#!/usr/bin/env python
"""
 Compute maximally localized Wannier functions using symmetry information.

 Reference: 
   R1. N. Marzari and D. Vanderbilt PRB 56 12847 (1997)
   R2. I. Souza, N. Marzari and D. Vanderbilt PRB 65 035109 (2001)
   R3. T. Koretsune Comp. Phys. Comm. 285 108645 (2023)
   R4. A. Damle, A. Levitt and L. Lin, Multiscale Model. Simul. 17, 167 (2019)
   R5. J. Qiao, G. Cistaro and N. Marzari, arXiv:2612.38492 (2026)
"""

import numpy as np
import scipy.linalg
import itertools
import functools
import contextlib
import subprocess
import textwrap
import datetime
import importlib.metadata
import argparse
import json
import shlex
import os
import sys
import traceback
import logging

from symwannier.win import Win
from symwannier.mmn import Mmn, _ranges
from symwannier.amn import Amn
from symwannier.sym import Sym
from symwannier.eig import Eig
from symwannier.nnkp import Nnkp
from symwannier.timedata import TimeData
from symwannier.kdist import KDist, world_comm

class _TangentSymmetrizer:
    """Projection of a tangent direction onto those that keep the rotations symmetric.

    A direction d holds an anti-Hermitian num_wann x num_wann matrix per k-point,
    in the local frame of Umat(k): the rotations move to Umat(k) exp(a d(k)). The
    full-BZ states are defined as the images of the irreducible ones with the band
    index untouched, and Umat as the irreducible rotations times the projector
    rotation W(g,k) = Rmat[g] diag(exp(-2 pi i k.Rshift[g])) (Amn.symmetrize_expand).
    Keeping that relation through the step needs

        d(gk) = W(g,k)^dagger d(k) W(g,k)        (conjugated when g is antiunitary)

    across a star and the same with d(k) on both sides within the little group
    G_k. The projection takes every direction of a star back to its irreducible
    point, averages the star and then G_k, and maps the result out again. It is
    orthogonal in <A,B> = sum_k Re Tr(A_k^dagger B_k), so a projected descent
    direction stays a descent direction.
    """

    def __init__(self, sym, amn, kd):
        Rmat, Rshift, _ = amn.projection_sym_mat()

        def rot(isym, k):
            return Rmat[isym] * np.exp(-2j*np.pi * np.einsum("a,na->n", k, Rshift[isym]))[None, :]

        self.kd = kd
        self.nks = sym.nks
        ks = range(kd.k0, kd.k1)
        self.iks = sym.equiv[kd.k0:kd.k1]
        self.trev = np.array([sym.t_rev[sym.equiv_sym[k]] == 1 for k in ks], dtype=bool)
        self.W = np.array([rot(sym.equiv_sym[k], sym.irr_kpoints[sym.equiv[k]]) for k in ks])
        self.count = np.bincount(sym.equiv, minlength=sym.nks).astype(float)
        # every (irreducible k-point, little-group operation) pair, flat, since the
        # little groups differ in size and most k-points have a small one
        pairs = [ (i, h) for i in range(sym.nks) for h in sym.little_group(i) ]
        self.pair_k = np.array([ i for i, _ in pairs ], dtype=int)
        self.pair_W = np.array([ rot(h, sym.irr_kpoints[i]) for i, h in pairs ])
        self.pair_trev = np.array([ sym.t_rev[h] == 1 for _, h in pairs ], dtype=bool)
        self.order = np.bincount(self.pair_k, minlength=sym.nks).astype(float)

    @staticmethod
    def _forward(W, X, trev):
        """W^dagger X W, conjugated where trev"""
        Y = np.einsum("kml,kmn,knj->klj", np.conj(W), X, W, optimize=True)
        return np.where(trev[:, None, None], np.conj(Y), Y)

    def __call__(self, d):
        # back to the irreducible point, and the average over the star
        dc = np.where(self.trev[:, None, None], np.conj(d), d)
        back = np.einsum("kml,kln,kjn->kmj", self.W, dc, np.conj(self.W), optimize=True)
        irr = np.zeros((self.nks,) + d.shape[1:], dtype=complex)
        np.add.at(irr, self.iks, back)
        irr = self.kd.sum(irr) / self.count[:, None, None]
        # the average over the little group
        avg = np.zeros_like(irr)
        np.add.at(avg, self.pair_k, self._forward(self.pair_W, irr[self.pair_k], self.pair_trev))
        avg /= self.order[:, None, None]
        # out to the star
        return self._forward(self.W, avg[self.iks], self.trev)


class Wannierize:
    """Compute maximally localized (and symmetry-adapted) Wannier functions.

    Parameters
    ----------
    prefix : str
        Prefix for input/output files (e.g., ``prefix.win``, ``prefix.mmn``).
    lsym : bool, optional
        Use symmetry-aware inputs (``*.isym``, ``*.immn``, ``*.iamn``, ``*.ieig``).
    lsite_sym : bool, optional
        Apply site symmetry after Wannierization (implies ``lsym=True``).
    prec : bool, optional
        If True, write high-precision outputs for hr.dat / tb.dat.
    log_level : int or str, optional
        Logging level (e.g., logging.DEBUG, logging.INFO, or 'DEBUG', 'INFO').
    log : logging.Logger, optional
        Logger to use; if not provided a module logger is created.
    minimizer : {"cg", "sd", "lbfgs"}, optional
        Conjugate gradients with wannier90's line search (default), steepest
        descent, or L-BFGS. See update_mmn.
    comm : mpi4py communicator, optional
        Distribute the k-points over the ranks of comm. Mmn, Umat and Umat_opt
        hold only the local k-points; Amn, the eigenvalues and the windows are
        kept on every rank. Only rank 0 writes files. The caller silences the
        other ranks and calls comm.Abort() on an exception (see main()).
    snap_kp : bool, optional
        Snap the k-points of prefix.nnkp to the exact i/mp_grid rationals of the
        Monkhorst-Pack grid (default: True).
    variational : bool, optional
        Experimental. Minimize the total spread directly with respect to the
        disentangled subspace and the gauge together (R4), by L-BFGS-B, instead of
        the two steps of R2 (disentanglement, then the gauge); minimizer is then
        not used. With lsite_sym the independent variables are the gauge matrices
        on the irreducible k-points, kept symmetry adapted (R5). See variational.py.
        Not with comm of more than one rank.
    variational_method : str, optional
        How the variational minimization moves on the gauge: "cayley" (default),
        L-BFGS-B on Cayley parameters of the unitary matrices, or "stiefel",
        Riemannian L-BFGS on the unitary group and the Stiefel manifold of the
        subspace (variational.StiefelVariational).
    keep_cut_bands : bool, optional
        Keep the bands of multiplets cut by num_bands in the outer window instead
        of leaving them out where they are cut (drop_incomplete_bands). Default:
        False.
    target : str, optional
        Experimental. Do not read prefix.amn (prefix.iamn) but build the initial
        projections from Mmn, as the most localized functions about given centers with
        given representations (spectral.py): "win", those of the projections of the win
        file, which may differ from those of the DFT run, or "FILE" or "FILE:NAME", of a
        file of targets (targets.py). With disentanglement they are made of the bands of
        the outer window. Not with dis_froz_proj.
    auto : {"atoms", "free"}, optional
        Experimental. As target, but it is searched for: on the atoms only, the most
        localized one, or at any position, the one with the smallest spread among the best
        refine ones (band_representations.choose_target). "free" without lsite_sym:
        localized functions picked from Mmn, without a target (auto_init.py).
    refine : int, optional
        With auto = "free" and lsite_sym: how many targets to minimize (default: 3).
    export_amn : bool, optional
        With target or auto (not "free" without lsite_sym), write the projections to
        prefix.amn (prefix.iamn with symmetry, and prefix.isym with their rotation
        matrices) in output_dir.
    output_dir : str, optional
        Directory for prefix_hr.dat, prefix_tb.dat, prefix_u.mat and
        prefix_u_dis.mat, made when they are written. Default: symwan, or
        symwan_sa with lsite_sym, in the directory of prefix.
    """

    def __init__(self, prefix, *, lsym=False, lsite_sym=False, prec=False, log_level=None, log=None, snap_kp=True, comm=None, minimizer="cg", output_dir=None, write_hr_irr=False, variational=False, variational_method="cayley", keep_cut_bands=False, target=None, auto=None, refine=3, export_amn=False):
        self.log = log or logging.getLogger(__name__)
        if not self.log.handlers:
            # Determine log level
            if log_level is None:
                level = logging.INFO
            elif isinstance(log_level, str):
                level = getattr(logging, log_level.upper(), logging.INFO)
            else:
                level = log_level
            logging.basicConfig(level=level, handlers=[_ConsoleHandler()])
        if variational_method not in ("cayley", "stiefel"):
            raise ValueError("variational_method must be 'cayley' or 'stiefel', not {!r}".format(
                variational_method))
        if auto not in (None, "atoms", "free"):
            raise ValueError("auto must be 'atoms' or 'free', not {!r}".format(auto))
        if auto is not None and target is not None:
            raise ValueError("either auto or target, not both")
        if auto == "atoms" and not (lsym or lsite_sym):
            raise ValueError("auto = 'atoms' needs the symmetry of prefix.isym (-s or -S)")
        # where the initial projections come from: prefix.amn; the centers and representations
        # of a target (spectral.py); or localized functions picked without one (auto_init.py)
        self._start = ("amn" if auto is None and target is None else
                       "picked" if auto == "free" and not lsite_sym else "target")
        self.target, self.auto = target, auto
        if export_amn and self._start != "target":
            raise ValueError("export_amn needs a target (or auto with a search for one)")
        search = auto is not None and self._start == "target"
        _section("Search for the centers and representations" if search else "Input")
        self.log.debug(f"Initializing Wannierize with prefix={prefix}, lsym={lsym}, lsite_sym={lsite_sym}")
        self.prefix = prefix
        self.time = TimeData(log=self.log)
        self.time.start_clock("input")
        self.win = Win(prefix, log=self.log)
        self.log.debug(f"Loaded win: num_wann={self.win.num_wann}")
        self.snap_kp = snap_kp
        self.nnkp = Nnkp(prefix + ".nnkp", log=self.log, snap_kp=snap_kp)
        self.log.debug(f"Loaded nnkp: nk={self.nnkp.nk}, nb={self.nnkp.nb}, num_wann={self.nnkp.num_wann}")
        self.kd = KDist(self.nnkp.nk, comm)
        if variational and self.kd.size > 1:
            raise ValueError("the variational minimization (-V) does not support MPI yet; "
                             "run it on one rank")
        if not self.kd.serial:
            self.log.info("k-points distributed over %d MPI ranks, %d to %d per rank",
                          self.kd.size, min(self.kd.counts), max(self.kd.counts))
        self.lsym = lsym
        self.lsite_sym = lsite_sym
        if self._start != "amn" and self.win.dis_froz_proj and self.win.num_bands > self.win.num_wann:
            raise ValueError("dis_froz_proj needs the projections of prefix.amn: use the "
                             "energy windows without them")
        # before Mmn is read: the search reads it, too
        self._target_lines = self._target_results = None
        if target is not None and target != "win":
            from symwannier.targets import read_target
            self._target_name, self._target_lines = read_target(target)
        elif search:
            self._search_target(refine, minimizer)
        # H(R) also by its irreducible blocks (hr_irr.py), for -S only
        if write_hr_irr and not lsite_sym:
            raise ValueError("--write-hr-irr needs -S: only symmetry-adapted Wannier "
                             "functions transform into each other")
        if write_hr_irr:
            from symwannier import hr_irr
            hr_irr._h5py()      # fail early if h5py is missing
        self.write_hr_irr = write_hr_irr
        self.prec = prec
        self.projectability_disentangle = self.win.dis_froz_proj
        if self.lsite_sym:
            self.lsym = True

        if self.lsym:
            with self.time.clock("read sym"):
                self.sym = Sym(file_sym=prefix + ".isym", nnkp=self.nnkp, log=self.log)
            self.log.debug(f"Loaded symmetry: nsym={len(self.sym.s)}")
            ext = 'i'
        else:
            self.sym = None
            ext = ''

        # -S -V: Mmn is kept on the irreducible k-points; the disentanglement and
        # the spread minimization work from them, and the overlaps of the full mesh
        # are built a block of k-points at a time (rotate_mmn0). mmn0 is expanded
        # to the full mesh only if a step still needs it.
        self._mmn_irr_only = bool(variational and lsite_sym)
        with self.time.clock("read mmn"):
            mmn = Mmn(file_mmn = prefix+"." + ext + "mmn", nnkp=self.nnkp, sym=self.sym, log=self.log, kd=self.kd,
                      expand=not self._mmn_irr_only)
        self._mmn_reader = mmn
        self._mmn0 = mmn.mmn
        self.log.debug("Loaded Mmn: shape={}".format(None if mmn.mmn is None else mmn.mmn.shape))

        self.num_bands = mmn.num_bands
        # without num_wann in the win file: all bands, until the target tells the number
        self._num_wann_given = self.win._settings["num_wann"][1]
        if self._num_wann_given and self.win.num_wann <= 0:
            raise ValueError("num_wann = {} in {}".format(self.win.num_wann, self.win.file_win))
        if not self._num_wann_given and self._start != "amn":
            self._default_num_wann()
        if self.num_bands != self.win.num_bands:
            raise ValueError("{} has {} bands, but num_bands = {} in {}.win (num_bands defaults "
                             "to num_wann and does not count exclude_bands)".format(prefix + "." + ext + "mmn", self.num_bands, self.win.num_bands, prefix))
        num_wann = self.num_wann = self.win.num_wann
        self.nk = self.nnkp.nk
        self.kpts = self.nnkp.kpoints
        self.nb = self.nnkp.nb
        self.bvec = self.nnkp.bvec
        self.wb = self.nnkp.wb
        self.kb2k = mmn.kb2k   # index of k+b, for every k-point of the mesh
        # U(k+b) for the local k-points, wherever k+b is held
        self._kb_plan = self.kd.plan(self.kd.local(self.kb2k))

        self.export_amn = export_amn
        self.spectral_info = None
        if self._start == "target":
            self._setup_spectral(self._target_lines)
            if self._num_wann_given and self.num_wann != num_wann:
                raise ValueError("the target {} has {} functions, but num_wann = {} in {}".format(
                    target, self.num_wann, num_wann, self.win.file_win))
        elif self._start == "picked":
            self._setup_picked()
        else:
            with self.time.clock("read amn"):
                self.amn = Amn(prefix+"." + ext + "amn", nnkp=self.nnkp, sym=self.sym, log=self.log)
        with self.time.clock("read eig"):
            self.eig = Eig(prefix+"." + ext + "eig", sym=self.sym, log=self.log)
        self.log.debug(f"Loaded Eig: shape={self.eig.eig.shape}")

        # the expansion cannot reproduce a band whose degenerate multiplet is cut by
        # num_bands; run() checks for them once the outer window is known
        self._mmn_for_band_check = mmn if self.sym is not None else None
        self._setup_guide_centres()

        if self._start == "amn":
            self._setup_projectability()
        self._validate_inputs()
        self.Umat_opt = None
        self._dis_kk = None      # the k-points of the disentanglement, if irreducible
        self._dis_symmetric = None   # the choice of a symmetric subspace (_setup_dis_symmetry)

        # default: symwan/ (symwan_sa/ with -S) next to the inputs
        if output_dir is None:
            output_dir = default_output_dir(prefix, self.lsite_sym)
        self.output_dir = output_dir
        seedname = os.path.join(output_dir, os.path.basename(prefix))
        self.file_hr_dat = seedname + "_hr.dat"
        self.file_hr_irr = seedname + "_hr_irr.h5"
        self.file_tb_dat = seedname + "_tb.dat"
        self.file_u_mat = seedname + "_u.mat"
        self.file_u_dis_mat = seedname + "_u_dis.mat"
        self.file_chk = seedname + ".chk"
        self.file_band = seedname + "_band"
        self.file_wsvec = seedname + "_wsvec.dat"
        self.file_centres_xyz = seedname + "_centres.xyz"
        self.file_json = seedname + ".json"
        self.file_targets = seedname + ".targets"
        self.file_amn = seedname + "." + ext + "amn"
        self.file_isym = seedname + ".isym"     # with the exported prefix.iamn
        for file_name in (self.file_amn, self.file_amn + ".gz") + (
                (self.file_isym,) if self.sym is not None else ()):
            if export_amn and os.path.exists(file_name):
                raise FileExistsError("{} exists; the exported projections do not replace it"
                                      .format(file_name))

        self.disentangle = (self.num_bands > self.num_wann)

        if minimizer not in ("sd", "cg", "lbfgs"):
            raise ValueError("minimizer must be 'sd', 'cg' or 'lbfgs', not {!r}".format(minimizer))
        self.minimizer = minimizer
        self.variational = variational
        self.variational_method = variational_method
        self.keep_cut_bands = keep_cut_bands
        self._dropped_bands = self._kept_bands = None   # by drop_incomplete_bands
        self.variational_ibz = None
        self.disentanglement_ibz = None
        # the minimization stops when the gradient, root mean square over the
        # k-points of dOmega/dW(k) (A^2 per radian), falls below this
        self.grad_thr = 1e-4
        self.lbfgs_memory = 10   # steps the L-BFGS minimization remembers
        self.num_cg_steps = 5    # conjugate steps between restarts, wannier90's default
        # the centers and spreads are printed at the start and the end, and every
        # num_print_cycles iterations when the win file asks for it
        self.num_print_cycles = self.win.num_print_cycles
        self._written = []       # output files, for the summary at the end
        self._dis_history = []   # (iteration, Omega_I, delta) of dis_extract
        self._dis_converged = None
        self._history = []       # (iteration, Omega, Omega_I, Omega_D, Omega_OD, gradient)
        self._min_status = None  # "converged", "stalled" or "not converged"
        self.time.stop_clock("input")

    def _setup_projectability(self):
        # projectability p_mk = sum_n |<psi_mk|g_n>|^2
        self.projectability = np.einsum(
            "knm,knm->kn", self.amn.amn, np.conj(self.amn.amn), optimize=True
        ).real
        if not np.all(np.isfinite(self.projectability)):
            raise ValueError("Amn contains NaN or inf")
        proj_log = self.log.info if self.projectability_disentangle else self.log.debug
        # p_mk > 1 shows that the projections are not orthonormal, and then the
        # thresholds dis_proj_min and dis_proj_max have no meaning
        self.projectability_orthonormal = np.max(self.projectability) <= 1 + 1e-6
        if not self.projectability_orthonormal:
            proj_log(
                "projectability reaches %.3f, so the projections are not orthonormal; "
                "only the energy windows are meaningful for this calculation",
                np.max(self.projectability))

    def _blank_amn(self):
        self.amn = Amn.blank(self.nnkp, self.num_bands, self.num_wann, sym=self.sym, log=self.log)

    def _search_target(self, refine, minimizer):
        """The lines of the target for auto, on every rank; the search runs on rank 0."""
        from symwannier.band_representations import choose_target
        from symwannier.spectral import SpectralError
        self.log.info("functions on the atoms" if self.auto == "atoms"
                      else "functions about any centers of the cell")
        error = None
        if self.kd.is_root:
            try:
                with self.time.clock("search"):
                    self._target_results = choose_target(self.prefix, self.auto == "atoms", refine,
                                                         log=self.log, minimizer=minimizer)
            except Exception as e:      # raised on every rank
                if self.kd.serial:
                    raise
                error = "{}: {}".format(type(e).__name__, e)
        lines = self._target_results[0]["projections"] if self._target_results else None
        if not self.kd.serial:
            lines, error = self.kd.comm.bcast((lines, error), root=0)
            if error is not None:
                raise SpectralError(error)
        self._target_name, self._target_lines = "1", lines
        self.log.info("  taken: 1")
        _section("Input")

    def _setup_spectral(self, lines=None, functions=None):
        """The projections (functions: their centers and rotation matrices; lines: of a
        target; else those of the win file) and, for isolated bands, Amn."""
        if functions is not None:
            self._set_num_wann(len(functions[0]))
            self._replace_projections(*functions)
        else:
            self._set_spectral_targets(lines)
        self._blank_amn()
        if self.num_bands == self.num_wann:
            with self.time.clock("initial amn"):
                self._init_spectral()
        # else in run(), when the windows are known

    def _set_spectral_targets(self, lines=None):
        """Take the projections of the win file, which need not be those of the DFT run,
        or those of lines, with their number as num_wann.

        Their centers and rotation matrices replace those of prefix.nnkp and
        prefix.isym. Without a projections block (auto_projections) those are kept.
        """
        from symwannier import make_nnkp
        from symwannier.band_representations import is_part, part_functions
        from symwannier.orbitals import rotation_matrices
        self._other_centers = False
        if self.win._get_param_keyword("select_projections", None, dtype=str) is not None:
            raise ValueError("select_projections is not supported without prefix.amn")
        if (self.win._find_block("unit_cell_cart") is not None
                and not np.allclose(make_nnkp.read_lattice(self.win), self.nnkp.a, atol=1e-4)):
            raise ValueError("unit_cell_cart of {} is not the lattice of prefix.nnkp".format(
                self.win.file_win))
        block = self.win._find_block("projections") if lines is None else lines
        if block is None:
            self.log.info("no projections in %s: those of prefix.%s are used", self.win.file_win,
                          "nnkp" if self.sym is None else "isym")
            return
        spinors = make_nnkp._logical(self.win, "spinors")
        if self.sym is not None and spinors != self.sym.spinors:
            raise ValueError("spinors = {} in {}, but prefix.isym is {} spinors".format(
                ".true." if spinors else ".false.", self.win.file_win,
                "with" if self.sym.spinors else "without"))
        a = self.nnkp.a
        labels, atoms = make_nnkp.read_atoms(self.win, a)
        parts = [line for line in block if is_part(line)]       # not of wannier90's syntax
        block = [line for line in block if not is_part(line)]
        if parts and self.sym is None:
            raise ValueError("representations (rep=) need the symmetry of prefix.isym (-s or -S)")
        projections, centers = [], np.zeros((0, 3))
        if block or not parts:
            projections = make_nnkp.read_projections(
                block, labels, atoms, np.linalg.inv(a).T,
                self.num_wann if lines is None and not parts else 0, spinors, self.log)
            centers = np.array([p.site for p in projections])
        rotmat = None
        if self.sym is not None:
            if projections:
                rotmat, centers = rotation_matrices(projections, self.sym, a)
            if parts:
                centers2, rotmat2 = part_functions(parts, self.sym, a, labels, atoms, self.log)
                if projections:
                    zero = np.zeros((self.sym.nsym, len(centers), len(centers2)))
                    rotmat2 = np.block([[rotmat, zero], [zero.swapaxes(1, 2), rotmat2]])
                centers, rotmat = np.concatenate([centers, centers2]), rotmat2
        if len(centers) != self.num_wann and lines is None:
            raise ValueError("{} has {} projections, but num_wann = {}".format(
                self.win.file_win, len(centers), self.num_wann))
        self._set_num_wann(len(centers))
        self._replace_projections(centers, rotmat)

    def _replace_projections(self, centers, rotmat=None):
        old = getattr(self.nnkp, "nw2r", None)
        self._other_centers = (old is None or old.shape != centers.shape
                               or not np.allclose(old, centers, atol=1e-4))
        self.nnkp.nw2r = centers
        if self.sym is not None:
            self.sym.rotmat, self.sym.centers = rotmat, centers

    def _default_num_wann(self):
        """num_wann (and num_bands) that prefix.win does not give: that of the bands."""
        from symwannier.spectral import SpectralError
        if self.target == "win":
            raise SpectralError("--target win needs num_wann in {}".format(self.win.file_win))
        if self.win._get_param_keyword("num_bands", None, dtype=int) is None:
            self.win.num_bands = self.num_bands
            self.win._settings["num_bands"] = ("those of the mmn file", False)
        self.win.num_wann = self.win.num_bands
        self.win._settings["num_wann"] = ("not given", False)
        if self._start == "picked" and any(self.win._settings[name][1] for name in (
                "dis_froz_max", "dis_win_max", "dis_win_min")):
            raise SpectralError("--auto free with energy windows needs num_wann in {}{}".format(
                self.win.file_win, "" if self.lsite_sym else " (or -S, if a gap is above the frozen window)"))

    def _set_num_wann(self, num_wann):
        if num_wann > self.num_bands:
            raise ValueError("{} projections for {} bands".format(num_wann, self.num_bands))
        self.num_wann = self.win.num_wann = num_wann
        self.disentangle = self.num_bands > num_wann
        self.win.dis_num_iter = (self.win._get_param_keyword("dis_num_iter", 200, dtype=int)
                                 if self.disentangle else 0)

    def _init_spectral(self):
        """self.amn from Mmn and the projection centers, without prefix.amn."""
        from symwannier.spectral import spectral_amn
        dis = self.num_bands > self.num_wann
        if not dis:     # below the files read
            self.log.info("")
        self.log.info("initial projections: the most localized functions about the projection "
                      "centers, from Mmn (experimental)")
        kd = self.kd
        rows = np.arange(self.nk) if self.sym is None else self.sym.iks2ik
        if kd.serial:
            mmn = self.mmn0 if self.sym is None else self.mmn0_irr()
        else:     # on rank 0
            mmn = kd.plan(rows if kd.is_root else rows[:0]).fetch(self.mmn0)
        self.spectral_info = spectral_amn(
            self.amn, mmn, rows, self.kb2k,
            lambda umat: kd.allgather(self.rotate_mmn0(kd.local(umat))),
            window=self.index_win if dis else None, frozen=self.index_froz if dis else None,
            kd=kd, log=self.log)
        self.log.info("")

    def _setup_picked(self):
        # without sym: neither the projections of prefix.isym nor their symmetry
        self.amn = Amn.blank(self.nnkp, self.num_bands, self.num_wann, log=self.log)
        if self.num_bands == self.num_wann:
            with self.time.clock("initial amn"):
                self._init_picked()
        # else in run(), when the windows are known

    def _init_picked(self):
        """self.amn and the guiding centers from Mmn alone."""
        from symwannier.auto_init import auto_amn
        dis = self.num_bands > self.num_wann
        if not dis:     # below the files read
            self.log.info("")
        self.log.info("initial projections: localized functions picked from Mmn, without the "
                      "projections of the input (experimental)")
        kd = self.kd
        mmn = self.mmn0
        if not kd.serial:     # on rank 0
            mmn = kd.plan(np.arange(self.nk if kd.is_root else 0)).fetch(mmn)
        a, centers, self.spectral_info = auto_amn(
            self.nnkp, mmn, self.kb2k, self.num_wann,
            window=self.index_win if dis else None, frozen=self.index_froz if dis else None,
            kd=kd, log=self.log)
        self.amn.set_amn(a)
        self.amn.projection_centers = centers
        self.log.info("")

    def _start_text(self):
        """How the initial projections were asked for, as on the command line."""
        return "--target {}".format(self.target) if self.auto is None else "--auto {}".format(self.auto)

    def _report_center_shift(self):
        """How far the Wannier centers are from those of the target: only -S keeps them there."""
        d = self.r.real @ np.linalg.inv(self.nnkp.a) - self.amn.projection_centers
        d = np.linalg.norm((d - np.round(d)) @ self.nnkp.a, axis=1)
        self.spectral_info["max_center_shift"] = float(np.max(d))
        self.log.info("distance of the Wannier centers from those of the target: up to %.4f Ang", np.max(d))
        if self.auto == "atoms" and np.max(d) > 0.5:
            self.log.warning("functions moved away from the atoms in the minimization, by up to %.2f Ang "
                             "(num_iter = 0 keeps the start)", np.max(d))

    def _write_targets(self):
        """The targets of the search of auto, the one taken first."""
        if not self.kd.is_root:
            return
        from symwannier.band_representations import write_targets
        self._written.append(self.file_targets)
        write_targets(self.file_targets, self._target_results, [
            "wannierize {} --auto {}: 1 was taken".format("-S" if self.lsite_sym else "-s", self.auto)])

    def _write_spectral_amn(self):
        if not self.kd.is_root:
            return
        self._written.append(self.file_amn)
        self.amn.write_amn(self.file_amn, irreducible=self.sym is not None)
        if self.sym is not None:
            # the projections may not be those of prefix.isym
            self._written.append(self.file_isym)
            self.sym.write_projections(self.prefix + ".isym", self.file_isym)
        elif self._other_centers:
            self.log.info("the projection centers are not those of prefix.nnkp: to use the exported "
                          "%s, write them as the projections of the win file and make prefix.nnkp "
                          "again (symwannier nnkp)",
                          os.path.basename(self.file_amn))

    def run(self):
        """Disentangle, minimize the spread and write the output files."""
        self._written, self._dis_history, self._history = [], [], []
        self._dis_converged = self._min_status = None
        self._dropped_bands = self._kept_bands = None
        # with disentanglement, the band check needs the outer window
        if not self.disentangle:
            self.check_unreproduced_bands()
        self._print_parameters()
        # disentanglement. minimize omega_I
        if self.disentangle:
            _section("Disentanglement")
            with self.time.clock("disentanglement"):
                with self.time.clock("window"):
                    if self.projectability_disentangle:
                        self.dis_window_projectability()
                    else:
                        self.dis_window()
                    if not self.keep_cut_bands:
                        self.drop_incomplete_bands()
                    self.check_unreproduced_bands()
                    self._setup_dis_irr()
                if self._start == "target":
                    with self.time.clock("initial amn"):
                        self._init_spectral()
                elif self._start == "picked":
                    with self.time.clock("initial amn"):
                        self._init_picked()
                    self._setup_guide_centres()
                    self.log.info("")
                with self.time.clock("projection"):
                    self.dis_project()
                with self.time.clock("iterations"):
                    self.dis_extract()
                if self._dis_kk is not None and not self._check_dis_irr():
                    self.log.warning(
                        "Omega_I from the irreducible k-points differs from that on the full "
                        "k-mesh by %.1e Ang^2 (e.g. a degenerate multiplet cut by num_bands "
                        "in the outer window), so the disentanglement is repeated on the "
                        "full k-mesh", self.dis_irr_diff)
                    self._dis_kk = self._mmn0_irr = None
                    self.disentanglement_ibz = False
                    self._dis_history = []
                    with self.time.clock("projection"):
                        self.dis_project()
                    with self.time.clock("iterations"):
                        self.dis_extract()
            # M0 U_opt(k+b) of the iterations is not used after them
            # (calc_womegaI forms it again)
            self.mmn0U = None

        # minimize omega_tot, show the final spreads and write hr.dat; the final
        # U and its spreads are timed as the last part of the minimization
        # (post_process stops the clock)
        with self.time.clock("spread minimization"):
            if self.variational:
                self.variational_wannierization()
            else:
                self.wannierization()
            self.post_process()

    def drop_incomplete_bands(self):
        """Take the bands not closed under the symmetry out of the outer window.

        num_bands can cut a degenerate multiplet at some k-points. The highest bands
        there (Sym.incomplete_bands) cannot be symmetrized, and the overlaps with
        them are not symmetric. They are taken out of the outer window at those
        k-points only, so that the bands used are closed under the symmetry at every
        k-point. Not where one of them is frozen, or where fewer than num_wann
        bands would be left: these stay, with a warning.

        Needs dis_window() or dis_window_projectability().
        """
        self._dropped_bands = self._kept_bands = None
        sym = self.sym
        if sym is None or sym.nbnd != self.num_bands:
            return
        drop = sym.incomplete_bands[sym.equiv] & self.index_win
        if not np.any(drop):
            return
        frozen = np.any(drop & self.index_froz, axis=1)
        few = np.sum(self.index_win & ~drop, axis=1) < self.num_wann
        for name, keep in (("they are in the frozen window", frozen),
                           ("fewer than num_wann = {} bands would be left".format(self.num_wann),
                            few & ~frozen)):
            stars = np.unique(sym.equiv[keep])
            if len(stars):
                self.log.warning(
                    "num_bands = %d cuts degenerate multiplets in the outer window at "
                    "irreducible k-points %s; the bands are kept, as %s, and the result is "
                    "not exactly symmetric. Increase num_bands",
                    self.num_bands, _ranges(stars + 1), name)
                kept = drop & np.isin(sym.equiv, stars)[:, None]
                self._kept_bands = kept if self._kept_bands is None else self._kept_bands | kept
                drop = drop & ~kept
        if not np.any(drop):
            return
        self._dropped_bands = drop
        self.index_win = self.index_win & ~drop
        self.index_nfroz = self.index_win & ~self.index_froz
        self.len_nfroz = np.sum(self.index_nfroz, axis=1)
        self.ndimwin = np.sum(self.index_win, axis=1)

        irr = drop[sym.iks2ik]
        lines = ["bands left out of the outer window at %d irreducible k-points (%d of the "
                 "full mesh), where num_bands = %d cuts degenerate multiplets:"
                 % (np.sum(np.any(irr, axis=1)), np.sum(np.any(drop, axis=1)), self.num_bands),
                 "    %6s  %-28s  %10s  %s" % ("irr. k", "k (crystal)", "min weight", "bands")]
        for iks in np.flatnonzero(np.any(irr, axis=1)):
            bands = np.flatnonzero(irr[iks])
            lines.append("    %6d  (%8.5f,%8.5f,%8.5f)  %10.4f  %s" % (
                (iks + 1,) + tuple(sym.irr_kpoints[iks])
                + (np.min(sym.incomplete_norm[iks, bands]), _ranges(bands + 1))))
        lines.append("    (min weight: smallest squared norm of the band under G_k; 1 for a "
                     "complete multiplet)")
        self.log.info("%s\n", "\n".join(lines))

    def check_unreproduced_bands(self):
        """Report the bands the symmetry expansion does not reproduce (Mmn.check_bands).

        Warns if such bands are used (inside the outer window, or any band without
        disentanglement). With disentanglement, call dis_window() or
        dis_window_projectability() first.
        """
        mmn = self._mmn_for_band_check
        self._band_ceiling = None   # every band below it reproduced (Mmn.check_bands)
        if mmn is None:
            return
        window, used, dropped = None, None, None
        if self.disentangle:
            dropped = self._dropped_bands
            if not hasattr(self, "index_win"):
                raise RuntimeError("check_unreproduced_bands needs the outer window: "
                                   "call dis_window() or dis_window_projectability() first")
            window = (self.win.dis_win_min,
                      self.win.dis_win_max if self.win.has_dis_win_max else None)
            used = self.index_win
        _, self._band_ceiling = mmn.check_bands(eig=self.eig.eig, window=window, used=used,
                                                 dropped=dropped)
        if self.disentangle:
            self.log.info("")

    def wannierization(self):
        """
        wannierization procedure
        """
        self.log.debug("Starting wannierization loop")
        _section("Spread minimization")
        with self.time.clock("initial U"):
            self.init_Umat_and_Mmn()

        omega = self.calc_omega(self.mmn)
        self.log.debug(f"Initial omega_tot = {omega:.8f}")
        _print("  initial centers and spreads")
        self.show_spreads()
        _print("! Initial:  omega_tot = {:15.8f}    time: {:12.6f}".format(omega, self.time.get_time()))
        _print()
        _print("  {:>4s}  {:>17s}  {:>10s}  {:>10s}  {:>9s}".format("iter", "Omega [Ang^2]", "change", "gradient", "time [s]"))
        self._print_iteration(0, omega, None, None)
        self._reset_minimizer()
        with self.time.clock("minimization"):
            self._min_status = "not converged" if self.win.num_iter > 0 else "not run"
            n_done = 0
            changes = []    # of Omega, for conv_window
            for i in range(self.win.num_iter):
                self.log.debug(f"Wannierization iteration {i+1}/{self.win.num_iter}")
                omega_prev = omega
                with self.time.clock("gradient"):
                    dw = self.calc_dw()
                with self.time.clock("step"):
                    omega = self.update_mmn(dw, omega)
                if self._converged:
                    self.log.debug("Wannierization converged")
                    self._min_status = "converged"
                    _print("  converged after {} iterations (gradient {:.2e} < {:.1e} Ang^2)".format(
                        n_done, self.grad_norm, self.grad_thr))
                    break
                if self._stalled:
                    self._min_status = "stalled"
                    _print("  stopped after {} iterations: no step lowers the spread (gradient {:.2e} Ang^2)".format(
                        n_done, self.grad_norm))
                    break
                n_done = i + 1
                self.log.debug(f"Iteration {i+1}: omega_tot = {omega:.8f}, delta_omega = {abs(omega - omega_prev):.2e}, gradient = {self.grad_norm:.2e}")
                self._print_iteration(i + 1, omega, omega_prev, self.grad_norm)
                if self.num_print_cycles and (i + 1) % self.num_print_cycles == 0:
                    _print("  centers and spreads at iteration {}".format(i + 1))
                    self.show_spreads()
                # wannier90's test (wann_main, internal_test_convergence), for conv_window > 1
                changes.append(omega - omega_prev)
                window = self.win.conv_window
                if window > 1 and len(changes) >= window and all(abs(d) <= self.win.conv_tol for d in changes[-window:]):
                    self._min_status = "converged"
                    _print("  converged after {} iterations: the change of Omega < {:.1e} Ang^2 over {} iterations".format(
                        n_done, self.win.conv_tol, window))
                    break
        if self._min_status == "not converged" and self.win.num_iter > 0:
            self.log.warning("the spread did not converge in num_iter = %d iterations "
                             "(gradient %.2e, threshold %.1e Ang^2)",
                             self.win.num_iter, self.grad_norm, self.grad_thr)
        _print()
        _print("! Final:    omega_tot = {:15.8f}    time: {:12.6f}".format(omega, self.time.get_time()))

    def variational_wannierization(self):
        """Minimize Omega directly over the subspace and the gauge (R4, R5).

        Replaces wannierization(): the two-step procedure of R2 becomes a joint
        minimization of the total spread over the unitary part and the
        disentangled subspace, by L-BFGS-B with the analytic gradient
        (variational.py). The gauge from Amn and, with disentanglement, from
        dis_extract is the starting point. With -S the spread is also shown as a
        sum over the stars of the irreducible k-points, before and after,
        with --log-level DEBUG.
        """
        from symwannier.variational import StiefelVariational, Variational
        _section("Spread minimization (variational)")
        self.log.warning("the variational minimization (-V) is experimental")
        _print()
        with self.time.clock("initial U"):
            self.init_Umat_and_Mmn()
            var = (StiefelVariational if self.variational_method == "stiefel" else Variational)(self)
        if var.use_irr:
            self.variational_ibz = bool(var.ibz)
        self._print_variational_setup(var)
        omega = self.calc_omega(self.mmn)
        _print("  initial centers and spreads")
        self.show_spreads()
        _print("! Initial:  omega_tot = {:15.8f}    time: {:12.6f}".format(omega, self.time.get_time()))
        self._print_star_table(var)
        _print()
        _print("  {:>4s}  {:>17s}  {:>10s}  {:>10s}  {:>9s}".format("iter", "Omega [Ang^2]", "change", "gradient", "time [s]"))
        self._print_iteration(0, omega, None, None)
        self.grad_norm = None
        prev = [omega]

        def step(i, umat, grad_norm, parts):
            # with var.ibz the spread comes from the irreducible k-points and the
            # full-mesh overlaps are formed only to print the spreads
            show = self.num_print_cycles and i % self.num_print_cycles == 0
            if parts is None or show:
                self.mmn = self.rotate_mmn0(umat)
                # also sets the centres and spreads that show_spreads prints
                omega_full = self.calc_omega(self.mmn)
            omega_i = omega_full if parts is None else parts[0]
            self.grad_norm = grad_norm
            self._print_iteration(i, omega_i, prev[0], grad_norm,
                                  parts=None if parts is None else parts[1:])
            prev[0] = omega_i
            if show:
                _print("  centers and spreads at iteration {}".format(i))
                self.show_spreads()

        with self.time.clock("minimization"):
            self._min_status, n_done = var.run(self.win.num_iter, callback=step)
            omega = var.finalize()
        if self._min_status == "converged":
            _print("  converged after {} iterations: {}".format(n_done, var.stop_reason))
        elif self._min_status == "stalled":
            _print("  stopped after {} iterations: {} (gradient {:.1e})".format(
                n_done, "no step lowers Omega" if self.variational_method == "stiefel"
                else "L-BFGS-B made no step", var.stall_gnorm))
        elif self._min_status == "not converged":
            self.log.warning("the spread did not converge in num_iter = %d iterations",
                             self.win.num_iter)
        if var.ibz:
            _print("      Omega, irreducible k-points - full mesh = {:.1e} Ang^2".format(
                var.final_diff))
        if var.n_near_cut:
            _print("      {} evaluations on the full k-mesh, with an M_nn at the branch cut of Im ln".format(
                var.n_near_cut))
        self._print_star_table(var)
        _print()
        _print("! Final:    omega_tot = {:15.8f}    time: {:12.6f}".format(omega, self.time.get_time()))

    def _print_variational_setup(self, var):
        """What -V optimizes, and where the spread is evaluated."""
        rows = [("independent k-points", "{} of {}".format(var.nkv, self.nk)),
                ("free bands", "up to {} at a k-point".format(var.nnmax) if var.has_Y
                 else "none: only the gauge is optimized"),
                ("variables", "{}{}".format(var.dim if self.variational_method == "stiefel" else var.size,
                                            ", before the average over G_k" if var.site_sym else "")),
                ("spread evaluated on", "the irreducible k-points (at the start {:.1e} Ang^2 from that "
                 "on the full k-mesh)".format(var.ibz_diff) if var.ibz else "the full k-mesh")]
        _print("variational minimization")
        for name, value in rows:
            _print_row(name, value, 20)
        _print()

    def _print_star_table(self, var):
        """The spread as a sum over the stars of the irreducible k-points (-V -S), a check
        shown with --log-level DEBUG."""
        if not var.use_irr or not self.log.isEnabledFor(logging.DEBUG):
            return
        _print()
        umat = self.Umat if not self.disentangle else np.matmul(self.Umat_opt, self.Umat)
        omega, rows = var.star_table(umat)
        _print("  spread from the irreducible k-points (Omega = sum of star sums / Nk):")
        _print("  {:>6s}  {:>5s}  {:>16s}  {:>16s}  {:>9s}".format(
            "irr k", "star", "g(k_irr)", "star sum / star", "max dev"))
        for iks, n, g0, mean, dev in rows:
            _print("  {:6d}  {:5d}  {:16.10f}  {:16.10f}  {:9.2e}".format(iks, n, g0, mean, dev))
        _print("  Omega (star sum) = {:15.10f} Ang^2".format(omega))

    def _print_iteration(self, i, omega, omega_prev, grad_norm, parts=None):
        """One row of the minimization table; the spread decomposed goes to prefix.json.
        parts: (Omega_I, Omega_D, Omega_OD) if known, else from self.mmn."""
        omega_i, omega_d, omega_od = self.calc_omega_detail(self.mmn) if parts is None else parts
        self._history.append((i, omega, omega_i, omega_d, omega_od, grad_norm))
        _print("  {:4d}  {:17.10f}  {:>10s}  {:>10s}  {:9.2f}".format(
            i, omega,
            "-" if omega_prev is None else "{:.2e}".format(omega - omega_prev),
            "-" if grad_norm is None else "{:.2e}".format(grad_norm),
            self.time.get_time()))

    def _mode(self):
        if self.lsite_sym:
            return "symmetry-adapted (-S)"
        if self.lsym:
            return "irreducible BZ (-s)"
        return "full BZ"

    def _print_parameters(self):
        """The parameters of the run, before it starts."""
        _section("Parameters")
        mesh = "{} x {} x {} ({} k-points".format(*self.win.mp_grid, self.nk)
        if self.sym is not None:
            mesh += ", {} irreducible".format(len(self.sym.irr_kpoints))
        rows = [("mode", self._mode()),
                ("num_wann", self.num_wann),
                ("num_bands", self.num_bands),
                ("k-mesh", mesh + ")")]
        if self.sym is not None:
            rows.append(("symmetry", "{} operations".format(len(self.sym.s))))
        if self.disentangle:
            outer = _window(self.win.dis_win_min, self.win.dis_win_max)
            frozen = (_window(self.win.dis_froz_min, self.win.dis_froz_max)
                      if self.win.has_dis_froz_window else None)
            if self.projectability_disentangle:
                # dis_froz_proj: the energies only bound the windows, which the
                # projectability decides
                outer += ", projectability >= dis_proj_min" + (
                    ", or " + frozen if frozen is not None else "")
                frozen = ("inside the outer window, projectability >= dis_proj_max"
                          + (" or " + frozen if frozen is not None else ""))
            rows += [("disentanglement", "projectability (dis_froz_proj)" if self.projectability_disentangle else "energy windows"),
                     ("outer window", outer)]
            # without dis_froz_max there is no frozen window
            if frozen is not None:
                rows.append(("frozen window", frozen))
            rows += [("dis_num_iter", self.win.dis_num_iter),
                     ("dis convergence", "|delta| < {:.1e} over {} iterations".format(
                         self.win.dis_conv_tol, self.win.dis_conv_window))]
        else:
            rows.append(("disentanglement", "none"))
        if self._start != "amn":
            rows.append(("initial U", "from Mmn, {} (experimental)".format(self._start_text())))
        if self.variational:
            from symwannier.variational import Variational
            how = ("Riemannian L-BFGS on the Stiefel manifold" if self.variational_method == "stiefel"
                   else "L-BFGS-B on Cayley parameters")
            rows += [("minimizer", "variational, subspace and gauge together "
                      "({}, experimental; --minimizer not used)".format(how)),
                     ("num_iter", self.win.num_iter),
                     ("convergence", "the change of Omega < {:.1e} Ang^2 over {} iterations".format(
                         Variational.omega_thr, Variational.conv_window))]
        else:
            rows += [("minimizer", self.minimizer),
                     ("num_iter", self.win.num_iter),
                     ("convergence", "gradient < {:.1e} Ang^2".format(self.grad_thr)
                      + (", or the change of Omega < {:.1e} Ang^2 over {} iterations".format(
                          self.win.conv_tol, self.win.conv_window) if self.win.conv_window > 1 else ""))]
        rows.append(("output", os.path.join(self.output_dir, "")))
        if self.kd.size > 1:
            rows.append(("MPI ranks", self.kd.size))
        for key, value in rows:
            _print_row(key, value, 17)
        # every keyword read from the win file, with the value used, and those not read
        _print("  {}:".format(os.path.basename(self.win.file_win)))
        for key, value, given in self.win.settings():
            _print_row(key, "{}{}".format(value, "" if given else "  (default)"), 26, indent=4)
        not_read = self.win.not_read()
        note = ""
        if "write_hr" in not_read or "write_tb" in not_read:
            note = " (hr.dat and tb.dat are always written)"
        _print("  ignored keywords of {}: {}{}".format(
            os.path.basename(self.win.file_win), ", ".join(not_read) if not_read else "none", note))

    def post_process(self):
        """Show the final spreads and write the output files."""
        self._final_spreads()
        if self._start == "target":
            self._report_center_shift()
        # started by run(), for the minimization and the final U
        self.time.stop_clock("spread minimization")
        self._write_output()

    def _final_spreads(self):
        """The final U (with -S, symmetrized) and its centers and spreads."""
        _section("Wannier functions")
        with self.time.clock("final U"):
            if self.disentangle:
                self.Umat = np.einsum("kmn,knp->kmp", self.Umat_opt, self.Umat, optimize=True)

            if self.lsite_sym:
                Umat_irk = self.kd.allgather(self.Umat)[self.sym.iks2ik[:]]
                self.log.info("symmetrization of the final U")
                with self.time.clock("symmetrize U"):
                    Umat_irk = self.amn.symmetrize_Gk(Umat_irk)
                    self.Umat = self.kd.local(self.amn.symmetrize_expand(Umat_irk))
                    # the average over G_k leaves U slightly non-unitary
                    self.Umat = self.amn.nearest_unitary(self.Umat)
                self.log.info("")

            self.mmn = self.rotate_mmn0(self.Umat)
            # centers and spreads of the final U
            self.calc_omega(self.mmn)
            self.show_spreads()
            self.omega_parts = self.calc_omega_detail(self.mmn)
            _print()
            for name, value in zip(("Omega_I", "Omega_D", "Omega_OD", "Omega"),
                                   self.omega_parts + (sum(self.omega_parts),)):
                _print("  {:<9s} {:15.10f} Ang^2".format(name, value))

    def _write_output(self):
        """Write the output files and the timing."""
        _section("Output")
        with self.time.clock("output"):
            for name, write, wanted in (
                    ("hr.dat", self.write_hr, True),
                    ("tb.dat", self.write_tb, True),
                    ("wsvec.dat", self.write_wsvec, True),
                    ("band", self.write_bands, self.win.bands_plot),
                    ("u.mat", self.write_u_matrices, self.win.write_u_matrices),
                    ("chk", self.write_chk, True),
                    ("centres.xyz", self.write_xyz, self.win.write_xyz),
                    ("amn", self._write_spectral_amn, self.export_amn),
                    ("targets", self._write_targets, self._target_results is not None),
                    # last: raises if H(R) is not symmetric
                    ("hr_irr.h5", self.write_hr_irr_file, self.write_hr_irr),
                    ("json", self.write_json, True)):
                if wanted:
                    with self.time.clock(name):
                        write()
        self.log.info("Output written to %s", os.path.join(self.output_dir, ""))
        for file_name in self._written:
            self.log.info("  %s", os.path.basename(file_name))
        _section("Timing [s]")
        self.time.show_all()

    def write_json(self):
        """Write prefix.json: the parameters, the convergence and the result of the run.

        For scripts, which then need not parse the log. Lengths in Angstrom,
        spreads in Angstrom^2, energies in eV; a window bound that is not set is null.
        In the minimization history, "gradient" is the RMS gradient at the start of
        the step that led to the iteration (null for iteration 0); with
        "variational" (-V) it is the norm of the gradient with respect to the real
        parameters at the iteration (variational.py; with "variational_method"
        "stiefel", of the Riemannian gradient), and "variational_ibz" says
        whether -S -V evaluated the spread from the irreducible k-points (null
        otherwise); "disentanglement_ibz" whether -S -V disentangled from the
        irreducible k-points (null without -S -V or disentanglement).
        "initial_projections" is there only if they are not those of prefix.amn (target,
        auto). "num_bands_left_out" counts the Bloch states of the full mesh left out of the
        outer window by drop_incomplete_bands. "status" is
        "converged", "stalled", "not converged" or "not run" (num_iter = 0). In the
        disentanglement history, "delta" is the quantity the iteration stops on, not
        the change from the previous iteration; "converged" is null for
        dis_num_iter = 0. "files" lists the files written by the calculation; the
        log of the command line, prefix.log, is not among them.
        """
        if not self.kd.is_root:
            return
        version = _version()
        win = self.win
        parameters = {
            "mode": self._mode(),
            "num_wann": int(self.num_wann),
            "num_bands": int(self.num_bands),
            "mp_grid": [int(x) for x in win.mp_grid],
            "num_kpoints": int(self.nk),
            "num_irreducible_kpoints": None if self.sym is None else len(self.sym.irr_kpoints),
            "num_symmetry_operations": None if self.sym is None else len(self.sym.s),
            "disentanglement": (None if not self.disentangle else
                                "projectability" if self.projectability_disentangle else "energy windows"),
            "minimizer": "variational" if self.variational else self.minimizer,
            "variational": bool(self.variational),
            "variational_method": self.variational_method if self.variational else None,
            "variational_ibz": self.variational_ibz,
            "disentanglement_ibz": self.disentanglement_ibz,
            "num_bands_left_out": (None if not self.disentangle or self.sym is None else
                                   0 if self._dropped_bands is None else
                                   int(np.sum(self._dropped_bands))),
            "num_iter": int(win.num_iter),
            "gradient_threshold": self.grad_thr,
            "conv_tol": float(win.conv_tol),
            "conv_window": int(win.conv_window),
            "snap_kp": bool(self.snap_kp),
            "guiding_centres": self.guide_centres is not None,
            # the win file as read: each keyword's value as given or the default used
            "win": {key: {"value": value, "given": given} for key, value, given in win.settings()},
            "win_not_read": win.not_read(),
        }
        if self.disentangle:
            parameters.update({
                "dis_win": _bounds(win.dis_win_min, win.dis_win_max),
                "dis_froz": (_bounds(win.dis_froz_min, win.dis_froz_max)
                             if win.has_dis_froz_window else None),
                "dis_num_iter": int(win.dis_num_iter),
                "dis_mix_ratio": float(win.dis_mix_ratio),
                "dis_conv_tol": float(win.dis_conv_tol),
                "dis_conv_window": int(win.dis_conv_window),
            })
            if self.projectability_disentangle:
                # the thresholds used, from the win file or determined from the data
                parameters["dis_proj_min"] = float(self.dis_proj_min_used)
                parameters["dis_proj_max"] = float(self.dis_proj_max_used)
        omega_i, omega_d, omega_od = (float(x) for x in self.omega_parts)
        data = {
            "program": "symWannier",
            "version": version,
            "git": _git_commit(),
            "prefix": os.path.basename(self.prefix),
            "written": datetime.datetime.now().isoformat(timespec="seconds"),
            "units": {"length": "Ang", "spread": "Ang^2", "energy": "eV"},
            "parameters": parameters,
            "disentanglement": None if not self.disentangle else {
                "converged": self._dis_converged,
                "history": [{"iteration": i, "omega_i": float(w), "delta": float(c)}
                            for i, w, c in self._dis_history],
            },
            "minimization": {
                "status": self._min_status,
                "history": [{"iteration": i, "omega": float(om), "omega_i": float(oi),
                             "omega_d": float(od), "omega_od": float(ood),
                             "gradient": None if g is None else float(g)}
                            for i, om, oi, od, ood, g in self._history],
            },
            "wannier_functions": {
                "centres": self.r.real.tolist(),
                "spreads": self.spreads.real.tolist(),
            },
            "spread": {"omega_i": omega_i, "omega_d": omega_d, "omega_od": omega_od,
                       "omega": omega_i + omega_d + omega_od},
            "files": list(dict.fromkeys(os.path.basename(f) for f in self._written + [self.file_json])),
        }
        if self._start != "amn":
            parameters["initial_projections"] = self._start_text()
            data["initial_projections"] = dict(self.spectral_info)
            if self._target_lines is not None:
                data["initial_projections"].update(target=self._target_name, lines=self._target_lines)
            if self._target_results is not None:
                data["initial_projections"]["search"] = self._target_results
        with self._open_output(self.file_json) as fp:
            json.dump(data, fp, indent=1)
            fp.write("\n")

    def _validate_inputs(self):
        if self.num_wann > self.num_bands:
            raise ValueError("num_wann ({}) must not exceed num_bands ({})".format(self.num_wann, self.num_bands))

        shape = (self._mmn0.shape if self._mmn0 is not None else
                 (self._mmn_reader.nk, self._mmn_reader.nb))
        if shape[0] != self.kd.nk_loc or shape[1] != self.nnkp.nb:
            raise ValueError("mmn shape {} inconsistent with nk={} or nb={}".format(shape, self.kd.nk_loc, self.nnkp.nb))

        if self.amn.nk != self.nnkp.nk:
            raise ValueError("amn nk={} inconsistent with nnkp nk={}".format(self.amn.nk, self.nnkp.nk))

        if self.eig.nk != self.nnkp.nk:
            raise ValueError("eig nk={} inconsistent with nnkp nk={}".format(self.eig.nk, self.nnkp.nk))

    def show_spreads(self):
        """Print the Wannier centers (Cartesian, Ang) and spreads (Ang^2)."""
        _print("  {:>4s}  {:>10s}  {:>10s}  {:>10s}  {:>15s}".format("WF", "x [Ang]", "y [Ang]", "z [Ang]", "spread [Ang^2]"))
        for nw in range(self.num_wann):
            r = np.round(self.r[nw].real, 6) + 0.0   # no "-0.000000"
            _print("  {:4d}  {:10.6f}  {:10.6f}  {:10.6f}  {:15.8f}".format(nw + 1, r[0], r[1], r[2], self.spreads[nw].real))
        r = np.round(np.sum(self.r.real, axis=0), 6) + 0.0
        _print("  {:>4s}  {:10.6f}  {:10.6f}  {:10.6f}  {:15.8f}".format("sum", r[0], r[1], r[2], np.sum(self.spreads.real)))

    @property
    def mmn0(self):
        """M0(k,b) of this rank's k-points; with -S -V expanded from the irreducible
        k-points when first used."""
        if self._mmn0 is None:
            self.log.info("expanding Mmn to the full k-mesh")
            self._mmn0 = self._mmn_reader.expand(range(self.kd.k0, self.kd.k1))
        return self._mmn0

    @mmn0.setter
    def mmn0(self, value):
        self._mmn0 = value

    def mmn0_at(self, iks):
        """M0(k,b) of the k-points iks (indices of the full mesh)."""
        if self._mmn0 is not None:
            return self._mmn0[iks]
        return self._mmn_reader.expand(iks)

    def mmn0_irr(self):
        """M0(k,b) of the irreducible k-points (sym.iks2ik); with -S -V the data
        read (Mmn.irr_overlaps), shared, not a copy: not to be changed in place."""
        if self._mmn0 is not None:
            return self._mmn0[self.sym.iks2ik]
        return self._mmn_reader.irr_overlaps()

    # k-points per block when the full-mesh overlaps are built without mmn0; at
    # most mmn0_block_bytes of overlaps per block
    mmn0_block = 64
    mmn0_block_bytes = 2**28

    def mmn0_blocks(self):
        """The k-points in blocks for which M0 is formed at once: one block if
        mmn0 is held, else blocks of at most mmn0_block k-points and
        mmn0_block_bytes (serial only)."""
        if self._mmn0 is not None:
            return [slice(0, self.kd.nk_loc)]
        per_k = self.nb * self.num_bands**2 * np.dtype(complex).itemsize
        n = max(1, min(self.mmn0_block, self.mmn0_block_bytes // per_k))
        return [slice(k0, min(k0 + n, self.nk)) for k0 in range(0, self.nk, n)]

    def rotate_mmn0(self, Umat):
        """U(k)^dagger M0(k,b) U(k+b), as update_Mmn_by_Umat(self.mmn0, Umat), but
        without the full M0 if it is not held (built a block at a time)."""
        if self._mmn0 is not None:
            return self.update_Mmn_by_Umat(self._mmn0, Umat)
        out = np.zeros([self.nk, self.nb, Umat.shape[2], Umat.shape[2]], dtype=complex)
        for ks in self.mmn0_blocks():
            m0 = self._mmn_reader.expand(range(ks.start, ks.stop))
            out[ks] = np.matmul(np.matmul(np.conj(Umat[ks]).swapaxes(1, 2)[:, None, :, :], m0),
                                Umat[self.kb2k[ks]])
        return out

    def update_Mmn_by_Umat(self, mmn, Umat):
        """Transform overlap matrix Mmn by unitary rotation.
        
        Computes Mmn = U^k Mmn^(0) U^(k+b) following R1_Eq.(61).
        
        Parameters
        ----------
        mmn : ndarray, shape (nk, nb, num_bands, num_bands)
            Overlap matrices between neighboring k-points.
        Umat : ndarray, shape (nk, num_bands, num_wann)
            Unitary rotation matrices at each k-point.
        
        Returns
        -------
        ndarray, shape (nk, nb, num_wann, num_wann)
            Rotated overlap matrices.
        """
        # U^(k)dagger Mmn U^(k+b); U^(k+b) is fetched from the rank that holds k+b
        Umat_dag = np.conj(Umat).swapaxes(1, 2)[:, None, :, :]
        return np.matmul(np.matmul(Umat_dag, mmn), self._kb_plan.fetch(Umat))

    def init_Umat_and_Mmn(self):
        """
        initialize self.Umat (U^k) and calculate self.mmn (Mmn = U^k Mmn^(0) U^k+b)
        Mmn0 (input) -> Mmn1 (disentangle) -> Mmn
        """
        self.log.debug(f"init_Umat_and_Mmn: disentangle={self.disentangle}")
        if self.disentangle:
            self.log.debug("init Umatrix and Mmn using Umatrix_opt")
            # Amn.Umat symmetrizes through the irreducible k-points, so it needs
            # Umat_opt on the whole mesh
            Umat_opt = self.kd.allgather(self.Umat_opt)
            self.Umat = self.kd.local(self.amn.Umat(index_win=self.index_win, Umat_opt=Umat_opt))
            if self._mmn0 is None:
                # -S -V: only the overlaps in the Wannier gauge are needed
                self.mmn1 = None
                self.mmn = self.rotate_mmn0(np.matmul(self.Umat_opt, self.Umat))
            else:
                self.mmn1 = self.update_Mmn_by_Umat(self.mmn0, self.Umat_opt)
                self.mmn = self.update_Mmn_by_Umat(self.mmn1, self.Umat)

        else:  # without disentangle
            self.log.debug("init Umatrix and Mmn")
            if hasattr(self, "amn"):
                self.Umat = self.kd.local(self.amn.Umat())
                if self._mmn0 is None:
                    self.mmn1 = None
                    self.mmn = self.rotate_mmn0(self.Umat)
                else:
                    self.mmn1 = self.mmn0
                    self.mmn = self.update_Mmn_by_Umat(self.mmn1, self.Umat)

            else:
                self.Umat = np.zeros([self.kd.nk_loc, self.num_bands, self.num_bands], dtype=complex)
                for n in range(self.num_bands):
                    self.Umat[:,n,n] = 1
                self.mmn1 = self.mmn0
                self.mmn = self.mmn1

    def _setup_guide_centres(self):
        """Set the centers that choose the branch of Im ln M_nn.

        The principal branch is correct only while |b.r| < pi, i.e. for centers
        near the origin. As wannier90's guiding_centres, the branch is taken
        closest to the projection centers. Default .true. (wannier90: .false.);
        guiding_centres = .false. gives the principal branch.
        """
        self.guide_centres = None
        if self.win.guiding_centres is False:
            self.log.info("guiding centers: off (guiding_centres = .false.)")
            return
        centers = self.amn.projection_centers
        if centers is None:
            self.log.info("guiding centers: off (no projection centers)")
            return
        self.guide_centres = np.array(centers) @ self.nnkp.a      # crystal -> cartesian
        self.log.info("guiding centers: on, at the projection centers")

    def _imln_mnn(self, mnn):
        """Im ln M_nn, on the branch closest to the guide centers."""
        if self.guide_centres is None:
            return np.log(mnn).imag
        # the phase a Wannier function sitting on the guide center would have
        pred = - np.einsum("ba,na->bn", self.bvec, self.guide_centres, optimize=True)
        return pred[np.newaxis,:,:] + np.log(mnn * np.exp(-1j*pred)[np.newaxis,:,:]).imag

    def calc_omega(self, mmn):
        """Calculate total spread functional Omega.
        
        Computes Omega = sum_n [<r^2>_n - <r>_n^2] following R1_Eqs.(11,31,32).
        Updates self.r (Wannier function centers) and self.spreads as side effects.
        Caches mnn and imlnmnn for reuse in calc_omega_detail.
        
        Parameters
        ----------
        mmn : ndarray, shape (nk, nb, num_wann, num_wann)
            Overlap matrices M^(k,b)_mn.
        
        Returns
        -------
        float
            Total spread Omega (sum of individual spreads).
        """
        self.log.debug(f"calc_omega: mmn.shape={mmn.shape}")
        # Cache for reuse in calc_omega_detail and calc_dw
        self._cached_mnn = np.einsum("kbnn->kbn", mmn, optimize=True)
        self._assert_nonzero_mnn(self._cached_mnn, "calc_omega")
        self._cached_imlnmnn = self._imln_mnn(self._cached_mnn)
        self._cached_r = -1/self.nk * self.kd.sum(np.einsum("b,ba,kbn->na", self.wb, self.bvec, self._cached_imlnmnn, optimize=True))
        
        r2a = np.sum(self.wb)*self.nk - self.kd.sum(np.einsum("b,kbn,kbn->n", self.wb, self._cached_mnn, np.conj(self._cached_mnn), optimize=True))
        r2b = self.kd.sum(np.einsum("b,kbn->n", self.wb, self._cached_imlnmnn**2))
        r2 = 1/self.nk * (r2a + r2b).real
        self.r = self._cached_r
        
        self.spreads = r2 - np.sum(self.r[:,:].real**2, axis=1)
        return np.sum(self.spreads)

    def calc_omega_detail(self, mmn):
        """Decompose spread into gauge-invariant (I), diagonal (D), and off-diagonal (OD) parts.
        
        Following R1_Eq.(13,18), Omega = OmegaI + OmegaD + OmegaOD.
        Returns the three components.
        Reuses cached mnn and imlnmnn from calc_omega if available.
        
        Parameters
        ----------
        mmn : ndarray, shape (nk, nb, num_wann, num_wann)
            Overlap matrices M^(k,b)_mn.
        """
        mmn2 = np.einsum("kbmn,kbmn->kb", mmn, np.conj(mmn), optimize=True).real
        OmegaI = self.kd.sum(np.einsum("b, kb->", self.wb, self.num_wann - mmn2, optimize=True))/self.nk

        mnn2 = np.einsum("kbnn,kbnn->kb", mmn, np.conj(mmn), optimize=True).real
        OmegaOD = self.kd.sum(np.einsum("b, kb->", self.wb, mmn2 - mnn2, optimize=True))/self.nk

        if hasattr(self, '_cached_mnn') and hasattr(self, '_cached_imlnmnn'):
            mnn = self._cached_mnn
            imlnmnn = self._cached_imlnmnn
        else:
            mnn = np.einsum("kbnn->kbn", mmn, optimize=True)
            self._assert_nonzero_mnn(mnn, "calc_omega_detail")
            imlnmnn = self._imln_mnn(mnn)
        
        r = -1/self.nk * self.kd.sum(np.einsum("b,ba,kbn->na", self.wb, self.bvec, imlnmnn, optimize=True))
        qn = imlnmnn + np.einsum("ba, na->bn", self.bvec, r, optimize=True)[np.newaxis,:,:]
        OmegaD = self.kd.sum(np.einsum("b, kbn->", self.wb, qn**2, optimize=True))/self.nk

        return OmegaI, OmegaD, OmegaOD

    def calc_dw(self):
        """Compute the gradient matrix G for steepest-descent update.
        
        Calculates the anti-Hermitian matrix dW(k) = G(k) following R1_Eq.(52),
        used to update the unitary rotations in the direction of decreasing spread.
        Reuses cached mnn, imlnmnn, r from calc_omega if available.
        
        Returns
        -------
        ndarray, shape (nk, num_wann, num_wann)
            Gradient matrices dW(k), anti-Hermitian at each k-point.
        """
        self.log.debug("calc_dw: computing gradient matrices")
        if hasattr(self, '_cached_mnn') and hasattr(self, '_cached_imlnmnn') and hasattr(self, '_cached_r'):
            mnn = self._cached_mnn
            imlnmnn = self._cached_imlnmnn
            r = self._cached_r
        else:
            mnn = np.einsum("kbnn->kbn", self.mmn, optimize=True)
            self._assert_nonzero_mnn(mnn, "calc_dw")
            imlnmnn = self._imln_mnn(mnn)
            r = -1/self.nk * self.kd.sum(np.einsum("b,ba,kbn->na", self.wb, self.bvec, imlnmnn, optimize=True))
        
        Rmn = np.einsum("kbmn,kbn->kbmn", self.mmn, np.conj(mnn), optimize=True)  # R1_Eq.(45)
        qn = imlnmnn + np.einsum("ba, na->bn", self.bvec, r, optimize=True)[np.newaxis,:,:] # R1_Eq.(47)
        T = np.einsum("kbmn, kbn->kbmn", self.mmn, qn/mnn, optimize=True)  # R1_Eq.(48,51)

        AR = (Rmn - np.conj(np.transpose(Rmn, axes=(0,1,3,2))))/2  # A[R] = (R-R^dagger)/2
        ST = (T + np.conj(np.transpose(T, axes=(0,1,3,2))))/(2j)  # S[T] = (T+T^dagger)/2i
        dw = 4/self.nk * np.einsum("b,kbmn->kmn", self.wb, AR - ST, optimize=True)  # R1_Eq.(52)
        return dw

    def _assert_nonzero_mnn(self, mnn, context):
        """Raise if some M_nn is zero (its logarithm is needed)."""
        if np.any(mnn == 0):
            count = np.count_nonzero(mnn == 0)
            raise ValueError("{}: mnn contains {} zero elements; log undefined".format(context, count))

    def calc_expdw(self, dw):
        """Compute matrix exponential exp(dW) via eigendecomposition.
        
        Since dW is anti-Hermitian, i*dW is Hermitian and can be diagonalized with real eigenvalues.
        Then exp(dW) = V exp(-i*lambda) V^dagger.
        
        Parameters
        ----------
        dw : ndarray, shape (nk, num_wann, num_wann)
            Anti-Hermitian gradient matrices.
        
        Returns
        -------
        ndarray, shape (nk, num_wann, num_wann)
            Unitary matrices exp(dW(k)).
        """
        e, v = np.linalg.eigh(1j*dw)
        exp_e = np.exp(-1j * e)  # (nk, num_wann)
        expdw = np.einsum("kab,kb,kcb->kac", v, exp_e, np.conj(v), optimize=True)
        return expdw

    def _ip(self, a, b):
        """<A,B> = sum_k Re Tr(A_k^dagger B_k), over the whole mesh."""
        return self.kd.sum(np.sum(np.real(np.conj(a) * b)))

    def _reset_minimizer(self):
        """Forget the L-BFGS history, at the start of the minimization."""
        self._lbfgs_s, self._lbfgs_y = [], []
        self._lbfgs_last = None          # (step, gradient) of the previous iteration
        self._trial_step = 1.0          # trial step of the parabolic line search
        self._converged = False          # the gradient fell below grad_thr
        self._stalled = False            # no step along the direction lowered Omega
        self.grad_norm = None            # rms over the k-points of dOmega/dW(k)
        self._cg_dir = None              # conjugate gradients: previous direction,
        self._cg_gg = None               # |gradient|^2 there,
        self._cg_count = 0               # and conjugate steps since the last restart
        if self.lsite_sym and not hasattr(self, "_tangent_symmetrizer"):
            self._tangent_symmetrizer = _TangentSymmetrizer(self.sym, self.amn, self.kd)

    def _symmetrize_tangent(self, d):
        """With -S, project the direction onto symmetric rotations."""
        if not self.lsite_sym:
            return d
        return self._tangent_symmetrizer(d)

    def _omega_along(self, d, a):
        """Omega at Umat exp(a d), with the rotations and overlaps it is evaluated at."""
        umat = np.einsum("kmn, knl->kml", self.Umat, self.calc_expdw(a * d), optimize=True)
        mmn = self.update_Mmn_by_Umat(self.mmn1, umat)
        return self.calc_omega(mmn), umat, mmn

    def _parabolic_step(self, d, omega, slope):
        """wannier90's line search: Omega at a trial step, then the minimum of the
        parabola through Omega(0), its slope and that value. Returns
        (omega, umat, mmn, step) of the best point found, or None."""
        a_t = self._trial_step
        om_t, u_t, m_t = self._omega_along(d, a_t)
        curv = 2 * (om_t - omega - slope * a_t) / a_t**2
        if curv > 0:
            a = -slope / curv
            om, u, m = self._omega_along(d, a)
            if om < min(omega, om_t):
                self._trial_step = a
                return om, u, m, a
        if om_t < omega:
            return om_t, u_t, m_t, a_t
        a = a_t
        for _ in range(30):
            a *= 0.5
            om, u, m = self._omega_along(d, a)
            if om < omega:
                self._trial_step = a
                return om, u, m, a
        return None

    def _armijo_step(self, d, omega, slope):
        """Quasi-Newton step 1, backtracking along a parabola until Omega falls
        enough. Returns (omega, umat, mmn, step), or None."""
        a = 1.0
        while a > 1e-6:
            om, u, m = self._omega_along(d, a)
            if om <= omega + 1e-4 * a * slope:
                return om, u, m, a
            a = max(0.1 * a, min(0.5 * a, -slope * a * a / (2 * (om - omega - slope * a))))
        return None

    def _lbfgs_step(self, g, omega):
        """L-BFGS: the direction from the last lbfgs_memory steps and gradients by
        the two-loop recursion, the quasi-Newton step 1 with Armijo backtracking,
        and wannier90's parabola on the first step and after a restart.
        Returns (direction, step found or None)."""
        if self._lbfgs_last is not None:
            s_prev, g_prev = self._lbfgs_last
            y = g - g_prev
            sy = self._ip(s_prev, y)
            if sy > 1e-12 * np.sqrt(self._ip(s_prev, s_prev) * self._ip(y, y)):
                self._lbfgs_s.append(s_prev)
                self._lbfgs_y.append(y)
                if len(self._lbfgs_s) > self.lbfgs_memory:
                    self._lbfgs_s.pop(0)
                    self._lbfgs_y.pop(0)

        # two-loop recursion
        q = g.copy()
        history = []
        for s_i, y_i in zip(reversed(self._lbfgs_s), reversed(self._lbfgs_y)):
            rho = 1 / self._ip(y_i, s_i)
            a_i = rho * self._ip(s_i, q)
            q -= a_i * y_i
            history.append((rho, a_i, s_i, y_i))
        if self._lbfgs_s:
            q *= self._ip(self._lbfgs_s[-1], self._lbfgs_y[-1]) / self._ip(self._lbfgs_y[-1], self._lbfgs_y[-1])
        for rho, a_i, s_i, y_i in reversed(history):
            q += (a_i - rho * self._ip(y_i, q)) * s_i
        d = self._symmetrize_tangent(-q)
        slope = self._ip(g, d)
        if slope >= 0:
            # the history no longer gives a descent direction
            self._lbfgs_s, self._lbfgs_y = [], []
            d = -g
            slope = self._ip(g, d)
        if slope == 0:
            return d, None

        step = self._armijo_step(d, omega, slope) if self._lbfgs_s else None
        if step is None:
            if self._lbfgs_s:
                self.log.debug("update_mmn: quasi-Newton step failed, dropping the history")
                self._lbfgs_s, self._lbfgs_y = [], []
                d = -g
                slope = self._ip(g, d)
            step = self._parabolic_step(d, omega, slope)
        return d, step

    def _cg_step(self, g, omega):
        """Conjugate gradients as wannier90 does them: Fletcher-Reeves, restarted
        to steepest descent after num_cg_steps conjugate steps, when the
        coefficient exceeds 3 and when the direction stops descending; the parabolic
        line search. Returns (direction, step found or None)."""
        gg = self._ip(g, g)
        beta = 0.0
        if self._cg_dir is not None and self._cg_count < self.num_cg_steps and self._cg_gg > 0:
            beta = gg / self._cg_gg
            if beta > 3:
                beta = 0.0
        d = -g if beta == 0 else self._symmetrize_tangent(-g + beta * self._cg_dir)
        slope = self._ip(g, d)
        if slope >= 0:
            beta, d = 0.0, -g
            slope = self._ip(g, d)
        self._cg_count = 0 if beta == 0 else self._cg_count + 1
        self._cg_dir, self._cg_gg = d, gg
        if slope == 0:
            return d, None
        return d, self._parabolic_step(d, omega, slope)

    def update_mmn(self, dw, omega):
        """One step of the spread minimization.

        dw is the descent direction at the current point, minus the gradient of
        Omega in <A,B> = sum_k Re Tr(A_k^dagger B_k): along Umat exp(a d) the
        slope at a = 0 is -<dw, d>. Three minimizers, chosen by self.minimizer:

        "cg"     conjugate gradients, as wannier90 does them (Fletcher-Reeves,
                 restarted every num_cg_steps), with wannier90's line search: Omega
                 at a trial step, then the minimum of the parabola through Omega(0),
                 its slope and that value; the trial step is the last step taken.
                 The default.
        "sd"     steepest descent along dw with the same line search; slow where
                 the spread is badly conditioned.
        "lbfgs"  L-BFGS, with the tangent vectors in the local frame of each
                 Umat(k).

        With -S, the gradient and the direction are projected onto symmetric
        rotations, so that the minimization does not leave a symmetric saddle
        point (e.g. the s, p, d orbitals of bcc Fe).

        If the rms gradient over the k-points is below grad_thr, nothing moves and
        self._converged is set; if no step lowers Omega, self._stalled is set.

        Returns the new Omega; Umat, mmn and the centers and spreads are updated.
        """
        g = -self._symmetrize_tangent(dw)
        # rms gradient per k-point (dw carries 1/N)
        self.grad_norm = np.sqrt(self.nk * self._ip(g, g))
        if self.grad_norm < self.grad_thr:
            self._converged = True
            return omega
        if self.minimizer == "lbfgs":
            d, step = self._lbfgs_step(g, omega)
        elif self.minimizer == "cg":
            d, step = self._cg_step(g, omega)
        else:
            d = -g
            slope = self._ip(g, d)
            step = self._parabolic_step(d, omega, slope) if slope < 0 else None
        if step is None:
            self.log.debug("update_mmn: no step lowers Omega")
            self.calc_omega(self.mmn)
            self._stalled = True
            return omega
        omega_new, self.Umat, self.mmn, a = step
        self.log.debug(f"update_mmn ({self.minimizer}): step {a:.4g}, omega={omega_new:.8f}")
        # refresh the caches of calc_dw and calc_omega_detail at the accepted point
        omega_new = self.calc_omega(self.mmn)
        self._lbfgs_last = (a * d, g)
        return omega_new

    def dis_window(self):
        """Define energy windows for disentanglement."""
        # bounds included; no frozen window without dis_froz_max
        self.index_win = (self.eig.eig >= self.win.dis_win_min) & (self.eig.eig <= self.win.dis_win_max)
        if self.win.has_dis_froz_window:
            self.index_froz = (self.index_win & (self.eig.eig >= self.win.dis_froz_min)
                               & (self.eig.eig <= self.win.dis_froz_max))
        else:
            self.index_froz = np.zeros(self.eig.eig.shape, dtype=bool)
        self.index_nfroz = self.index_win & (~self.index_froz)
        self.len_nfroz = np.sum(self.index_nfroz, axis=1)
        self.ndimwin = np.sum(self.index_win, axis=1)
        self.ndimfroz = np.sum(self.index_froz, axis=1)
        self.log.debug(f"dis_window: ndimwin min={np.min(self.ndimwin)}, max={np.max(self.ndimwin)}, ndimfroz min={np.min(self.ndimfroz)}, max={np.max(self.ndimfroz)}")

    def dis_window_projectability(self, dis_proj_max = None, dis_proj_min = None):
        """Define disentanglement windows using projectability from Amn overlaps.

        As wannier90's dis_windows_proj: within the outer energy window, states in
        the frozen energy window or with p_mk >= dis_proj_max are frozen, and
        states with p_mk < dis_proj_min are excluded.

        The thresholds are the arguments, or those of the win file, or else
        (dis_proj_auto) the lowest and highest multi-Otsu thresholds of all
        projectabilities (_otsu_thresholds).
        """
        if not self.projectability_orthonormal:
            raise ValueError(
                "projectability disentanglement needs orthonormal projections, and "
                "p_mk = sum_n |<psi_mk|g_n>|^2 reaches {:.3f} here. Use the atom_proj "
                "interface of pw2wannier90, which orthonormalizes the projectors, or "
                "the energy windows instead.".format(np.max(self.projectability)))

        self.log.info("projectability windows (dis_froz_proj)")
        win = self.win
        for name, value in (("dis_proj_min", dis_proj_min), ("dis_proj_max", dis_proj_max)):
            if value is not None and not 0 <= value <= 1:
                raise ValueError("{} = {:g} is not in [0, 1]".format(name, value))
        given_min, given_max = win.dis_proj_min, win.dis_proj_max
        if (given_min is None) != (given_max is None):
            raise ValueError("found {} but not {}: give both, or neither for dis_proj_auto".format(
                *(("dis_proj_min", "dis_proj_max") if given_max is None
                  else ("dis_proj_max", "dis_proj_min"))))
        # each threshold from the argument, else the win file, else dis_proj_auto
        thresholds = {}
        for name, arg, given in (("dis_proj_max", dis_proj_max, given_max),
                                 ("dis_proj_min", dis_proj_min, given_min)):
            if arg is not None:
                thresholds[name] = (arg, "argument")
            elif given is not None:
                thresholds[name] = (given, "win file")
        if len(thresholds) < 2:
            if not win.dis_proj_auto:
                raise ValueError("dis_froz_proj with dis_proj_auto = .false. needs dis_proj_min and dis_proj_max")
            classes = win.dis_proj_auto_num_classes
            thr, classes_eff = _otsu_thresholds(self.projectability, classes)
            if thr is None:
                raise ValueError("dis_proj_auto: fewer than 3 distinct projectability clusters; "
                                 "set dis_proj_min and dis_proj_max")
            if classes_eff < classes:
                self.log.info("  dis_proj_auto: only %d distinct projectability clusters; "
                              "%d classes instead of %d", classes_eff, classes_eff, classes)
            note = "dis_proj_auto: multi-Otsu, %d classes" % classes_eff
            thresholds.setdefault("dis_proj_max", (thr[-1], note))
            thresholds.setdefault("dis_proj_min", (thr[0], note))
        for name in ("dis_proj_max", "dis_proj_min"):
            _log_row(self.log, name, "%.4f" % thresholds[name][0], thresholds[name][1])
        dis_proj_min, dis_proj_max = thresholds["dis_proj_min"][0], thresholds["dis_proj_max"][0]

        if not 0 <= dis_proj_min <= dis_proj_max <= 1:
            raise ValueError("projectability thresholds must satisfy 0 <= dis_proj_min <= dis_proj_max <= 1")

        energy_outer = ((self.eig.eig >= self.win.dis_win_min) &
                        (self.eig.eig <= self.win.dis_win_max))
        energy_frozen = np.zeros_like(energy_outer)
        if self.win.has_dis_froz_window:
            energy_frozen = ((self.eig.eig >= self.win.dis_froz_min) &
                             (self.eig.eig <= self.win.dis_froz_max))

        self.dis_proj_min_used, self.dis_proj_max_used = dis_proj_min, dis_proj_max
        self.index_froz = energy_outer & (energy_frozen | (self.projectability >= dis_proj_max))
        self.index_win = energy_outer & (energy_frozen | (self.projectability >= dis_proj_min))
        self.index_nfroz = self.index_win & (~self.index_froz)
        self.len_nfroz = np.sum(self.index_nfroz, axis=1)
        self.ndimwin = np.sum(self.index_win, axis=1)
        self.ndimfroz = np.sum(self.index_froz, axis=1)
        for name, n in (("frozen bands per k-point", self.ndimfroz),
                        ("outer-window bands per k-point", self.ndimwin)):
            _log_row(self.log, name, "%d to %d" % (np.min(n), np.max(n)), "mean %.2f" % np.mean(n))

    def _setup_dis_irr(self):
        """With -S -V, disentangle on the irreducible k-points if possible.

        The Z matrix of a full-mesh k-point is that of its irreducible k-point in
        the rotated basis of the bands, when the subspaces at k+b are symmetric, as
        those of Amn.Umat and of the iterations from them are. The subspace of the
        irreducible k-point then gives that of its star, U_opt(g k) = C_g[U_opt(k)],
        and Omega_I is a sum over the stars. Needs the irreducible k-points to be
        their own images and the windows to be the same over each star. A band of
        the outer window whose degenerate multiplet is cut by num_bands breaks the
        symmetry of the overlaps; run() then compares Omega_I with that on the
        full mesh (_check_dis_irr) and repeats the disentanglement there if needed.
        """
        self._dis_kk = None
        self._setup_dis_symmetry()
        if not self._mmn_irr_only:
            return
        sym = self.sym
        own = sym.equiv_sym[sym.iks2ik]
        reason = None
        if not (np.allclose(sym.s[own], np.eye(3)) and np.all(sym.t_rev[own] == 0)):
            reason = "the irreducible k-points are not their own images"
        else:
            for name in ("index_win", "index_froz"):
                a = getattr(self, name)
                if not np.array_equal(a, a[sym.iks2ik][sym.equiv]):
                    reason = "the {} window differs within a star of k-points".format(
                        "outer" if name == "index_win" else "frozen")
                    break
        if reason is not None:
            self.disentanglement_ibz = False
            self.log.warning("%s, so the disentanglement runs on the full k-mesh", reason)
            return
        self.disentanglement_ibz = True
        self._dis_kk = sym.iks2ik
        self._dis_wk = np.bincount(sym.equiv, minlength=sym.nks).astype(float)
        self._dis_conj = sym.t_rev[sym.equiv_sym] == 1
        self._mmn0_irr = self.mmn0_irr()
        _print("disentanglement from the {} irreducible k-points\n".format(sym.nks))

    symmetric_dis = True     # with -S, keep the symmetry in the disentanglement

    def _setup_dis_symmetry(self):
        """With -S: the choice of the subspace for each representation (symmetric_dis.py)."""
        self._dis_symmetric = None
        if not (self.lsite_sym and self.symmetric_dis):
            return
        from symwannier.symmetric_dis import SymmetricSubspace
        sym = self.sym
        own = sym.equiv_sym[sym.iks2ik]
        try:
            if not (np.allclose(sym.s[own], np.eye(3)) and np.all(sym.t_rev[own] == 0)):
                raise ValueError("the irreducible k-points are not their own images")
            self._dis_iks = {int(k): iks for iks, k in enumerate(sym.iks2ik)}
            self._dis_symmetric = SymmetricSubspace(self.amn, self.index_win, self.index_froz)
        except ValueError as e:
            self.log.warning("the disentanglement is not constrained to the symmetry: %s", e)

    def _dis_star(self):
        """U_opt of every k-point from that of the irreducible ones, with _dis_symmetric."""
        if self._dis_kk is not None:
            return self._dis_expand()
        sym = self.sym
        u = self.kd.allgather(self.Umat_opt)[sym.iks2ik][self.kd.local(sym.equiv)]
        conj = self.kd.local(sym.t_rev[sym.equiv_sym] == 1)
        u[conj] = np.conj(u[conj])
        self.Umat_opt = u

    # Omega_I from the irreducible k-points and on the full mesh agree to this (Ang^2)
    dis_irr_thr = 1e-8

    def _check_dis_irr(self):
        """Compare Omega_I of the subspaces with that on the full mesh; True if
        they agree to dis_irr_thr."""
        m = self.rotate_mmn0(self.Umat_opt)
        full = self.num_wann * np.sum(self.wb) - np.einsum(
            "b,kbmn,kbmn->", self.wb, m, np.conj(m), optimize=True).real/self.nk
        self.dis_irr_diff = abs(self.calc_womegaI() - full)
        self.log.info("      Omega_I, irreducible k-points - full mesh = %.1e Ang^2",
                      self.dis_irr_diff)
        return self.dis_irr_diff <= self.dis_irr_thr

    def _dis_rows(self):
        """(row, kl, k) of the disentanglement: the row of mmn0U and of the Z
        matrices, the local index of Umat_opt and the k-point of the full mesh."""
        if self._dis_kk is None:
            ks = range(self.kd.k0, self.kd.k0 + self.kd.nk_loc)
            if self._dis_symmetric is not None:
                ks = [k for k in ks if k in self._dis_iks]
            return [(k - self.kd.k0, k - self.kd.k0, k) for k in ks]
        return [(i, k - self.kd.k0, k) for i, k in enumerate(self._dis_kk)]

    def _dis_expand(self):
        """U_opt of the full mesh from that of the irreducible k-points."""
        u = self.Umat_opt[self._dis_kk][self.sym.equiv]
        u[self._dis_conj] = np.conj(u[self._dis_conj])
        self.Umat_opt = u

    def dis_project(self):
        """Calculate self.Umat_opt and update mmn0 from amn file."""
        self.log.debug("dis_project: starting projection")
        # window sizes, as checked in wannier90's dis_windows
        if self.projectability_disentangle:
            widen, narrow = "lower dis_proj_min, or widen dis_win_min / dis_win_max", \
                            "raise dis_proj_max, or narrow dis_froz_min / dis_froz_max"
        else:
            widen, narrow = "widen dis_win_min / dis_win_max", "narrow dis_froz_min / dis_froz_max"
        for k in range(self.kd.k0, self.kd.k0 + self.kd.nk_loc):
            if self.ndimwin[k] < self.num_wann:
                raise ValueError(
                    "the outer window holds {} states at k-point {}, fewer than num_wann "
                    "= {}; {}".format(self.ndimwin[k], k+1, self.num_wann, widen))
            if self.ndimfroz[k] > self.num_wann:
                raise ValueError(
                    "the frozen window holds {} states at k-point {}, more than num_wann "
                    "= {}; {}".format(self.ndimfroz[k], k+1, self.num_wann, narrow))
        # Umat_opt[:nk_loc, :num_bands, :num_wann], this rank's block of k-points
        self.Umat_opt = self.kd.local(self.amn.Umat(index_win = self.index_win, what="initial U_dis")).copy()

        # dis_proj_froz in wannier90
        # wannier90 uses ortho-fix which is not implemented here
        # index_win, index_froz and ndimfroz cover the whole mesh
        for _, kl, k in self._dis_rows():
            # cqpq = Q_inner P_G Q_inner in R2_Eq.(27)
            Umatk = self.Umat_opt[kl,self.index_win[k,:],:]
            lnfroz = (~self.index_froz[ k, self.index_win[k,:] ]).astype(int)
            cqpq = np.einsum("m,ml,nl,n->mn", lnfroz, Umatk, np.conj(Umatk), lnfroz, optimize=True)

            self.Umat_opt[kl,:,:] = 0
            self.Umat_opt[kl, self.index_froz[k,:], :self.ndimfroz[k]] = np.identity(self.ndimfroz[k])
            if self._dis_symmetric is not None:
                free = lnfroz == 1
                self.Umat_opt[kl, self.index_nfroz[k,:], self.ndimfroz[k]:self.num_wann] = (
                    self._dis_symmetric.select(self._dis_iks[k], cqpq[free][:, free]))
                continue
            e, v = scipy.linalg.eigh(-cqpq)  # "-" sign for descending order
            self.Umat_opt[kl, self.index_win[k,:], self.ndimfroz[k]:self.num_wann] = v[:, :self.num_wann - self.ndimfroz[k]]
        if self._dis_symmetric is not None:
            self._dis_star()
        elif self._dis_kk is not None:
            self._dis_expand()

        self.update_mmn0U()

    def update_mmn0U(self):
        """
        update mmn0U = mmn0[num_bands, num_win] x Umat_opt[num_win, num_wann]
        """
        if self._dis_kk is not None:   # the irreducible k-points only
            self.mmn0U = np.matmul(self._mmn0_irr, self.Umat_opt[self.kb2k[self._dis_kk]])
            return
        self.mmn0U = np.matmul(self.mmn0, self._kb_plan.fetch(self.Umat_opt))  # Eq. (61)

    def init_zmatrix(self):
        """
        calculate Zmatrix (zmat)
        Zmatrix = sum_b wb <u^(0)_mk | P^(i)_k+b | u^0_nk>
                = sum_{bl} wb <u^(0)_mk | u^(i)_lk+b > < u^(i)_lk+b | u^0_nk >
        mu : Mmn_k U^(i)_k+b = <u^(0)_mk | u^(i)_lk+b >
        """
        # mu = mmn0[num_bands, num_win] x Umat_opt[num_win, num_wann]
        # zmat = mu x mu^\dagger
        nk_loc = self.mmn0U.shape[0]   # the irreducible k-points with _dis_kk
        zmat_froz = np.zeros([nk_loc, self.num_bands, self.num_bands], dtype=complex)
        zmat_nfroz = np.zeros([nk_loc, self.num_bands, self.num_bands], dtype=complex)
        # zmat[k,m,n] = sum_{b,l} wb[b] mu[k,b,m,l] conj(mu[k,b,n,l]); contract over (b,l) with batched matmul
        mu = self.mmn0U.transpose(0, 2, 1, 3).reshape(nk_loc, self.num_bands, -1)
        mu_wb = (self.mmn0U * self.wb[None, :, None, None]).transpose(0, 2, 1, 3).reshape(nk_loc, self.num_bands, -1)
        zmat = np.matmul(mu_wb, np.conj(mu).swapaxes(1, 2))
        for kl, _, k in self._dis_rows():
            zmat_froz[kl,:self.ndimfroz[k],:self.ndimfroz[k]] = zmat[kl, self.index_froz[k,:], :][:, self.index_froz[k,:]]
            zmat_nfroz[kl,:self.len_nfroz[k],:self.len_nfroz[k]] = zmat[kl, self.index_nfroz[k,:], :][:, self.index_nfroz[k,:]]

        return zmat_froz, zmat_nfroz

    def calc_womegaI(self):
        if self.mmn0U is None:   # freed after the disentanglement
            self.update_mmn0U()
        if self._dis_kk is not None:   # a sum over the stars
            mmn = np.matmul(np.conj(self.Umat_opt[self._dis_kk]).swapaxes(1, 2)[:, None, :, :], self.mmn0U)
            return self.num_wann * np.sum(self.wb) - np.einsum(
                "k,b,kbmn,kbmn->", self._dis_wk, self.wb, mmn, np.conj(mmn), optimize=True).real/self.nk
        if self._dis_symmetric is not None:
            # a sum over the stars, as that of the eigenvalues in dis_extract: the overlaps
            # of the full mesh have the symmetry only to the digits of the files
            ks = [kl for _, kl, _ in self._dis_rows()]
            mmn = np.matmul(np.conj(self.Umat_opt[ks]).swapaxes(1, 2)[:, None, :, :], self.mmn0U[ks])
            star = np.bincount(self.sym.equiv)[[self._dis_iks[self.kd.k0 + kl] for kl in ks]]
            return self.num_wann * np.sum(self.wb) - self.kd.sum(np.einsum(
                "k,b,kbmn,kbmn->", star.astype(float), self.wb, mmn, np.conj(mmn), optimize=True).real)/self.nk
        mmn = np.matmul(np.conj(self.Umat_opt).swapaxes(1, 2)[:, None, :, :], self.mmn0U)
        return self.num_wann * np.sum(self.wb) - self.kd.sum(np.einsum("b,kbmn,kbmn->", self.wb, mmn, np.conj(mmn), optimize=True)).real/self.nk

    def dis_extract(self):
        # delta = Omega_I(previous Z) / Omega_I - 1, as in wannier90
        _print("  {:>4s}  {:>17s}  {:>11s}  {:>9s}".format("iter", "Omega_I [Ang^2]", "delta", "time [s]"))
        converged = False
        for i in range(self.win.dis_num_iter):
            with self.time.clock("Z matrix"):
                zmat_froz, zmat_nfroz = self.init_zmatrix()
                if not i == 0:
                    # update zmatrix
                    zmat_nfroz = self.win.dis_mix_ratio * zmat_nfroz + (1-self.win.dis_mix_ratio) * zmat_nfroz_old

            # zmat_froz is zero outside the frozen block, so the full trace equals the block trace
            wkomegaI1 = self.num_wann * np.sum(self.wb) - np.trace(zmat_froz, axis1=1, axis2=2).real

            with self.time.clock("diagonalize Z"):
                for iz, kl, k in self._dis_rows():
                    if self._dis_symmetric is not None:
                        z = zmat_nfroz[iz, :self.len_nfroz[k], :self.len_nfroz[k]]
                        v = self._dis_symmetric.select(self._dis_iks[k], z)
                        wkomegaI1[iz] -= np.sum(np.conj(v) * (z @ v)).real
                        self.Umat_opt[kl, self.index_nfroz[k,:], self.ndimfroz[k]:self.num_wann] = v
                        continue
                    # Here, we consider -Z because we need eigvals of Z in descending order
                    e, v = scipy.linalg.eigh(-zmat_nfroz[iz, :self.len_nfroz[k], :self.len_nfroz[k]])
                    e = -e
                    wkomegaI1[iz] -= np.sum( e[:(self.num_wann-self.ndimfroz[k])] )

                    self.Umat_opt[kl, self.index_win[k,:], self.ndimfroz[k]:self.num_wann] = 0
                    self.Umat_opt[kl, self.index_nfroz[k,:], self.ndimfroz[k]:self.num_wann] = v[:,:self.num_wann-self.ndimfroz[k]]
                if self._dis_symmetric is not None:
                    self._dis_star()
                elif self._dis_kk is not None:
                    self._dis_expand()
            with self.time.clock("update Mmn"):
                self.update_mmn0U()

            if self._dis_kk is not None:   # a sum over the stars
                womegaI1 = np.sum(self._dis_wk * wkomegaI1)/self.nk
            elif self._dis_symmetric is not None:
                star = np.bincount(self.sym.equiv)
                # a float also on a rank without irreducible k-points
                womegaI1 = self.kd.sum(float(sum(star[self._dis_iks[k]] * wkomegaI1[iz]
                                                 for iz, _, k in self._dis_rows())))/self.nk
            else:
                womegaI1 = self.kd.sum(np.sum(wkomegaI1))/self.nk

            with self.time.clock("Omega_I"):
                womegaI = self.calc_womegaI()

            delta = womegaI1/womegaI - 1
            self._dis_history.append((i + 1, womegaI, delta))
            _print("  {:4d}  {:17.10f}  {:11.2e}  {:9.2f}".format(i + 1, womegaI, delta, self.time.get_time()))
            recent = self._dis_history[len(self._dis_history) - self.win.dis_conv_window:]
            if (len(self._dis_history) >= self.win.dis_conv_window
                    and all(abs(d) < self.win.dis_conv_tol for _, _, d in recent)):
                converged = True
                break

            zmat_nfroz_old = zmat_nfroz
        self._dis_converged = converged if self.win.dis_num_iter > 0 else None
        if self.win.dis_num_iter > 0:
            if converged:
                _print("  converged after {} iterations: |delta| < {:.1e} over {} iterations, "
                      "Omega_I = {:.10f} Ang^2".format(i + 1, self.win.dis_conv_tol,
                                                       self.win.dis_conv_window, womegaI))
            else:
                self.log.warning("the disentanglement did not converge in dis_num_iter = %d "
                                 "iterations (last delta %.2e)",
                                 self.win.dis_num_iter, womegaI1/womegaI - 1)

    def calc_irvec(self):
        """R-vectors of the Wigner-Seitz supercell and their degeneracies, as
        wannier90's hamiltonian_wigner_seitz finds them."""
        a = _lattice(self.win, self.nnkp)
        mp_grid = self.win.mp_grid
        size = self.win.ws_search_size
        key = (np.asarray(a, dtype=float).tobytes(), tuple(mp_grid), tuple(size), self.win.ws_distance_tol)
        if getattr(self, "_irvec_key", None) == key:
            return
        irvec, ndegen = wigner_seitz(a, mp_grid, size, self.win.ws_distance_tol)
        self.irvec = irvec
        self.ndegen = ndegen
        self._irvec_key = key

    def calc_ham_r(self):
        """Return H(R) = 1/Nk sum_k e^{-2 pi i k.R} U^k+ diag(e_k) U^k and the phase factors e^{-2 pi i k.R}.

        Requires ``self.irvec`` (see ``calc_irvec``).
        """
        ham_k = np.einsum("kni,kn,knj->kij", np.conj(self.Umat), self.kd.local(self.eig.eig), self.Umat, optimize=True)
        kr = np.einsum("ka,ra->kr", self.kd.local(self.kpts), self.irvec, optimize=True)
        fac = np.exp(-2 * np.pi * 1j * kr)   # for this rank's k-points
        ham_r = self.kd.sum(np.einsum("kij,kr->ijr", ham_k, fac, optimize=True))/self.nk
        return ham_r, fac

    def _open_output(self, file_name):
        """Open an output file (on rank 0), making its directory if needed."""
        os.makedirs(os.path.dirname(file_name) or ".", exist_ok=True)
        self._written.append(file_name)
        return open(file_name, "w")

    def _header(self):
        """First line of the output files, as wannier90 writes it (TRIQS parses it)."""
        return " written {}\n".format(datetime.datetime.now().strftime('on %d%b%Y at %H:%M:%S'))

    def write_hr(self):
        self.calc_irvec()
        ham_r, _ = self.calc_ham_r()
        if not self.kd.is_root:
            return

        with self._open_output(self.file_hr_dat) as fp:
            write_hr_file(fp, self._header(), ham_r, self.irvec, self.ndegen, self.prec)

    def write_hr_irr_file(self):
        """Write prefix_hr_irr.h5 (docs/hr_irr_format.md); raises if H(R) is not
        symmetric to hr_irr.TOL eV."""
        from symwannier import hr_irr
        self.calc_irvec()
        ham_r, _ = self.calc_ham_r()
        if not self.kd.is_root:
            return
        Rmat, Rshift, pos = self.amn.projection_sym_mat()
        symm = hr_irr.SiteSymmetry.from_projections(self.sym, Rmat, Rshift, pos)
        mp_grid = self.win.mp_grid
        a = _lattice(self.win, self.nnkp)
        ham = hr_irr.on_mesh(ham_r, self.irvec, mp_grid)
        version = _version()
        try:
            reps, dev = hr_irr.write(self.file_hr_irr, symm, ham, self.irvec, self.ndegen,
                                     mp_grid, "symWannier " + version, unit_cell_cart=a,
                                     wannier_centres=np.asarray(self.r.real, dtype=float),
                                     use_ws_distance=bool(self.win.use_ws_distance),
                                     ws_search_size=self.win.ws_search_size,
                                     ws_distance_tol=self.win.ws_distance_tol)
        except hr_irr.NotSymmetricError as err:
            ceiling = getattr(self, "_band_ceiling", None)
            if ceiling is None:
                raise
            raise hr_irr.NotSymmetricError(
                "{} All bands below {:.4f} eV are reproduced by the symmetry expansion: set "
                "dis_win_max below this value, or compute more bands.".format(err, ceiling)) from None
        self._written.append(self.file_hr_irr)
        stored = sum(len(symm.orbitals[a_]) * len(symm.orbitals[b_]) for a_, b_, _ in reps)
        _print("  {}: {} blocks on {} sites, {} of {} matrix elements of H(R); "
              "max deviation {:.1e} eV".format(
                  os.path.basename(self.file_hr_irr), len(reps), symm.nsite, stored,
                  int(np.prod(mp_grid)) * self.num_wann**2, dev))

    def calc_ws_shifts(self):
        """ndeg[R, i, j] and the shifts T of use_ws_distance (see _ws_shifts)."""
        self.calc_irvec()
        win = self.win
        a = _lattice(self.win, self.nnkp)
        centres = np.asarray(self.r.real, dtype=float)
        key = (self.irvec.tobytes(), centres.tobytes(), np.asarray(a, dtype=float).tobytes(),
               tuple(win.mp_grid), tuple(win.ws_search_size), win.ws_distance_tol)
        if getattr(self, "_ws_key", None) != key:
            self._ws = _ws_shifts(self.irvec, centres, a, win.mp_grid, win.ws_search_size,
                                  win.ws_distance_tol)
            self._ws_key = key
        return self._ws

    def write_wsvec(self):
        """Write prefix_wsvec.dat as wannier90's ws_write_vec: for each R and pair
        i, j, the number of shifts T and the shifts (one shift 0 without
        use_ws_distance)."""
        if not self.kd.is_root:
            return
        self.calc_irvec()
        use_ws = self.win.use_ws_distance
        if use_ws:
            ndeg, shifts = self.calc_ws_shifts()
        date = datetime.datetime.now().strftime("%d%b%Y at %H:%M:%S")
        pos = 0
        with self._open_output(self.file_wsvec) as fp:
            fp.write("## written on {}  with use_ws_distance=.{}.\n".format(date, "true" if use_ws else "false"))
            for ir, r in enumerate(self.irvec):
                for i, j in itertools.product(range(self.num_wann), repeat=2):
                    fp.write("{:5d}{:5d}{:5d}{:5d}{:5d}\n".format(*r, i + 1, j + 1))
                    if not use_ws:
                        fp.write("    1\n    0    0    0\n")
                        continue
                    fp.write("{:5d}\n".format(ndeg[ir, i, j]))
                    for t in shifts[pos:pos + ndeg[ir, i, j]]:
                        fp.write("{:5d}{:5d}{:5d}\n".format(*t))
                    pos += ndeg[ir, i, j]

    def write_bands(self):
        """Write the bands along kpoint_path as wannier90's bands_plot (gnuplot
        format): prefix_band.dat, .kpt, .labelinfo.dat and .gnu. Collective under MPI.
        """
        win = self.win
        if "cut" in win.bands_plot_mode:
            self.log.warning("bands_plot_mode = cut is not supported; the bands are those of s-k")
        if "gnu" not in win.bands_plot_format:
            self.log.warning("bands_plot_format = %s is not supported; the bands are written for gnuplot",
                             win.bands_plot_format)
        if win.bands_plot_project is not None:
            self.log.warning("bands_plot_project is not supported; the bands are written without projections")
        self.calc_irvec()
        ham_r, _ = self.calc_ham_r()
        if not self.kd.is_root:
            return

        a = _lattice(self.win, self.nnkp)
        recip = 2 * np.pi * np.linalg.inv(a).T
        path = _band_path(win.kpoint_path, recip, win.bands_num_points)
        if win.use_ws_distance:
            vecs, ham = _ws_hamiltonian(ham_r, self.irvec, self.ndegen, *self.calc_ws_shifts())
            phase = np.exp(2j * np.pi * path["kpts"] @ vecs.T)
            ham_k = np.einsum("kv,ijv->kij", phase, ham, optimize=True)
        else:
            phase = np.exp(2j * np.pi * path["kpts"] @ self.irvec.T) / self.ndegen
            ham_k = np.einsum("kr,ijr->kij", phase, ham_r, optimize=True)
        eig = np.linalg.eigvalsh(ham_k)            # [k, band], ascending as ZHPEVX
        xval = path["xval"]

        with self._open_output(self.file_band + ".dat") as fp:
            for band in eig.T:
                for x, e in zip(xval, band):
                    fp.write(_fortran_e(x) + _fortran_e(e) + "\n")
                fp.write("  \n")
        with self._open_output(self.file_band + ".kpt") as fp:
            fp.write("{:12d}\n".format(len(xval)))
            for k in path["kpts"]:
                fp.write("{:12.6f}{:12.6f}{:12.6f}   1.0\n".format(*k))
        with self._open_output(self.file_band + ".labelinfo.dat") as fp:
            for label, i, x in path["special"]:
                fp.write("{:<20s}   {:10d}   {:18.10f}{:18.10f}{:18.10f}{:18.10f}\n".format(
                    label, i + 1, x, *path["kpts"][i]))
        # the plot script: the special points and ranges of plot_interpolate_gnuplot,
        # as variables
        emin, emax = eig.min() - 1, eig.max() + 1
        xs = np.concatenate([[0.0], np.cumsum(path["length"])])
        name = os.path.basename(self.file_band)
        with self._open_output(self.file_band + ".gnu") as fp:
            fp.write("# {}: Wannier-interpolated bands along kpoint_path (symWannier {})\n".format(
                os.path.basename(self.prefix), _version()))
            fp.write("# usage: gnuplot -persist {}.gnu\n\n".format(name))
            fp.write("# special points along the path\n")
            for i, (g, x) in enumerate(zip(path["glabel"], xs)):
                fp.write("x{} = {:.5f}    # {}\n".format(i, x, g))
            fp.write("xmin = x0\nxmax = x{}\n".format(len(xs) - 1))
            fp.write("ymin = {:.5f}\nymax = {:.5f}\n\n".format(emin, emax))
            fp.write("# to write a file, uncomment one pair\n")
            fp.write('# set terminal pngcairo size 800,600 enhanced font "Helvetica,14"\n')
            fp.write('# set output "{}.png"\n'.format(name))
            fp.write('# set terminal postscript eps color enhanced "Helvetica" 20\n')
            fp.write('# set output "{}.eps"\n'.format(name))
            fp.write('# set terminal pdfcairo size 5in,4in enhanced font "Helvetica,12"\n')
            fp.write('# set output "{}.pdf"\n\n'.format(name))
            fp.write("set nokey\n")
            fp.write("set xrange [xmin:xmax]\n")
            fp.write("set yrange [ymin:ymax]\n")
            fp.write('set ylabel "Energy (eV)"\n')
            label = lambda g: '"' + g.replace("\\", "\\\\").replace('"', '\\"') + '"'
            tics = ["{} x{}".format(label(g), i) for i, g in enumerate(path["glabel"])]
            fp.write("set xtics (" + ", ".join(tics) + ")\n")
            for i in range(1, len(xs) - 1):
                fp.write("set arrow from x{0}, ymin to x{0}, ymax nohead\n".format(i))
            # a jump in the path (A|B) repeats its x: each continuous part is drawn
            # on its own, so that the lines do not join across the jump
            starts = [0] + [j for j in range(1, len(xval)) if xval[j] == xval[j - 1]] + [len(xval)]
            if len(starts) == 2:
                fp.write('\nplot "{}.dat" with lines lc rgb "black"\n'.format(name))
            else:
                parts = ['every ::{}::{} with lines lc rgb "black"'.format(a, b - 1)
                         for a, b in zip(starts[:-1], starts[1:])]
                fp.write('\nplot "{}.dat" '.format(name) + ', \\\n     "" '.join(parts) + "\n")
        if win.use_ws_distance:
            how = ".true."
        else:
            how = ".false."
        self.log.info("bands along kpoint_path: %d k-points (use_ws_distance = %s)",
                      len(xval), how)

    def write_tb(self):
        self.calc_irvec()
        ham_r, fac = self.calc_ham_r()

        mnn = np.einsum("kbnn->kbn", self.mmn, optimize=True)
        imlnmnn = self._imln_mnn(mnn)
        rk = - np.einsum("b,ba,kbn->ank", self.wb, self.bvec, imlnmnn, optimize=True)
        rr = self.kd.sum(np.einsum("ank,kr->anr", rk, fac, optimize=True))/self.nk
        rr2 = 1j * self.kd.sum(np.einsum("b,ba,kbmn,kr->amnr", self.wb, self.bvec, self.mmn, fac, optimize=True))/self.nk
        if not self.kd.is_root:
            return

        with self._open_output(self.file_tb_dat) as fp:
            fp.write(self._header())
            fp.write(" {0[0]:15.8f} {0[1]:15.8f} {0[2]:15.8f}\n".format(self.nnkp.a[0,:]))
            fp.write(" {0[0]:15.8f} {0[1]:15.8f} {0[2]:15.8f}\n".format(self.nnkp.a[1,:]))
            fp.write(" {0[0]:15.8f} {0[1]:15.8f} {0[2]:15.8f}\n".format(self.nnkp.a[2,:]))
            fp.write("{:12d}\n{:12d}\n".format(self.num_wann, len(self.ndegen)))
            fp.write(textwrap.fill("".join(["{:5d}".format(x) for x in self.ndegen]), 75, drop_whitespace=False))
            fp.write("\n")
            #
            # write <0n|H|Rm>
            #
            for irpts in range(len(self.ndegen)):
                fp.write("\n")
                fp.write("".join( "{:5d}".format(x) for x in self.irvec[irpts,:] ))
                fp.write("\n")
                for i, j in itertools.product( range(self.num_wann), repeat=2 ):
                    line = "{:5d}{:5d}  ".format(j+1, i+1)
                    if self.prec:
                        line += " {:22.15e} {:22.15e}".format(ham_r[j,i,irpts].real, ham_r[j,i,irpts].imag)
                    else:
                        line += " {:15.8e} {:15.8e}".format(ham_r[j,i,irpts].real, ham_r[j,i,irpts].imag)
                    fp.write(line + "\n")
            #
            # write <0n|r|Rm>
            #
            for irpts in range(len(self.ndegen)):
                fp.write("\n")
                fp.write("".join( "{:5d}".format(x) for x in self.irvec[irpts,:] ))
                fp.write("\n")
                for i, j in itertools.product( range(self.num_wann), repeat=2 ):
                    line = "{:5d}{:5d}  ".format(j+1, i+1)
                    if i == j:
                        line += "".join([" {:15.8e} {:15.8e}".format(x.real, x.imag) for x in rr[:,i,irpts]])
                    else:
                        line += "".join([" {:15.8e} {:15.8e}".format(x.real, x.imag) for x in rr2[:,j,i,irpts]])
                    fp.write(line + "\n")

    def write_xyz(self):
        """Write prefix_centres.xyz as wannier90's write_xyz = .true.

        The Wannier centers (label X), then the atoms of the win file grouped by
        label and written with the element symbol (fe1 -> Fe, C_a -> C), in
        Cartesian Angstrom, as in wannier90 3.1.
        """
        if not self.kd.is_root:
            return
        win = self.win
        cart = win.atoms_cart if win.atoms_cart is not None else win.atoms_frac @ self.nnkp.a
        labels = [x.lower() for x in win.atoms_symbol]
        centres = self.r.real.copy()
        if win.translate_home_cell:
            centres = np.array([self._translate_home(r) for r in centres])
        with self._open_output(self.file_centres_xyz) as fp:
            fp.write("{:6d}\n".format(self.num_wann + len(labels)))
            fp.write(" Wannier centres, written by symWannier {}\n".format(
                datetime.datetime.now().strftime('on %d%b%Y at %H:%M:%S')))
            for r in centres:
                fp.write("X      " + "   ".join("{:14.8f}".format(x) for x in r) + "\n")
            for sp in dict.fromkeys(labels):
                symbol = sp[:1].upper() + (sp[1:2] if sp[1:2].isalpha() and sp[1:2].isascii() else "")
                for label, pos in zip(labels, cart):
                    if label == sp:
                        fp.write("{:2s}     ".format(symbol) + "   ".join("{:14.8f}".format(x) for x in pos) + "\n")

    def _translate_home(self, r):
        """Move a Cartesian vector into the home cell, as wannier90's
        utility_translate_home."""
        f = np.linalg.solve(self.nnkp.a.T, r)
        for i in range(3):
            if f[i] < 0:
                f[i] += np.ceil(abs(f[i]))
            if f[i] > 1:
                f[i] -= int(f[i])
        return f @ self.nnkp.a

    def write_u_matrices(self):
        """Write prefix_u.mat and, with disentanglement, prefix_u_dis.mat.

        Format of wannier90's write_u_matrices: U_dis(k) has num_bands rows, the
        first ndimwin(k) for the bands in the outer window, lowest first, and the
        rest zero. U_dis U, with the rows put back on their bands, is the final
        self.Umat. The gauge is that of wannier90 after dis_extract:
        - without -S, U_dis(k) are the eigenvectors of the Hamiltonian in the
          disentangled subspace and U = U_dis^dagger Umat;
        - with -S, U_dis is not rotated (U_dis(gk) must stay related to U_dis(k)):
          U = nearest unitary to U_opt^dagger Umat and U_dis = Umat U^dagger.
        """
        u, u_dis = self._u_matrices()
        if not self.kd.is_root:
            return

        header = self._header()

        def write(file_mat, mat):
            nrow, ncol = mat.shape[1:]
            with self._open_output(file_mat) as fp:
                fp.write(header)
                fp.write("{:12d}{:12d}{:12d}\n".format(self.nk, ncol, nrow))
                for ik in range(self.nk):
                    fp.write("\n")
                    fp.write("{:15.10f}{:+15.10f}{:+15.10f}\n".format(*self.kpts[ik]))
                    for j, i in itertools.product(range(ncol), range(nrow)):
                        fp.write("{:15.10f}{:+15.10f}\n".format(mat[ik, i, j].real, mat[ik, i, j].imag))

        write(self.file_u_mat, u)
        if self.disentangle:
            write(self.file_u_dis_mat, u_dis)

    def _u_matrices(self, eigen_gauge=False):
        """U and U_dis as wannier90 stores u_matrix and u_matrix_opt, on rank 0.

        See write_u_matrices for the gauge; eigen_gauge takes U_dis to the
        eigenvectors also with -S. U_dis is compact: its first ndimwin(k) rows are
        the bands of the outer window. Returns (u, u_dis), u_dis None without
        disentanglement; (None, None) on the other ranks. Collective.
        """
        if self.disentangle:
            if self.lsite_sym and not eigen_gauge:
                self.log.info("u_matrix (U_dis^dagger U) of prefix_u.mat")
                u = self.amn.nearest_unitary(np.einsum("kmi,kmj->kij", np.conj(self.Umat_opt), self.Umat, optimize=True))
            else:
                ham = np.einsum("kmi,km,kmj->kij", np.conj(self.Umat), self.kd.local(self.eig.eig), self.Umat, optimize=True)
                _, z = np.linalg.eigh(ham)
                u = np.conj(z).swapaxes(1, 2)
            u_dis = np.einsum("kmj,kij->kmi", self.Umat, np.conj(u), optimize=True)
            u_dis = self.kd.allgather(u_dis)
        else:
            u, u_dis = self.Umat, None
        u = self.kd.allgather(u)
        if not self.kd.is_root:
            return None, None
        if u_dis is not None:
            # weight outside the window is lost in the compact form
            outside = max((np.max(np.abs(u_dis[ik, ~self.index_win[ik], :])) for ik in range(self.nk)
                           if not np.all(self.index_win[ik])), default=0.0)
            if outside > 1e-8:
                self.log.warning("U has weight %.3e on bands outside the outer window, "
                                 "which is not written to prefix_u_dis.mat and prefix.chk",
                                 outside)
            compact = np.zeros_like(u_dis)
            for ik in range(self.nk):
                compact[ik, :self.ndimwin[ik], :] = u_dis[ik, self.index_win[ik], :]
            u_dis = compact
        return u, u_dis

    def _chk_b_order(self):
        """For each k-point, the index in nnkp.bvec of the nn-th neighbor of the
        nnkp file (wannier90's order, which differs between k-points)."""
        nnkp = self.nnkp
        order = np.zeros((nnkp.nk, nnkp.nb), dtype=int)
        for ik, d in enumerate(nnkp.nnkpts):
            b = nnkp.kpoints[d[:, 1] - 1] - nnkp.kpoints[d[:, 0] - 1] + d[:, 2:5]
            match = np.all(np.isclose(b[:, None, :], nnkp.bvec_crys[None, :, :], atol=1e-6), axis=2)
            if not np.all(match.sum(axis=1) == 1):
                raise RuntimeError("the b-vectors of the nnkp file at k-point {} differ from "
                                   "those of the first k-point".format(ik + 1))
            order[ik] = match.argmax(axis=1)
        return order

    def write_chk(self):
        """Write prefix.chk, wannier90's (3.x) checkpoint file at "postwann".

        Fortran unformatted sequential as gfortran writes it. U_dis is in the gauge
        of the eigenvectors also with -S (wannier90.x assumes it without
        site_symmetry; U_dis U is the same in either gauge). Not written if a
        record exceeds 2 GiB. Collective under MPI; rank 0 writes.
        """
        nw, nb, nk = self.num_wann, self.num_bands, self.nk
        size_m = nk * self.nnkp.nb * nw * nw * 16
        size_opt = nk * nb * nw * 16
        if max(size_m, size_opt) > _MAX_RECORD:
            if self.kd.is_root:
                self.log.warning("%s is not written: a record would be %.1f GiB, more than "
                                 "the 2 GiB limit of a Fortran record",
                                 os.path.basename(self.file_chk), max(size_m, size_opt) / 2**30)
            return
        # on every rank, before the file is opened
        order = self._chk_b_order()
        u, u_dis = self._u_matrices(eigen_gauge=True)

        def record(fp, *arrays):
            data = [np.asarray(a) for a in arrays]
            n = sum(a.nbytes for a in data)
            np.array([n], dtype=np.int32).tofile(fp)
            for a in data:
                a.tofile(fp)
            np.array([n], dtype=np.int32).tofile(fp)

        fp = None
        if self.kd.is_root:
            os.makedirs(os.path.dirname(self.file_chk) or ".", exist_ok=True)
            self._written.append(self.file_chk)
            fp = open(self.file_chk, "wb")
            header = datetime.datetime.now().strftime("written on %d%b%Y at %H:%M:%S")
            i4 = lambda *x: np.array(x, dtype=np.int32)
            record(fp, np.frombuffer(header.ljust(33)[:33].encode(), dtype=np.uint8))
            record(fp, i4(nb))
            record(fp, i4(len(self.nnkp.exclude_bands)))
            record(fp, i4(*self.nnkp.exclude_bands))
            # the reciprocal lattice from real_lattice, as in wannier90: from the 7
            # decimals of prefix.nnkp, WannierBerri's consistency check (1e-14) fails
            real_lattice = np.asarray(self.nnkp.a, dtype=float)
            recip_lattice = 2 * np.pi * np.linalg.inv(real_lattice).T
            record(fp, real_lattice.ravel(order="F"))
            record(fp, recip_lattice.ravel(order="F"))
            record(fp, i4(nk))
            record(fp, i4(*self.win.mp_grid))
            record(fp, np.asarray(self.kpts, dtype=float))          # kpt_latt(i, k)
            record(fp, i4(self.nnkp.nb))
            record(fp, i4(nw))
            record(fp, np.frombuffer(b"postwann".ljust(20), dtype=np.uint8))
            record(fp, i4(1 if self.disentangle else 0))            # a logical
            if self.disentangle:
                gaps = sum(1 for w in self.index_win if np.any(w)
                           and not np.all(w[np.flatnonzero(w)[0]:np.flatnonzero(w)[-1] + 1]))
                if gaps:
                    self.log.info("%s: the outer window has a gap at %d k-points "
                                  "(dis_froz_proj), which WannierBerri cannot read",
                                  os.path.basename(self.file_chk), gaps)
                record(fp, np.array([self.omega_parts[0]], dtype=float))
                record(fp, self.index_win.astype(np.int32))         # lwindow(i, k)
                record(fp, np.asarray(self.ndimwin, dtype=np.int32))
                record(fp, u_dis.astype(complex).transpose(0, 2, 1))   # u_matrix_opt(i, j, k)
            record(fp, u.astype(complex).transpose(0, 2, 1))           # u_matrix(i, j, k)
            # m_matrix(i, j, b, k): the length first, then each rank's block
            np.array([size_m], dtype=np.int32).tofile(fp)

        # M = <u_mk|u_n,k+b> of the Wannier gauge, its b in wannier90's order at each k;
        # rank 0 fetches the blocks in turn
        kd = self.kd

        def write_m(block, k0):
            for i, m in enumerate(block):
                m[order[k0 + i]].astype(complex).transpose(0, 2, 1).tofile(fp)

        if kd.serial:
            write_m(self.mmn, 0)
        else:
            for src in range(kd.size):
                idx = np.arange(kd.offsets[src], kd.offsets[src] + kd.counts[src]) if kd.is_root else np.zeros(0, dtype=int)
                block = kd.plan(idx).fetch(self.mmn)
                if kd.is_root:
                    write_m(block, kd.offsets[src])

        if kd.is_root:
            np.array([size_m], dtype=np.int32).tofile(fp)
            record(fp, np.asarray(self.r.real, dtype=float))         # wannier_centres(i, j)
            record(fp, np.asarray(self.spreads.real, dtype=float))
            fp.close()


# wannier90's ndegenx: it stops when more shifts than this are equally near
_WS_NDEGENX = 8


def wigner_seitz(a, mp_grid, size, ws_distance_tol):
    """The lattice vectors R in the Wigner-Seitz supercell and their degeneracies, as
    wannier90's hamiltonian_wigner_seitz finds them (Wannierize.calc_irvec)."""
    tol2 = ws_distance_tol**2
    real_metric = a @ a.T
    # the candidates n, in wannier90's order (the last index runs fastest)
    axes = [np.arange(-size[d]*mp_grid[d], size[d]*mp_grid[d]+1) for d in range(3)]
    mp_list = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
    # the shifts by superlattice vectors
    ilist = np.array(list(itertools.product(*[range(-size[d]-1, size[d]+2) for d in range(3)])))
    shifts = ilist * mp_grid

    def dist(r):
        r = r.astype(float)
        return np.sum((r @ real_metric) * r, axis=1)

    # the candidates first, with |n - s|^2 = |n|^2 - 2 n.s + |s|^2 one shift s at
    # a time (all at once takes too much memory for a dense mesh), and a margin
    # for its rounding; then the distances of the few left as wannier90 has them
    n_f = mp_list.astype(float)
    n2 = dist(mp_list)
    dist_min = n2.copy()
    for shift in shifts:
        gs = real_metric @ shift
        np.minimum(dist_min, n2 - 2 * (n_f @ gs) + shift @ gs, out=dist_min)
    s2_max = np.max(np.sum((shifts @ real_metric) * shifts, axis=1))
    irvec = mp_list[n2 - dist_min < tol2 + 1e-8 * (1 + n2 + s2_max)]
    dist_min = dist(irvec)
    for shift in shifts:
        np.minimum(dist_min, dist(irvec - shift), out=dist_min)
    ind = np.abs(dist(irvec) - dist_min) < tol2
    irvec, dist_min = irvec[ind], dist_min[ind]
    ndegen = np.zeros(len(irvec), dtype=int)
    for shift in shifts:
        ndegen += np.abs(dist(irvec - shift) - dist_min) < tol2
    # check sum rule
    if abs(np.sum(1/ndegen) - np.prod(mp_grid)) > 1e-8:
        raise RuntimeError("error in finding Wigner-Seitz points: "
                           "try a larger ws_search_size in the win file")
    return irvec, ndegen


def write_hr_file(fp, header, ham_r, irvec, ndegen, prec):
    """prefix_hr.dat as wannier90 writes it: H_ij(R) = ham_r[i, j, iR]."""
    num_wann = ham_r.shape[0]
    fp.write(header)
    fp.write("{:12d}\n{:12d}\n".format(num_wann, len(ndegen)))
    fp.write(textwrap.fill("".join(["{:5d}".format(x) for x in ndegen]), 75, drop_whitespace=False))
    fp.write("\n")
    for irpts in range(len(ndegen)):
        for i, j in itertools.product( range(num_wann), repeat=2 ):
            line = "".join( "{:5d}".format(x) for x in irvec[irpts,:] )
            line += "{:5d}{:5d}".format(j+1, i+1)
            if prec:
                line += "{:20.15f}{:20.15f}".format(ham_r[j,i,irpts].real, ham_r[j,i,irpts].imag)
            else:
                line += "{:12.6f}{:12.6f}".format(ham_r[j,i,irpts].real, ham_r[j,i,irpts].imag)
            fp.write(line + "\n")


def _ws_shifts(irvec, centres, a, mp_grid, size, tol, chunk=200000):
    """The supercell shifts of use_ws_distance, as wannier90's ws_translate_dist finds
    them (R_wz_sc, with R0 = 0).

    For each R and pair i, j, with r = R + tau_j - tau_i (Angstrom), the shift T among
    the superlattice vectors (n_a mp_grid_a, |n_a| <= size_a + 1) that makes |r + T|
    smallest is found first, the first in the order of the loop on a tie; if that
    length is below tol, T alone is taken. Otherwise T + T' is taken for every T'
    that gives the same length to within tol (Angstrom, on the length).

    Returns ndeg[R, i, j] and the shifts (in lattice vectors) of all R, i, j in that
    order, ndeg[R, i, j] of them each: shifts[sum(ndeg), 3]. The pairs are taken
    `chunk` at a time, so that memory stays near the size of the result.
    """
    nr, nw = len(irvec), len(centres)
    a = np.asarray(a, dtype=float)
    ainv = np.linalg.inv(a)
    sup = np.array(list(itertools.product(*[range(-size[d]-1, size[d]+2) for d in range(3)]))) * mp_grid
    step = max(1, chunk // (nw * nw))
    ndeg_all = np.zeros((nr, nw, nw), dtype=int)
    shifts_all = []
    for r0 in range(0, nr, step):
        rc = irvec[r0:r0 + step]
        # -tau_i + (R + tau_j), as wannier90 sums it
        r_in = ((rc @ a)[:, None, None, :] + centres[None, None, :, :]) - centres[None, :, None, :]
        r_in = r_in.reshape(-1, 3)
        n = len(r_in)

        f_in = r_in @ ainv
        r_bz = r_in.copy()
        d2_bz = np.sum(r_bz**2, axis=1)
        t_bz = np.zeros((n, 3), dtype=int)
        for t in sup:
            r = (f_in + t) @ a
            d2 = np.sum(r**2, axis=1)
            m = d2 < d2_bz
            r_bz[m], d2_bz[m], t_bz[m] = r[m], d2[m], t

        ndeg = np.zeros(n, dtype=int)
        shifts = np.zeros((n, _WS_NDEGENX, 3), dtype=int)
        near = d2_bz < tol**2
        ndeg[near] = 1
        shifts[near, 0] = t_bz[near]
        f_bz = r_bz @ ainv
        dist_bz = np.sqrt(d2_bz)
        for t in sup:
            r = (f_bz + t) @ a
            m = (np.abs(np.sqrt(np.sum(r**2, axis=1)) - dist_bz) < tol) & ~near
            if np.any(ndeg[m] >= _WS_NDEGENX):
                raise RuntimeError("use_ws_distance: more than {} equivalent positions at the same "
                                   "distance".format(_WS_NDEGENX))
            shifts[m, ndeg[m]] = t_bz[m] + t
            ndeg[m] += 1
        ndeg_all[r0:r0 + len(rc)] = ndeg.reshape(len(rc), nw, nw)
        shifts_all.append(shifts[np.arange(_WS_NDEGENX) < ndeg[:, None]])
    return ndeg_all, np.concatenate(shifts_all).reshape(-1, 3)


def _ws_hamiltonian(ham_r, irvec, ndegen, ndeg, shifts):
    """H_ij(R) of hr.dat spread over R + T, ndeg and T as _ws_shifts returns them, with the weight
    1/(ndegen(R) ndeg_ij(R)) of wannier90's plot_interpolate_bands. Returns the lattice
    vectors v and H'[i, j, v], with H(k) = sum_v exp(2 pi i k.v) H'[:, :, v]."""
    nw = ham_r.shape[0]
    ir, i, j = np.nonzero(ndeg)
    count = ndeg[ir, i, j]
    ir, i, j = np.repeat(ir, count), np.repeat(i, count), np.repeat(j, count)
    vec = irvec[ir] + shifts
    vecs, idx = np.unique(vec, axis=0, return_inverse=True)
    ham = np.zeros((nw, nw, len(vecs)), dtype=complex)
    np.add.at(ham, (i, j, idx.ravel()), ham_r[i, j, ir] / (ndegen[ir] * ndeg[ir, i, j]))
    return vecs, ham


def _band_path(segments, recip, num_points):
    """The k-points of wannier90's band plot along kpoint_path (plot_interpolate_bands).

    segments are (label, k, label, k) in crystal coordinates and recip the reciprocal
    vectors (rows, 1/Angstrom). The first segment gets num_points divisions, the others
    in proportion to their length; a segment that does not start where the last one
    ended (point or label) starts with a point of its own, at the same distance.
    Returns the k-points, their distances along the path (xval), the segment lengths,
    the special points (label, index, xval) of labelinfo.dat and the labels of the plot.
    """
    metric = recip @ recip.T
    length = np.array([np.sqrt((k1 - k0) @ metric @ (k1 - k0)) for _, k0, _, k1 in segments])
    npts = [num_points] + [int(np.floor(num_points * l / length[0] + 0.5)) for l in length[1:]]
    first = [True] + [np.sum((segments[i - 1][3] - segments[i][1])**2) > 1e-6
                      or segments[i - 1][2] != segments[i][0] for i in range(1, len(segments))]
    kpts, xval, special = [], [], []
    for (l0, k0, l1, k1), n, l, f in zip(segments, npts, length, first):
        if f:
            xval.append(xval[-1] if xval else 0.0)
            kpts.append(k0)
            special.append((l0, len(kpts) - 1, xval[-1]))
        for j in range(1, n + 1):
            xval.append(xval[-1] + l / n if xval else 0.0)
            kpts.append(k0 + (k1 - k0) * (j / n))   # j / n first, as wannier90
        special.append((l1, len(kpts) - 1, xval[-1]))
    kpts[-1] = segments[-1][3]
    glabel = [segments[0][0]]
    for i in range(1, len(segments)):
        a, b = segments[i - 1][2], segments[i][0]
        glabel.append(a if a == b else (a + "|" + b)[:20])   # character(len=20) in wannier90
    glabel.append(segments[-1][2])
    return dict(kpts=np.array(kpts), xval=np.array(xval), length=length,
                special=special, glabel=glabel)


def _fortran_e(x, w=16, d=8):
    """x in Fortran's Ew.d format, as in 0.12345678E+01."""
    if x == 0:
        s = ("-" if np.signbit(x) else "") + "0." + "0" * d + "E+00"
    else:
        mant, exp = "{:.{}e}".format(abs(x), d - 1).split("e")
        s = "0." + mant.replace(".", "") + "E{:+03d}".format(int(exp) + 1)
        if x < 0:
            s = "-" + s
    return s.rjust(w)


def _otsu_thresholds(values, num_classes, nbins=64):
    """The num_classes - 1 multi-Otsu thresholds of values in [0, 1], as wannier90's
    dis_otsu_thresholds (disentangle.F90).

    The values are put in nbins bins over [0, 1]; the cuts maximize
    sum_c S_c^2 / N_c (S_c the sum of the bin indices, N_c the count of class c),
    the first maximum in ascending order winning as in wannier90, and each
    threshold is the center of the last bin below its cut. Returns (thresholds,
    classes used), or (None, 0) when fewer than 3 bins are populated.

    wannier90 searches all cuts; here the maximum is found by dynamic programming
    (same order of summation, so the same number) and the cuts by a pruned search.
    """
    d = 1.0 / nbins
    k = np.clip(np.trunc(np.clip(np.ravel(values), 0.0, 1.0) / d).astype(int), 0, nbins - 1)
    counts = np.bincount(k, minlength=nbins)
    populated = np.flatnonzero(counts)
    if len(populated) < 3:
        return None, 0
    classes = min(num_classes, len(populated))
    ncut = classes - 1
    if len(populated) == classes:
        return (populated[:ncut] + 0.5) * d, classes

    pcum = np.concatenate([[0.0], np.cumsum(counts.astype(float))])     # pcum[b+1]: bins 0..b
    scum = np.concatenate([[0.0], np.cumsum(np.arange(nbins) * counts.astype(float))])
    h = np.zeros([nbins, nbins])                    # h[a, b]: the class of bins a..b
    for a in range(nbins):
        for b in range(a, nbins):
            n = pcum[b + 1] - pcum[a]
            if n > 0:
                x = scum[b + 1] - scum[a]
                h[a, b] = x * x / n

    # cut l (0-based) is the last bin of class l, and lies in [l, nbins - ncut + l - 1]
    def last(level):
        return nbins - ncut + level - 1

    # best[l][b]: the largest sum, from the lowest class up, of classes 0..l with
    # class l ending at bin b
    neg = -np.inf
    best = np.full([ncut, nbins], neg)
    for b in range(0, last(0) + 1):
        best[0, b] = 0.0 + h[0, b]
    for level in range(1, ncut):
        for b in range(level, last(level) + 1):
            best[level, b] = max(best[level - 1, a - 1] + h[a, b] for a in range(level, b + 1))
    top = max(best[ncut - 1, c] + h[c + 1, nbins - 1] for c in range(ncut - 1, last(ncut - 1) + 1))

    # rest[l][a]: an upper bound of what classes l.. add when class l starts at bin a
    rest = np.full([ncut + 1, nbins + 1], neg)
    rest[ncut, :nbins] = h[:, nbins - 1]
    for level in range(ncut - 1, -1, -1):
        for a in range(level, nbins):
            ends = range(a, min(last(level), nbins - 1) + 1)
            rest[level, a] = max((h[a, b] + rest[level + 1, b + 1] for b in ends), default=neg)
    slack = 1e-12 * max(abs(top), 1.0)

    cuts = []

    def search(level, a, partial):
        for b in range(max(a, level), last(level) + 1):
            p = partial + h[a, b]
            if level == ncut - 1:
                if p + h[b + 1, nbins - 1] == top:
                    cuts.append(b)
                    return True
            elif p + rest[level + 1, b + 1] >= top - slack:
                cuts.append(b)
                if search(level + 1, b + 1, p):
                    return True
                cuts.pop()
        return False

    found = search(0, 0, 0.0)
    assert found
    return (np.array(cuts) + 0.5) * d, classes


def _log_row(log, name, value, note):
    """Log '  name = value (note)', aligned as amn.log_value."""
    log.info("  %-31s = %s (%s)", name, value, note)


def _lattice(win, nnkp):
    """Lattice vectors (rows, Angstrom): unit_cell_cart of the win file, or the
    7 decimals of prefix.nnkp."""
    if win.unit_cell_cart is not None:
        return win.unit_cell_cart
    return np.asarray(nnkp.a, dtype=float)


def _version():
    try:
        return importlib.metadata.version("symwannier")
    except importlib.metadata.PackageNotFoundError:
        return "unknown"


# the report: every line starts with _INDENT, lines longer than _WIDTH are wrapped,
# and the section titles are centered in a rule that also ends at _WIDTH
_INDENT = "    "
_WIDTH = 80


def _layout(text, hang=4):
    """text as lines of the report: indented, wrapped when longer than _WIDTH (the
    continuation lines indented hang more), and a leading "!" kept in the first
    column, as QE does."""
    out = []
    for line in text.split("\n"):
        if not line.strip():
            out.append("")
            continue
        lead = _INDENT
        if line.startswith("!"):
            lead, line = "!" + _INDENT[1:], line[1:].lstrip()
        body = line.lstrip()
        lead += line[:len(line) - len(body)]
        if len(lead) + len(body) <= _WIDTH:
            out.append(lead + body)
        else:
            out.extend(textwrap.wrap(body, _WIDTH, initial_indent=lead,
                                     subsequent_indent=" " * (len(lead) + hang),
                                     break_long_words=False, break_on_hyphens=False))
    return "\n".join(out)


def _print(text="", hang=4):
    """Print text as lines of the report (see _layout)."""
    print(_layout(text, hang))


def _print_row(name, value, width, indent=2):
    """Print "name value"; a long value is wrapped in its own column."""
    _print("{}{:<{w}s} {}".format(" " * indent, name, value, w=width), hang=width + 1)


@functools.lru_cache(maxsize=None)
def _git_commit():
    """The commit of the source when symWannier runs from its git checkout
    (pip install -e), with "-dirty" for uncommitted changes; None otherwise."""
    src = os.path.dirname(os.path.abspath(__file__))

    def git(*args):
        r = subprocess.run(["git", "-C", src] + list(args), capture_output=True, timeout=5)
        return r.stdout.decode("utf-8", errors="replace").strip() if r.returncode == 0 else None

    try:
        top = git("rev-parse", "--show-toplevel")
        if top is None or not os.path.samefile(os.path.join(top, "src", "symwannier"), src):
            return None
        commit = git("rev-parse", "--short=7", "HEAD")
        status = git("status", "--porcelain", "--untracked-files=no")
        if not commit or status is None:
            return None
        return commit + "-dirty" if status else commit
    except (OSError, subprocess.SubprocessError):
        return None


def _section(title, first=False):
    """Print the title of a section of the run's report (first: without the blank
    line above, at the top of the report)."""
    title = " {} ".format(title)
    n = _WIDTH - len(_INDENT) - len(title)
    print(("" if first else "\n") + _INDENT + "=" * (n // 2) + title + "=" * (n - n // 2) + "\n")


def _report_start(progname, argv):
    """Print the head of a command's report: the version, the git commit, the
    start time, the command line and the directory."""
    commit = _git_commit()
    _section("symWannier {}".format(_version()), first=True)
    if commit:
        _print("{:<10s} {}".format("git", commit))
    _print("{:<10s} {}".format("started", datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")))
    _print_row("command", shlex.join(progname.split() + list(argv)), 10, indent=0)
    _print_row("directory", os.getcwd(), 10, indent=0)


def _report_end():
    """Print the last line of a command's report."""
    _print("\n{:<10s} {}".format("finished", datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")))


@contextlib.contextmanager
def _console_logging(level=logging.INFO):
    """Inside the block, the "symwannier" logger (yielded) writes to the console
    as wannierize does (_ConsoleHandler), from level up, whatever logging the
    caller has set up: the report is the command's output. The records still
    reach the caller's handlers. The logger is restored after the block."""
    log = logging.getLogger("symwannier")
    old_level = log.level
    console = _ConsoleHandler()
    log.addHandler(console)
    log.setLevel(level)
    try:
        yield log
    finally:
        log.removeHandler(console)
        log.setLevel(old_level)
        console.close()


# the longest Fortran record gfortran writes without splitting it into subrecords
_MAX_RECORD = 2**31 - 1

# Win's values for an unset window bound
_NO_LOWER, _NO_UPPER = -100000, 100000


def _bounds(lo, hi):
    """A window for prefix.json, None for an unset bound."""
    return [None if lo == _NO_LOWER else float(lo), None if hi == _NO_UPPER else float(hi)]


def _window(lo, hi):
    """An energy window for the parameter table."""
    lo, hi = _bounds(lo, hi)
    return "{} to {} eV".format("-inf" if lo is None else "{:.4f}".format(lo),
                                "+inf" if hi is None else "{:.4f}".format(hi))


class _LevelFormatter(logging.Formatter):
    """The message, with "WARNING: " or "ERROR: " in front of those, as lines of
    the report (see _layout)."""
    def format(self, record):
        text = super().format(record)
        if record.levelno >= logging.WARNING:
            text = "{}: {}".format(record.levelname, text)
        return _layout(text)


class _ConsoleHandler(logging.StreamHandler):
    """INFO to stdout, in order with print(); WARNING and ERROR to stderr after
    flushing stdout. With main()'s tee in sys.stdout, the stream behind it is used
    (the log file has its own handler), and records marked as detail (the parts
    of each step in the timing) go only to the log file."""
    def __init__(self):
        super().__init__(sys.stdout)
        self.setFormatter(_LevelFormatter("%(message)s"))

    def emit(self, record):
        out = sys.stdout
        if isinstance(out, _Tee):
            if getattr(record, "detail", False):
                return
            out = out.stream
        if record.levelno >= logging.WARNING:
            out.flush()
            out = sys.stderr
        self.stream = out
        super().emit(record)


def _move_previous_output(out_dir, prefix):
    """Rename an output directory that holds files of a previous run to out_dir.1
    (or .2, ...) and return the new name. Nothing is moved, and None returned, when
    the directory is empty or missing, or holds the current directory or the input
    files (as with -o .): their files are overwritten."""
    path = os.path.realpath(out_dir)
    if not os.path.isdir(path) or not os.listdir(path):
        return None
    for keep in (os.getcwd(), os.path.dirname(os.path.abspath(prefix))):
        try:
            if os.path.commonpath([path, os.path.realpath(keep)]) == path:
                return None
        except ValueError:      # on different drives (Windows)
            pass
    base = os.path.normpath(out_dir)
    n = 1
    while os.path.lexists("{}.{}".format(base, n)):
        n += 1
    os.rename(base, "{}.{}".format(base, n))
    return "{}.{}".format(base, n)


def default_output_dir(prefix, lsite_sym):
    """symwan/, or symwan_sa/ for the symmetry-adapted functions, next to the inputs."""
    return os.path.join(os.path.dirname(prefix), "symwan_sa" if lsite_sym else "symwan")


class _Tee:
    """Writes to a stream and to the log file."""
    def __init__(self, stream, fp):
        self.stream, self.fp = stream, fp

    def write(self, text):
        self.stream.write(text)
        self.fp.write(text)
        return len(text)

    def flush(self):
        self.stream.flush()
        self.fp.flush()

    def __getattr__(self, name):
        return getattr(self.stream, name)


def main(argv=None, for_cli=False):
    if argv is None:
        argv = sys.argv[1:]
    progname = "symwannier wannierize" if for_cli else "python wannierize.py"

    parser = argparse.ArgumentParser(
        prog=progname,
        description="Compute maximally localized Wannier functions using symmetry information."
    )

    parser.add_argument(
        "-s", "--symmetry",
        action="store_true",
        help="Construct Wannier functions from prefix.isym, prefix.immn, prefix.iamn, and prefix.ieig"
    )

    parser.add_argument(
        "-S", "--site-symmetry",
        action="store_true",
        help="Construct symmetry-adapted Wannier functions from the same files"
    )

    parser.add_argument(
        "-H", "--high-precision",
        action="store_true",
        help="Enable high-precision output for hr.dat and tb.dat"
    )

    parser.add_argument(
        "--log-level",
        type=str,
        default="INFO",
        choices=["DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"],
        help="Set logging level (default: INFO)"
    )


    def _str2bool(s):
        return str(s).lower() in ("1", "true", "yes", "on", "t")

    parser.add_argument(
        "--snap-kp",
        type=_str2bool, default=True, metavar="BOOL",
        help="Round the k-points of prefix.nnkp to the exact Monkhorst-Pack "
             "grid (default: true)"
    )

    parser.add_argument(
        "--minimizer",
        choices=["cg", "sd", "lbfgs"], default=None,
        help="Spread minimizer: conjugate gradients as in wannier90 (default), "
             "steepest descent, or L-BFGS"
    )

    parser.add_argument(
        "-V", "--variational",
        action="store_true",
        help="(experimental) Minimize the total spread directly over the "
             "disentangled subspace and the gauge together (Damle, Levitt and Lin "
             "2019; with -S on the irreducible k-points under the site symmetry, "
             "Qiao, Cistaro and Marzari, arXiv:2612.38492), instead of "
             "disentanglement followed by the spread minimization. Not with "
             "--minimizer or MPI"
    )

    parser.add_argument(
        "--variational-method",
        choices=["cayley", "stiefel"], default=None,
        help="With -V: L-BFGS-B on Cayley parameters of the unitary matrices "
             "(default), or Riemannian L-BFGS on the Stiefel manifold of the subspace"
    )

    parser.add_argument(
        "--keep-cut-bands",
        action="store_true",
        help="With -s or -S: keep the bands of degenerate multiplets cut by num_bands "
             "in the outer window. By default they are left out at the k-points where "
             "they are cut, as they break the symmetry"
    )

    start = parser.add_mutually_exclusive_group()
    start.add_argument(
        "--amn", action="store_true",
        help="Start from the projections of prefix.amn (with -s or -S prefix.iamn); the default"
    )
    start.add_argument(
        "--auto",
        choices=["atoms", "free"],
        help="(experimental) Start without prefix.amn, from localized functions that the bands "
             "can make: atoms, only with their centers on the atoms (needs -s or -S), or free, "
             "with any centers, for a small spread. prefix.targets holds the choices"
    )
    start.add_argument(
        "--target", metavar="win|FILE[:NAME]",
        help="(experimental) Start without prefix.amn, from the most localized functions with "
             "the centers and the symmetry of the projections of prefix.win, or of a target "
             "in FILE (see symwannier find-targets)"
    )
    parser.add_argument(
        "--refine", type=int, default=None, metavar="N",
        help="With -S --auto free: minimize the spread of the N most localized targets and "
             "take the smallest (default: 3)"
    )

    parser.add_argument(
        "--export-amn",
        action="store_true",
        help="With --target or --auto (not -s --auto free): write the initial projections to "
             "the output directory, as prefix.amn (with -s or -S prefix.iamn, and "
             "prefix.isym with their rotation matrices)"
    )

    parser.add_argument(
        "-o", "--output-dir",
        default=None, metavar="DIR",
        help="Output directory (default: symwan, or symwan_sa with -S, in the "
             "directory of prefix). The output of a previous run there is moved "
             "to DIR.1 (.2, ...), unless DIR holds the inputs"
    )

    parser.add_argument(
        "--write-hr-irr", action="store_true",
        help="With -S, also write prefix_hr_irr.h5, the symmetry-irreducible "
             "blocks of H(R) (needs h5py)"
    )
    parser.add_argument(
        "prefix",
        help="Prefix name of input/output files"
    )

    args = parser.parse_args(argv)
    if args.variational and args.minimizer is not None:
        parser.error("--minimizer does not apply to -V (variational), which has its own "
                     "minimizer (--variational-method)")
    if args.variational_method is not None and not args.variational:
        parser.error("--variational-method needs -V")
    if args.export_amn and args.target is None and args.auto is None:
        parser.error("--export-amn needs --target or --auto")
    if args.refine is not None and not (args.site_symmetry and args.auto == "free" and args.refine > 0):
        parser.error("--refine N, N > 0, needs -S --auto free")
    minimizer = args.minimizer if args.minimizer is not None else "cg"

    # under MPI only rank 0 prints
    comm = world_comm()
    log_level = args.log_level
    is_root = comm is None or comm.Get_rank() == 0
    stdout = sys.stdout
    if not is_root:
        sys.stdout = open(os.devnull, "w")
        log_level = "ERROR"
    # restored at the end, for callers that go on after main()
    root = logging.getLogger()
    root_level, root_handlers = root.level, list(root.handlers)
    logging.basicConfig(level=getattr(logging, log_level), handlers=[_ConsoleHandler()])

    # rank 0 also writes output_dir/prefix.log; the level is set on symWannier's
    # own loggers, so that the log is complete whatever logging is set up already
    loggers = [logging.getLogger(name) for name in dict.fromkeys(["symwannier", __name__])
               if name == "symwannier" or not name.startswith("symwannier.")]
    levels = [logger.level for logger in loggers]
    log_fp = None
    handler = None
    try:
        for logger in loggers:
            logger.setLevel(getattr(logging, log_level))
        if is_root:
            # inside the try, so that an error aborts every MPI rank
            out_dir = args.output_dir if args.output_dir is not None else default_output_dir(args.prefix, args.site_symmetry)
            moved = _move_previous_output(out_dir, args.prefix)
            os.makedirs(out_dir, exist_ok=True)
            log_fp = open(os.path.join(out_dir, os.path.basename(args.prefix) + ".log"), "w")
            sys.stdout = _Tee(stdout, log_fp)
            _report_start(progname, argv)
            if comm is not None:
                _print("{:<10s} {}".format("MPI ranks", comm.Get_size()))
            if moved:
                _print("{:<10s} {} moved to {}".format("previous", os.path.join(out_dir, ""),
                                                       os.path.join(moved, "")))
            handler = logging.StreamHandler(log_fp)
            handler.setFormatter(_LevelFormatter("%(message)s"))
            for logger in loggers:
                logger.addHandler(handler)

        wann = Wannierize(prefix=args.prefix, lsym=args.symmetry, lsite_sym=args.site_symmetry, prec=args.high_precision, log_level=log_level, snap_kp=args.snap_kp, comm=comm, minimizer=minimizer, output_dir=args.output_dir, write_hr_irr=args.write_hr_irr, variational=args.variational, variational_method=args.variational_method or "cayley", keep_cut_bands=args.keep_cut_bands, target=args.target, auto=args.auto, refine=args.refine or 3, export_amn=args.export_amn)
        wann.run()
        if is_root:
            _report_end()
    except Exception as e:
        from symwannier.spectral import SpectralError
        if comm is None and isinstance(e, SpectralError):
            # no functions for what was asked: the message tells what to do
            logger = logging.getLogger("symwannier")
            if logger.isEnabledFor(logging.ERROR):
                logger.error("%s", e)
            else:       # --log-level CRITICAL: do not stop without a word
                print(_layout("ERROR: {}".format(e)), file=sys.stderr)
            sys.exit(1)
        if log_fp is not None:
            traceback.print_exc(file=log_fp)
            log_fp.flush()
        if comm is None:
            raise
        # abort, or the other ranks would wait for this one
        traceback.print_exc()
        sys.stderr.flush()
        comm.Abort(1)
    finally:
        if sys.stdout is not stdout:
            if not is_root:
                sys.stdout.close()
            sys.stdout = stdout
        for logger, level in zip(loggers, levels):
            logger.setLevel(level)
            if handler is not None:
                logger.removeHandler(handler)
        if log_fp is not None:
            log_fp.close()
        for h in root.handlers[:]:
            if h not in root_handlers:
                root.removeHandler(h)
        root.setLevel(root_level)


if __name__ == '__main__':
    main()
