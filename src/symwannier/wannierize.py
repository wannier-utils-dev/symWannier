#!/usr/bin/env python
"""
 Compute maximally localized Wannier functions using symmetry information.

 Reference: 
   R1. N. Marzari and D. Vanderbilt PRB 56 12847 (1997)
   R2. I. Souza, N. Marzari and D. Vanderbilt PRB 65 035109 (2001)
   R3. T. Koretsune Comp. Phys. Comm. 285 108645 (2023)
"""

import numpy as np
import scipy.linalg
import itertools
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
from symwannier.mmn import Mmn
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
        It is the only positional argument; the others are given by name.
    lsym : bool, optional
        Use symmetry-aware inputs (``*.isym``, ``*.immn``, ``*.iamn``, ``*.ieig``).
    lsite_sym : bool, optional
        Apply site symmetry after Wannierization (implies ``lsym=True``).
    prec : bool, optional
        If True, write high-precision outputs for hr.dat / tb.dat.
    optimize_memory_usage : bool, optional
        If True, prioritize memory efficiency over speed (default: False).
        If False (default), prioritize speed (may use more memory). 
    projectability_disentangle : bool, optional
        If True, build disentanglement windows from AMN projectability instead of energy windows.
    log_level : int or str, optional
        Logging level (e.g., logging.DEBUG, logging.INFO, or 'DEBUG', 'INFO').
    log : logging.Logger, optional
        Logger to use; if not provided a module logger is created.
    minimizer : {"cg", "sd", "lbfgs"}, optional
        How the spread is minimized: conjugate gradients with wannier90's parabolic
        line search, as wannier90 does (default), steepest descent with the same
        line search, or L-BFGS, which needs the fewest iterations and can reach
        lower minima than wannier90 does. See update_mmn.
    comm : mpi4py communicator, optional
        Distribute the k-points of the full mesh over the ranks of comm. Mmn and
        everything derived from it, and the rotations Umat and Umat_opt, then hold
        only this rank's block of k-points, while Amn, the eigenvalues and the
        windows are kept whole on every rank. The spreads, centers and outputs are
        the same on every rank, and only rank 0 writes files. Two things are left
        to the caller, as main() does them: silencing the other ranks, which print
        too, and calling comm.Abort() on an exception. An error found at one
        k-point is raised only on the rank that holds it, and the others would wait
        for that rank in their next exchange for as long as the job runs.
    snap_kp : bool, optional
        Snap the k-points of prefix.nnkp to the exact i/mp_grid rationals of the
        Monkhorst-Pack grid (default: True).
    output_dir : str, optional
        Directory for prefix_hr.dat, prefix_tb.dat, prefix_u.mat and
        prefix_u_dis.mat, made when they are written. Default: symwan, or
        symwan_sa with lsite_sym, in the directory of prefix.
    """

    def __init__(self, prefix, *, lsym=False, lsite_sym=False, prec=False, optimize_memory_usage=False, projectability_disentangle=False, log_level=None, log=None, snap_kp=True, comm=None, minimizer="cg", output_dir=None, write_hr_irr=False):
        self.log = log or logging.getLogger(__name__)
        if not self.log.handlers:
            # Determine log level
            if log_level is None:
                level = logging.INFO
            elif isinstance(log_level, str):
                level = getattr(logging, log_level.upper(), logging.INFO)
            else:
                level = log_level
            logging.basicConfig(level=level, handlers=[_console_handler()])
        _section("Input")
        self.log.debug(f"Initializing Wannierize with prefix={prefix}, lsym={lsym}, lsite_sym={lsite_sym}")
        self.prefix = prefix
        self.time = TimeData(log=self.log)
        self.win = Win(prefix, log=self.log)
        self.log.debug(f"Loaded win: num_wann={self.win.num_wann}")
        self.snap_kp = snap_kp
        self.nnkp = Nnkp(prefix + ".nnkp", log=self.log, snap_kp=snap_kp)
        self.log.debug(f"Loaded nnkp: nk={self.nnkp.nk}, nb={self.nnkp.nb}, num_wann={self.nnkp.num_wann}")
        self.kd = KDist(self.nnkp.nk, comm)
        if not self.kd.serial:
            self.log.info("k-points distributed over %d MPI ranks, %d to %d per rank",
                          self.kd.size, min(self.kd.counts), max(self.kd.counts))
        self.lsym = lsym
        self.lsite_sym = lsite_sym
        # H(R) also by its irreducible blocks (hr_irr.py), for -S only
        if write_hr_irr and not lsite_sym:
            raise ValueError("--write-hr-irr needs -S: only symmetry-adapted Wannier "
                             "functions transform into each other")
        if write_hr_irr:
            from symwannier import hr_irr
            hr_irr._h5py()      # before the run, not at its end
        self.write_hr_irr = write_hr_irr
        self.prec = prec
        self.optimize_memory_usage = optimize_memory_usage
        self.projectability_disentangle = projectability_disentangle
        if self.lsite_sym:
            self.lsym = True

        if self.lsym:
            self.time.start_clock("sym read")
            self.sym = Sym(file_sym=prefix + ".isym", nnkp=self.nnkp, log=self.log)
            self.time.stop_clock("sym read")
            self.log.debug(f"Loaded symmetry: nsym={len(self.sym.s)}")
            ext = 'i'
        else:
            self.sym = None
            ext = ''

        self.time.start_clock("mmn read")
        mmn = Mmn(file_mmn = prefix+"." + ext + "mmn", nnkp=self.nnkp, sym=self.sym, log=self.log, kd=self.kd)
        self.time.stop_clock("mmn read")
        self.log.debug(f"Loaded Mmn: shape={mmn.mmn.shape}")

        self.mmn0 = mmn.mmn
        self.num_bands = mmn.num_bands
        # wannier90 stops here too (overlap_read)
        if self.num_bands != self.win.num_bands:
            raise ValueError("{} has {} bands, but num_bands = {} in {}.win (num_wann when num_bands "
                             "is not given); with exclude_bands, num_bands counts the bands that are "
                             "left".format(prefix + "." + ext + "mmn", self.num_bands, self.win.num_bands, prefix))
        self.num_wann = self.win.num_wann
        self.nk = self.nnkp.nk
        self.kpts = self.nnkp.kpoints
        self.nb = self.nnkp.nb
        self.bvec = self.nnkp.bvec
        self.wb = self.nnkp.wb
        self.kb2k = mmn.kb2k   # index of k+b, for every k-point of the mesh
        # U(k+b) for the local k-points, wherever k+b is held
        self._kb_plan = self.kd.plan(self.kd.local(self.kb2k))

        self.time.start_clock("amn read")
        self.amn = Amn(prefix+"." + ext + "amn", nnkp=self.nnkp, sym=self.sym, log=self.log)
        self.time.stop_clock("amn read")
        self.eig = Eig(prefix+"." + ext + "eig", sym=self.sym, log=self.log)
        self.log.debug(f"Loaded Amn: shape={self.amn.amn.shape}, Eig: shape={self.eig.eig.shape}")

        # the expansion cannot reproduce a band whose degenerate multiplet is cut by
        # num_bands; run() checks for them once the outer window is known
        self._mmn_for_band_check = mmn if self.sym is not None else None
        self._setup_guide_centres()

        # Projectability p_mk = sum_n |<psi_mk|g_n>|^2 for optional disentanglement mode
        self.projectability = np.einsum(
            "knm,knm->kn", self.amn.amn, np.conj(self.amn.amn), optimize=True
        ).real
        is_finite = np.isfinite(self.projectability)
        num_nan = np.isnan(self.projectability).sum()
        num_inf = np.isinf(self.projectability).sum()
        num_neg = (self.projectability < 0).sum()
        # the projectability matters only for its disentanglement, -P
        proj_log = self.log.info if self.projectability_disentangle else self.log.debug
        self.log.debug(
            "projectability stats: "
            f"min={np.min(self.projectability):.6e}, max={np.max(self.projectability):.6e}, "
            f"nan={num_nan}, inf={num_inf}, neg={num_neg}"
        )
        if not is_finite.all():
            raise ValueError("projectability contains NaN or inf")
        if num_neg != 0:
            raise ValueError("projectability contains negative values")
        # p_mk = sum_n |<psi_mk|g_n>|^2 is bounded by 1 only for orthonormal trial
        # orbitals. The projections written by hand in the win file overlap, and then
        # the thresholds dis_proj_min and dis_proj_max, which live in [0,1], mean
        # nothing: everything with any weight ends up frozen.
        self.projectability_orthonormal = np.max(self.projectability) <= 1 + 1e-6
        if not self.projectability_orthonormal:
            proj_log(
                "projectability reaches %.3f, so the projections are not orthonormal; "
                "only the energy windows are meaningful for this calculation",
                np.max(self.projectability))
        self._validate_inputs()
        self.Umat_opt = None

        # the output has wannier90's file names, in a directory of its own so that it
        # is not taken for (or overwritten by) the output of wannier90.x: symwan/, or
        # symwan_sa/ for the symmetry-adapted functions of -S, next to the inputs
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

        self.disentangle = (self.num_bands > self.num_wann)

        if minimizer not in ("sd", "cg", "lbfgs"):
            raise ValueError("minimizer must be 'sd', 'cg' or 'lbfgs', not {!r}".format(minimizer))
        self.minimizer = minimizer
        # the minimization stops when the gradient, root mean square over the
        # k-points of dOmega/dW(k) (A^2 per radian), falls below this
        self.grad_thr = 1e-4
        self.lbfgs_memory = 10   # steps the L-BFGS minimization remembers
        self.num_cg_steps = 5    # conjugate steps between restarts, wannier90's default
        # the centres and spreads are printed at the start and the end, and every
        # num_print_cycles iterations when the win file asks for it
        self.num_print_cycles = self.win.num_print_cycles
        self._written = []       # output files, for the summary at the end
        self._dis_history = []   # (iteration, Omega_I, delta) of dis_extract
        self._dis_converged = None
        self._history = []       # (iteration, Omega, Omega_I, Omega_D, Omega_OD, gradient)
        self._min_status = None  # "converged", "stalled" or "not converged"

    def run(self):
        """
        main subroutine
        """
        # a second run() of the same object reports itself only
        self._written, self._dis_history, self._history = [], [], []
        self._dis_converged = self._min_status = None
        # the band check closes the Input section; with disentanglement it waits
        # for the outer window, which decides whether the bands it finds matter
        if not self.disentangle:
            self.check_unreproduced_bands()
        self._print_parameters()
        # disentanglement. minimize omega_I
        if self.disentangle:
            _section("Disentanglement")
            if self.projectability_disentangle:
                self.dis_window_projectability()
            else:
                self.dis_window()
            self.check_unreproduced_bands()
        if self.disentangle:
            self.dis_project()
            self.dis_extract()

        # minimize omega_tot
        self.wannierization()

        # show final spreads and write hr.dat
        self.post_process()

    def check_unreproduced_bands(self):
        """Report the bands the symmetry expansion does not reproduce (Mmn.check_bands).

        A warning when the calculation takes them in - the outer window, index_win,
        with projectability for -P, or every band without disentanglement - and a
        line of information otherwise. Only with lsym; collective under MPI.
        run() calls it; with disentanglement it needs the outer window, so call
        dis_window() or dis_window_projectability() first.
        """
        mmn = self._mmn_for_band_check
        self._band_ceiling = None   # every band below it reproduced (Mmn.check_bands)
        if mmn is None:
            return
        window, used = None, None
        if self.disentangle:
            if not hasattr(self, "index_win"):
                raise RuntimeError("check_unreproduced_bands needs the outer window: "
                                   "call dis_window() or dis_window_projectability() first")
            window = (self.win.dis_win_min,
                      self.win.dis_win_max if self.win.has_dis_win_max else None)
            used = self.index_win
        _, self._band_ceiling = mmn.check_bands(eig=self.eig.eig, window=window, used=used)

    def wannierization(self):
        """
        wannierization procedure
        """
        self.log.debug("Starting wannierization loop")
        _section("Spread minimization")
        self.init_Umat_and_Mmn()

        omega = self.calc_omega(self.mmn)
        self.log.debug(f"Initial omega_tot = {omega:.8f}")
        print("  initial centres and spreads")
        self.show_spreads()
        print("! Initial:  omega_tot = {:15.8f}    time: {:12.6f}".format(omega, self.time.get_time()))
        print()
        print("  {:>4s}  {:>17s}  {:>10s}  {:>10s}  {:>9s}".format("iter", "Omega [Ang^2]", "change", "gradient", "time [s]"))
        self._print_iteration(0, omega, None, None)
        self._reset_minimizer()
        self.time.start_clock("wannierization")
        # "not run" when num_iter = 0, as in inputs that only disentangle
        self._min_status = "not converged" if self.win.num_iter > 0 else "not run"
        n_done = 0
        changes = []    # of Omega, for conv_window
        for i in range(self.win.num_iter):
            self.log.debug(f"Wannierization iteration {i+1}/{self.win.num_iter}")
            omega_prev = omega
            dw = self.calc_dw()
            omega = self.update_mmn(dw, omega)
            if self._converged:
                self.log.debug("Wannierization converged")
                self._min_status = "converged"
                print("  converged after {} iterations (gradient {:.2e} < {:.1e} Ang^2)".format(
                    n_done, self.grad_norm, self.grad_thr))
                break
            if self._stalled:
                self._min_status = "stalled"
                print("  stopped after {} iterations: no step lowers the spread (gradient {:.2e} Ang^2)".format(
                    n_done, self.grad_norm))
                break
            n_done = i + 1
            self.log.debug(f"Iteration {i+1}: omega_tot = {omega:.8f}, delta_omega = {abs(omega - omega_prev):.2e}, gradient = {self.grad_norm:.2e}")
            self._print_iteration(i + 1, omega, omega_prev, self.grad_norm)
            if self.num_print_cycles and (i + 1) % self.num_print_cycles == 0:
                print("  centres and spreads at iteration {}".format(i + 1))
                self.show_spreads()
            # wannier90's test (wann_main, internal_test_convergence), for conv_window > 1
            changes.append(omega - omega_prev)
            window = self.win.conv_window
            if window > 1 and len(changes) >= window and all(abs(d) <= self.win.conv_tol for d in changes[-window:]):
                self._min_status = "converged"
                print("  converged after {} iterations: the change of Omega < {:.1e} Ang^2 over {} iterations".format(
                    n_done, self.win.conv_tol, window))
                break
        self.time.stop_clock("wannierization")
        if self._min_status == "not converged" and self.win.num_iter > 0:
            self.log.warning("the spread did not converge in num_iter = %d iterations "
                             "(gradient %.2e, threshold %.1e Ang^2)",
                             self.win.num_iter, self.grad_norm, self.grad_thr)
        print("! Final:    omega_tot = {:15.8f}    time: {:12.6f}".format(omega, self.time.get_time()))

    def _print_iteration(self, i, omega, omega_prev, grad_norm):
        """One row of the minimization table; the spread decomposed goes to prefix.json."""
        omega_i, omega_d, omega_od = self.calc_omega_detail(self.mmn)
        self._history.append((i, omega, omega_i, omega_d, omega_od, grad_norm))
        print("  {:4d}  {:17.10f}  {:>10s}  {:>10s}  {:9.2f}".format(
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
                # -P: the energies only bound the windows, which projectability decides
                outer += ", projectability >= dis_proj_min" + (
                    ", or " + frozen if frozen is not None else "")
                frozen = ("inside the outer window, projectability >= dis_proj_max"
                          + (" or " + frozen if frozen is not None else ""))
            rows += [("disentanglement", "projectability (-P)" if self.projectability_disentangle else "energy windows"),
                     ("outer window", outer)]
            # without dis_froz_max there is no frozen window
            if frozen is not None:
                rows.append(("frozen window", frozen))
            rows += [("dis_num_iter", self.win.dis_num_iter),
                     ("dis convergence", "|delta| < {:.1e} over {} iterations".format(
                         self.win.dis_conv_tol, self.win.dis_conv_window))]
        else:
            rows.append(("disentanglement", "none"))
        rows += [("minimizer", self.minimizer),
                 ("num_iter", self.win.num_iter),
                 ("convergence", "gradient < {:.1e} Ang^2".format(self.grad_thr)
                  + (", or the change of Omega < {:.1e} Ang^2 over {} iterations".format(
                      self.win.conv_tol, self.win.conv_window) if self.win.conv_window > 1 else "")),
                 ("output", os.path.join(self.output_dir, ""))]
        if self.kd.size > 1:
            rows.append(("MPI ranks", self.kd.size))
        for key, value in rows:
            print("  {:<17s} {}".format(key, value))
        # every keyword read from the win file, with the value used, and those not read
        print("  {} (as given, or the default used):".format(os.path.basename(self.win.file_win)))
        for key, value, given in self.win.settings():
            print("    {:<20s} {}{}".format(key, value, "" if given else "  (default)"))
        not_read = self.win.not_read()
        note = ""
        if "write_hr" in not_read or "write_tb" in not_read:
            note = " (hr.dat and tb.dat are written always)"
        print("  not read from {} (for wannier90.x or postw90.x, or misspelt): {}{}".format(
            os.path.basename(self.win.file_win), ", ".join(not_read) if not_read else "none", note))

    def post_process(self):
        _section("Wannier functions")
        if self.disentangle:
            self.Umat = np.einsum("kmn,knp->kmp", self.Umat_opt, self.Umat, optimize=True)

        if self.lsite_sym:
            Umat_irk = self.kd.allgather(self.Umat)[self.sym.iks2ik[:]]
            self.log.info("symmetrization of the final U")
            Umat_irk = self.amn.symmetrize_Gk(Umat_irk)
            self.Umat = self.kd.local(self.amn.symmetrize_expand(Umat_irk))
            # Group averaging leaves U off the unitary manifold; H(k) is built
            # as U^dagger diag(eps) U, so the deviation propagates straight
            # into hr.dat / tb.dat and shows up as broken point-group symmetry.
            # The projection acts on each k-point alone, so the local block will do
            self.Umat = self.amn.nearest_unitary(self.Umat)

        self.mmn = self.update_Mmn_by_Umat(self.mmn0, self.Umat)
        # the centres and spreads of the U(k) written out, after -S symmetrization
        self.calc_omega(self.mmn)
        self.show_spreads()
        self.omega_parts = self.calc_omega_detail(self.mmn)
        print()
        for name, value in zip(("Omega_I", "Omega_D", "Omega_OD", "Omega"),
                               self.omega_parts + (sum(self.omega_parts),)):
            print("  {:<9s} {:15.10f} Ang^2".format(name, value))
        _section("Output")
        self.write_hr()
        self.write_tb()
        self.write_wsvec()
        if self.win.bands_plot:
            self.write_bands()
        if self.win.write_u_matrices:
            self.write_u_matrices()
        self.write_chk()
        if self.win.write_xyz:
            self.write_xyz()
        if self.write_hr_irr:
            # last, so that the other files are written when H(R) is not symmetric
            self.write_hr_irr_file()
        self.write_json()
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
        the step that led to the iteration (null for iteration 0); "status" is
        "converged", "stalled", "not converged" or "not run" (num_iter = 0). In the
        disentanglement history, "delta" is the quantity the iteration stops on, not
        the change from the previous iteration; "converged" is null for
        dis_num_iter = 0. "files" lists the files written by the calculation; the
        log of the command line, prefix.log, is not among them.
        """
        if not self.kd.is_root:
            return
        try:
            version = importlib.metadata.version("symwannier")
        except importlib.metadata.PackageNotFoundError:
            version = "unknown"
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
            "minimizer": self.minimizer,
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
            # once each, also when write_json is called again
            "files": list(dict.fromkeys(os.path.basename(f) for f in self._written + [self.file_json])),
        }
        with self._open_output(self.file_json) as fp:
            json.dump(data, fp, indent=1)
            fp.write("\n")

    def _validate_inputs(self):
        """Validate basic consistency of loaded inputs to fail fast with clear errors."""
        self.log.debug(f"Validating inputs: num_wann={self.num_wann}, num_bands={self.num_bands}, nk={self.nnkp.nk}, nb={self.nnkp.nb}")
        if self.num_wann > self.num_bands:
            raise ValueError("num_wann ({}) must not exceed num_bands ({})".format(self.num_wann, self.num_bands))

        if self.mmn0.shape[0] != self.kd.nk_loc or self.mmn0.shape[1] != self.nnkp.nb:
            raise ValueError("mmn shape {} inconsistent with nk={} or nb={}".format(self.mmn0.shape, self.kd.nk_loc, self.nnkp.nb))

        if getattr(self.amn, "nk", None) and self.amn.nk != self.nnkp.nk:
            raise ValueError("amn nk={} inconsistent with nnkp nk={}".format(self.amn.nk, self.nnkp.nk))

        if getattr(self.eig, "nk", None) and self.eig.nk != self.nnkp.nk:
            raise ValueError("eig nk={} inconsistent with nnkp nk={}".format(self.eig.nk, self.nnkp.nk))

    def show_spreads(self):
        """Print the Wannier centres (Cartesian, Ang) and spreads (Ang^2)."""
        print("  {:>4s}  {:>10s}  {:>10s}  {:>10s}  {:>15s}".format("WF", "x [Ang]", "y [Ang]", "z [Ang]", "spread [Ang^2]"))
        for nw in range(self.num_wann):
            r = np.round(self.r[nw].real, 6) + 0.0   # no "-0.000000"
            print("  {:4d}  {:10.6f}  {:10.6f}  {:10.6f}  {:15.8f}".format(nw + 1, r[0], r[1], r[2], self.spreads[nw].real))
        r = np.round(np.sum(self.r.real, axis=0), 6) + 0.0
        print("  {:>4s}  {:10.6f}  {:10.6f}  {:10.6f}  {:15.8f}".format("sum", r[0], r[1], r[2], np.sum(self.spreads.real)))

    def update_Mmn_by_Umat(self, mmn, Umat):
        """Transform overlap matrix Mmn by unitary rotation.
        
        Computes Mmn = U^k Mmn^(0) U^(k+b) following R1_Eq.(61).
        Uses either global pre-compute (fast, memory-heavy) or batched k-loop (balanced).
        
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
        # U^k(dagger)[k,1,m,l] Mmn[k,b,l,p] U^(k+b)[k,b,p,n]; batched matmul uses BLAS.
        # Both are this rank's block of k-points, and U^(k+b) is fetched from
        # whichever rank holds k+b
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
            self.mmn1 = self.update_Mmn_by_Umat(self.mmn0, self.Umat_opt)
            self.mmn = self.update_Mmn_by_Umat(self.mmn1, self.Umat)

        else:  # without disentangle
            self.log.debug("init Umatrix and Mmn")
            if hasattr(self, "amn"):
                self.Umat = self.kd.local(self.amn.Umat())
                self.mmn1 = self.mmn0
                self.mmn = self.update_Mmn_by_Umat(self.mmn1, self.Umat)

            else:
                self.Umat = np.zeros([self.kd.nk_loc, self.num_bands, self.num_bands], dtype=complex)
                for n in range(self.num_bands):
                    self.Umat[:,n,n] = 1
                self.mmn1 = self.mmn0
                self.mmn = self.mmn1

    def _setup_guide_centres(self):
        """Pick the centres the branch of Im ln M_nn is taken closest to.

        The Wannier center is -1/N sum_kb w_b b Im ln M_nn, and Im ln is multivalued.
        Taking the principal branch is only safe while |b.r| stays below pi, i.e. while
        the center is within about half the supercell of the origin; past that the
        branch wraps, the centers land in the wrong cell and the minimization fails.
        wannier90 avoids it with guiding_centres, which fits guide centers to the data
        every num_guide_cycles iterations. Here the projection centers are already
        known - the symmetry expansion needs them - so they serve as the guide
        directly, and the safe window moves from the origin to them.

        This is on unless the win file says guiding_centres = .false., which restores
        the principal branch. That default is deliberately not wannier90's, whose own
        default is .false.: with the guide the results of the bundled systems move by
        at most 2e-14, while without it a projection written at a periodic image far
        from the origin silently fails to localize.
        """
        self.guide_centres = None
        if getattr(self.win, "guiding_centres", None) is False:
            self.log.info("guiding centres: off (guiding_centres = .false.)")
            return
        centers = getattr(self.amn, "projection_centers", None)
        if centers is None:
            self.log.info("guiding centres: off (no projection centers)")
            return
        self.guide_centres = np.array(centers) @ self.nnkp.a      # crystal -> cartesian
        self.log.info("guiding centres: on, at the projection centers")

    def _imln_mnn(self, mnn):
        """Im ln M_nn, on the branch closest to the guide centres."""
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

        # Reuse cached values if available (set by calc_omega)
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
        # Reuse cached values if available (set by calc_omega)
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
        """Validate that diagonal overlaps are nonzero before logarithm.
        
        Parameters
        ----------
        mnn : ndarray
            Diagonal overlap elements M^(k,b)_nn.
        context : str
            Caller name for error messages.
        
        Raises
        ------
        ValueError
            If any element of mnn is exactly zero.
        """
        self.log.debug(f"_assert_nonzero_mnn: checking {context}, mnn.shape={mnn.shape}")
        if np.any(mnn == 0):
            count = np.count_nonzero(mnn == 0)
            self.log.error(f"{context}: mnn contains {count} zero elements")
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
        # Batched eigendecomposition for all k-points
        e, v = np.linalg.eigh(1j*dw)
        # Vectorized matrix multiplication: V @ diag(exp(-i*lambda)) @ V^H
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
        """The direction kept to symmetric rotations for symmetry-adapted Wannier
        functions (-S); unchanged otherwise, -s included, where symmetry serves
        only to build the inputs."""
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
        slope at a = 0 is -<dw, d>. Two minimizers, chosen by self.minimizer:

        "cg"     conjugate gradients, as wannier90 does them (Fletcher-Reeves,
                 restarted every num_cg_steps), with wannier90's line search: Omega
                 at a trial step, then the minimum of the parabola through Omega(0),
                 its slope and that value; the trial step is the last step taken.
                 The default.
        "sd"     steepest descent along dw with the same line search; slow where
                 the spread is badly conditioned.
        "lbfgs"  L-BFGS, with the tangent vectors kept in the local frame of each
                 Umat(k) as wannier90 keeps its conjugate-gradient directions. It
                 needs far fewer iterations, and goes on to lower minima.

        For symmetry-adapted Wannier functions (-S), the gradient and the
        direction are projected onto the directions that keep the rotations
        symmetric. The spread can have a symmetric stationary point that is not a
        minimum - the atom-centred s, p, d orbitals of Fe are one - and a
        minimizer that follows round-off out of it ends in symmetry-broken
        orbitals, differently for every summation order. The projection keeps the
        minimization on the symmetric solutions. With -s the minimization is
        unconstrained, as in wannier90, and may leave such a point.

        Convergence is decided here, before the step: when the gradient, root mean
        square over the k-points of dOmega/dW(k), is below grad_thr, nothing moves
        and self._converged is set; when no step along the direction lowers Omega,
        self._stalled is.

        Returns the new Omega; Umat, mmn and the centres and spreads are updated.
        """
        g = -self._symmetrize_tangent(dw)
        # converged before stepping: the rms gradient per k-point, which unlike the
        # norm of the whole array does not grow with the mesh (dw carries 1/N)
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
        # the caches calc_dw and calc_omega_detail read must belong to the accepted point
        omega_new = self.calc_omega(self.mmn)
        self._lbfgs_last = (a * d, g)
        return omega_new

    def dis_window(self):
        """Define energy windows for disentanglement."""
        # array with self.nband size. Without dis_froz_max there is no frozen
        # window, as in wannier90 (its +100000 placeholder would freeze every band)
        # the bounds belong to the windows, as in wannier90 (and dis_window_projectability)
        self.index_win = (self.eig.eig >= self.win.dis_win_min) & (self.eig.eig <= self.win.dis_win_max)
        if self.win.has_dis_froz_window:
            # frozen bands are taken from the outer window only, as in wannier90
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

        The projectability of each Bloch state is p_mk = sum_n |<psi_mk|g_n>|^2.
        Inside the outer energy window, the states with p at or above dis_proj_max are
        frozen, with those of the frozen energy window, and the others with p below
        dis_proj_min are left out, as wannier90's dis_windows_proj does.

        The thresholds are the arguments, or dis_proj_min and dis_proj_max of the win
        file (both or neither, as in wannier90), or else, with dis_proj_auto (on by
        default), the lowest and highest of the multi-Otsu thresholds of the
        projectabilities of all bands and k-points, as wannier90's develop (after
        4.0.1) determines them (_otsu_thresholds).
        """
        if not self.projectability_orthonormal:
            raise ValueError(
                "projectability disentanglement needs orthonormal projections, and "
                "p_mk = sum_n |<psi_mk|g_n>|^2 reaches {:.3f} here. Use the atom_proj "
                "interface of pw2wannier90, which orthonormalizes the projectors, or "
                "the energy windows instead.".format(np.max(self.projectability)))

        self.log.info("projectability windows (-P)")
        win = self.win
        for name, value in (("dis_proj_min", dis_proj_min), ("dis_proj_max", dis_proj_max)):
            if value is not None and not 0 <= value <= 1:
                raise ValueError("{} = {:g} is not in [0, 1]".format(name, value))
        given_min = getattr(win, "dis_proj_min", None)
        given_max = getattr(win, "dis_proj_max", None)
        # as wannier90 (readwrite.F90): the win file gives both thresholds or neither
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
            if not getattr(win, "dis_proj_auto", True):
                raise ValueError("-P with dis_proj_auto = .false. needs dis_proj_min and dis_proj_max")
            classes = getattr(win, "dis_proj_auto_num_classes", 5)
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

        # Match Wannier90 dis_windows_proj: the outer energy window is always
        # applied, while the frozen subspace is the union of the energy-frozen
        # states and states above dis_proj_max. Energy-frozen states are kept
        # even if their projectability is below dis_proj_min.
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

    def dis_project(self):
        """Calculate self.Umat_opt and update mmn0 from amn file."""
        self.log.debug("dis_project: starting projection")
        assert hasattr(self, "amn"), "file_amn is not specified"
        # the checks of wannier90's dis_windows, at this rank's k-points; without
        # them the projection below stops on an opaque shape or LAPACK error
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
        for kl in range(self.kd.nk_loc):
            k = self.kd.k0 + kl   # index_win, index_froz and ndimfroz cover the whole mesh
            # cqpq = Q_inner P_G Q_inner in R2_Eq.(27)
            Umatk = self.Umat_opt[kl,self.index_win[k,:],:]
            lnfroz = (~self.index_froz[ k, self.index_win[k,:] ]).astype(int)
            cqpq = np.einsum("m,ml,nl,n->mn", lnfroz, Umatk, np.conj(Umatk), lnfroz, optimize=True)
            # check hermiticity
            #assert np.sum(np.abs(cqpq - np.transpose(np.conj(cqpq)))) < 1e-5  # check hermiticity

            e, v = scipy.linalg.eigh(-cqpq)  # "-" sign for descending order
            self.Umat_opt[kl,:,:] = 0
            self.Umat_opt[kl, self.index_froz[k,:], :self.ndimfroz[k]] = np.identity(self.ndimfroz[k])
            self.Umat_opt[kl, self.index_win[k,:], self.ndimfroz[k]:self.num_wann] = v[:, :self.num_wann - self.ndimfroz[k]]

            # check unitary
            #assert np.allclose( np.matmul(np.transpose(np.conj(self.Umat_opt[:,:,k])), self.Umat_opt[:,:,k]), np.eye(self.num_wann) )

        self.update_mmn0U()

    def update_mmn0U(self):
        """
        update mmn0U = mmn0[num_bands, num_win] x Umat_opt[num_win, num_wann]
        """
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
        nk_loc = self.kd.nk_loc
        zmat_froz = np.zeros([nk_loc, self.num_bands, self.num_bands], dtype=complex)
        zmat_nfroz = np.zeros([nk_loc, self.num_bands, self.num_bands], dtype=complex)
        # zmat[k,m,n] = sum_{b,l} wb[b] mu[k,b,m,l] conj(mu[k,b,n,l]); contract over (b,l) with batched matmul
        mu = self.mmn0U.transpose(0, 2, 1, 3).reshape(nk_loc, self.num_bands, -1)
        mu_wb = (self.mmn0U * self.wb[None, :, None, None]).transpose(0, 2, 1, 3).reshape(nk_loc, self.num_bands, -1)
        zmat = np.matmul(mu_wb, np.conj(mu).swapaxes(1, 2))
        for kl in range(nk_loc):
            k = self.kd.k0 + kl
            zmat_froz[kl,:self.ndimfroz[k],:self.ndimfroz[k]] = zmat[kl, self.index_froz[k,:], :][:, self.index_froz[k,:]]
            zmat_nfroz[kl,:self.len_nfroz[k],:self.len_nfroz[k]] = zmat[kl, self.index_nfroz[k,:], :][:, self.index_nfroz[k,:]]

        return zmat_froz, zmat_nfroz

    def calc_womegaI(self):
        mmn = np.matmul(np.conj(self.Umat_opt).swapaxes(1, 2)[:, None, :, :], self.mmn0U)
        return self.num_wann * np.sum(self.wb) - self.kd.sum(np.einsum("b,kbmn,kbmn->", self.wb, mmn, np.conj(mmn), optimize=True)).real/self.nk

    def dis_extract(self):
        print()
        # delta = Omega_I estimated with the previous Z matrix over Omega_I, minus 1:
        # the quantity the iteration stops on, not the change from the row above. As
        # in wannier90, it has converged when |delta| < dis_conv_tol for the last
        # dis_conv_window iterations (at once for dis_conv_window = 0)
        print("  {:>4s}  {:>17s}  {:>11s}  {:>9s}".format("iter", "Omega_I [Ang^2]", "delta", "time [s]"))
        converged = False
        for i in range(self.win.dis_num_iter):
            zmat_froz, zmat_nfroz = self.init_zmatrix()
            if not i == 0:
                # update zmatrix
                zmat_nfroz = self.win.dis_mix_ratio * zmat_nfroz + (1-self.win.dis_mix_ratio) * zmat_nfroz_old

            # zmat_froz is zero outside the frozen block, so the full trace equals the block trace
            wkomegaI1 = self.num_wann * np.sum(self.wb) - np.trace(zmat_froz, axis1=1, axis2=2).real

            for kl in range(self.kd.nk_loc):
                k = self.kd.k0 + kl
                # Here, we consider -Z because we need eigvals of Z in descending order
                e, v = scipy.linalg.eigh(-zmat_nfroz[kl, :self.len_nfroz[k], :self.len_nfroz[k]])
                e = -e
                wkomegaI1[kl] -= np.sum( e[:(self.num_wann-self.ndimfroz[k])] )

                self.Umat_opt[kl, self.index_win[k,:], self.ndimfroz[k]:self.num_wann] = 0
                self.Umat_opt[kl, self.index_nfroz[k,:], self.ndimfroz[k]:self.num_wann] = v[:,:self.num_wann-self.ndimfroz[k]]

                # check unitary
                #assert np.allclose( np.matmul(np.transpose(np.conj(self.Umat_opt[:,:,k])), self.Umat_opt[:,:,k]), np.eye(self.num_wann) )
            self.update_mmn0U()
            
            womegaI1 = self.kd.sum(np.sum(wkomegaI1))/self.nk

            womegaI = self.calc_womegaI()

            delta = womegaI1/womegaI - 1
            self._dis_history.append((i + 1, womegaI, delta))
            print("  {:4d}  {:17.10f}  {:11.2e}  {:9.2f}".format(i + 1, womegaI, delta, self.time.get_time()))
            recent = self._dis_history[len(self._dis_history) - self.win.dis_conv_window:]
            if (len(self._dis_history) >= self.win.dis_conv_window
                    and all(abs(d) < self.win.dis_conv_tol for _, _, d in recent)):
                converged = True
                break

            zmat_nfroz_old = zmat_nfroz
        # None (not run) when dis_num_iter = 0
        self._dis_converged = converged if self.win.dis_num_iter > 0 else None
        if self.win.dis_num_iter > 0:
            if converged:
                print("  converged after {} iterations: |delta| < {:.1e} over {} iterations, "
                      "Omega_I = {:.10f} Ang^2".format(i + 1, self.win.dis_conv_tol,
                                                       self.win.dis_conv_window, womegaI))
            else:
                self.log.warning("the disentanglement did not converge in dis_num_iter = %d "
                                 "iterations (last delta %.2e)",
                                 self.win.dis_num_iter, womegaI1/womegaI - 1)

    def calc_irvec(self):
        """The lattice vectors R in the Wigner-Seitz supercell and their degeneracies,
        as wannier90's hamiltonian_wigner_seitz finds them. With d(n) the squared
        length of n in the lattice metric, R = n is kept when d(n) is within
        ws_distance_tol**2 of the smallest d(n - i*mp_grid), |i_a| <= ws_search_size_a + 1,
        and ndegen counts the shifts that are. Found once for hr.dat, tb.dat and
        the bands, again only when the lattice or these keywords change."""
        # the lattice of the win file, as wannier90 has it; prefix.nnkp has 7
        # decimals only
        a = self.win.unit_cell_cart if self.win.unit_cell_cart is not None else np.asarray(self.nnkp.a, dtype=float)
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
        """First line of the output files, exactly as wannier90 writes it.

        Nothing is added to it: TRIQS reads hr.dat and tb.dat by skipping the five
        words of this line, and TRIQS DFTTools takes any line of u.mat with two
        dots for a matrix element. Which program wrote the files is told by the
        directory they are in.
        """
        return " written {}\n".format(datetime.datetime.now().strftime('on %d%b%Y at %H:%M:%S'))

    def write_hr(self):
        self.calc_irvec()
        ham_r, _ = self.calc_ham_r()
        if not self.kd.is_root:
            return

        with self._open_output(self.file_hr_dat) as fp:
            write_hr_file(fp, self._header(), ham_r, self.irvec, self.ndegen, self.prec)

    def write_hr_irr_file(self):
        """prefix_hr_irr.h5 (docs/hr_irr_format.md): H(R) by one block of
        each orbit of the site symmetry, from which symwannier expand-hr writes
        prefix_hr.dat. Not written, with an error, when the blocks do not give back
        H(R) to hr_irr.TOL eV."""
        from symwannier import hr_irr
        self.calc_irvec()
        ham_r, _ = self.calc_ham_r()
        if not self.kd.is_root:
            return
        Rmat, Rshift, pos = self.amn.projection_sym_mat()
        symm = hr_irr.SiteSymmetry.from_projections(self.sym, Rmat, Rshift, pos)
        mp_grid = self.win.mp_grid
        a = self.win.unit_cell_cart if self.win.unit_cell_cart is not None else np.asarray(self.nnkp.a, dtype=float)
        ham = hr_irr.on_mesh(ham_r, self.irvec, mp_grid)
        try:
            version = importlib.metadata.version("symwannier")
        except importlib.metadata.PackageNotFoundError:
            version = "unknown"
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
                "{} Here every band below {:.4f} eV is reproduced at every k-point (see the "
                "warnings above): set dis_win_max below that in the win file, or compute "
                "more bands (num_bands).".format(err, ceiling)) from None
        self._written.append(self.file_hr_irr)
        stored = sum(len(symm.orbitals[a_]) * len(symm.orbitals[b_]) for a_, b_, _ in reps)
        print("  {}: {} blocks of {} sites, {} of the {} H_ij(R mod mp_grid); "
              "H(R) from them differs by at most {:.1e} eV".format(
                  os.path.basename(self.file_hr_irr), len(reps), symm.nsite, stored,
                  int(np.prod(mp_grid)) * self.num_wann**2, dev))

    def calc_ws_shifts(self):
        """The shifts T of use_ws_distance for the R-vectors of calc_irvec and the
        Wannier centres (see _ws_shifts): ndeg[R, i, j] and the shifts T in that order. Found
        once, again only when the R-vectors, the centres or the keywords change."""
        self.calc_irvec()
        win = self.win
        a = win.unit_cell_cart if win.unit_cell_cart is not None else np.asarray(self.nnkp.a, dtype=float)
        centres = np.asarray(self.r.real, dtype=float)
        key = (self.irvec.tobytes(), centres.tobytes(), np.asarray(a, dtype=float).tobytes(),
               tuple(win.mp_grid), tuple(win.ws_search_size), win.ws_distance_tol)
        if getattr(self, "_ws_key", None) != key:
            self._ws = _ws_shifts(self.irvec, centres, a, win.mp_grid, win.ws_search_size,
                                  win.ws_distance_tol)
            self._ws_key = key
        return self._ws

    def write_wsvec(self):
        """prefix_wsvec.dat, as wannier90's ws_write_vec writes it with hr.dat: for each
        R of hr.dat and each pair i, j, the number of shifts T and the shifts (in
        lattice vectors), so that hr.dat can be interpolated as with use_ws_distance.
        With use_ws_distance = .false., one shift 0 everywhere."""
        if not self.kd.is_root:
            return
        self.calc_irvec()
        use_ws = self.win.use_ws_distance
        if use_ws:
            ndeg, shifts = self.calc_ws_shifts()
        date = datetime.datetime.now().strftime("%d%b%Y at %H:%M:%S")
        pos = 0
        with self._open_output(self.file_wsvec) as fp:
            # wannier90's time is 9 characters, the last a blank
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
        """Bands interpolated along kpoint_path, written as wannier90's bands_plot does
        (plot_interpolate_bands, gnuplot format): prefix_band.dat, prefix_band.kpt,
        prefix_band.labelinfo.dat and prefix_band.gnu.

        H(k) is the Fourier sum of hr.dat, over its R-vectors with their degeneracies;
        with use_ws_distance (the default, as in wannier90), H_ij(R) is put at the
        R + T nearest to tau_j - tau_i (see _ws_shifts). Collective under MPI.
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

        # the distances along the path from the lattice of the win file, as wannier90
        # has it (prefix.nnkp's has 7 decimals)
        a = win.unit_cell_cart if win.unit_cell_cart is not None else np.asarray(self.nnkp.a, dtype=float)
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
        # the plot script, as plot_interpolate_gnuplot writes it
        emin, emax = eig.min() - 1, eig.max() + 1
        ends = np.cumsum(path["length"])
        glabel = path["glabel"]
        with self._open_output(self.file_band + ".gnu") as fp:
            fp.write("set style data dots\nset nokey\n")
            fp.write("set xrange [0:{:8.5f}]\n".format(xval[-1]))
            fp.write("set yrange [{:9.5f} :{:9.5f}]\n".format(emin, emax))
            for x in ends[:-1]:
                fp.write("set arrow from {:8.5f},{:10.5f} to {:8.5f},{:10.5f} nohead\n".format(x, emin, x, emax))
            tics = ['"{}" {:8.5f}'.format(g, x) for g, x in zip(glabel, np.concatenate([[0.0], ends]))]
            fp.write("set xtics (" + ",".join(tics) + ")\n")
            fp.write(' plot "{}.dat"\n'.format(os.path.basename(self.file_band)))
        if win.use_ws_distance:
            how = "with the shifts of wsvec.dat (use_ws_distance = .true.)"
        else:
            how = "over its R-vectors as they are (use_ws_distance = .false.)"
        self.log.info("bands along kpoint_path: %d k-points, interpolated from hr.dat %s",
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
        """Write prefix_centres.xyz as wannier90's write_xyz = .true. does.

        The Wannier centres, labelled X and moved into the home cell with
        translate_home_cell = .true., then the atoms of the win file, all in
        Cartesian Angstrom. As in wannier90 3.1 (param_get_atoms), the atoms are
        grouped by their label, case ignored, in the order the labels first
        appear, and written with the element symbol: the first two characters of
        the label, the first capitalized and the second dropped unless it is a
        letter (fe1 -> Fe, C_a -> C, si -> Si).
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
            # wannier90 writes " Wannier centres, written by Wannier90 on<date> at <time>"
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
        """A Cartesian vector moved into the home cell, as wannier90's
        utility_translate_home does: a negative fractional coordinate is raised
        by ceiling(|f|), one above 1 lowered by int(f), and 0 and 1 are kept."""
        f = np.linalg.solve(self.nnkp.a.T, r)
        for i in range(3):
            if f[i] < 0:
                f[i] += np.ceil(abs(f[i]))
            if f[i] > 1:
                f[i] -= int(f[i])
        return f @ self.nnkp.a

    def write_u_matrices(self):
        """Write prefix_u.mat and, with disentanglement, prefix_u_dis.mat.

        The format is that of wannier90's write_u_matrices = .true. (plot_u_matrices):
        U(k) is num_wann x num_wann, and U_dis(k) has num_bands rows of which the
        first ndimwin(k) are the bands inside the outer window, lowest first, and the
        rest are zero, as wannier90 stores u_matrix_opt. Their product, with the rows
        of U_dis put back on their bands, is the final self.Umat that hr.dat and
        tb.dat are built from.

        post_process has merged the two factors, so they are taken apart again, in
        the gauge wannier90 leaves U_dis in at the end of dis_extract (its general
        branch; wannier90's gamma_only branch, which symWannier does not have,
        differs with site symmetry):
        - without -S, U_dis(k) are the eigenvectors of the Hamiltonian in the
          disentangled subspace, lowest first, and U = U_dis^dagger Umat;
        - with -S, as in wannier90's symmetry-adapted mode, U_dis is not rotated to
          the eigenvectors, since U_dis(gk) has to stay related to U_dis(k). It is
          kept as the disentangled subspace: U = nearest unitary to U_opt^dagger Umat
          (Umat has been symmetrized after the minimization) and U_dis = Umat U^dagger.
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
            # the compact rows hold only the bands in the window; weight on any other
            # band would be lost. The disentanglement puts none there, and the -S
            # symmetrization none as long as the window does not cut a multiplet
            outside = max((np.max(np.abs(u_dis[ik, ~self.index_win[ik], :])) for ik in range(self.nk)
                           if not np.all(self.index_win[ik])), default=0.0)
            if outside > 1e-8:
                self.log.warning("U has weight %.3e on bands outside the outer window, which "
                                 "u_matrix_opt (prefix_u_dis.mat, prefix.chk) cannot hold; "
                                 "the files miss it", outside)
            compact = np.zeros_like(u_dis)
            for ik in range(self.nk):
                compact[ik, :self.ndimwin[ik], :] = u_dis[ik, self.index_win[ik], :]
            u_dis = compact
        return u, u_dis

    def _chk_b_order(self):
        """For each k-point, the index in nnkp.bvec of wannier90's nn-th neighbour.

        symWannier keeps the b-vectors in one order at every k-point (nnkp.bvec, taken
        from the first k-point); wannier90 keeps them in the order of the nnkp file,
        which changes from one k-point to the next.
        """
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
        """Write prefix.chk, the checkpoint file of wannier90 (3.x), for postw90.x,
        wannier90.x restart = plot or wannierise, WannierBerri and the like.

        Fortran unformatted sequential, as gfortran writes it (a 4-byte length before
        and after each record, native byte order), with the records of wannier90's
        param_write_chkpt at checkpoint "postwann": lattices in Angstrom, the k-points
        in crystal coordinates, u_matrix_opt (compact, see _u_matrices) and
        u_matrix, whose product is the final U of hr.dat, M_mn(k,b) in that gauge
        with the b-vectors in the order of prefix.nnkp, and the centres and spreads.
        U_dis is in the gauge of its eigenvectors also with -S (unlike
        prefix_u_dis.mat): wannier90.x builds H(k) on that assumption unless it runs
        with site_symmetry, and the product U_dis U, which postw90.x uses, is the
        same in either gauge.
        Arrays go out in Fortran order. A record over 2 GiB, which gfortran would
        split into subrecords, is not written: the file is left out with a warning.
        Collective under MPI; rank 0 writes, M is passed to it one rank at a time.
        """
        nw, nb, nk = self.num_wann, self.num_bands, self.nk
        size_m = nk * self.nnkp.nb * nw * nw * 16
        size_opt = nk * nb * nw * 16
        if max(size_m, size_opt) > _MAX_RECORD:
            if self.kd.is_root:
                self.log.warning("%s is not written: a record of it would be %.1f GiB, over "
                                 "the 2 GiB a Fortran record holds without subrecords",
                                 os.path.basename(self.file_chk), max(size_m, size_opt) / 2**30)
            return
        # on every rank and before the file is opened, so that an error stops them all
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
            # real_lattice(i,j) is component j of vector i, as the rows of nnkp.a. The
            # reciprocal lattice is made from it, as wannier90 does, rather than read
            # from prefix.nnkp, whose 7 decimals leave the two reciprocal to only 1e-8;
            # WannierBerri asks for 1e-14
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
                    # -P can leave bands out of the middle of the window; wannier90 and
                    # postw90 follow lwindow, WannierBerri's reader asks for one block
                    self.log.info("%s: the outer window is not one block of bands at %d "
                                  "k-points (-P); WannierBerri does not read such a file",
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
                                   "distance (wannier90 stops here too)".format(_WS_NDEGENX))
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
    dis_otsu_thresholds (disentangle.F90, develop after 4.0.1) computes them.

    The values are clipped to [0, 1] and put in nbins equal bins over [0, 1]; the cuts
    between the classes maximize the between-class variance sum_c S_c^2 / N_c (S_c the
    sum of the bin indices, N_c the count of class c), the first maximum in ascending
    order of the cuts winning, as wannier90's exhaustive search has it, and each
    threshold is the centre of the last bin below its cut. At most as many classes as
    populated bins are made. Returns (thresholds, classes used), or (None, 0) when
    fewer than 3 bins are populated.

    The search is not exhaustive here: the best value is found by dynamic programming,
    summing the classes from the lowest up as wannier90 does (float addition is
    monotonic, so the maximum is the same number), and the cuts by a search in
    ascending order that skips the branches that cannot reach it.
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
    """One value under the heading its caller logs, as amn.log_value lines them up."""
    log.info("  %-31s = %s (%s)", name, value, note)


def _section(title):
    """Print the title of a section of the run's report."""
    print("\n== {} ==".format(title))


# the longest Fortran record gfortran writes without splitting it into subrecords
_MAX_RECORD = 2**31 - 1

# Win's defaults for the lower and upper bound of a window the win file does not set
_NO_LOWER, _NO_UPPER = -100000, 100000


def _bounds(lo, hi):
    """A window for prefix.json: None for a bound left at Win's default, which means no bound."""
    return [None if lo == _NO_LOWER else float(lo), None if hi == _NO_UPPER else float(hi)]


def _window(lo, hi):
    """An energy window for the parameter table."""
    lo, hi = _bounds(lo, hi)
    return "{} to {} eV".format("-inf" if lo is None else "{:.4f}".format(lo),
                                "+inf" if hi is None else "{:.4f}".format(hi))


class _LevelFormatter(logging.Formatter):
    """The message alone, with "WARNING: " or "ERROR: " in front of those."""
    def format(self, record):
        text = super().format(record)
        if record.levelno >= logging.WARNING:
            text = "{}: {}".format(record.levelname, text)
        return text


class _ConsoleHandler(logging.StreamHandler):
    """The messages of a run on the console. INFO goes to stdout, where the report
    is printed, so that the two keep their order also when stdout is a file (and so
    is buffered); WARNING and ERROR go to stderr, after what stdout holds. The
    stream is looked up at each message: main() puts a tee to the log file in
    sys.stdout, and the console takes the stream behind it, as the log file has
    a handler of its own."""
    def __init__(self):
        super().__init__(sys.stdout)
        self.setFormatter(_LevelFormatter("%(message)s"))

    def emit(self, record):
        out = sys.stdout
        if isinstance(out, _Tee):
            out = out.stream
        if record.levelno >= logging.WARNING:
            out.flush()
            out = sys.stderr
        self.stream = out
        super().emit(record)


def _console_handler():
    return _ConsoleHandler()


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
        help="Generate Wannier functions in the conventional manner using prefix.isym, prefix.immn, prefix.iamn, and prefix.ieig"
    )

    parser.add_argument(
        "-S", "--site-symmetry",
        action="store_true",
        help="Generate symmetry-adapted Wannier functions using prefix.isym, prefix.immn, prefix.iamn, and prefix.ieig"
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

    parser.add_argument(
        "--optimize-memory",
        action="store_true",
        dest="optimize_memory_usage",
        help="Prioritize memory efficiency over speed (default: optimize for speed)"
    )

    def _str2bool(s):
        return str(s).lower() in ("1", "true", "yes", "on", "t")

    parser.add_argument(
        "--snap-kp",
        type=_str2bool, default=True, metavar="BOOL",
        help="Snap .nnkp k-points to the exact i/mp_grid rationals of the "
             "Monkhorst-Pack grid (default: True). Keep the finite-digit "
             "values with: --snap-kp false"
    )

    parser.add_argument(
        "-P", "--projectability-disentangle",
        action="store_true",
        help="Use AMN projectability to define disentanglement windows instead of energy windows"
    )

    parser.add_argument(
        "--minimizer",
        choices=["cg", "sd", "lbfgs"], default="cg",
        help="Spread minimization: conjugate gradients with a parabolic line "
             "search, as wannier90 (default), steepest descent with the same line "
             "search, or L-BFGS, which needs the fewest iterations and can reach "
             "lower minima than wannier90 does"
    )

    parser.add_argument(
        "-o", "--output-dir",
        default=None, metavar="DIR",
        help="Directory for prefix_hr.dat, prefix_tb.dat, prefix_u.mat and "
             "prefix_u_dis.mat, the names wannier90.x uses (default: symwan, or "
             "symwan_sa with -S, in the directory of prefix). It is made if needed"
    )

    parser.add_argument(
        "--write-hr-irr", action="store_true",
        help="with -S, also write prefix_hr_irr.h5 (HDF5, needs h5py): "
             "H(R) by one block of each orbit of the site symmetry; symwannier "
             "expand-hr writes prefix_hr.dat from it, symwannier show-hr prints it"
    )
    parser.add_argument(
        "prefix",
        help="Prefix name of input/output files"
    )

    args = parser.parse_args(argv)

    # under mpirun / srun the k-points are distributed over the ranks; only rank 0
    # reports, and the others keep their errors
    comm = world_comm()
    log_level = args.log_level
    is_root = comm is None or comm.Get_rank() == 0
    stdout = sys.stdout
    if not is_root:
        sys.stdout = open(os.devnull, "w")
        log_level = "ERROR"
    # basicConfig sets up the console when nothing else has; that too is undone
    # at the end, for a caller that runs main() and goes on
    root = logging.getLogger()
    root_level, root_handlers = root.level, list(root.handlers)
    logging.basicConfig(level=getattr(logging, log_level), handlers=[_console_handler()])

    # rank 0 keeps what it prints and logs in output_dir/prefix.log, as wannier90.x
    # keeps prefix.wout (whose format this is not, hence the other name). The
    # level is set on symWannier's own loggers rather than on the root logger, so
    # that the log gets the run's messages whatever logging is set up already,
    # and is put back afterwards, as is sys.stdout
    loggers = [logging.getLogger(name) for name in dict.fromkeys(["symwannier", __name__])
               if name == "symwannier" or not name.startswith("symwannier.")]
    levels = [logger.level for logger in loggers]
    log_fp = None
    handler = None
    try:
        for logger in loggers:
            logger.setLevel(getattr(logging, log_level))
        if is_root:
            # inside the try: under MPI, a file that cannot be written must end
            # every rank through comm.Abort rather than leave them waiting
            out_dir = args.output_dir if args.output_dir is not None else default_output_dir(args.prefix, args.site_symmetry)
            os.makedirs(out_dir, exist_ok=True)
            log_fp = open(os.path.join(out_dir, os.path.basename(args.prefix) + ".log"), "w")
            try:
                version = importlib.metadata.version("symwannier")
            except importlib.metadata.PackageNotFoundError:
                version = "unknown"
            log_fp.write("symWannier {}\n".format(version))
            log_fp.write("{:<10s} {}\n".format("started", datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")))
            log_fp.write("{:<10s} {}\n".format("command", shlex.join(progname.split() + list(argv))))
            log_fp.write("{:<10s} {}\n".format("directory", os.getcwd()))
            if comm is not None:
                log_fp.write("{:<10s} {}\n".format("MPI ranks", comm.Get_size()))
            sys.stdout = _Tee(stdout, log_fp)
            handler = logging.StreamHandler(log_fp)
            handler.setFormatter(_LevelFormatter("%(message)s"))
            for logger in loggers:
                logger.addHandler(handler)

        wann = Wannierize(prefix=args.prefix, lsym=args.symmetry, lsite_sym=args.site_symmetry, prec=args.high_precision, optimize_memory_usage=args.optimize_memory_usage, projectability_disentangle=args.projectability_disentangle, log_level=log_level, snap_kp=args.snap_kp, comm=comm, minimizer=args.minimizer, output_dir=args.output_dir, write_hr_irr=args.write_hr_irr)
        wann.run()
        if log_fp is not None:
            log_fp.write("\n{:<10s} {}\n".format("finished", datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")))
    except Exception:
        if log_fp is not None:
            traceback.print_exc(file=log_fp)
            log_fp.flush()
        if comm is None:
            raise
        # an error found at one k-point is raised only on the rank that holds it, and
        # the others would wait for it in their next sum for as long as the job runs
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
