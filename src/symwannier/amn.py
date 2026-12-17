#!/usr/bin/env python

import numpy as np
import scipy.linalg
import itertools
import logging

from symwannier.io_utils import open_text_or_gz


def log_value(log, quantity, value, note):
    """One measured value under the heading its caller logs: "  quantity = value (note)",
    the = signs in a column."""
    log.info("  %-31s = %.5e (%s)", quantity, value, note)


def svd(m, full_matrices=True, log=None):
    """scipy.linalg.svd with LAPACK's gesdd, retried with gesvd when gesdd fails.

    gesdd (divide and conquer, scipy's default) can stop with "SVD did not
    converge" on matrices whose singular values all coincide, which is exactly
    the form of an already unitary U(k). This was seen with MKL 2023.1 run on one
    thread, for a 182 x 72 U(k) with all singular values equal to 1 within 1e-13;
    the same matrix succeeds on four threads, with gesvd, or after a perturbation
    of 1e-14. gesvd (QR iteration) is the more robust of the two, and for the
    sizes met here the cost of the retry is negligible.
    """
    try:
        return scipy.linalg.svd(m, full_matrices=full_matrices)
    except np.linalg.LinAlgError:
        (log or logging.getLogger(__name__)).info(
            "gesdd did not converge for a %d x %d matrix; retrying with gesvd", *m.shape)
        return scipy.linalg.svd(m, full_matrices=full_matrices, lapack_driver="gesvd")

class Amn():
    """Reader and processor for Amn files
    Amn(k) = <psi_mk|g_n>
    """

    def __init__(self, file_amn, nnkp, sym = None, log=None):
        """Load Amn data from file and prepare symmetry handling.

        Parameters
        ----------
        file_amn : str
            Path to amn file (optionally gzipped).
        nnkp : Nnkp
            Parsed nnkp object providing k-point and neighbor info.
        sym : Sym, optional
            Symmetry data. If provided, Amn is symmetrized/expanded accordingly.
        log : logging.Logger, optional
            Logger to use; if not provided a module logger is created.
        """
        self.log = log or logging.getLogger(__name__)
        if not self.log.handlers:
            logging.basicConfig(level=logging.INFO, format="%(message)s")

        self.nnkp = nnkp
        self.sym = sym
        self.projection_centers = None  # Will be initialized after reading amn
        self._reported_lattice_shifts = False

        fp, used_path = open_text_or_gz(file_amn, desc="amn file")
        self.log.info(f"Reading {used_path}")
        with fp:
            self._read_amn(fp)

    def _read_amn(self, fp):
        """Read amn contents from an open file-like object."""
        lines = fp.readlines()
        num_bands, nk, num_wann = [ int(x) for x in lines[1].split() ]
        flat = np.fromstring("".join(lines[2:]), sep=" ")
        dat = flat.reshape(nk, num_wann, num_bands, 5)
        amn = np.transpose(dat[:,:,:,3] + 1j*dat[:,:,:,4], axes=(0,2,1))

        self.num_bands = num_bands
        self.num_wann = num_wann

        # Initialize projection centers from sym.isym or nnkp.nw2r
        self._init_projection_centers()

        ####### simple case (without symmetry) #######
        if self.sym is None:
            self.nk = nk
            self.amn = amn

        ####### symmetrized case #######
        else:
            if self.projection_centers is None:
                raise ValueError(
                    "sym is provided but no Wannier centers found in prefix.isym or prefix.nnkp. "
                    "Either provide centers in .isym/.nnkp or disable symmetry (sym=None)."
                )
            self.nk = self.sym.nkf
            self.check_symmetry_Gk(amn)
            self.amn = self.symmetrize_expand(amn)

    def check_symmetry_Gk(self, amn, thr=1e-4):
        """Check that Amn is invariant under the site symmetry G_k of the irreducible k-points.

        Amn read from prefix.iamn is already G_k symmetric whenever the projections and
        the wave functions written by pw2wannier90.x are consistent, so it is checked
        here instead of being symmetrized: the G_k average would change it by ~1e-9 at
        best, and where it does change it appreciably it is because repmat is not
        unitary (see Sym.check_repmat), in which case the average shrinks the affected
        bands instead of improving them.

        The bands whose degenerate multiplet is cut by num_bands (Sym.cut_bands) are
        left out of the check: repmat is not unitary for them, so the G_k average
        cannot reproduce them whatever Amn is, and counting them would hide a real
        asymmetry of the other bands behind theirs (or report one that is not there).
        They are only counted here; Mmn.check_bands lists them, where the outer
        window decides whether they matter.

        Returns the relative deviation from G_k symmetry of the bands checked.
        """
        amn_sym = self._symmetrize_Gk_internal(amn)
        cut = getattr(self.sym, "cut_bands", None)
        if cut is None or cut.shape != amn.shape[:2]:
            cut = np.zeros(amn.shape[:2], dtype=bool)
        dev = amn_sym - amn
        norm = np.linalg.norm(amn[~cut])
        diff = np.linalg.norm(dev[~cut]) / norm if norm > 0 else 0.0
        if diff > thr:
            self.log.warning(
                "Amn is not symmetric under G_k (relative deviation %.5e, more than %.0e)",
                diff, thr)
        else:
            self.log.info("Amn: deviation from G_k symmetry = %.5e (relative)", diff)
        if np.any(cut):
            # counted only: Mmn.check_bands lists the bands, where the outer window
            # says whether they matter
            n_band, n_k = int(np.sum(cut)), int(np.sum(np.any(cut, axis=1)))
            self.log.info(
                "  excluded from the G_k check: %d band%s at %d irreducible k-point%s, whose degenerate "
                "multiplet%s num_bands cuts (relative deviation %.5e with them)",
                n_band, "s" if n_band > 1 else "", n_k, "s" if n_k > 1 else "",
                "s" if n_band > 1 else "",
                np.linalg.norm(dev) / np.linalg.norm(amn))
        return diff

    def symmetrize_Gk(self, amn, thr=0):
        """Symmetrize Amn (or U) on irreducible k-points using site symmetry G_k.
        The change is logged as a row under the caller's heading."""
        amn_sym = self._symmetrize_Gk_internal(amn)
        norm = np.linalg.norm(amn)
        diff = np.linalg.norm(amn_sym - amn) / norm if norm > 0 else 0.0
        log_value(self.log, "change by the average over G_k", diff, "relative")
        
        #if thr > 0:
        #    for i in range(20):
        #        amn = amn_sym
        #        amn_sym = self._symmetrize_Gk_internal(amn)
        #        diff = np.sum(np.abs(amn_sym - amn))/self.sym.nks
        #        if diff < thr:
        #            break
        #    print("  symmetrize Gk diff2 = {:15.5e}".format(diff))
        return amn_sym

    def _symmetrize_Gk_internal(self, amn):
        """
        symmetrize Amn/U using G_k
        Amn = <psi_m k | g_n> = 1/N(h) sum_h <psi_m k | h h^-1 | g_n>
            = 1/N(h) sum_h <psi_m k | h | psi_l > < psi_l | h^-1 | g_n>

        | w_n k> = U_mn(k) | psi_m k>
        U_mn(k) = < psi_m k | w_n k >
        """
        amn_sym = np.zeros_like(amn)
        Rmat, Rshift, pos = self.projection_sym_mat()
        for ik, k in enumerate(self.sym.irr_kpoints):
            # for all h (h in G_k)
            isym_list = self.sym.little_group(ik)
            nh = len(isym_list)
            for isym in isym_list:
                # Rmat[isym,m,n] = <g_m| S^-1 |g_n>
                phase2 = np.einsum("a,na->n", k, Rshift[isym, :, :], optimize=True)
                phase = np.exp(-1j * 2*np.pi * phase2)
                amn_ik = np.einsum("ml,ln,n->mn", amn[ik,:,:], Rmat[isym,:,:], phase, optimize=True)
                if self.sym.t_rev[isym] == 1:
                    amn_ik = np.conj(amn_ik)
                amn_ik = np.einsum("ml,ln->mn", self.sym.repmat[ik,isym,:,:], amn_ik, optimize=True)
                amn_sym[ik,:,:] += amn_ik
            amn_sym[ik,:,:] /= nh

        return amn_sym

    def symmetrize_expand(self, Umat_irk):
        """
        Generate Amn/Umat(full_k) from Amn/Umat(irr_k)
        Umat(full_k) = Umat(irr_k) (Rmat+phase)

        Amn(k_full) = <psi_m k_f | g_n>
                    = <psi_m k_i | g_0^-1(kf) | g_n>
                    = <psi_m k_i | Rmat(n,l) | g_l(r-R_l)>   ! R_l: lattice vector
                    = exp(i k_i R_l) <psi_m k_i | Rmat(n,l) | g_l(r)>

        irr_k[iks] x s[isym] = full_k[ik]
        """
        _, dim1, dim2 = Umat_irk.shape
        Umat = np.zeros([self.sym.nkf, dim1, dim2], dtype=complex)
        Rmat, Rshift, pos = self.projection_sym_mat()
        for ik, k in enumerate(self.sym.full_kpoints):
            iks = self.sym.equiv[ik]
            ks = self.sym.irr_kpoints[iks,:]
            isym = self.sym.equiv_sym[ik]
            phase2 = np.einsum("a,na->n", ks, Rshift[isym, :, :], optimize=True)
            phase = np.exp(-1j * 2*np.pi * phase2)
            Umat[ik,:,:] = np.einsum("ml,ln,n->mn", Umat_irk[iks,:,:], Rmat[isym,:,:], phase, optimize=True)
            if self.sym.t_rev[isym] == 1:
                Umat[ik,:,:] = np.conj(Umat[ik,:,:])
        return Umat

    def nearest_unitary(self, Umat):
        """Project each U(k) back onto the unitary manifold, in place.

        Averaging unitary matrices over a little group does not preserve
        unitarity, so every symmetrization has to be followed by this. The
        SVD form u @ v is the unitary matrix closest to the input in the
        Frobenius norm, which is the same construction used to build U from
        Amn in the first place. max |sigma - 1| is how far the input was from
        unitary; it is large where repmat is not unitary (see Sym.check_repmat).
        It is logged as a row under the caller's heading.
        """
        dev = 0.0
        for k in range(Umat.shape[0]):
            u, s, v = svd(Umat[k, :, :], full_matrices=False, log=self.log)
            Umat[k, :, :] = np.matmul(u, v)
            dev = max(dev, np.max(np.abs(s - 1)))
        log_value(self.log, "deviation from unitarity", dev,
                  "max |singular value - 1|, removed by the projection")
        return Umat

    def Umat_symmetrize(self, Umat, Umat_opt = None, what="initial U"):
        """Symmetrize Umat (and optionally combine with disentanglement rotations).
        what names the matrix in the heading of the messages."""
        self.log.info("symmetrization of the %s", what)
        Umat_irk = Umat[self.sym.iks2ik[:]]
        if Umat_opt is not None:
            Umat_opt_irk = Umat_opt[self.sym.iks2ik[:]]
            Umat_full_irk = np.einsum("klm,kmn->kln", Umat_opt_irk, Umat_irk, optimize=True)
            Umat_full_irk = self.symmetrize_Gk(Umat_full_irk)
            Umat_full = self.symmetrize_expand(Umat_full_irk)
            Umat_new = np.einsum("kml,kmn->kln", np.conj(Umat_opt), Umat_full, optimize=True)
        else:
            Umat_irk = self.symmetrize_Gk(Umat_irk)
            Umat_new = self.symmetrize_expand(Umat_irk)
        norm = np.linalg.norm(Umat)
        diff = np.linalg.norm(Umat_new - Umat) / norm if norm > 0 else 0.0
        # against the input U: includes the average over G_k logged above
        log_value(self.log, "total change of U", diff,
                  "relative; average over G_k and full-BZ expansion")
        Umat_new = self.nearest_unitary(Umat_new)
        return Umat_new

    def write_amn(self, file_amn):
        """Write Amn data back to disk in wannier90 format."""
        with open(file_amn, "w") as fp:
            fp.write("Amn created by amn.py\n")
            fp.write("{} {} {}\n".format(self.num_bands, self.nk, self.num_wann))
            for ik, m, n in itertools.product( range(self.nk), range(self.num_wann), range(self.num_bands) ):
                # num_bands, num_wann, nk
                fp.write("{0} {1} {2}  {3.real:18.12f}  {3.imag:18.12f}\n".format(n+1, m+1, ik+1, self.amn[ik,n,m]))

    def Umat(self, index_win=None, check=True, Umat_opt=None, what="initial U"):
        """Construct initial U matrices from Amn via SVD (and optional disentanglement).
           amn[:num_bands, :num_wann, :nk]
           m[:num_bands, :num_wann] => SVD => u[:num_bands, :num_bands], v[:num_wann, :num_wann]
           Umat[:num_bands, :num_wann] = u[:num_bands, :num_wann] . v[:num_wann, :num_wann]

        Parameters
        ----------
        index_win : ndarray[bool], optional
            Disentanglement window mask per k and band. Outside window elements are zeroed.
        check : bool, optional
            If True, verify unitarity per k-point.
        Umat_opt : ndarray, optional
            Disentanglement rotations; if provided, Amn is rotated before SVD.
        what : str, optional
            The name of the matrix in the messages of the symmetrization.

        Returns
        -------
        ndarray
            Umat of shape (nk, num_bands or num_wann, num_wann).
        """
        if Umat_opt is None:   # Umat simply from Amn
            Umat = np.zeros_like(self.amn)
            for k in range(self.nk):
                m = self.amn[k,:,:]
                if index_win is not None:
                    m[~index_win[k,:],:] = 0   # m = 0 for outside of index window
                    u, s, v = svd(m, log=self.log)
                    Umat[k,index_win[k,:],:] = np.matmul(u[index_win[k,:],:self.num_wann], v)
                else:
                    u, s, v = svd(m, log=self.log)
                    Umat[k,:,:] = np.matmul(u[:,:self.num_wann], v)

        else:  # Umat after disentanglement
            Umat = np.zeros([self.nk, self.num_wann, self.num_wann], dtype=complex)
            for k in range(self.nk):
                m = np.einsum("lm,ln->mn", np.conj(Umat_opt[k,:,:]), self.amn[k,:,:], optimize=True)
                u, s, v = svd(m, log=self.log)
                Umat[k,:,:] = np.matmul(u, v)
        if self.sym is not None:
            Umat = self.Umat_symmetrize( Umat, Umat_opt, what=what )

        if check:
            # check Umat^\dagger Umat = I (also on the symmetrized path: the
            # symmetrization is exactly what used to break it)
            for k in range(self.nk):
                assert np.allclose( np.matmul(np.transpose(np.conj(Umat[k,:,:])), Umat[k,:,:]), np.eye(self.num_wann), atol=1e-5 ), "Umat is not unitary for k = {}".format(k)

        return Umat

    def _init_projection_centers(self):
        """Initialize projection centers from prefix.isym or prefix.nnkp."""
        # Priority 1: sym.centers from .isym file if available
        if (self.sym is not None and 
            hasattr(self.sym, 'centers') and 
            self.sym.centers is not None and
            self.sym.centers.shape[0] == self.num_wann):
            self.projection_centers = self.sym.centers
            self.log.info("projection centers: read from the isym file")
            return
        
        # Priority 2: Fall back to nnkp.nw2r from .nnkp file
        if (self.nnkp is not None and
            hasattr(self.nnkp, 'nw2r') and
            self.nnkp.nw2r is not None and
            self.nnkp.nw2r.shape[0] == self.num_wann):
            self.projection_centers = self.nnkp.nw2r
            self.log.info("projection centers: read from the nnkp file")
            return
        
        # No centers available
        self.projection_centers = None

    def projection_sym_mat(self):
        """Return rotation matrices and lattice shifts for projecting Wannier centers."""
        pos = self.projection_centers
        Rmat = self.sym.rotmat   # Rotation matrix

        # calculate Rshift (Rotated Wannier center R - corresponding Wannier center)
        Rshift = np.zeros([self.sym.nsym, self.num_wann, 3])
        for isym in range(self.sym.nsym):
            #assert np.allclose( np.einsum("ab,cb->ac", Rmat[isym], Rmat[isym]), np.eye(Rmat.shape[1]) )  # Rmat is orthogonal
            for iw in range(self.num_wann):
                rpos = pos[ np.logical_not(Rmat[isym,:,iw] == 0) ]
                if len(rpos) == 0:
                    # pw2wannier90 omits a rotation matrix whose entries are all below
                    # 1e-10, which leaves the block zero and the image undefined
                    raise ValueError(
                        "symmetry operation {} does not rotate projection {} into any "
                        "other; prefix.isym has no rotation matrix for it"
                        .format(isym+1, iw+1))
                r0 = rpos[0]
                if not np.allclose(rpos, r0, atol=1e-3):
                    raise ValueError(
                        "symmetry operation {} rotates projection {} into projections "
                        "sitting on different centers".format(isym+1, iw+1))
                Rshift[isym, iw, :] = self.sym.apply_r(isym, pos[iw]) - r0

        if not np.all(np.abs(Rshift - np.round(Rshift)) < 1e-3):
            raise ValueError("Rshift is not a lattice vector; the projection centers of "
                             "prefix.isym or prefix.nnkp are not consistent with the "
                             "symmetry operations")
        # a lattice vector exactly: prefix.nnkp gives the centres with five decimals
        # (0.33333), which leaves Rshift off by 1e-5 and the phase exp(-2 pi i k.Rshift)
        # off enough that the operations no longer compose (graphene: H(R) of -S
        # broke the symmetry by 4e-5 eV)
        Rshift = np.round(Rshift)

        self._report_lattice_shifts(Rshift, pos)
        return Rmat, Rshift, pos

    def _report_lattice_shifts(self, Rshift, pos):
        """Report how often a symmetry operation moves a projection by a lattice vector.

        The expansion multiplies Amn by exp(-2 pi i k Rshift), so where Rshift vanishes
        the phase is one everywhere and the symmetry acts on the projections by rotation
        alone. That is the case when every projection center is a point the operations
        leave where it is, which is worth aiming for: a center sitting elsewhere brings
        the phase in even when the group is symmorphic and all the projections share one
        center - GaAs has its single center at (1/4,1/4,1/4) and 36 of its 48 operations
        move it by a lattice vector. A nonsymmorphic group, or projections spread over
        several sites, cannot avoid it.
        """
        if self._reported_lattice_shifts:
            return
        self._reported_lattice_shifts = True

        nonzero = np.any(np.abs(Rshift) > 1e-6, axis=2)      # [nsym, num_wann]
        if not np.any(nonzero):
            self.log.debug("projection centers: the symmetry acts on them by rotation alone")
            return
        nsym_moved = int(np.sum(np.any(nonzero, axis=1)))
        centers = np.unique(np.round(pos, 6), axis=0)
        self.log.debug(
            "projection centers: %d of %d symmetry operations move a projection to an "
            "equivalent site in another cell (%d distinct center%s); the expansion takes "
            "this into account with a phase",
            nsym_moved, Rshift.shape[0], len(centers), "" if len(centers) == 1 else "s")
        self.log.debug(
            "putting the origin on the site the projections sit at removes the phase "
            "where the space group allows")

