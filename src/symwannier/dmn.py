#!/usr/bin/env python

import numpy as np
import logging

class Dmn():
    """Generator for the wannier90 dmn file (site symmetry).

    wannier90 uses the dmn file as

        U(Rk) = d(R,k) U(k) D^dagger(R,k)

    where k runs over the irreducible k-points, R over the symmetry operations,
    Rk = kptsym(R,k), d = d_matrix_band (num_bands) and D = d_matrix_wann
    (num_wann). d comes from repmat of prefix.isym, D from rotmat and the
    lattice shifts of the projection centers, as in Amn.symmetrize_expand, so
    the file is consistent with the files written by expand_wannier_inputs.

    Only spatial operations are listed (the file has no antiunitary ones). The
    operation between an irreducible k-point and a member of its orbit,
    g2 g1^-1, is linear when g1 and g2 are both spatial or both time-reversed
    (then d and D are conjugated); a mismatch raises in _build.

    The matrices may differ from pw2wannier90's by one phase per (operation,
    k-point), which cancels in wannier90 since d and D always appear together.
    """

    def __init__(self, nnkp, sym, amn, log=None):
        """Build the dmn data from the symmetry information.

        Parameters
        ----------
        nnkp : Nnkp
            Parsed nnkp object.
        sym : Sym
            Symmetry data read from prefix.isym.
        amn : Amn
            Amn object, used for the projection rotation matrices and for
            num_bands / num_wann.
        log : logging.Logger, optional
            Logger to use; if not provided a module logger is created.
        """
        self.log = log or logging.getLogger(__name__)
        if not self.log.handlers:
            logging.basicConfig(level=logging.INFO, format="%(message)s")

        self.nnkp = nnkp
        self.sym = sym
        self.amn = amn
        self.num_bands = amn.num_bands
        self.num_wann = amn.num_wann
        self.nk = sym.nkf
        self.nkirr = sym.nks

        self._build()

    def _spatial_symops(self):
        """Symmetry operations without time reversal, the identity first."""
        isym_list = [ isym for isym in range(self.sym.nsym) if self.sym.t_rev[isym] == 0 ]
        identity = [ isym for isym in isym_list
                     if np.array_equal(self.sym.s[isym], np.eye(3, dtype=int))
                     and np.allclose(self.sym.ft[isym], 0) ]
        if len(identity) != 1:
            raise ValueError("prefix.isym does not contain a unique identity operation")
        # wannier90 assumes that the first operation is the identity
        isym_list.remove(identity[0])
        return [identity[0]] + isym_list

    def _orbits(self):
        """Split the full mesh into orbits of the spatial operations.

        The irreducible k-points of prefix.isym are used as seeds, so when the
        spatial operations already cover the mesh the orbits are exactly their
        stars and the irreducible set of the dmn is the one of prefix.isym. When
        time reversal is needed as well - prefix.isym reduces the mesh further
        than the spatial operations can - the stars break into several orbits and
        the dmn gets more irreducible k-points than prefix.isym has.
        """
        sym = self.sym
        ik2ir = - np.ones([self.nk], dtype=int)
        ir2ik = []
        for ik in list(sym.iks2ik) + list(range(self.nk)):
            if ik2ir[ik] >= 0:
                continue
            ir = len(ir2ik)
            ir2ik.append(ik)
            for isym in self.isym_list:
                ik2 = sym.search_ik_full(np.dot(sym.s[isym], sym.full_kpoints[ik]))
                if ik2ir[ik2] < 0:
                    ik2ir[ik2] = ir
        return ik2ir, np.array(ir2ik, dtype=int)

    def _build(self):
        """Build kptsym and the d matrices for every irreducible k and operation."""
        sym = self.sym
        Rmat, Rshift, _ = self.amn.projection_sym_mat()

        self.isym_list = self._spatial_symops()
        self.nsym = len(self.isym_list)
        self.ik2ir, self.ir2ik = self._orbits()
        self.nkirr = len(self.ir2ik)
        self.log.info("dmn: {} spatial symmetry operations out of {}, {} irreducible k-points"
                      .format(self.nsym, sym.nsym, self.nkirr))

        self.kptsym = np.zeros([self.nsym, self.nkirr], dtype=int)
        self.d_matrix_wann = np.zeros([self.nsym, self.nkirr, self.num_wann, self.num_wann], dtype=complex)
        self.d_matrix_band = np.zeros([self.nsym, self.nkirr, self.num_bands, self.num_bands], dtype=complex)

        for ir in range(self.nkirr):
            # k-point of the dmn, its irreducible k-point and operation in prefix.isym
            ik1 = self.ir2ik[ir]
            iks = sym.equiv[ik1]
            ks = sym.irr_kpoints[iks]
            rep1 = sym.equiv_sym[ik1]
            m1 = self._rot(Rmat, Rshift, rep1, ks)

            for i, isym in enumerate(self.isym_list):
                ik2 = sym.search_ik_full(np.dot(sym.s[isym], sym.full_kpoints[ik1]))
                self.kptsym[i, ir] = ik2
                rep2 = sym.equiv_sym[ik2]

                # R rep1 = rep2 h, h in the little group (the spinor sign cancels)
                isym_h, _, _ = sym.search_symop([[rep2, -1], [isym, 1], [rep1, 1]])
                if sym.t_rev[isym_h] != 0:
                    raise ValueError(
                        "k-points {} and {} of the full mesh are related by a spatial "
                        "operation but reached from the irreducible mesh with and without "
                        "time reversal; the dmn file cannot represent an antiunitary "
                        "operation".format(ik1+1, ik2+1))

                # band side: d(R,k) = repmat[k, h]
                d = sym.repmat[iks, isym_h, :, :]

                # Wannier side, through the same decomposition (the rotation of R
                # alone gets the phase wrong when R k leaves the first BZ)
                mat = np.conj(m1).T @ self._rot(Rmat, Rshift, isym_h, ks) \
                                   @ self._rot(Rmat, Rshift, rep2, ks)

                if sym.t_rev[rep1] == 1:
                    d = np.conj(d)
                    mat = np.conj(mat)

                self.d_matrix_band[i, ir, :, :] = d
                self.d_matrix_wann[i, ir, :, :] = np.conj(mat).T

    @staticmethod
    def _rot(Rmat, Rshift, isym, k):
        """Rotation of the projections for one operation, with the phase at k.

        The same matrix that Amn.symmetrize_expand contracts Amn with.
        """
        phase2 = np.einsum("a,na->n", k, Rshift[isym, :, :], optimize=True)
        phase = np.exp(-1j * 2*np.pi * phase2)
        return np.einsum("ln,n->ln", Rmat[isym,:,:], phase, optimize=True)

    def check(self, amn_full, thr=1e-4):
        """Check the dmn against Amn in the full BZ.

        Verifies the relation wannier90 relies on,

            A(Rk) = d(R,k) A(k) D^dagger(R,k),

        for every irreducible k and every symmetry operation. Returns the largest
        deviation (about 1e-6 or less normally; 1e-2 when num_bands cuts a
        multiplet).
        """
        diff = 0.0
        for iks in range(self.nkirr):
            a1 = amn_full[ self.ir2ik[iks], :, :]
            for i in range(self.nsym):
                a2 = amn_full[ self.kptsym[i, iks], :, :]
                rhs = np.einsum("ml,ln,pn->mp", self.d_matrix_band[i,iks], a1,
                                np.conj(self.d_matrix_wann[i,iks]), optimize=True)
                diff = max(diff, np.max(np.abs(a2 - rhs)))
        if diff > thr:
            self.log.warning("dmn is not consistent with Amn (max deviation %.5e)", diff)
        else:
            self.log.info("dmn vs Amn: max deviation = %.5e", diff)
        return diff

    def write_dmn(self, file_dmn):
        """Write the dmn file in wannier90 format."""
        with open(file_dmn, "w") as fp:
            fp.write("dmn created by dmn.py\n")
            fp.write("{:9d}{:9d}{:9d}{:9d}\n".format(
                self.num_bands, self.nsym, self.nkirr, self.nk))

            fp.write("\n")
            self._write_int(fp, self.ik2ir + 1)
            fp.write("\n")
            self._write_int(fp, self.ir2ik + 1)
            for iks in range(self.nkirr):
                fp.write("\n")
                self._write_int(fp, self.kptsym[:, iks] + 1)

            # Fortran order: d_matrix_wann(num_wann, num_wann, nsym, nkptirr), then
            # d_matrix_band
            for mat in (self.d_matrix_wann, self.d_matrix_band):
                for iks in range(self.nkirr):
                    for i in range(self.nsym):
                        fp.write("\n")
                        for n in range(mat.shape[3]):
                            for m in range(mat.shape[2]):
                                v = mat[i, iks, m, n]
                                fp.write(" ({:18.10E},{:18.10E})\n".format(v.real, v.imag))

    @staticmethod
    def _write_int(fp, values):
        """Write an integer list, 10 per line, as wannier90's own files do."""
        for i in range(0, len(values), 10):
            fp.write("".join("{:9d}".format(x) for x in values[i:i+10]) + "\n")
