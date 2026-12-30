#!/usr/bin/env python

import numpy as np
import itertools
import logging

from symwannier.io_utils import open_text_or_gz
from symwannier.kdist import KDist

def _ranges(numbers):
    """Sorted integers as runs: [71, 72, 73, 139] -> "71-73, 139"."""
    runs = []
    for n in numbers:
        if runs and n == runs[-1][1] + 1:
            runs[-1][1] = n
        else:
            runs.append([n, n])
    return ", ".join(str(a) if a == b else "%d-%d" % (a, b) for a, b in runs)


def irr_link(sym, nnkp, bvec_equiv, ikf, ibf):
    """The IBZ link from which the overlap of the full-mesh link (kf, bf) is built.

    M(kf,bf) = C_f[ M(ki,bi) C_b[d(h, kb)] factor ] phase, where ki is the
    irreducible k-point of kf = g1 ki, bi = g1^-1 bf, kb the irreducible k-point of
    ki + bi, and h = g2^-1 g1^-1 g3 the operation of the little group of kb that
    relates the two images of kf + bf (g2, g3 the operations that bring kb to
    ki + bi and to kf + bf). C_f, C_b are complex conjugations for antiunitary
    g1, g2.

    Parameters
    ----------
    bvec_equiv : ndarray
        ``sym.kpoint_equiv_info(nnkp.bvec_crys)``.

    Returns
    -------
    dict
        iki, ibi, ikbi (full index of ki + bi), ikbf (full index of kf + bf),
        isym (h), factor (double-group sign), phase, conj_f, conj_b, conj_h.
    """
    kf = sym.full_kpoints[ikf]
    bf = nnkp.bvec_crys[ibf]
    # s[isym] . irr_k[iki] = full_k[ikf]
    iki = sym.equiv[ikf]
    isym1 = sym.equiv_sym[ikf]
    ki = sym.irr_kpoints[iki]
    ## s[isym] . bvec[ibi] ~= bvec[ bvec_equiv[ibf,isym1] ]  i.e. S.bi = bf
    ibi = bvec_equiv[ibf, isym1]
    bi = nnkp.bvec_crys[ibi]
    ikbi = sym.search_ik_full(ki + bi)
    ikbf = sym.search_ik_full(kf + bf)
    isym2 = sym.equiv_sym[ikbi]
    isym3 = sym.equiv_sym[ikbf]
    # g[isym2]^-1 g[isym1]^-1 g[isym3] = s[isym,:,:], ft[isym,:,:] + tdiff
    isym, factor, tdiff = sym.search_symop([[isym2, -1], [isym1, -1], [isym3, 1]])

    # e^{-i b_i T}
    #   from g0^-1 e^{-i b_f r} => e^{i b_i r} g0^-1 x e^{-i b_i T}
    # e^{i (k_i+b_i) Tdiff}
    #   from h = g0^-1(ki+bi) g0^-1(kf) g0(kf+bf)
    kbi_eq = sym.irr_kpoints[sym.equiv[ikbi]]
    arg1 = - np.dot(bi, sym.ft[isym1, :])
    arg2 = - np.dot(kbi_eq, tdiff)
    if sym.t_rev[isym2] == 1:
        arg2 *= -1
    if sym.t_rev[isym1] == 1:
        arg1 *= -1
        arg2 *= -1
    if sym.t_rev[isym] == 1:
        arg2 *= -1
    phase = np.exp(2j*np.pi * (arg1 + arg2))
    return dict(iki=iki, ibi=ibi, ikbi=ikbi, ikbf=ikbf, isym=isym, factor=factor,
                phase=phase, conj_f=sym.t_rev[isym1] == 1, conj_b=sym.t_rev[isym2] == 1,
                conj_h=sym.t_rev[isym] == 1)


class Mmn:
    """Reader for mmn files (overlap matrices between neighboring k-points)."""

    def __init__(self, file_mmn, nnkp, sym=None, log=None, kd=None, expand=True):
        """Load Mmn data and set up k-space neighbor mappings.

        Parameters
        ----------
        file_mmn : str
            Path to mmn file (optionally gzipped).
        nnkp : Nnkp
            Parsed nnkp object.
        sym : Sym, optional
            Symmetry data for IBZ handling.
        log : logging.Logger, optional
            Logger instance.
        kd : KDist, optional
            Distribution of the k-points over MPI ranks. self.mmn then holds only
            this rank's block [kd.k0, kd.k1) of the full mesh, while kb2k still
            covers the whole mesh. Without it every k-point is held.
        expand : bool, optional
            With sym: if False, self.mmn is not built (None) and only the data of
            the irreducible k-points is kept; expand() gives the overlaps of any
            k-points of the full mesh. Default True.
        """
        self.log = log or logging.getLogger(__name__)
        if not self.log.handlers:
            logging.basicConfig(level=logging.INFO, format="%(message)s")
        self.nnkp = nnkp
        self.sym = sym
        self.kd = kd if kd is not None else KDist(nnkp.nk)
        self.mmn_irr = None   # kept only with sym and expand=False

        # Determine if immn based on file extension
        ibz = file_mmn.endswith(".immn")

        fp, used_path = open_text_or_gz(file_mmn, desc="mmn file")
        self.log.info(f"Reading {used_path}")
        with fp:
            self._read_mmn(fp, ibz)

        self._mmn_full_klist(expand)

    def check_bands(self, eig=None, thr=1e-4, window=None, used=None, dropped=None):
        """Find the bands the symmetry expansion cannot reproduce.

        The expanded Mmn must satisfy M(k,b) = M(k+b,-b)^dagger. A degenerate
        multiplet cut by num_bands breaks this from its first band up, and where
        that happens differs between k-points, so the useful bound is an energy:
        every band below e_max is reproduced at every k-point. Bands for which
        repmat is not unitary (Sym.cut_bands) are included. Only bands inside the
        outer window are warned about; otherwise one line of info is logged.

        Parameters
        ----------
        eig : ndarray, optional
            Eigenvalues of the full BZ, [nk, num_bands].
        thr : float, optional
            Tolerance on the identity.
        window : tuple, optional
            (dis_win_min, dis_win_max), bounds included; dis_win_max None if not
            set. Without window and used, or without eig, every band counts as used.
        used : ndarray[bool], optional
            [nk, num_bands], the bands in the outer window of Wannierize
            (projectability included); takes precedence over window.
        dropped : ndarray[bool], optional
            [nk, num_bands], bands taken out of the calculation: neither they nor
            their overlaps are checked.

        Returns
        -------
        n_bands : ndarray[int]
            Number of leading bands that pass the test at each k-point.
        e_max : float or None
            Energy below which every band is reproduced at every k-point; None
            when no band is affected, some k-point has no good band, or eig is None.
        """
        bvec = self.nnkp.bvec_crys
        opp = - np.ones([len(bvec)], dtype=int)
        for i in range(len(bvec)):
            for j in range(len(bvec)):
                if np.allclose(bvec[i], -bvec[j]):
                    opp[i] = j
                    break
        if np.any(opp < 0):
            self.log.info("the b-vector shell has no -b for every b; skipping the band check")
            return np.full([self.nk], self.num_bands), None

        # M(k+b,-b) is fetched from the rank of k+b, one b at a time to save memory
        kd = self.kd
        kb2k_loc = kd.local(self.kb2k)
        dev_loc = np.zeros([kd.nk_loc, self.num_bands, self.num_bands])
        for ib in range(self.nb):
            if self.mmn is None:   # not expanded (expand=False): one b at a time
                ks = range(kd.k0, kd.k1)
                fwd = self.expand(ks, [ib])[:, 0]
                back = self.expand(kb2k_loc[:, ib], [opp[ib]])[:, 0]
            else:
                fwd = self.mmn[:, ib, :, :]
                back = kd.plan(kb2k_loc[:, ib]).fetch(self.mmn[:, opp[ib], :, :])
            dev = np.abs(fwd - np.conj(back).transpose(0,2,1))
            if dropped is not None:
                dev[kd.local(dropped)] = 0
                dev.swapaxes(1, 2)[dropped[kb2k_loc[:, ib]]] = 0
            dev_loc = np.maximum(dev_loc, dev)

        n_loc = np.full([kd.nk_loc], self.num_bands, dtype=int)
        for il in range(kd.nk_loc):
            dev = dev_loc[il]
            run = 0.0
            for n in range(self.num_bands):
                run = max(run, dev[n,:n+1].max(), dev[:n+1,n].max())
                if run > thr:
                    n_loc[il] = n
                    break
        n_bands = kd.allgather(n_loc)

        # bands not reproduced, at every k-point of the full mesh
        bad = np.arange(self.num_bands)[None, :] >= n_bands[:, None]
        cut = self.sym.cut_bands if self.sym is not None else None
        if cut is not None and cut.shape[1] == self.num_bands:
            if dropped is not None:
                cut = cut & ~dropped[self.sym.iks2ik]
            bad |= cut[self.sym.equiv]
        else:
            cut = np.zeros([0, self.num_bands], dtype=bool)

        if not np.any(bad):
            self.log.info("Mmn: the symmetry expansion is consistent for all %d bands\n"
                          "    (M(k+b,-b) = M(k,b)^dagger within %.0e)", self.num_bands, thr)
            return n_bands, None

        affected = np.flatnonzero(np.any(bad, axis=1))
        n_good = np.argmax(bad[affected], axis=1)
        e_max = None
        if eig is not None and np.all(n_good > 0):
            e_max = float(np.min(eig[affected, n_good - 1]))

        if used is not None:
            inside = bad & used
        elif eig is None or window is None:
            inside = bad
        else:
            win_min, win_max = window
            in_win = eig >= win_min
            if win_max is not None:
                in_win &= eig <= win_max
            inside = bad & in_win
        nk_bad = int(np.sum(np.any(bad, axis=1)))

        if not np.any(inside):
            lowest = ", the lowest at %.4f eV" % np.min(eig[bad]) if eig is not None else ""
            self.log.info(
                "num_bands = %d cuts degenerate multiplets at %d of %d k-points "
                "(%d Bloch states%s); they are outside the outer window",
                self.num_bands, nk_bad, self.nk, int(np.sum(bad)), lowest)
            return n_bands, e_max

        lines = [
            "num_bands = %d cuts degenerate multiplets at %d of %d k-points; there "
            "the symmetry expansion does not reproduce the highest bands (as few as %d "
            "of %d are reproduced)" % (self.num_bands, nk_bad, self.nk, int(n_good.min()),
                                       self.num_bands)]
        if len(cut):
            cut_in = cut & inside[self.sym.iks2ik]
            if np.any(cut_in):
                lines.append("    %6s  %-28s  %10s  %s" % ("irr. k", "k (crystal)", "min weight", "bands"))
                for iks in np.flatnonzero(np.any(cut_in, axis=1)):
                    k = self.sym.irr_kpoints[iks]
                    bands = np.flatnonzero(cut_in[iks])
                    lines.append("    %6d  (%8.5f,%8.5f,%8.5f)  %10.4f  %s" % (
                        iks + 1, k[0], k[1], k[2], np.min(self.sym.cut_norm[iks, bands]),
                        _ranges(bands + 1)))
                lines.append("    (min weight: smallest squared norm of the band under G_k; "
                             "1 for a complete multiplet)")
        if eig is not None and (window is not None or used is not None):
            win_min, win_max = window if window is not None else (None, None)
            if window is None:
                where = ""
            elif win_max is None:
                where = ("; dis_win_max is not set: up to the highest eigenvalue, "
                         "%.4f eV" % np.max(eig))
            else:
                where = "; dis_win_max = %g" % win_max
            lines.append(
                "  %d of these Bloch states, at %d k-points, are inside the outer window%s; "
                "the disentanglement may pick them up"
                % (int(np.sum(inside)), int(np.sum(np.any(inside, axis=1))), where))
        if e_max is not None:
            lines.append(
                "  all bands below %.4f eV are reproduced; set dis_win_max below this value"
                % e_max)
        self.log.warning("%s", "\n".join(lines))
        return n_bands, e_max

    def expand(self, iks, ibs=None):
        """Overlaps of k-points of the full mesh, built from the irreducible ones.

        Parameters
        ----------
        iks : sequence of int
            Indices of the full mesh.
        ibs : sequence of int, optional
            Indices of the b-vectors. Default: all.

        Returns
        -------
        ndarray, shape (len(iks), len(ibs), num_bands, num_bands)
        """
        if self.mmn_irr is None:
            raise RuntimeError("expand() needs Mmn(..., expand=False)")
        ibs = range(self.nb) if ibs is None else ibs
        mmn = np.zeros([len(iks), len(ibs), self.num_bands, self.num_bands], dtype=complex)
        for il, ikf in enumerate(iks):
            for jb, ibf in enumerate(ibs):
                lk = irr_link(self.sym, self.nnkp, self._bvec_equiv, ikf, ibf)
                iki, ibi, isym = lk["iki"], lk["ibi"], lk["isym"]
                ikbi_eq = self.sym.equiv[lk["ikbi"]]

                d = self.sym.repmat[ikbi_eq,isym,:,:]    # built once per link
                if np.sum(np.abs(d)) < 1e-5:
                    print(lk["ikbi"])
                    print(ikbi_eq)

                assert lk["ikbf"] == self.kb2k[ikf,ibf]
                if lk["conj_b"]:
                    mmn[il,jb,:,:] = np.einsum("mn,np->mp", self.mmn_irr[iki,ibi,:,:], np.conj(d), optimize=True) * lk["factor"]
                else:
                    mmn[il,jb,:,:] = np.einsum("mn,np->mp", self.mmn_irr[iki,ibi,:,:], d, optimize=True) * lk["factor"]
                if lk["conj_f"]:
                    mmn[il,jb,:,:] = np.conj(mmn[il,jb,:,:])
                mmn[il,jb,:,:] *= lk["phase"]
        return mmn

    # the representation matrix of the identity is the unit matrix to this
    ident_thr = 1e-10

    def irr_overlaps(self):
        """Overlaps of the irreducible k-points, in the order of sym.iks2ik.

        The data read, without a copy, when every link of an irreducible k-point is
        built from itself by the identity, whose representation matrix is the unit
        matrix to ident_thr (as expand() would, but without the product with it);
        else expand(sym.iks2ik).
        """
        if self.mmn_irr is None:
            raise RuntimeError("irr_overlaps() needs Mmn(..., expand=False)")
        sym = self.sym
        for iks, ikf in enumerate(sym.iks2ik):
            for ibf in range(self.nb):
                lk = irr_link(sym, self.nnkp, self._bvec_equiv, ikf, ibf)
                h = lk["isym"]
                d = sym.repmat[sym.equiv[lk["ikbi"]], h]
                if not (lk["iki"] == iks and lk["ibi"] == ibf and not lk["conj_f"]
                        and lk["factor"] == 1 and lk["phase"] == 1
                        and np.array_equal(sym.s[h], np.eye(3)) and sym.t_rev[h] == 0
                        and np.max(np.abs(d - np.eye(d.shape[0]))) <= self.ident_thr):
                    return self.expand(sym.iks2ik)
        return self.mmn_irr

    def write_mmn(self, file_mmn):
        """Write overlap matrices to file in wannier90 format."""
        if not self.kd.serial:
            raise NotImplementedError("write_mmn needs every k-point on one rank")
        with open(file_mmn, "w") as fp:
            fp.write("Mmn created by mmn.py\n")
            fp.write("{} {} {}\n".format(self.num_bands, self.nk, self.nb))
            for ik, ib in itertools.product(range(self.nk), range(self.nb)):
                if ib == 0:   # expand=False: one k-point at a time
                    mmn_k = self.mmn[ik] if self.mmn is not None else self.expand([ik])[0]
                k = self.sym.full_kpoints[ik]
                b = self.nnkp.bvec_crys[ib]
                ikb = self.kb2k[ik,ib]
                g = k + b - self.sym.full_kpoints[ikb]
                fp.write("{0}  {1}  {2[0]}  {2[1]}  {2[2]}\n".format(ik+1, ikb+1, np.round(g).astype("int")))
                # loop order: m (column) outer, n (row) inner  ->  mmn[ik,ib].T.ravel()
                mmn_kb = mmn_k[ib,:,:].T.ravel()
                np.savetxt(fp, np.column_stack([mmn_kb.real, mmn_kb.imag]), fmt="%18.12f  %18.12f")

    def _read_mmn(self, fp, ibz):
        """Parse mmn file content and populate overlap matrices.

        Parameters
        ----------
        fp : file object
            Open file pointer to mmn file.
        ibz : bool
            True if file is an IBZ mmn (immn), False otherwise.

        Sets the following attributes:
        
        num_bands : int
            Number of bands.
        nks : int
            Number of irreducible k-points.
        nb : int
            Number of b-vectors.
        mmn : ndarray
            Overlap matrices M^k,b_mn.
        kb2k : ndarray
            Index of k+b.
        kpb_info : ndarray
            Information about k+b.
        """
        first_line = fp.readline()
        if not first_line:
            raise ValueError("Empty mmn file")

        if ibz and self.sym is None:
            raise Exception("IBZ Mmn requires symmetry information.")

        header = fp.readline()
        if not header:
            raise ValueError("mmn file missing header line")
        self.num_bands, self.nks, self.nb = [ int(x) for x in header.split() ]

        # keep this rank's block of a full-BZ file; an IBZ file is kept whole
        keep0, keep1 = (0, self.nks) if ibz else (self.kd.k0, self.kd.k1)
        self.mmn = np.zeros([keep1 - keep0, self.nb, self.num_bands, self.num_bands], dtype=complex)
        self.kpb_info = np.zeros([self.nks, self.nb, 5], dtype=int)

        block_size = self.num_bands * self.num_bands
        for ik, ib in itertools.product(range(self.nks), range(self.nb)):
            head = fp.readline()
            if not head:
                raise ValueError("mmn file ended unexpectedly while reading header")
            d = [ int(x) for x in head.split() ]
            assert ik == d[0]-1, "{} {}".format(ik, d[0])
            self.kpb_info[ik,ib,:] = d

            block_lines = list(itertools.islice(fp, block_size))
            if len(block_lines) != block_size:
                raise ValueError("mmn file ended unexpectedly while reading data block")
            if not keep0 <= ik < keep1:
                continue
            flat = np.fromstring(" ".join(block_lines), sep=" ")
            data = flat.reshape(self.num_bands, self.num_bands, 2)
            self.mmn[ik-keep0,ib,:,:] = data[:,:,0].T + 1j * data[:,:,1].T

    def _mmn_full_klist(self, expand=True):
        if self.sym is None:
            assert self.nks == self.nnkp.nk
        else:
            assert self.sym.nkf == self.nnkp.nk
        self.nk = self.nnkp.nk   # nk for full k list
        assert self.nb == self.nnkp.nb

        self.kb2k = - np.ones([self.nk, self.nb], dtype=int)  # -1 becomes non-negative when defined
        ####### simple case (without symmetry) #######
        if self.sym is None:
            # one k-point at a time; kb2k for every k-point, blocks for the local ones
            for ik in range(self.nk):
                local = self.kd.is_local(ik)
                if local:
                    il = ik - self.kd.k0
                    mmn_ik = self.mmn[il, :, :, :].copy()
                kpb_info_ik = self.kpb_info[ik, :, :].copy()
                found = np.zeros(self.nb, dtype=bool)

                for ib in range(self.nb):
                    info = kpb_info_ik[ib, :]
                    bvec = self.nnkp.calc_bvec(info)
                    matches = np.flatnonzero(np.all(np.isclose(self.nnkp.bvec, bvec), axis=1))
                    if len(matches) != 1:
                        raise ValueError(
                            f"MMN block ({ik + 1}, {ib + 1}) matches "
                            f"{len(matches)} nnkp b-vectors"
                        )

                    ibt = matches[0]
                    if found[ibt]:
                        raise ValueError(
                            f"duplicate MMN b-vector {ibt + 1} "
                            f"at k-point {ik + 1}"
                        )

                    ikb = info[1] - 1
                    if not 0 <= ikb < self.nk:
                        raise ValueError(
                            f"MMN block ({ik + 1}, {ib + 1}) has invalid "
                            f"neighbor k-point {info[1]}"
                        )

                    found[ibt] = True
                    if local:
                        self.mmn[il, ibt, :, :] = mmn_ik[ib, :, :]
                    self.kpb_info[ik, ibt, :] = info
                    self.kb2k[ik, ibt] = ikb

                if not np.all(found):
                    missing = np.flatnonzero(~found)[0]
                    raise ValueError(
                        f"missing MMN b-vector {missing + 1} "
                        f"at k-point {ik + 1}"
                    )

        ####### symmetrized case #######
        else:
            self.mmn_irr = self.mmn   # M(ki, b) of the irreducible k-points
            self._bvec_equiv = self.sym.kpoint_equiv_info(self.nnkp.bvec_crys)
            for ikf, kf in enumerate(self.sym.full_kpoints):
                for ibf, bf in enumerate(self.nnkp.bvec_crys):
                    self.kb2k[ikf,ibf] = self.sym.search_ik_full(kf + bf)
            if expand:
                self.mmn = self.expand(range(self.kd.k0, self.kd.k1))
                self.mmn_irr = None
            else:
                self.mmn = None

        assert np.all( self.kb2k[:,:] >= 0 )  # check all kb2k is defined

