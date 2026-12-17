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


class Mmn:
    """Reader for mmn files (overlap matrices between neighboring k-points)."""

    def __init__(self, file_mmn, nnkp, sym=None, log=None, kd=None):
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
        """
        self.log = log or logging.getLogger(__name__)
        if not self.log.handlers:
            logging.basicConfig(level=logging.INFO, format="%(message)s")
        self.nnkp = nnkp
        self.sym = sym
        self.kd = kd if kd is not None else KDist(nnkp.nk)

        # Determine if immn based on file extension
        ibz = file_mmn.endswith(".immn")

        fp, used_path = open_text_or_gz(file_mmn, desc="mmn file")
        self.log.info(f"Reading {used_path}")
        with fp:
            self._read_mmn(fp, ibz)

        self._mmn_full_klist()

    def check_bands(self, eig=None, thr=1e-4, window=None, used=None):
        """Find the bands the symmetry expansion cannot reproduce.

        <u_mk|u_n,k+b> is by definition the adjoint of <u_n,k+b|u_mk>, so the
        expanded Mmn has to satisfy M(k,b) = M(k+b,-b)^dagger. A band whose
        degenerate multiplet is cut by num_bands breaks it: the symmetry mixes that
        band with one that is not in the file. The identity holds for the bands
        below the first such band and fails from there on, so the number of leading
        bands that satisfy it is the number of bands the expansion reproduces.

        Which bands those are changes from k-point to k-point, because a multiplet
        that is cut at one k-point need not be degenerate at another, so num_bands
        cannot be chosen to avoid the problem. An energy can: every band below the
        returned ceiling is reproduced at every k-point, which is what the outer
        disentanglement window (dis_win_max) has to stay below.

        The bands for which repmat is not unitary (Sym.cut_bands) are reported here
        too. Bands that lie outside the outer window do not enter the calculation, so
        when every affected band does, the report is a single line of information;
        only bands inside the window are warned about.

        Parameters
        ----------
        eig : ndarray, optional
            Eigenvalues of the full BZ, [nk, num_bands], used for the energy ceiling.
        thr : float, optional
            Tolerance on the identity.
        window : tuple, optional
            The outer window (dis_win_min, dis_win_max) the bands are used in, bounds
            included as in wannier90.x; a dis_win_max of None means that it is not
            set, and the window reaches the highest eigenvalue, as in wannier90.
            Without it (and without used), or without eig, every band counts as used.
            used, when given, decides whether or not eig is.
        used : ndarray[bool], optional
            [nk, num_bands], the bands the calculation actually takes in (the outer
            window of Wannierize, projectability included). It decides what is
            inside instead of window, which then only names the window in the message.

        Returns
        -------
        n_bands : ndarray[int]
            Number of leading bands whose Mmn the expansion reproduces at each
            k-point (the test of Mmn alone). The bands of a cut multiplet that this
            test passes (Sym.cut_bands) are not counted off here; they are reported,
            and they lower e_max.
        e_max : float or None
            Highest energy up to which every band is reproduced at every k-point,
            cut multiplets included; None when no band is affected, when some
            k-point has no good band, or when eig is not given.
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

        # M(k+b,-b) lives on whichever rank owns k+b. It is fetched one b at a time,
        # since all of them at once would be as large again as the block of Mmn
        kd = self.kd
        kb2k_loc = kd.local(self.kb2k)
        dev_loc = np.zeros([kd.nk_loc, self.num_bands, self.num_bands])
        for ib in range(self.nb):
            back = kd.plan(kb2k_loc[:, ib]).fetch(self.mmn[:, opp[ib], :, :])
            dev_loc = np.maximum(dev_loc, np.abs(self.mmn[:, ib, :, :] - np.conj(back).transpose(0,2,1)))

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

        # the bands not reproduced, and those for which repmat is not unitary, at
        # every k-point of the full mesh
        bad = np.arange(self.num_bands)[None, :] >= n_bands[:, None]
        cut = getattr(self.sym, "cut_bands", None)
        if cut is not None and cut.shape[1] == self.num_bands:
            bad |= cut[self.sym.equiv]
        else:
            cut = np.zeros([0, self.num_bands], dtype=bool)

        if not np.any(bad):
            self.log.info("Mmn: the symmetry expansion is consistent for all %d bands "
                          "(M(k+b,-b) = M(k,b)^dagger within %.0e)", self.num_bands, thr)
            return n_bands, None

        # the leading bands that are fine at each affected k-point, cut multiplets
        # included, and the energy below which every band is fine everywhere
        affected = np.flatnonzero(np.any(bad, axis=1))
        n_good = np.argmax(bad[affected], axis=1)
        e_max = None
        if eig is not None and np.all(n_good > 0):
            # no energy is safe when some k-point has no good band at all
            e_max = float(np.min(eig[affected, n_good - 1]))

        # which of them the calculation takes in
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
            # reached only with used, or with eig and window, given
            lowest = ", the lowest at %.4f eV" % np.min(eig[bad]) if eig is not None else ""
            self.log.info(
                "the symmetry expansion does not reproduce %d Bloch states, at %d of %d k-points "
                "(degenerate multiplets cut by num_bands = %d%s); "
                "all of them are outside the outer window and are not used",
                int(np.sum(bad)), nk_bad, self.nk, self.num_bands, lowest)
            return n_bands, e_max

        # one warning: its first line, and the details below it indented
        lines = [
            "the symmetry expansion does not reproduce the highest bands at "
            "%d of %d k-points (as few as %d of %d bands); a degenerate multiplet is cut "
            "by num_bands there" % (nk_bad, self.nk, int(n_good.min()), self.num_bands)]
        if len(cut):
            cut_in = cut & inside[self.sym.iks2ik]
            if np.any(cut_in):
                lines.append("  representation matrices are not unitary for these bands, whose "
                             "multiplet num_bands = %d cuts:" % self.num_bands)
                lines.append("    %6s  %-28s  %10s  %s" % ("irr. k", "k (crystal)", "min weight", "bands"))
                for iks in np.flatnonzero(np.any(cut_in, axis=1)):
                    k = self.sym.irr_kpoints[iks]
                    bands = np.flatnonzero(cut_in[iks])
                    lines.append("    %6d  (%8.5f,%8.5f,%8.5f)  %10.4f  %s" % (
                        iks + 1, k[0], k[1], k[2], np.min(self.sym.cut_norm[iks, bands]),
                        _ranges(bands + 1)))
                lines.append("    (min weight: the least squared norm a band keeps under an "
                             "operation of G_k; 1 for a complete multiplet)")
        if eig is not None and (window is not None or used is not None):
            win_min, win_max = window if window is not None else (None, None)
            if window is None:
                where = "as the calculation sets it"
            elif win_max is None:
                where = ("dis_win_max is not set, so the outer window reaches the highest "
                         "eigenvalue, %.4f eV, as in wannier90" % np.max(eig))
            else:
                where = "dis_win_max = %g" % win_max
            lines.append(
                "  at %d k-points these bands are inside the outer window (%d Bloch "
                "states; %s), so the disentanglement may pick them up"
                % (int(np.sum(np.any(inside, axis=1))), int(np.sum(inside)), where))
        if e_max is not None:
            lines.append(
                "  every band below %.4f eV is reproduced at every k-point; keep "
                "the outer window dis_win_max below that value" % e_max)
        self.log.warning("%s", "\n".join(lines))
        return n_bands, e_max

    def write_mmn(self, file_mmn):
        """Write overlap matrices to file in wannier90 format."""
        if not self.kd.serial:
            raise NotImplementedError("write_mmn needs every k-point on one rank")
        with open(file_mmn, "w") as fp:
            fp.write("Mmn created by mmn.py\n")
            fp.write("{} {} {}\n".format(self.num_bands, self.nk, self.nb))
            for ik, ib in itertools.product(range(self.nk), range(self.nb)):
                k = self.sym.full_kpoints[ik]
                b = self.nnkp.bvec_crys[ib]
                ikb = self.kb2k[ik,ib]
                g = k + b - self.sym.full_kpoints[ikb]
                fp.write("{0}  {1}  {2[0]}  {2[1]}  {2[2]}\n".format(ik+1, ikb+1, np.round(g).astype("int")))
                # loop order: m (column) outer, n (row) inner  ->  mmn[ik,ib].T.ravel()
                mmn_kb = self.mmn[ik,ib,:,:].T.ravel()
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

        # immn requires symmetry information; a regular mmn can be used with or without
        if ibz and self.sym is None:
            raise Exception("IBZ Mmn requires symmetry information.")

        header = fp.readline()
        if not header:
            raise ValueError("mmn file missing header line")
        self.num_bands, self.nks, self.nb = [ int(x) for x in header.split() ]

        # A plain mmn file covers the full mesh, and only this rank's block of it is
        # kept. The irreducible file is kept whole: any k-point of the full mesh may
        # be expanded from any irreducible one.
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

    def _mmn_full_klist(self):
        if self.sym is None:
            assert self.nks == self.nnkp.nk
        else:
            assert self.sym.nkf == self.nnkp.nk
        self.nk = self.nnkp.nk   # nk for full k list
        assert self.nb == self.nnkp.nb

        self.kb2k = - np.ones([self.nk, self.nb], dtype=int)  # -1 becomes non-negative when defined
        ####### simple case (without symmetry) #######
        if self.sym is None:
            # Reorder one k-point at a time to avoid duplicating the full
            # MMN array, which can be large for many bands and k-points.
            for ik in range(self.nk):
                # kb2k is needed for every k-point, the blocks only for the local ones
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
            mmn = np.zeros([self.kd.nk_loc, self.nb, self.num_bands, self.num_bands], dtype=complex)

            bvec_equiv = self.sym.kpoint_equiv_info(self.nnkp.bvec_crys)
            for ikf, kf in enumerate(self.sym.full_kpoints):
                if not self.kd.is_local(ikf):
                    # kb2k is needed for every k-point, the expansion only for the local ones
                    for ibf, bf in enumerate(self.nnkp.bvec_crys):
                        self.kb2k[ikf,ibf] = self.sym.search_ik_full(kf + bf)
                    continue
                il = ikf - self.kd.k0
                # s[isym] . irr_k[iki] = full_k[ikf]
                iki = self.sym.equiv[ikf]
                isym1 = self.sym.equiv_sym[ikf]
                ki = self.sym.irr_kpoints[iki]
                for ibf, bf in enumerate(self.nnkp.bvec_crys):
                    ## s[isym] . bvec[ibi] ~= bvec[ bvec_equiv[ibf,isym1] ]  i.e. S.bi = bf
                    ibi = bvec_equiv[ibf,isym1]
                    bi = self.nnkp.bvec_crys[ibi]
                    ikbi = self.sym.search_ik_full(ki + bi)
                    ikbf = self.sym.search_ik_full(kf + bf)
                    isym2 = self.sym.equiv_sym[ikbi]
                    isym3 = self.sym.equiv_sym[ikbf]
                    # g[isym2]^-1 g[isym1]^-1 g[isym3] = s[isym,:,:], ft[isym,:,:] + tdiff
                    isym, factor, tdiff = self.sym.search_symop( [[isym2, -1], [isym1, -1], [isym3, 1]] )

                    ikbi_eq = self.sym.equiv[ ikbi ]

                    if np.sum(np.abs(self.sym.repmat[ikbi_eq,isym,:,:])) < 1e-5:
                        print(ikbi)
                        print(ikbi_eq)

                    self.kb2k[ikf,ibf] = ikbf
                    if self.sym.t_rev[isym2] == 1:
                        mmn[il,ibf,:,:] = np.einsum("mn,np->mp", self.mmn[iki,ibi,:,:], np.conj(self.sym.repmat[ikbi_eq,isym,:,:]), optimize=True) * factor
                    else:
                        mmn[il,ibf,:,:] = np.einsum("mn,np->mp", self.mmn[iki,ibi,:,:], self.sym.repmat[ikbi_eq,isym,:,:], optimize=True) * factor
                    if self.sym.t_rev[isym1] == 1:
                        mmn[il,ibf,:,:] = np.conj(mmn[il,ibf,:,:])

                    # e^{-i b_i T} 
                    #   from g0^-1 e^{-i b_f r} => e^{i b_i r} g0^-1 x e^{-i b_i T}
                    # e^{i (k_i+b_i) Tdiff}
                    #   from h = g0^-1(ki+bi) g0^-1(kf) g0(kf+bf)
                    kbi_eq = self.sym.irr_kpoints[ikbi_eq]
                    arg1 = - np.dot(bi, self.sym.ft[isym1,:])
                    arg2 = - np.dot(kbi_eq, tdiff)
                    if self.sym.t_rev[isym2] == 1:
                        arg2 *= -1
                    if self.sym.t_rev[isym1] == 1:
                        arg1 *= -1
                        arg2 *= -1
                    if self.sym.t_rev[isym] == 1:
                        arg2 *= -1
                    phase = np.exp( 2j*np.pi* (arg1 + arg2) )
                    mmn[il,ibf,:,:] *= phase

            self.mmn = mmn

        assert np.all( self.kb2k[:,:] >= 0 )  # check all kb2k is defined

