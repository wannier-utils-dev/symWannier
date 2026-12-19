#!/usr/bin/env python
"""
Expand Wannier input files using symmetry information:
prefix.immn, prefix.iamn, prefix.ieig, prefix.isym => prefix.mmn, prefix.amn, prefix.eig
"""

import os
import sys
import argparse
import logging

from symwannier.nnkp import Nnkp
from symwannier.sym import Sym
from symwannier.amn import Amn
from symwannier.mmn import Mmn
from symwannier.eig import Eig
from symwannier.win import Win
from symwannier.dmn import Dmn
from symwannier.spn import Spn
from symwannier.kdist import world_comm
from symwannier.wannierize import _LevelFormatter

def main(argv=None, for_cli=False):
    """Expand symmetry-reduced Wannier input files to full k-point sets.

    Parameters
    ----------
    argv : list, optional
        Command-line arguments.
    for_cli : bool, optional
        Whether called from CLI.
    """
    if argv is None:
        argv = sys.argv[1:]
    progname = "symwannier expand" if for_cli else "python expand_wannier_inputs.py"

    handler = logging.StreamHandler()
    handler.setFormatter(_LevelFormatter("%(message)s"))
    logging.basicConfig(level=logging.INFO, handlers=[handler])
    log = logging.getLogger(__name__)

    parser = argparse.ArgumentParser(
        prog=progname,
        description="Expand Wannier input files using symmetry information."
    )

    parser.add_argument(
        "--dmn",
        action="store_true",
        help="Also write prefix.dmn for wannier90's site_symmetry"
    )

    parser.add_argument(
        "--spn",
        action="store_true",
        help="Also expand prefix.ispn to prefix.spn"
    )

    parser.add_argument(
        "prefix",
        help="Prefix name of input/output files"
    )

    args = parser.parse_args(argv)
    prefix = args.prefix

    # the expansion is not distributed: on several ranks every one of them would
    # write the same files at once
    if world_comm() is not None:
        raise RuntimeError("symwannier expand runs on a single rank; start it without mpirun")

    nnkp = Nnkp(file_nnkp=prefix+".nnkp", log=log)
    sym = Sym(file_sym=prefix+".isym", nnkp=nnkp, log=log)

    # Eig
    log.info(f"{prefix}.ieig => {prefix}.eig")
    eig = Eig(file_eig=prefix+".ieig", sym=sym, log=log)
    eig.write_eig(prefix+".eig")

    # Amn
    log.info(f"{prefix}.iamn => {prefix}.amn")
    amn = Amn(file_amn=prefix+".iamn", sym=sym, nnkp=nnkp, log=log)
    amn.write_amn(prefix+".amn")

    # Mmn
    log.info(f"{prefix}.immn => {prefix}.mmn")
    mmn = Mmn(file_mmn=prefix+".immn", nnkp=nnkp, sym=sym, log=log)
    mmn.write_mmn(prefix+".mmn")

    # which bands the expansion reproduces, and the outer window that keeps to them.
    # wannier90.x takes the window from prefix.win; without disentanglement, or
    # without the file, every band counts as used
    window = None
    if os.path.exists(prefix + ".win"):
        try:
            win = Win(prefix, log=log)
        except ValueError as e:
            log.warning("%s.win could not be read (%s); every band counts as used", prefix, e)
        else:
            if mmn.num_bands > win.num_wann:
                window = (win.dis_win_min, win.dis_win_max if win.has_dis_win_max else None)
    mmn.check_bands(eig=eig.eig, window=window)

    # Spn
    if args.spn:
        log.info(f"{prefix}.ispn => {prefix}.spn")
        spn = Spn(file_spn=prefix+".ispn", nnkp=nnkp, sym=sym, log=log)
        spn.write_spn(prefix+".spn")

    # Dmn
    if args.dmn:
        log.info(f"{prefix}.isym => {prefix}.dmn")
        dmn = Dmn(nnkp=nnkp, sym=sym, amn=amn, log=log)
        dmn.check(amn.amn)
        dmn.write_dmn(prefix+".dmn")

if __name__ == '__main__':
    main()
