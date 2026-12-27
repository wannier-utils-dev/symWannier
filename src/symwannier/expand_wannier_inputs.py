#!/usr/bin/env python
"""
Expand Wannier input files using symmetry information:
prefix.immn, prefix.iamn, prefix.ieig, prefix.isym => prefix.mmn, prefix.amn, prefix.eig
"""

import os
import sys
import argparse

from symwannier.nnkp import Nnkp
from symwannier.sym import Sym
from symwannier.amn import Amn
from symwannier.mmn import Mmn
from symwannier.eig import Eig
from symwannier.win import Win
from symwannier.dmn import Dmn
from symwannier.spn import Spn
from symwannier.kdist import world_comm
from symwannier.timedata import TimeData
from symwannier.wannierize import _console_logging, _report_end, _report_start, _section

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
        "--basis", default=None, metavar="FILE",
        help="Write prefix.amn (and prefix.dmn) in the basis FILE gives to whole "
             "shells of the projections, as symwannier wannierize --basis"
    )

    parser.add_argument(
        "prefix",
        help="Prefix name of input/output files"
    )

    args = parser.parse_args(argv)

    # the expansion is not distributed: on several ranks every one of them would
    # write the same files at once
    if world_comm() is not None:
        raise RuntimeError("symwannier expand runs on a single rank; start it without mpirun")

    with _console_logging() as log:
        expand(args.prefix, progname, argv, log, dmn=args.dmn, spn=args.spn, basis=args.basis)


def expand(prefix, progname, argv, log, dmn=False, spn=False, basis=None):
    """Read the IBZ files of prefix, write the full-BZ ones, and report it as
    wannierize does: sections, the files written and the time of each step."""
    _report_start(progname, argv)
    time = TimeData(log=log)

    _section("Input")
    # reading includes the expansion to the full BZ
    with time.clock("read"):
        with time.clock("nnkp, isym"):
            nnkp = Nnkp(file_nnkp=prefix+".nnkp", log=log)
            sym = Sym(file_sym=prefix+".isym", nnkp=nnkp, log=log)
        with time.clock("ieig"):
            eig = Eig(file_eig=prefix+".ieig", sym=sym, log=log)
        basis_change = None
        if basis is not None:
            from symwannier.basis import read_basis
            basis_change = read_basis(basis, nnkp,
                                      Win(prefix, log=log) if os.path.exists(prefix + ".win") else None,
                                      log=log)
            if basis_change.sites:
                # wannier90.x takes the projection centres from the win file
                raise ValueError("{}: site lines give trial functions on other centres, which "
                                 "wannier90.x does not know of; use symwannier wannierize -s / -S "
                                 "--basis".format(basis))
            if basis_change.sort_ud:
                # wannier90.x takes the projection centres in the order of the win file
                raise ValueError("{}: legacy-sort-ud reorders the projections, possibly across "
                                 "sites, while wannier90.x keeps the order of the win file; "
                                 "symwannier expand does not take it".format(basis))
        with time.clock("iamn"):
            amn = Amn(file_amn=prefix+".iamn", sym=sym, nnkp=nnkp, log=log, basis=basis_change)
        with time.clock("immn"):
            mmn = Mmn(file_mmn=prefix+".immn", nnkp=nnkp, sym=sym, log=log)
        if spn:
            with time.clock("ispn"):
                spin = Spn(file_spn=prefix+".ispn", nnkp=nnkp, sym=sym, log=log)

    # which bands the expansion reproduces, and the outer window that keeps to them.
    # wannier90.x takes the window from prefix.win; without disentanglement, or
    # without the file, every band counts as used
    with time.clock("check bands"):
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

    _section("Output")
    written = []
    files = [("eig", eig.write_eig), ("amn", amn.write_amn), ("mmn", mmn.write_mmn)]
    if spn:
        files.append(("spn", spin.write_spn))
    with time.clock("write"):
        for ext, write in files:
            with time.clock(ext):
                write(prefix + "." + ext)
            written.append(prefix + "." + ext)
    if dmn:
        with time.clock("dmn"):
            d = Dmn(nnkp=nnkp, sym=sym, amn=amn, log=log)
            d.check(amn.amn)
            d.write_dmn(prefix+".dmn")
        written.append(prefix+".dmn")
    log.info("Output written:")
    for file_name in written:
        log.info("  %s", file_name)

    _section("Timing [s]")
    time.show_all()
    _report_end()

if __name__ == '__main__':
    main()
