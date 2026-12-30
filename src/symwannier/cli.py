#!/usr/bin/env python
"""
symwannier - Symmetry-adapted Wannier tools
"""

import argparse
from symwannier import expand_wannier_inputs, wannierize, hr_irr, make_nnkp, targets, band_representations

def main():
    parser = argparse.ArgumentParser(
        prog="symwannier",
        description="symwannier - Symmetry-adapted Wannier tools",
    )

    subparsers = parser.add_subparsers(dest="command", help="Subcommands")

    subparsers.add_parser("nnkp", help="Write prefix.nnkp from prefix.win, as wannier90.x -pp", add_help=False)

    expand_parser = subparsers.add_parser("expand", help="Expand input files using symmetry information", add_help=False)

    wannier_parser = subparsers.add_parser("wannierize", help="Perform Wannierization using symmetry inputs", add_help=False)

    subparsers.add_parser("compare-targets", help="Compare candidate projections for the bands (experimental)", add_help=False)

    subparsers.add_parser("find-targets", help="Find centers and orbitals that the bands allow (experimental)", add_help=False)

    subparsers.add_parser("expand-hr", help="Write prefix_hr.dat from prefix_hr_irr.h5", add_help=False)

    subparsers.add_parser("show-hr", help="Print prefix_hr_irr.h5 as text", add_help=False)

    args, remainder = parser.parse_known_args()

    if args.command == "nnkp":
        make_nnkp.main(remainder, for_cli=True)
    elif args.command == "expand":
        expand_wannier_inputs.main(remainder, for_cli=True)
    elif args.command == "wannierize":
        wannierize.main(remainder, for_cli=True)
    elif args.command == "compare-targets":
        targets.main(remainder, for_cli=True)
    elif args.command == "find-targets":
        band_representations.main(remainder, for_cli=True)
    elif args.command == "expand-hr":
        hr_irr.main(remainder, for_cli=True)
    elif args.command == "show-hr":
        hr_irr.main_show(remainder, for_cli=True)
    else:
        parser.print_help()
