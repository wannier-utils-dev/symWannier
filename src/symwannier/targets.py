#!/usr/bin/env python
"""Compare candidate projections (centers and orbitals) for the bands of one DFT run.

symwannier compare-targets prefix FILE: for each candidate of FILE, whether the bands can
have Wannier functions with these centers and this symmetry, and how localized the most
localized ones are (spectral.py). prefix.immn, .isym, .ieig and .nnkp are read once;
prefix.iamn is not needed. FILE holds the candidates as

    [name]
    lines of a projections block of the win file, or f=X,Y,Z:p:rep=N

as symwannier find-targets writes it, or by hand. rep=N: the N-th representation of the site
group in the shell, on the whole orbit of the position (band_representations.py).
"""

import argparse
import contextlib
import copy
import io
import json
import logging
import os
import sys

import numpy as np

from symwannier.make_nnkp import NnkpError
from symwannier.spectral import _polar
from symwannier.timedata import TimeData
from symwannier.wannierize import (Wannierize, _console_logging, _print, _print_row, _report_end, _report_start,
                                   _section)


def read_targets(file_targets):
    """[(name, lines of the projections block)] of a file of candidates."""
    targets = []
    with open(file_targets) as fp:
        for raw in fp:
            line = raw.split("!")[0].split("#")[0].strip()
            if not line:
                continue
            if line.startswith("["):        # a projection line never starts with a bracket
                if not line.endswith("]") or not line[1:-1].strip():
                    raise ValueError("{}: {!r} is not \"[name]\"".format(file_targets, raw.strip()))
                targets.append((line[1:-1].strip(), []))
            elif not targets:
                raise ValueError("{}: {!r} comes before the first [name]".format(file_targets, raw.strip()))
            else:
                targets[-1][1].append(line)
    names = [name for name, _ in targets]
    for name, lines in targets:
        if not lines:
            raise ValueError("{}: no projections for [{}]".format(file_targets, name))
        if names.count(name) > 1:
            raise ValueError("{}: [{}] is given more than once".format(file_targets, name))
    if not targets:
        raise ValueError("{}: no candidates".format(file_targets))
    return targets


def subspace_asymmetry(sym, u):
    """Largest deviation of the projectors P = u u^dagger, u on the full mesh, from the
    symmetry: g P g^-1 = P for the little group, and P of a star that of its irreducible
    k-point (conjugated for time reversal), as the bands there are its images."""
    proj = u @ np.conj(u).swapaxes(1, 2)
    irr = proj[sym.iks2ik]
    images = irr[sym.equiv]
    anti = sym.t_rev[sym.equiv_sym] == 1
    images[anti] = np.conj(images[anti])
    out = np.max(np.abs(proj - images))
    for iks, p in enumerate(irr):
        for g in sym.little_group(iks):
            d = sym.repmat[iks, g]
            out = max(out, np.max(np.abs(d @ (np.conj(p) if sym.t_rev[g] == 1 else p) @ np.conj(d.T) - p)))
    return out


def read_target(text):
    """(name, lines) of FILE:NAME, or of the only candidate of FILE."""
    file_targets, name = text, None
    if not os.path.exists(text) and ":" in text:
        file_targets, name = text.split(":", 1)
    targets = read_targets(file_targets)
    names = [n for n, _ in targets]
    if name is None and len(targets) > 1:
        raise ValueError("{} has {} targets: give one, {}:NAME (NAME: {})".format(
            file_targets, len(targets), file_targets, ", ".join(names)))
    if name is not None and name not in names:
        raise ValueError("{}: no target [{}] (there are: {})".format(file_targets, name, ", ".join(names)))
    return targets[0 if name is None else names.index(name)]


@contextlib.contextmanager
def quiet():
    """No output of the runs inside."""
    logger = logging.getLogger("symwannier")
    level = logger.level
    logger.setLevel(logging.ERROR)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            yield
    finally:
        logger.setLevel(level)


class TargetComparison(Wannierize):
    """The data of a run, for several sets of projections."""

    def __init__(self, prefix, **kwargs):
        super().__init__(prefix, lsite_sym=True, target="win", **kwargs)

    def _default_num_wann(self):
        self.target = None      # the number of the win file is not that of a candidate
        super()._default_num_wann()

    def _setup_spectral(self, lines=None, functions=None):
        # the projections of the win file are not a candidate
        self._blank_amn()

    def candidate(self, lines=None, functions=None):
        """A Wannierize for the projections of lines, or for functions, (centers, rotation
        matrices); the overlaps are shared."""
        wann = copy.copy(self)
        wann.__class__ = Wannierize
        wann.win, wann.nnkp, wann.sym = copy.copy(self.win), copy.copy(self.nnkp), copy.copy(self.sym)
        wann.win._settings = dict(self.win._settings)
        wann.time = TimeData(log=self.log)
        wann._setup_spectral(lines, functions)
        wann._setup_guide_centres()
        wann._write_output = lambda: None
        return wann

    def compare(self, name, lines=None, minimize=False, functions=None):
        """The result for one candidate, a dict. "reason" tells why there are no functions:
        "representations", "frozen bands", "dependent" or "error"; "message" explains it.
        "status" of the minimization is that of Wannierize, or "asymmetric subspace" if the
        disentanglement broke the symmetry (the result then means nothing), or "other
        subspace" if it chose, at some k-point, states without overlap with the functions."""
        result = {"name": name, "projections": None if lines is None else list(lines),
                  "possible": False}
        try:
            with quiet():
                wann = self.candidate(lines, functions)
                if not minimize:
                    wann.win.dis_num_iter = wann.win.num_iter = 0
                elif wann.win.num_iter == 0:
                    wann.win.num_iter = 200     # the default of num_iter
                wann.run()
        except (ValueError, NnkpError) as e:
            result.update(reason=getattr(e, "reason", "error"), message=str(e))
            return result
        status = wann._min_status
        if minimize and wann.disentangle:
            # the disentanglement minimizes Omega_I without the symmetry: it can break it, or
            # leave the representations of the projections
            u = _polar(wann.amn.amn)
            overlap = np.linalg.svd(np.conj(wann.Umat_opt).swapaxes(1, 2) @ u, compute_uv=False)
            if subspace_asymmetry(wann.sym, wann.Umat_opt) > 1e-2:
                status = "asymmetric subspace"
            elif np.min(overlap) < 1e-3:
                status = "other subspace"
        info = wann.spectral_info
        functions = info["functions"]
        shift = wann.r.real - wann.amn.projection_centers @ wann.nnkp.a
        result.update(
            possible=True, num_wann=int(wann.num_wann),
            localization=float(sum(f["dimension"] * f["orbit"] * f["value"] for f in functions) / wann.num_wann),
            localization_orthonormal=info["localization_orthonormal"],
            min_singular_value=info["min_singular_value"],
            omega_start=float(wann._history[0][1]), omega=float(sum(wann.omega_parts)),
            status=status, max_center_shift=float(np.max(np.linalg.norm(shift, axis=1))),
            centres=wann.r.real.tolist(), spreads=wann.spreads.real.tolist())
        return result


def compare_targets(prefix, targets, minimize=False, callback=None, log=None):
    """The results (TargetComparison.compare) for targets, [(name, lines)]."""
    data = TargetComparison(prefix, log=log)
    results = []
    for name, lines in targets:
        results.append(data.compare(name, lines, minimize))
        if callback is not None:
            callback(results[-1])
    return results


def main(argv=None, for_cli=False):
    if argv is None:
        argv = sys.argv[1:]
    progname = "symwannier compare-targets" if for_cli else "python targets.py"
    parser = argparse.ArgumentParser(
        prog=progname,
        description="(experimental) Compare candidate projections for the bands of prefix.immn, "
                    "prefix.isym and prefix.ieig, with the windows of prefix.win: whether symmetry-"
                    "adapted Wannier functions with these centers are possible, and their spread.")
    parser.add_argument("--minimize", action="store_true",
                        help="Also disentangle and minimize the spread, as wannierize -S (default: the "
                             "spread of the most localized functions about the centers)")
    parser.add_argument("-o", "--output", metavar="FILE", help="Also write the results to FILE (JSON)")
    parser.add_argument("prefix", help="Prefix of the input files")
    parser.add_argument("targets", metavar="FILE",
                        help="The candidates: [name], then lines as in the projections block")
    args = parser.parse_args(argv)

    with _console_logging() as log:
        _report_start(progname, argv)
        try:
            targets = read_targets(args.targets)
            width = max(len("target"), *(len(name) for name, _ in targets))
            rows = []

            def show(r):
                if not rows:
                    _section("Candidates")
                    _print("  {:{w}s} {:>4s} {:>9s} {:>8s} {:>10s}{} {:>7s}".format(
                        "target", "num", "<(r-c)^2>", "min s.v.", "Omega",
                        " {:>10s}".format("minimized") if args.minimize else "", "shift", w=width))
                rows.append(r)
                if not r["possible"]:
                    _print("  {:{w}s} no: {}".format(
                        r["name"], r["reason"] if r["reason"] != "error" else "see below", w=width))
                    return
                _print("  {:{w}s} {:4d} {:9.4f} {:8.3f} {:10.4f}{} {:7.4f}{}".format(
                    r["name"], r["num_wann"], r["localization"], r["min_singular_value"], r["omega_start"],
                    " {:10.4f}".format(r["omega"]) if args.minimize else "", r["max_center_shift"],
                    " (a)" if args.minimize and r["status"] != "converged" else "", w=width))

            results = compare_targets(args.prefix, targets, args.minimize, show, log)
        except (ValueError, NnkpError, OSError) as e:
            log.error("%s", e)
            sys.exit(1)
        _print()
        rows = [("<(r-c)^2>", "mean periodic (r-c)^2, c the center; per function (Ang^2)"),
                ("min s.v.", "smallest singular value of A(k); small: nearly dependent"),
                ("Omega", "total spread before the minimization (Ang^2)")]
        if args.minimize:
            rows.append(("minimized", "total spread after the minimization (Ang^2)"))
        rows.append(("shift", "largest distance of a Wannier center from its target (Ang)"))
        for name, text in rows:
            _print_row(name, text, 11)
        _print()
        log.info("  Omega of different numbers of functions, <(r-c)^2> of different orbitals do not compare")
        for r in results:
            if args.minimize and r["possible"] and r["status"] != "converged":
                log.info("  (a) %s: %s%s", r["name"], r["status"], " after the disentanglement: the "
                         "minimized Omega has no meaning; set the windows, or dis_num_iter = 0"
                         if r["status"] == "asymmetric subspace" else "")
        bad = [r for r in results if not r["possible"]]
        if bad:
            _section("Why not")
            for r in bad:
                log.info("%s: %s", r["name"], r["message"])
        if args.output:
            with open(args.output, "w") as fp:
                json.dump(results, fp, indent=1)
                fp.write("\n")
            _section("Output")
            log.info("Output written:")
            log.info("  %s", args.output)
        _report_end()


if __name__ == "__main__":
    main()
