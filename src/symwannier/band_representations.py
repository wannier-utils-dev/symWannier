#!/usr/bin/env python
"""Find the centers and representations that Wannier functions of given bands can have.

symwannier find-targets prefix: the band representations induced from the representations
of the site groups are combined so that they match those of the bands at the irreducible
k-points, m(frozen) <= sum_i n_i m_i <= m(window) for each representation of each little
group (topological quantum chemistry: B. Bradlyn et al., Nature 547, 298 (2017); for a
window: J. Qiao, G. Cistaro and N. Marzari, arXiv:2612.38492). No tables are used: the
representations come from the matrices of prefix.isym, those of the sites from s, p, d and
f functions. The combinations are found by integer programming, the most localized ones
(spectral.py) first.
"""

import argparse
import copy
import itertools
import json
import logging
import re
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp, minimize

from symwannier.amn import Amn
from symwannier.make_nnkp import read_atoms, read_projections
from symwannier.orbitals import operation_matrices
from symwannier.spectral import (BlockLocalization, LocalizationOperator, SpectralError,
                                 SymmetryAction, _Channel, _check_window, _same_center,
                                 band_matrices, irreducible_parts, link_weights, lowest_functions)
from symwannier.targets import TargetComparison, quiet
from symwannier.wannierize import (_console_logging, _print, _print_row, _report_end, _report_start,
                                   _section)

_NAMES = ["s", "pz", "px", "py", "dz2", "dxz", "dyz", "dx2-y2", "dxy",
          "fz3", "fxz2", "fyz2", "fz(x2-y2)", "fxyz", "fx(x2-3y2)", "fy(3x2-y2)"]
_SHELLS = [slice(0, 1), slice(1, 4), slice(4, 9), slice(9, 16)]


# ---- positions

def site_operations(sym, position, tol=1e-4):
    """The operations that keep a position up to a lattice vector."""
    shift = np.array([sym.apply_r(g, position) for g in range(sym.nsym)]) - position
    return np.flatnonzero(np.all(np.abs(shift - np.round(shift)) < tol, axis=1))


def orbit(sym, position, tol=1e-4):
    """The positions equivalent to position in the cell, itself first, and for each an
    operation that takes position there."""
    out, ops = [np.asarray(position, dtype=float)], [None]
    for g in range(sym.nsym):
        x = sym.apply_r(g, position)
        if not any(np.all(np.abs(x - y - np.round(x - y)) < tol) for y in out):
            out.append(x - np.floor(x + tol))
            ops.append(g)
    return np.array(out), ops


def special_positions(sym, grid=48):
    """One position of each orbit of isolated special positions: those that no line, plane or
    volume of positions with the same site group contains. They differ from each other by
    simple fractions of the lattice vectors: they are looked for on a grid through one
    of them, wherever the origin of the cell is."""
    origin = _one_special_position(sym)
    if origin is None:
        return []
    n = np.arange(grid) / grid
    r = np.array(np.meshgrid(n, n, n, indexing="ij")).reshape(3, -1).T + origin
    r = r - np.floor(r + 1e-9)
    r[np.abs(r) < 1e-9] = 0
    keep = np.zeros((len(r), sym.nsym), dtype=bool)
    for g in range(sym.nsym):
        shift = r @ (sym.s[g] - np.eye(3)) - sym.ft[g]
        keep[:, g] = np.all(np.abs(shift - np.round(shift)) < 1e-4, axis=1)
    groups, first, inverse = np.unique(keep, axis=0, return_index=True, return_inverse=True)
    inverse = np.ravel(inverse)
    out = []
    for i, group in enumerate(groups):
        # directions that every operation of the site group leaves as they are
        fixed = np.mean(sym.s[group], axis=0)
        if np.linalg.norm(fixed) > 1e-6:
            continue
        for x in r[inverse == i]:
            if not any(_equivalent(sym, x, y) for y in out):
                out.append(x)
    return sorted(out, key=lambda x: (len(orbit(sym, x)[0]), tuple(x)))


def _one_special_position(sym):
    """A position that one operation, or two together, keep and no neighbor of it; or None."""
    s = sym.s - np.eye(3)       # r s - ft = r + L: r (s - 1) = ft + L
    for g in range(sym.nsym):
        if abs(np.linalg.det(s[g])) > 1e-6:
            return np.linalg.solve(s[g].T, sym.ft[g])
    cells = np.array(np.meshgrid(*[np.arange(-2, 3)] * 3)).reshape(3, -1).T
    for g in range(sym.nsym):
        for h in range(g):
            m = np.hstack([s[g], s[h]])
            if np.linalg.matrix_rank(m) < 3:
                continue
            right = np.hstack([np.repeat(sym.ft[g] + cells, len(cells), axis=0),
                               np.tile(sym.ft[h] + cells, (len(cells), 1))])
            r = right @ np.linalg.pinv(m)
            good = np.flatnonzero(np.max(np.abs(r @ m - right), axis=1) < 1e-6)
            if len(good):
                return r[good[0]]
    return None


def _equivalent(sym, x, y, tol=1e-4):
    images = x @ sym.s - sym.ft - y
    return bool(np.any(np.all(np.abs(images - np.round(images)) < tol, axis=1)))


def symmetric_position(sym, position, a, tol=0.1):
    """The position that the operations moving this one by less than tol (Ang) keep."""
    x = np.array(position, dtype=float)
    images = x @ sym.s - sym.ft
    images -= np.round(images - x)
    near = images[np.linalg.norm((images - x) @ a, axis=1) < tol]
    y = np.mean(near, axis=0)
    # not if they are no group, e.g. some of them just beyond tol
    return y if len(site_operations(sym, y)) >= len(near) else x


def localized_positions(mmn, kb2k, nnkp, sym, window=None, starts=60, seed=1234):
    """Centers t of the most localized functions of the bands, without a symmetry of the
    functions given: the local minima over t of the lowest eigenvalue of P V_t P (spectral.py).

    mmn is that of the full mesh, window [nk, num_bands] the bands to take. The minima are
    reached from random positions: all together first (_descend), then one by one from the
    inequivalent ones. Returns [(value, position)], inequivalent, lowest first.
    """
    w, _ = link_weights(nnkp)
    bvec = nnkp.bvec
    rng = np.random.default_rng(seed)

    def lowest(t, v0):
        e, c = lowest_functions(mmn, kb2k, w, bvec, t, window, v0.shape[2], v0)
        z = np.einsum("km,kbm->b", np.conj(c[:, :, 0]), (mmn @ c[kb2k][..., :1])[..., 0])
        return e[0], 2 * (w * np.imag(np.exp(1j * bvec @ t) * z)) @ bvec, c

    found = []
    points = rng.random((starts, 3)) @ nnkp.a
    points, functions = _descend(BlockLocalization(mmn, kb2k, w, bvec, window), sym, points, nnkp.a)
    done = []
    for start, last in zip(points, functions):
        x = start @ np.linalg.inv(nnkp.a)
        if any(_near(sym, x, y, nnkp.a) for y in done + [y for _, y in found]):
            continue
        done.append(x)

        def value(t):
            nonlocal last
            e, gradient, last = lowest(t, last)
            return e, gradient

        res = minimize(value, start, jac=True, method="BFGS", options={"gtol": 1e-3})
        if np.linalg.norm(res.jac) > 1e-2:      # no minimum was reached
            continue
        x = position = res.x @ np.linalg.inv(nnkp.a)
        for tol in (0.1, 0.01, 0.001):
            # a symmetric position next to it, unless the minimum is off that
            y = symmetric_position(sym, position, nnkp.a, tol)
            if lowest(y @ nnkp.a, last)[0] < res.fun + 1e-5:
                x = y
                break
        if not any(_near(sym, x, y, nnkp.a) for _, y in found):
            x = x - np.floor(x + 1e-9)
            x[np.abs(x) < 1e-9] = 0
            found.append((float(res.fun), x))
    return sorted(found, key=lambda f: f[0])


FOLLOWED = 4        # functions about a point, kept from one position of it to the next


def _descend(solver, sym, points, a, rounds=60, tol=0.002):
    """Move points (Cartesian) towards the minima over t of the lowest value: t to the center
    of the lowest function about t, for which <V_t> is smaller there, and again, until all
    move by less than tol (Ang). Points that meet, up to the symmetry, are taken once.
    Returns them with their functions, the lowest first."""
    mmn, kb2k, w, bvec = solver.args
    functions = last = None
    accuracy = 0.05         # of the functions; higher when the points hardly move
    for _ in range(rounds):
        # one more function, drawn at random each time: another one can become the lowest
        values, functions = solver.lowest(points, min(FOLLOWED, solver.size), accuracy, functions,
                                          extra=1, needed=1)
        c, x = functions[..., 0], points @ np.linalg.inv(a)
        z = sum(np.einsum("kmt,kbmt->bt", np.conj(c[k:k+1]), mmn[k:k+1] @ c[kb2k[k:k+1]])
                for k in range(len(c)))
        move = -np.einsum("b,bt,bi->ti", w, np.imag(np.exp(1j * bvec @ points.T) * z), bvec)
        # the lowest first; of points that met, or equivalent ones, only that
        keep = []
        for i in np.argsort(values[:, 0]):
            if not any(_near(sym, x[i], x[j], a, 0.03) for j in keep):
                keep.append(i)
        points, move, functions = points[keep], move[keep], functions[:, :, keep]
        size = np.max(np.linalg.norm(move, axis=1), initial=0)
        if size < tol and accuracy < 0.05:
            break
        if size < 5 * tol:
            accuracy = 0.005
        step = move
        if last is not None:        # longer steps along a flat valley (Barzilai and Borwein)
            before, move0 = last[0][keep], last[1][keep]
            change = np.sum(before * (move0 - move), axis=1)
            length = np.sum(before**2, axis=1) / np.where(change > 0, change, np.inf)
            step = move * np.clip(length, 1, 10)[:, None]
            step *= np.minimum(1, 0.3 / np.maximum(np.linalg.norm(step, axis=1), 1e-30))[:, None]
        points, last = points + step, (step, move)
    return points, functions.transpose(2, 0, 1, 3)


def _near(sym, x, y, a, tol=0.1):
    """Is a position within tol (Ang) of one of the orbit of the other?"""
    d = x @ sym.s - sym.ft - y
    return bool(np.min(np.linalg.norm((d - np.round(d)) @ a, axis=1)) < tol)


def connected(sym, x, y, tol=1e-4):
    """Can x be moved to a position of the orbit of y with the site group unchanged, along a
    line, a plane or anywhere? Then both have the same band representations."""
    def shifts(r):
        ops = site_operations(sym, r, tol)
        return ops, np.round(r @ sym.s[ops] - sym.ft[ops] - r)

    ops, shift = shifts(x)
    cells = np.array(np.meshgrid(*[np.arange(-2, 3)] * 3)).reshape(3, -1).T
    for z in orbit(sym, y, tol)[0]:
        ops2, shift2 = shifts(z)
        if not np.array_equal(ops, ops2):
            continue
        # z + cell with the same lattice vectors: every position between has them, too
        move = shift2[:, None] + cells @ (sym.s[ops] - np.eye(3))        # [ops, cells, 3]
        if np.any(np.all(np.abs(move - shift[:, None]) < tol, axis=(0, 2))):
            return True
    return False


# ---- representations of the sites

class BandRepresentation:
    """An irreducible representation of the site group of a position, on its orbit.

    copies: [(shell, number, functions)], where it is found in the s, p, d and f shells
    (times the spin); number: of the representation in the shell (site_representations).
    centers [n, 3], rotmat [nsym, n, n]: as those of projections, n = dim * len(orbit), for
    the functions of the first copy.
    """

    def __init__(self, sym, position, copies, harmonics):
        self.position = np.asarray(position, dtype=float)
        self.positions, takes = orbit(sym, position)
        self.sym, self.harmonics, self.copies, self._takes = sym, harmonics, copies, takes
        shell, _, first = copies[0]
        self.dim = first.shape[1]
        num, functions = len(self.positions), self.on_orbit(shell, first)
        self.centers = np.repeat(self.positions, self.dim, axis=0)
        n = num * self.dim
        self.rotmat = np.zeros((sym.nsym, n, n), dtype=complex)
        for g in range(sym.nsym):
            for j in range(num):
                x = sym.apply_r(g, self.positions[j]) - self.positions
                i = int(np.flatnonzero(np.all(np.abs(x - np.round(x)) < 1e-3, axis=1))[0])
                block = np.conj(functions[i].T) @ self._act(shell, g, functions[j])
                block[np.abs(block) < 1e-10] = 0
                self.rotmat[g, i*self.dim:(i+1)*self.dim, j*self.dim:(j+1)*self.dim] = block
        self.label = self.describe([copies[0]])[0]

    def _act(self, shell, g, f):
        return _shell_matrix(self.harmonics, shell, g) @ (np.conj(f) if self.sym.t_rev[g] == 1 else f)

    def on_orbit(self, shell, functions):
        """The functions on every position of the orbit."""
        return [functions if g is None else self._act(shell, g, functions) for g in self._takes]

    def describe(self, copies):
        """(text, lines of a target) of copies of one shell, of any representations here:
        orbitals if they span the same space on every position, else the representations."""
        shell = copies[0][0]
        found = self._orbitals(shell, np.hstack([c[2] for c in copies]))
        if found is not None:
            return found
        if len(copies) > 1:
            text, lines = zip(*(self.describe([c]) for c in copies))
            text = ["{}{}".format("%d " % text.count(x) if text.count(x) > 1 else "", x)
                    for x in dict.fromkeys(text)]
            return " + ".join(text), [x for part in lines for x in part]
        _, number, f = copies[0]
        name = "{}:rep={}".format("spdf"[shell], number)
        return ("{} ({} of {})".format(name, f.shape[1], len(f)),
                ["f={:.8f},{:.8f},{:.8f}:{}".format(*self.position, name)])

    def _orbitals(self, shell, functions):
        names, nspin = _NAMES[_SHELLS[shell]], len(functions) // (2*shell + 1)
        text, lines = None, []
        for x, f in zip(self.positions, self.on_orbit(shell, functions)):
            p = f @ np.conj(f.T)
            # whole orbitals, each with every spin
            q = np.einsum("iaja->ij", p.reshape(len(names), nspin, len(names), nspin)) / nspin
            chosen = np.round(np.diag(q).real)
            if np.max(np.abs(p - np.kron(np.diag(chosen), np.eye(nspin)))) > 1e-4:
                return None
            chosen = np.flatnonzero(chosen == 1)
            whole = len(chosen) == len(names)
            if text is None:
                text = "spdf"[shell] if whole else ",".join(names[i] for i in chosen)
            lines.append("f={:.8f},{:.8f},{:.8f}:{}".format(
                *x, "spdf"[shell] if whole else
                "l={},mr={}".format(shell, ",".join(str(i + 1) for i in chosen))))
        return text, lines


def _shell_matrix(harmonics, shell, g):
    ang, spin = harmonics
    s = _SHELLS[shell]
    return ang[g][s, s] if spin is None else np.kron(ang[g][s, s], spin[g])


def shell_representations(sym, position, shell, harmonics, a, seed=1234):
    """The inequivalent irreducible representations of the site group of position in a shell
    (times the spin): [(characters of the unitary operations, copies)], copies
    [(2l+1)(times 2), dim]. Their order depends only on the operations as rotations in space,
    not on their order in prefix.isym: "rep=N" in a target is the N-th. The spin is that of
    prefix.isym, quantized along the Cartesian z axis."""
    ops = site_operations(sym, position)
    anti = sym.t_rev[ops] == 1
    d = np.array([_shell_matrix(harmonics, shell, g) for g in ops])

    def commuting(h):
        h = np.conj(d).swapaxes(1, 2) @ h @ d
        h[anti] = np.conj(h[anti])
        return np.mean(h, axis=0)

    # a fixed order of the operations, and a fixed sign of their spin parts
    unitary = ops[~anti]
    rot = np.round(np.linalg.inv(a) @ sym.s[unitary] @ a, 3) + 0.0
    order = np.lexsort(rot.reshape(len(rot), 9).T[::-1])
    sign = np.ones(len(unitary))
    if harmonics[1] is not None:
        u = harmonics[1][unitary]
        parts = np.stack([(u[:, 0, 0] + u[:, 1, 1]).real, (u[:, 0, 0] - u[:, 1, 1]).imag,
                          (u[:, 0, 1] + u[:, 1, 0]).imag, (u[:, 0, 1] - u[:, 1, 0]).real], axis=1)
        parts = np.where(np.abs(parts) < 1e-6, 0, np.sign(parts))
        sign = parts[np.arange(len(u)), np.argmax(parts != 0, axis=1)]
    out = []
    for copies in irreducible_parts(commuting, d.shape[1], np.random.default_rng(seed)):
        x = copies[0]
        chi = np.einsum("ia,gij,ja->g", np.conj(x), d[~anti], x, optimize=True)
        key = np.round((chi * sign)[order], 3)
        key = x.shape[1], tuple(-key.real + 0.0), tuple(-key.imag + 0.0)
        out.append((key, chi, _orbital_copies(copies, d, anti)))
    return [(chi, copies) for _, chi, copies in sorted(out, key=lambda c: c[0])]


def _orbital_copies(copies, d, anti):
    """The same copies of a representation, but made of single orbitals where possible."""
    dim = copies[0].shape[1]
    space = np.hstack(copies)
    space = space @ np.conj(space.T)
    out, used = [], np.zeros_like(space)
    for i in np.flatnonzero(np.abs(np.diag(space) - 1) < 1e-6):
        if used[i, i].real > 1e-6:
            continue
        images = d[:, :, i].T           # of a real unit vector
        u, s, _ = np.linalg.svd(images, full_matrices=False)
        x = _clean(u[:, s > 1e-6 * s[0]])
        if x.shape[1] == dim and np.max(np.abs(used @ x)) < 1e-6:
            out.append(x)
            used = used + x @ np.conj(x.T)
    return out if len(out) == len(copies) else [_clean(x) for x in copies]


def site_representations(sym, position, harmonics, a):
    """The inequivalent irreducible representations of the site group of position found in the
    s, p, d and f shells (times the spin), as BandRepresentation, in the order of the shells."""
    found = []
    for shell in range(len(_SHELLS)):
        for number, (chi, copies) in enumerate(shell_representations(sym, position, shell, harmonics, a)):
            copies = [(shell, number + 1, x) for x in copies]
            for other, dim, there in found:
                if dim == copies[0][2].shape[1] and np.allclose(other, chi, atol=1e-4):
                    there += copies
                    break
            else:
                found.append((chi, copies[0][2].shape[1], copies))
    return [BandRepresentation(sym, position, copies, harmonics) for _, _, copies in found]


_PART = re.compile(r"(.+):([spdf]):rep=(\d+)(?::r=\d+)?")


def is_part(line):
    """Is a line of a target a representation in a shell, SITE:SHELL:rep=N (":r=..", to tell
    copies apart, does not matter), instead of a line of wannier90's projections block?"""
    return _PART.fullmatch("".join(line.lower().split())) is not None


def part_functions(lines, sym, a, labels, atoms, log):
    """Centers and rotation matrices of the lines SITE:SHELL:rep=N, on the whole orbits."""
    harmonics = operation_matrices(sym, a)
    parts = []
    for line in lines:
        site, shell, number = _PART.fullmatch("".join(line.lower().split())).groups()
        l = "spdf".index(shell)
        orbits = []
        for p in read_projections([site + ":s"], labels, atoms, np.linalg.inv(a).T, 0, False, log):
            if not any(_equivalent(sym, p.site, x) for x in orbits):
                orbits.append(p.site)
        for x in orbits:
            found = shell_representations(sym, x, l, harmonics, a)
            if not 1 <= int(number) <= len(found):
                raise ValueError("{}: the {} shell has {} representation{} there".format(
                    line.strip(), shell, len(found), "s" if len(found) > 1 else ""))
            parts.append(BandRepresentation(sym, x, [(l, int(number), found[int(number) - 1][1][0])],
                                            harmonics))
    return direct_sum(parts)


def direct_sum(parts):
    """Centers and rotation matrices of several BandRepresentation together."""
    n = sum(len(r.centers) for r in parts)
    rotmat, i = np.zeros((len(parts[0].rotmat), n, n), dtype=complex), 0
    for r in parts:
        j = i + len(r.centers)
        rotmat[:, i:j, i:j] = r.rotmat
        i = j
    return np.concatenate([r.centers for r in parts]), rotmat


def _clean(x):
    """The same space with a basis of unit vectors, if it has one."""
    p = x @ np.conj(x.T)
    unit = np.flatnonzero(np.abs(np.diag(p) - 1) < 1e-6)
    return np.eye(len(x), dtype=complex)[:, unit] if len(unit) == x.shape[1] else x


# ---- multiplicities at the irreducible k-points

class LittleGroupMultiplicities:
    """The representations of the little groups that the bands (of a window) contain."""

    def __init__(self, sym, window=None, frozen=None, seed=1234):
        self.sym = sym
        rng = np.random.default_rng(seed)
        self.unitary, self.characters = [], []     # for each irreducible k
        self.window, self.frozen = [], []
        for iks, (ops, d) in enumerate(band_matrices(sym)):
            anti = sym.t_rev[ops] == 1
            bands = np.arange(sym.nbnd) if window is None else np.flatnonzero(window[iks])
            d = d[:, bands][:, :, bands]

            def commuting(h, d=d, anti=anti):
                h = d @ np.where(anti[:, None, None], np.conj(h), h) @ np.conj(d).swapaxes(1, 2)
                return np.mean(h, axis=0)

            channels = irreducible_parts(commuting, len(bands), rng)
            unitary = d[~anti]
            self.unitary.append(ops[~anti])
            self.characters.append(np.array([
                np.einsum("ia,gij,ja->g", np.conj(c[0]), unitary, c[0], optimize=True) for c in channels]))
            self.window.append(np.array([len(c) for c in channels]))
            if frozen is None:
                self.frozen.append(self.window[-1] if window is None else np.zeros(len(channels), dtype=int))
            else:
                f = np.flatnonzero(frozen[iks][bands])
                chi = np.einsum("gii->g", unitary[:, f][:, :, f])
                self.frozen.append(np.round(self._project(iks, chi)).astype(int))
        self.lower, self.upper = np.concatenate(self.frozen), np.concatenate(self.window)

    def _project(self, iks, chi):
        c = self.characters[iks]
        return (np.conj(c) @ chi).real / np.sum(np.abs(c)**2, axis=1)

    def of(self, amn):
        """The multiplicities of the projections of amn in the order of lower and upper, or
        None if they have a representation that the bands do not have."""
        rmat, rshift, _ = amn.projection_sym_mat()
        out = []
        for iks, k in enumerate(self.sym.irr_kpoints):
            g = self.unitary[iks]
            chi = np.conj(np.einsum("gii,gi->g", rmat[g], np.exp(-2j*np.pi * rshift[g] @ k)))
            m = self._project(iks, chi)
            if (np.max(np.abs(m - np.round(m))) > 0.02
                    or np.max(np.abs(np.round(m) @ self.characters[iks] - chi)) > 0.05):
                return None
            out.append(np.round(m).astype(int))
        return np.concatenate(out)


# ---- the search

def valence_shells(label):
    """The s, p, d, f (0 to 3) shells usually taken for an element, () if label is none."""
    name = re.match("[A-Za-z]*", label)[0].capitalize()
    elements = """H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn
        Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd
        Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th
        Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr""".split()
    if name not in elements:
        return ()
    z = elements.index(name) + 1
    if z <= 2:
        return (0,)
    if 57 <= z <= 71 or z >= 89:
        return (0, 1, 2, 3)
    if 21 <= z <= 30 or 39 <= z <= 48 or 72 <= z <= 80:
        return (0, 1, 2)
    return (0, 1)


def _best(cost, constraints, num, **options):
    """The num solutions x (0 or 1 for each variable) with the smallest cost."""
    out, constraints = [], list(constraints)
    while len(out) < num:
        res = milp(cost, constraints=constraints, integrality=np.ones(len(cost)), bounds=Bounds(0, 1),
                   options=options)
        if res.status == 2:         # infeasible: no other combination
            break
        if not res.success:
            raise RuntimeError("the search for combinations failed: {}".format(res.message))
        x = np.round(res.x).astype(int)
        out.append(x)
        # not this one again
        constraints.append(LinearConstraint((2*x - 1)[None, :], -np.inf, np.sum(x) - 1))
    return out


class TargetSearch(TargetComparison):
    """The band representations for the bands of a run and their combinations."""

    max_copies = 32     # of one representation on one position: s to f with spin, without symmetry

    def __init__(self, prefix, num_wann=None, positions=(), localized=True, atoms_only=False, **kwargs):
        """positions: [(name, position)] in addition to the isolated special ones and the atoms;
        localized: also the centers of the most localized functions (localized_positions);
        atoms_only: only the atoms (and positions)."""
        super().__init__(prefix, **kwargs)
        # without a number: that of an isolated group of bands, or self.num_wann is the
        # largest possible one and self.smallest the smallest
        self.automatic = num_wann is None and not self._num_wann_given
        self.smallest = None
        if self.automatic:
            self._number_from_windows(atoms_only)
        else:
            self._set_num_wann(self.num_wann if num_wann is None else num_wann)
        sym = self.sym
        window = frozen = None
        if self.disentangle:
            if self.projectability_disentangle:
                raise ValueError("dis_froz_proj needs the projections of prefix.amn")
            self.dis_window()
            self.drop_incomplete_bands()
            window, frozen = self.index_win[sym.iks2ik], self.index_froz[sym.iks2ik]
            for name, mask in (("outer", self.index_win), ("frozen", self.index_froz)):
                _check_window(sym, sym.iks2ik, mask, name)
            froz, win = int(np.max(self.ndimfroz)), int(np.min(self.ndimwin))
            if froz > self.num_wann or win < self.num_wann:
                raise ValueError("{} functions: the frozen window holds up to {} bands, the outer "
                                 "window at least {}".format(self.num_wann, froz, win))
        elif np.any(sym.cut_bands):
            raise SpectralError("num_bands cuts degenerate multiplets: the bands are not an isolated group")
        self.window = window
        self.bands = LittleGroupMultiplicities(sym, window, frozen)
        self.positions = self._positions(positions, atoms_only)
        if localized and not atoms_only:
            self._add_localized_positions()
        self.representations = []
        self._found = {}           # on the atoms: [(representation, its number above or None)]
        self.limited = False        # more copies than max_copies would be possible
        harmonics = operation_matrices(sym, self.nnkp.a)
        data = self.mmn0_irr()
        matrices = band_matrices(sym)
        for name, x in self.positions:
            for r in site_representations(sym, x, harmonics, self.nnkp.a):
                r.name, r.on_atom = name, any(_equivalent(sym, x, y) for y in self.atoms)
                if r.on_atom:
                    self._found.setdefault(tuple(x), []).append(r)
                if len(r.centers) > self.num_wann:
                    continue
                amn = self._amn(r)
                r.multiplicities = self.bands.of(amn)
                if r.multiplicities is None:
                    continue
                m = r.multiplicities > 0
                copies = min(int(np.min(self.bands.upper[m] // r.multiplicities[m])),
                             self.num_wann // len(r.centers))
                self.limited |= copies > self.max_copies
                copies = min(copies, self.max_copies)
                if copies > 0:
                    r.values = self._localization(amn, data, matrices, copies)
                    self.limited |= len(r.values) < copies
                    self.representations.append(r)

    def _number_from_windows(self, atoms_only):
        """The number of functions, or its range, if none is given."""
        win = self.win
        self.dis_window()
        if not win.has_dis_froz_window:
            if not np.all(self.index_win):
                raise SpectralError("num_wann or dis_froz_max must be given: the outer window "
                                    "(dis_win_min, dis_win_max) does not hold all bands")
            self._set_num_wann(self.num_bands)
            return
        froz = int(np.max(self.ndimfroz))
        if froz == 0:
            raise SpectralError("num_wann must be given: there are no bands in the frozen window, up to "
                                "dis_froz_max = {:g} (the lowest is at {:g})".format(
                                    win.dis_froz_max, np.min(self.eig.eig)))
        if froz == self.num_bands:
            self._set_num_wann(froz)
            return
        self._set_num_wann(froz)        # for drop_incomplete_bands
        self.drop_incomplete_bands()
        if atoms_only:
            self.smallest = froz
            atoms = read_atoms(win, self.nnkp.a)[1]
            shells = 16 * len(atoms) * (2 if self.sym.spinors else 1)       # s to f
            self._set_num_wann(max(self.smallest, min(int(np.min(self.ndimwin)), shells)))
            self.disentangle = True         # also if this is all bands: fewer are tried
        elif froz != np.min(self.ndimfroz):
            raise SpectralError("num_wann must be given: the frozen window holds {} to {} bands, so that the "
                             "windows do not tell it".format(np.min(self.ndimfroz), froz))

    def _positions(self, more, atoms_only):
        """[(name, position)] of inequivalent positions."""
        labels, cart = read_atoms(self.win, self.nnkp.a)
        atoms = [(n.capitalize(), x) for n, x in zip(labels, np.asarray(cart) @ np.linalg.inv(self.nnkp.a))]
        out = []
        self.atoms = [x for _, x in atoms]
        special = [] if atoms_only else [("", x) for x in special_positions(self.sym)]
        for name, x in list(more) + atoms + special:
            if not any(_equivalent(self.sym, np.asarray(x, dtype=float), y) for _, y in out):
                out.append((name, np.asarray(x, dtype=float)))
        return out

    def _add_localized_positions(self):
        window = self.index_win if self.disentangle else None
        for _, x in localized_positions(self.mmn0, self.kb2k, self.nnkp, self.sym, window):
            # more positions than functions: e.g. hybrids of any direction about an atom
            if len(orbit(self.sym, x)[0]) <= self.num_wann and not any(
                    connected(self.sym, x, y) for _, y in self.positions):
                self.positions.append(("*", x))

    def _amn(self, r):
        sym, nnkp = copy.copy(self.sym), copy.copy(self.nnkp)
        sym.rotmat, sym.centers = r.rotmat, r.centers
        return Amn.blank(nnkp, self.num_bands, len(r.centers), sym=sym, log=self.log)

    def _localization(self, amn, mmn, matrices, copies):
        """The lowest <V> (spectral.py) of the functions with this representation."""
        w, _ = link_weights(self.nnkp)
        rows = self.sym.iks2ik
        basis = np.eye(amn.num_wann, dtype=complex)

        def make_operator(b):
            return LocalizationOperator(mmn, rows, self.kb2k[rows], w, self.nnkp.bvec,
                                        amn.projection_centers @ self.nnkp.a, b)

        channel = _Channel(amn, [basis], make_operator,
                           lambda b: SymmetryAction(amn, b, matrices, self.window),
                           _same_center(amn.projection_centers), np.random.default_rng(1234),
                           copies - 1, 1e-6, None, every=True)
        return channel.values[:copies]

    def combinations(self, num=10, atoms_only=False, num_wann=None):
        """The num best combinations, [[number of copies of each of self.representations]],
        by the sum of <V> over the functions."""
        num_wann = num_wann or self.num_wann
        reps = self.representations
        owner = np.array([i for i, r in enumerate(reps) for _ in r.values
                          if r.on_atom or not atoms_only], dtype=int)
        if not len(owner):
            return []
        size = np.array([len(reps[i].centers) for i in owner], dtype=float)
        cost = size * np.array([v for r in reps for v in r.values if r.on_atom or not atoms_only])
        m = np.array([reps[i].multiplicities for i in owner], dtype=float).T
        constraints = [LinearConstraint(m, self.bands.lower, self.bands.upper),
                       LinearConstraint(size[None, :], num_wann, num_wann)]
        order = [(j, j + 1) for j in range(len(owner) - 1) if owner[j] == owner[j + 1]]
        if order:
            a = np.zeros((len(order), len(owner)))
            for row, (i, j) in enumerate(order):
                a[row, i], a[row, j] = 1, -1
            constraints.append(LinearConstraint(a, 0, np.inf))
        return [np.bincount(owner, weights=x, minlength=len(reps)).astype(int).tolist()
                for x in _best(cost, constraints, num)]

    def whole_shells(self, num=10, valence=True):
        """As combinations, but of whole s, p, d and f shells of the atoms, from
        self.smallest to self.num_wann functions: the num smallest ones, then by <V>.
        valence: with all shells of valence_shells. The symmetry alone does not tell a d
        shell from others on a site of low symmetry."""
        number = {id(r): i for i, r in enumerate(self.representations)}
        columns, owner = [], []         # counts of the representations for some shells of an atom
        for site, found in enumerate(self._found.values()):
            needed = set(valence_shells(found[0].name)) if valence else set()
            for shells in itertools.chain(*(itertools.combinations(range(4), n) for n in range(1, 5))):
                if not needed <= set(shells):
                    continue
                counts = np.zeros(len(self.representations), dtype=int)
                for r in found:
                    inside = [c[0] in shells for c in r.copies]
                    n = sum(inside)
                    # the functions are the n most localized ones: they must be those of the
                    # lowest shells
                    if n and (id(r) not in number or n > len(r.values) or not all(inside[:n])):
                        break
                    if n:
                        counts[number[id(r)]] = n
                else:
                    columns.append(counts)
                    owner.append(site)
        if not columns or valence and len(set(owner)) < len(self._found):
            return []
        columns, owner = np.array(columns), np.array(owner)
        reps = self.representations
        size = columns @ np.array([len(r.centers) for r in reps])
        value = np.array([sum(len(r.centers) * np.sum(r.values[:n]) for r, n in zip(reps, c)) for c in columns])
        cost = size + 0.5 * value / max(np.sum(value), 1e-300)      # <V> decides between equal sizes
        m = (columns @ np.array([r.multiplicities for r in reps])).T
        constraints = [LinearConstraint(m, self.bands.lower, self.bands.upper),
                       LinearConstraint(size[None, :], self.smallest, self.num_wann),
                       LinearConstraint((owner == np.arange(len(self._found))[:, None]).astype(float),
                                        1 if valence else 0, 1)]
        return [(x @ columns).tolist() for x in _best(cost, constraints, num, mip_rel_gap=0)]

    def functions(self, counts):
        """Centers and rotation matrices of a combination."""
        return direct_sum([r for r, n in zip(self.representations, counts) for _ in range(n)])

    def describe(self, counts):
        """(text, lines of a target). Copies of a representation are named after the shells
        that have it, the lowest first; the functions need not have their angular form."""
        groups = {}
        for r, n in zip(self.representations, counts):
            if n:
                groups.setdefault(tuple(r.position), []).append((r, n))
        text, lines = [], []
        for x, found in groups.items():
            here = found[0][0]
            shells, more = {}, []
            for r, n in found:
                for c in r.copies[:n]:
                    shells.setdefault(c[0], []).append(c)
                if n > len(r.copies):       # more than s to f have
                    more.append((r, n - len(r.copies)))
            parts = [here.describe(shells[s]) for s in sorted(shells)]
            names = [name for name, _ in parts]
            lines += [line for _, some in parts for line in some]
            for r, n in more:
                shell, number, _ = r.copies[0]
                names.append("{} {}:rep={}".format(n, "spdf"[shell], number))
                lines += ["f={:.8f},{:.8f},{:.8f}:{}:rep={}:r={}".format(*x, "spdf"[shell], number, i + 2)
                          for i in range(n)]
            where = here.name.strip("*")
            if [name for name, _ in self.positions].count(here.name) > 1 or not where:
                # an element on several inequivalent positions: which of them
                where = (where + " ({:g} {:g} {:g})".format(*(round(v, 4) + 0.0 for v in x))).strip()
            text.append("{}{}: {}".format("%d " % len(here.positions) if len(here.positions) > 1 else "",
                                          where, " + ".join(names)))
        return "; ".join(text), lines


def find_targets(prefix, num_wann=None, positions=(), num=10, refine=0, localized=True,
                 atoms_only=False, log=None, **kwargs):
    """The search and the results of its best combinations (TargetComparison.compare, with
    "projections" their lines in a file of targets). The combinations are those with the
    smallest <V>, listed by the Omega of their orthonormal functions; with atoms_only by <V>
    of these: Omega is the spread about their own centers, and prefers functions that are
    not at the atoms. Before the orthonormalization <V> does not tell dependent ones. If the
    number of functions is not known (TargetSearch.smallest), the combinations of whole
    shells with the valence shells of the atoms, the smallest first; without a possible one,
    those of any whole shells, and then of parts of shells ("shells" tells which). With
    refine = N the spread of the best N is minimized, and those come first, by their Omega
    ("refined": True); the others are not compared with them. The best combination with
    functions on the atoms only is always among those minimized."""
    search = TargetSearch(prefix, num_wann, positions, localized, atoms_only, log=log, **kwargs)
    num = max(num, refine)

    def compare(combinations):
        out = []
        for counts in combinations:
            text, lines = search.describe(counts)
            functions = search.functions(counts)
            r = search.compare(text, functions=functions)
            r.update(projections=lines, refined=False, num_wann=len(functions[0]))
            out.append((r, counts))
        return out

    def order(key):
        return lambda c: (c[0]["num_wann"], c[0][key]) if c[0]["possible"] else (np.inf, np.inf)

    if search.smallest is None:
        combinations = search.combinations(num)
        on_atoms = search.combinations(num, atoms_only=True) if refine and not atoms_only else []
        results = compare(combinations + [c for c in on_atoms if c not in combinations])
    else:
        on_atoms, results, tried = [], [], []
        steps = [("valence", lambda: search.whole_shells(num)),
                 ("whole", lambda: search.whole_shells(num, valence=False))]
        steps += [("parts", lambda n=n: search.combinations(num, num_wann=n))
                  for n in range(search.smallest, search.num_wann + 1)]
        for search.shells, combinations in steps:
            new = [c for c in combinations() if c not in tried]
            tried += new
            results += compare(new)
            if any(r["possible"] for r, _ in results):
                break
    results.sort(key=order("localization_orthonormal" if atoms_only else "omega_start"))
    best = min((c for c in results if c[1] in on_atoms and c[0]["possible"]),
               key=order("localization_orthonormal"), default=None)
    chosen = results[:refine] + [c for c in results[refine:] if c is best]
    results = chosen + [c for c in results if not any(c is x for x in chosen)]
    refine = len(chosen)
    for r, counts in chosen:
        if r["possible"]:
            r.update(search.compare(r["name"], minimize=True, functions=search.functions(counts)),
                     projections=r["projections"], refined=True)
    results = [r for r, _ in results]
    if search.smallest is None:     # else for different numbers of functions
        results[:refine] = _by_omega(results[:refine])
    return search, results


SAME_OMEGA = 1e-3       # Ang^2: the same minimum, reached from different targets


def _status_order(r):
    """Of a refined result: 2 or more if its Omega has no meaning."""
    if not r["possible"]:
        return 3
    return {"converged": 0, "asymmetric subspace": 2, "other subspace": 2}.get(r["status"], 1)


def _by_omega(results):
    """Refined results by Omega, those without a meaningful one at the end; the more localized
    target of equal ones first."""
    left = sorted(results, key=lambda r: (_status_order(r), r.get("omega", 0)))
    out = []
    while left:
        same = [r for r in left if _status_order(r) == _status_order(left[0])
                and abs(r.get("omega", 0) - left[0].get("omega", 0)) < SAME_OMEGA]
        first = min(same, key=lambda r: r.get("localization", 0))
        out.append(first)
        left = [r for r in left if r is not first]
    return out


def choose_target(prefix, atoms_only, refine=3, log=None, **kwargs):
    """The search for wannierize --auto: (results, the chosen one first).

    atoms_only: the most localized functions about the atoms, the combination with the
    smallest <V> of orthonormal functions; else that with the smallest Omega among
    the best refine ones, minimized. Raises SpectralError if there is none.
    """
    log = log or logging.getLogger(__name__)
    with quiet():
        search, results = find_targets(prefix, refine=0 if atoms_only else max(refine, 1),
                                       atoms_only=atoms_only, **kwargs)
    possible = [r for r in results if r["possible"]]
    if not possible:
        number = search.num_wann if search.smallest is None else "{} to {}".format(
            search.smallest, search.num_wann)
        text = "the bands have no {} Wannier functions with {}".format(
            number, "their centers on the atoms and the symmetry of the crystal" if atoms_only
            else "the symmetry of the crystal at the positions tried")
        if results or search.limited:
            text = "no {} functions {} were found, in {} combinations tried".format(
                number, "on the atoms" if atoms_only else "at the positions tried", len(results))
        raise SpectralError("{} (among s to f; see symwannier find-targets{}){}".format(
            text, " --atoms-only" if atoms_only else "",
            ": use --auto free or --target" if atoms_only else ""), "representations")
    if search.automatic:
        log.info("%s", "num_wann is not given: all {} bands, as an isolated group".format(search.num_wann)
                 if not search.disentangle else
                 "num_wann is not given: {}, the bands of the frozen window (a gap above it)".format(search.num_wann)
                 if search.smallest is None else
                 "num_wann is not given: {}, the smallest combination for the bands of the frozen window "
                 "(up to {})".format(results[0]["num_wann"], int(np.max(search.ndimfroz))))
        if search.smallest is not None and search.shells != "valence":
            log.warning("the usual valence shells of the atoms (s, p, d, f) do not fit the bands and the "
                        "windows; %s are taken: check the choice, or give num_wann",
                        "other whole shells" if search.shells == "whole" else "parts of shells")
    if results[0]["refined"] and _status_order(results[0]) >= 2:
        raise SpectralError("the disentanglement left the symmetry or the functions of every target "
                            "that was minimized: set the energy windows")
    _show_results(search, results, log, atoms_only)
    if results[0]["refined"] and results[0]["status"] != "converged":
        log.warning("the minimization for the target was %s: the order may change with more "
                    "iterations (num_iter)", results[0]["status"])
    return results


def write_targets(file_targets, results, first=()):
    """The possible results as a file for --target and compare-targets, named 1, 2, ..."""
    with open(file_targets, "w") as fp:
        fp.write("! targets of symWannier (wannierize --target FILE:NAME)\n")
        for line in first:
            fp.write("! {}\n".format(line))
        for i, r in enumerate(results):
            if r["possible"]:
                fp.write("\n[{}]\n! {}\n! <(r-c)^2> {:.4f} (orthonormal {:.4f}), Omega {:.4f} Ang^2{}\n{}\n".format(
                    i + 1, r["name"], r["localization"], r["localization_orthonormal"],
                    r["omega"] if r["refined"] else r["omega_start"],
                    " ({})".format(r["status"]) if r["refined"] else " before the minimization",
                    "\n".join(r["projections"])))


def _show_results(search, results, log, atoms_only=False):
    several = search.smallest is not None
    _section("Combinations, the smallest first" if several else
             "Combinations for {} functions".format(search.num_wann))
    if not results:
        log.info("  none%s", "" if search.limited else
                 ": with these positions, the bands are not a sum of band representations")
    if search.limited:
        log.info("  the search is not complete: at most %d copies of one representation on a "
                 "position are tried, and not all of them were found for each", search.max_copies)
    refined = sum(r["refined"] for r in results)
    if results:
        _print("       {:>10s}  {:>11s}  {:>8s}  {:>10s}{}".format(
            "<(r-c)^2>", "orthonormal", "min s.v.", "Omega", "  {:>10s}".format("minimized") if refined else ""))
    for i, r in enumerate(results):
        _print("  {:3d}  {}{}".format(i + 1, "{} functions, ".format(r["num_wann"]) if several else "", r["name"]))
        if r["possible"]:
            _print("       {:10.4f}  {:11.4f}  {:8.3f}  {:10.4f}{}".format(
                r["localization"], r["localization_orthonormal"], r["min_singular_value"], r["omega_start"],
                "  {:10.4f} ({})".format(r["omega"], r["status"]) if r["refined"] else ""))
        else:
            _print("       no: {}".format(r["reason"]))
    if results:
        _print()
        rows = [("<(r-c)^2>", "mean periodic (r-c)^2, c the center; per function (Ang^2)"),
                ("orthonormal", "the same after the orthonormalization"),
                ("min s.v.", "smallest singular value of A(k); small: nearly dependent"),
                ("Omega", "total spread before the minimization (Ang^2)")]
        if refined:
            rows.append(("minimized", "total spread after the minimization (Ang^2)"))
        for name, text in rows:
            _print_row(name, text, 11)
        _print()
    log.info("  by %s. Named after the lowest shells that have the representations; the functions "
             "need not have their angular form", "Omega, the first {} after the minimization".format(refined)
             if refined else "<(r-c)^2> of the orthonormal functions" if atoms_only else "Omega, that of the start")


def main(argv=None, for_cli=False):
    if argv is None:
        argv = sys.argv[1:]
    progname = "symwannier find-targets" if for_cli else "python band_representations.py"
    parser = argparse.ArgumentParser(
        prog=progname,
        description="(experimental) Find centers and orbitals whose representations match those of "
                    "the bands of prefix.immn and prefix.isym at the k-points of the mesh, by the "
                    "spread of the most localized functions. The windows are those of prefix.win.")
    parser.add_argument("-n", "--num-wann", type=int, default=None,
                        help="Number of functions (default: num_wann of the win file)")
    parser.add_argument("--max", type=int, default=10, metavar="N", help="Combinations to list (default: 10)")
    parser.add_argument("--position", action="append", default=[], metavar="X,Y,Z",
                        help="Another position (crystal coordinates), e.g. a bond center; repeatable. "
                             "The atoms are always taken")
    parser.add_argument("--atoms-only", action="store_true",
                        help="Only the atoms (and --position). By default also the isolated special "
                             "positions and the centers of the most localized functions that the "
                             "bands can make (marked *)")
    parser.add_argument("--refine", type=int, default=0, metavar="N",
                        help="Also disentangle and minimize the spread of the best N, as wannierize "
                             "-S, and list them by Omega")
    parser.add_argument("-o", "--output", metavar="FILE",
                        help="Write the possible combinations to FILE, for wannierize --target and "
                             "compare-targets")
    parser.add_argument("--json", metavar="FILE", help="Write all results to FILE")
    parser.add_argument("prefix", help="Prefix of the input files")
    args = parser.parse_args(argv)
    positions = []
    for text in args.position:
        try:
            x = [float(v) for v in text.split(",")]
        except ValueError:
            x = []
        if len(x) != 3:
            parser.error("--position {}: three numbers separated by commas are needed".format(text))
        positions.append(("", np.array(x)))

    with _console_logging() as log:
        _report_start(progname, argv)
        try:
            search, results = find_targets(args.prefix, args.num_wann, positions, args.max, args.refine,
                                           atoms_only=args.atoms_only, log=log)
        except (ValueError, OSError, RuntimeError) as e:
            log.error("%s", e)
            sys.exit(1)
        _section("Positions")
        for name, x in search.positions:
            found = [r for r in search.representations if np.allclose(r.position, x)]
            _print("  {:3s} ({:8.5f} {:8.5f} {:8.5f}) x {:<3d} {}".format(
                name, *(np.round(x, 5) + 0.0), len(orbit(search.sym, x)[0]),
                ", ".join("{} [{:.3f}]".format(r.label, r.values[0]) for r in found) or "-"))
        log.info("  representations that the bands contain, by orbitals that have them (up to f); in "
                 "brackets the smallest <(r-c)^2> (Ang^2) of such functions, c the position")
        _show_results(search, results, log, args.atoms_only)
        if len(results) >= args.max:
            log.info("  there may be more (--max)")
        log.info("  k-points that are not in the mesh are not compared. The functions are in a basis "
                 "of the representations; hybrids (sp3, bonds) of the same functions have a smaller Omega")
        written = []
        if args.output:
            write_targets(args.output, results)
            written.append(args.output)
        if args.json:
            with open(args.json, "w") as fp:
                json.dump(results, fp, indent=1)
                fp.write("\n")
            written.append(args.json)
        if written:
            _section("Output")
            log.info("Output written:")
            for f in written:
                log.info("  %s", f)
        _report_end()


if __name__ == "__main__":
    main()
