#!/usr/bin/env python
"""Write prefix.nnkp from prefix.win, as wannier90.x -pp prefix does.

The lattice, the k-points, the b-vectors (nnkpts), the projections and
exclude_bands are those of wannier90 4.x (kmesh.F90, readwrite.F90), and the
file is written in its format, so that it is the same as wannier90.x's apart
from the date. The arithmetic follows wannier90's order of operations, so that
the printed digits agree too.

Not supported (an error is raised; use wannier90.x -pp): random projections,
kmesh_shell_from_file, higher_order_n > 1, gamma_only and select_projections.
"""

import argparse
import datetime
import logging
import math
import re
import sys

import numpy as np

from symwannier.win import BOHR_ANGSTROM, Win
from symwannier.wannierize import _console_logging, _report_end, _report_start, _section

TWOPI = 2 * 3.141592653589793238462643383279

EPS2, EPS6, EPS7, EPS8 = 1e-2, 1e-6, 1e-7, 1e-8

# angular states of the projection names: (l, m) as in readwrite.F90
_ORBITALS = {
    "s": [(0, 1)],
    "p": [(1, 1), (1, 2), (1, 3)], "pz": [(1, 1)], "px": [(1, 2)], "py": [(1, 3)],
    "d": [(2, m) for m in range(1, 6)], "dz2": [(2, 1)], "dxz": [(2, 2)], "dyz": [(2, 3)],
    "dx2-y2": [(2, 4)], "dxy": [(2, 5)],
    "f": [(3, m) for m in range(1, 8)], "fz3": [(3, 1)], "fxz2": [(3, 2)], "fyz2": [(3, 3)],
    "fxyz": [(3, 4)], "fz(x2-y2)": [(3, 5)], "fx(x2-3y2)": [(3, 6)], "fy(3x2-y2)": [(3, 7)],
}
# hybrids: name -> (l, number of states), with name-n for one state
_HYBRIDS = {"sp": (-1, 2), "sp2": (-2, 3), "sp3": (-3, 4), "sp3d": (-4, 5), "sp3d2": (-5, 6)}
for _name, (_l, _n) in _HYBRIDS.items():
    _ORBITALS[_name] = [(_l, m) for m in range(1, _n + 1)]
    for _m in range(1, _n + 1):
        _ORBITALS["{}-{}".format(_name, _m)] = [(_l, _m)]
# number of m states of each l
_NUM_M = {l: n for l, n in _HYBRIDS.values()}
_NUM_M.update({l: 2 * l + 1 for l in range(4)})


class NnkpError(ValueError):
    """An input that wannier90.x -pp refuses, or that is not supported here."""


# ---- lattice arithmetic, in the order of wannier90's utility.F90

def _inv3(a):
    """Cofactors and determinant (utility_inv3): b / det is the transposed inverse."""
    b = np.empty((3, 3))
    b[0, 0] = a[1, 1]*a[2, 2] - a[2, 1]*a[1, 2]
    b[0, 1] = a[1, 2]*a[2, 0] - a[2, 2]*a[1, 0]
    b[0, 2] = a[1, 0]*a[2, 1] - a[2, 0]*a[1, 1]
    b[1, 0] = a[2, 1]*a[0, 2] - a[0, 1]*a[2, 2]
    b[1, 1] = a[2, 2]*a[0, 0] - a[0, 2]*a[2, 0]
    b[1, 2] = a[2, 0]*a[0, 1] - a[0, 0]*a[2, 1]
    b[2, 0] = a[0, 1]*a[1, 2] - a[1, 1]*a[0, 2]
    b[2, 1] = a[0, 2]*a[1, 0] - a[1, 2]*a[0, 0]
    b[2, 2] = a[0, 0]*a[1, 1] - a[1, 0]*a[0, 1]
    det = a[0, 0]*b[0, 0] + a[0, 1]*b[0, 1] + a[0, 2]*b[0, 2]
    return b, det


def recip_lattice(real_lattice):
    """Reciprocal lattice vectors (rows) of the lattice vectors (rows)."""
    b, det = _inv3(real_lattice)
    if abs(det) < 1e-5:
        raise NnkpError("the unit cell has almost zero volume")
    return TWOPI * b / det


def _frac_to_cart(frac, lattice):
    return lattice[0]*frac[..., 0:1] + lattice[1]*frac[..., 1:2] + lattice[2]*frac[..., 2:3]


def _cart_to_frac(cart, inv_lattice):
    return inv_lattice[:, 0]*cart[..., 0:1] + inv_lattice[:, 1]*cart[..., 1:2] + inv_lattice[:, 2]*cart[..., 2:3]


# ---- reading the win file

def _fortran_float(text):
    return float(text.strip().lower().replace("d", "e"))


def _fortran_int(text):
    text = text.strip()
    if not text or not text.lstrip("+-").isdigit():
        raise ValueError("not an integer: {!r}".format(text))
    return int(text)


def _coord(text):
    """Three numbers separated by commas (utility_string_to_coord)."""
    parts = text.split(",", 2)
    if len(parts) != 3:
        raise NnkpError("cannot read {!r} as three numbers".format(text))
    try:
        return np.array([_fortran_float(p) for p in parts])
    except ValueError:
        raise NnkpError("cannot read {!r} as three numbers".format(text)) from None


def _range_vector(keyword, text):
    """A list such as "1-4, 8 10:12" (get_range_vector), in the order given."""
    values = []
    text = re.sub(r"\s*([-:])\s*", r"\1", text)
    for item in text.replace(",", " ").replace(";", " ").split():
        for sep in "-:":
            if sep in item.strip("-:"):
                a, b = item.split(sep, 1)
                break
        else:
            a, b = item, None
        try:
            a = _fortran_int(a)
            b = a if b is None else _fortran_int(b)
        except ValueError:
            raise NnkpError("cannot read {} = {}".format(keyword, text)) from None
        values.extend(range(min(a, b), max(a, b) + 1))
    if not values:
        raise NnkpError("{} is blank".format(keyword))
    if len(set(values)) != len(values):
        raise NnkpError("{} has duplicate values".format(keyword))
    if min(values) < 1:
        raise NnkpError("{} must contain positive numbers".format(keyword))
    return values


def _lines(block):
    """Block lines in lower case (wannier90 reads the win file in lower case)."""
    return [line.lower() for line in block]


def _units(lines, name, has_units):
    """Drop the units line (ang or bohr) if has_units, and return the factor to
    Angstrom."""
    if not has_units:
        return 1.0
    unit = lines.pop(0)
    if "bohr" in unit:
        return BOHR_ANGSTROM
    if "ang" not in unit:
        raise NnkpError("units in block {} not recognised".format(name))
    return 1.0


def _logical(win, keyword):
    value = win._get_param_keyword(keyword, None, dtype=str)
    return False if value is None else Win._as_logical(keyword, value)


def read_lattice(win):
    block = win._find_block("unit_cell_cart")
    if block is None:
        raise NnkpError("the win file has no unit_cell_cart block")
    lines = _lines(block)
    # four lines: the first gives the units
    scale = _units(lines, "unit_cell_cart", len(lines) == 4)
    if len(lines) != 3:
        raise NnkpError("unit_cell_cart must have three lines of vectors")
    lattice = np.array([[_fortran_float(x) for x in line.replace(",", " ").split()[:3]]
                        for line in lines])
    return lattice * scale


def read_atoms(win, real_lattice):
    """Labels (lower case) and Cartesian positions (Angstrom) of the atoms."""
    frac = win._find_block("atoms_frac")
    cart = win._find_block("atoms_cart")
    if frac is not None and cart is not None:
        raise NnkpError("the win file gives both atoms_frac and atoms_cart")
    if frac is None and cart is None:
        return [], np.zeros([0, 3])
    lines = _lines(frac if frac is not None else cart)
    # a first line that is not a label and three numbers gives the units
    scale = 1.0 if frac is not None else _units(
        lines, "atoms_cart", bool(lines) and len(lines[0].replace(",", " ").split()) < 4)
    labels, pos = [], []
    for line in lines:
        words = line.replace(",", " ").split()
        if len(words) < 4:
            raise NnkpError("cannot read the atom line {!r}".format(line))
        labels.append(words[0])
        pos.append([_fortran_float(x) for x in words[1:4]])
    pos = np.array(pos)
    if frac is not None:
        return labels, _frac_to_cart(pos, real_lattice)
    return labels, pos * scale


def read_kpoints(win, mp_grid):
    """The kpoints block, or the mp_grid mesh when there is none (wannier90 4.x)."""
    num_kpts = int(np.prod(mp_grid))
    block = win._find_block("kpoints")
    if block is None:
        return np.array([[i / mp_grid[0], j / mp_grid[1], k / mp_grid[2]]
                         for i in range(mp_grid[0]) for j in range(mp_grid[1])
                         for k in range(mp_grid[2])])
    if len(block) != num_kpts:
        raise NnkpError("the kpoints block has {} lines; mp_grid needs {}".format(len(block), num_kpts))
    return np.array([[_fortran_float(x) for x in line.replace(",", " ").split()[:3]] for line in block])


class Projection:
    """One projection function (proj_type)."""
    def __init__(self, site, l, m, z, x, radial, zona, s=None, s_qaxis=None):
        self.site, self.l, self.m = site, l, m
        self.z, self.x, self.radial, self.zona = z, x, radial, zona
        self.s, self.s_qaxis = s, s_qaxis


def read_projections(lines, labels, atoms_cart, inv_lattice, num_wann, spinors, log):
    """The projections block, as w90_readwrite_get_projections reads it."""
    lines = _lines(lines)
    if not lines:
        raise NnkpError("the projections block is empty")
    lconvert = False
    first = lines[0]
    if "random" in first:
        raise NnkpError("random projections are not supported; use wannier90.x -pp")
    if "ang" in first:
        lines = lines[1:]
    elif "bohr" in first:
        lines = lines[1:]
        lconvert = True
    projs = []
    for raw in lines:
        dummy = raw.replace(" ", "").replace("\t", "")
        if not dummy:
            continue
        pos1 = dummy.find(":")
        if pos1 < 0:
            raise NnkpError("malformed projection definition: {}".format(raw.strip()))
        ctemp = dummy[:pos1]
        if "c=" in ctemp:
            pos_cart = _coord(ctemp[2:])
            if lconvert:
                pos_cart = pos_cart * BOHR_ANGSTROM
            sites = [_cart_to_frac(pos_cart, inv_lattice)]
        elif "f=" in ctemp:
            sites = [_coord(ctemp[2:])]
        else:
            if not labels:
                raise NnkpError("atom centred projection requested but no atoms defined")
            if ctemp not in labels:
                raise NnkpError("atom site not recognised: {}".format(ctemp))
            sites = [_cart_to_frac(atoms_cart[i], inv_lattice)
                     for i, label in enumerate(labels) if label == ctemp]
        dummy = dummy[pos1 + 1:]

        s_qaxis = np.array([0.0, 0.0, 1.0])
        spins = [1, -1] if spinors else [None]
        pos = dummy.find("[")
        if pos >= 0:
            if not spinors:
                raise NnkpError("spin quantisation axis given but spinors = .false.: {}".format(raw.strip()))
            end = dummy[pos + 1:].find("]")
            if end < 0:
                raise NnkpError("no closing square bracket for the spin axis: {}".format(raw.strip()))
            s_qaxis = _coord(dummy[pos + 1:pos + 1 + end])
            dummy = dummy[:pos]
        pos = dummy.rfind("(")
        if pos >= 0 and any(f in dummy[pos:] for f in ("(x2-y2)", "(x2-3y2)", "(3x2-y2)")):
            pos = -1
        if pos >= 0:
            if not spinors:
                raise NnkpError("spin given but spinors = .false.: {}".format(raw.strip()))
            end = dummy[pos + 1:].find(")")
            if end < 0:
                raise NnkpError("no closing bracket for the spin: {}".format(raw.strip()))
            spin = dummy[pos + 1:pos + 1 + end]
            up, down = "u" in spin, "d" in spin
            if not up and not down:
                raise NnkpError("found brackets but neither u nor d: {}".format(raw.strip()))
            spins = [1] * up + [-1] * down
            dummy = dummy[:pos]

        pos1 = dummy.find(":")
        states = set()
        for part in (dummy[:pos1] if pos1 >= 0 else dummy).split(";"):
            states |= _angular_states(part, raw)

        z, x = np.array([0.0, 0.0, 1.0]), np.array([1.0, 0.0, 0.0])
        zona, radial = 1.0, 1
        if pos1 >= 0:
            rest = dummy[pos1 + 1:]
            def value(key):
                p = rest.find(key)
                return None if p < 0 else rest[p + len(key):].split(":")[0]
            try:
                if value("z=") is not None:
                    z = _coord(value("z="))
                if value("x=") is not None:
                    x = _coord(value("x="))
                if value("zona=") is not None:
                    zona = _fortran_float(value("zona="))
                if value("r=") is not None:
                    radial = _fortran_int(value("r="))
            except ValueError:
                raise NnkpError("cannot read the projection {}".format(raw.strip())) from None

        for site in sites:
            for l, m in sorted(states):
                for s in spins:
                    projs.append(Projection(site, l, m, z, x, radial, zona,
                                            s, s_qaxis if spinors else None))
    if len(projs) < num_wann:
        raise NnkpError("too few projection functions defined: {} for num_wann = {}".format(
            len(projs), num_wann))
    for i, p in enumerate(projs):
        _orthogonal_axes(p, i, log)
    return projs


def _angular_states(text, raw):
    """The (l, m) of one ";"-separated part: l=..,mr=.. or names."""
    states = set()
    if text.startswith("l="):
        lpart, _, mpart = text[2:].partition(",")
        try:
            l = _fortran_int(lpart)
        except ValueError:
            raise NnkpError("cannot read the l state in {}".format(raw.strip())) from None
        if not -5 <= l <= 3:
            raise NnkpError("incorrect l state requested: {}".format(raw.strip()))
        if not mpart:
            return {(l, m) for m in range(1, _NUM_M[l] + 1)}
        if not mpart.startswith("mr="):
            raise NnkpError("problem reading the m state in {}".format(raw.strip()))
        for word in mpart[3:].split(","):
            try:
                m = _fortran_int(word)
            except ValueError:
                raise NnkpError("cannot read the m state in {}".format(raw.strip())) from None
            if not 1 <= m <= _NUM_M[l]:
                raise NnkpError("m = {} is out of range for l = {}: {}".format(m, l, raw.strip()))
            states.add((l, m))
        return states
    for name in text.split(","):
        if name not in _ORBITALS:
            raise NnkpError("problem reading the l state {} in {}".format(name, raw.strip()))
        states.update(_ORBITALS[name])
    return states


def _orthogonal_axes(p, i, log):
    """Normalise z and x, and make x orthogonal to z (as wannier90)."""
    z = p.z / math.sqrt(p.z[0]*p.z[0] + p.z[1]*p.z[1] + p.z[2]*p.z[2])
    x = p.x / math.sqrt(p.x[0]*p.x[0] + p.x[1]*p.x[1] + p.x[2]*p.x[2])
    cosphi = z[0]*x[0] + z[1]*x[1] + z[2]*x[2]
    if abs(cosphi) > EPS6:
        if p.l >= 0 and p.m == 1:
            # wannier90 takes a random x for these orbitals, which do not depend on it;
            # take z x (a coordinate axis) instead, so that the file is reproducible
            axis = np.eye(3)[np.argmin(abs(z))]
            x = np.array([z[1]*axis[2] - z[2]*axis[1], z[2]*axis[0] - z[0]*axis[2],
                          z[0]*axis[1] - z[1]*axis[0]])
            x = x / math.sqrt(x[0]*x[0] + x[1]*x[1] + x[2]*x[2])
            log.info("projection %d: x-axis not orthogonal to z; %s does not depend on it, "
                     "x = (%.7f, %.7f, %.7f) written (wannier90.x writes a random one)",
                     i + 1, "s" if p.l == 0 else "the orbital", *x)
        elif abs(cosphi) > EPS2:
            raise NnkpError("projection {}: z and x axes are not orthogonal".format(i + 1))
        else:
            x = (x - cosphi * z) / math.sqrt(1 - cosphi * cosphi)
    p.z, p.x = z, x


# ---- b-vectors (kmesh.F90)

def _supercell(recip, size):
    """Lattice translations of the search supercell, ordered by length as
    kmesh_supercell_sort orders them (ties within 1e-8: higher index first)."""
    r = range(-size, size + 1)
    lmn = [(0, 0, 0)] + [(l, m, n) for l in r for m in r for n in r if (l, m, n) != (0, 0, 0)]
    lmn = np.array(lmn)
    pos = _frac_to_cart(lmn.astype(float), recip)
    dist = np.sqrt(pos[:, 0]*pos[:, 0] + pos[:, 1]*pos[:, 1] + pos[:, 2]*pos[:, 2])
    order = np.empty(len(lmn), dtype=int)
    for loop in range(len(lmn) - 1, -1, -1):
        guess = np.argmax(dist)
        index = np.flatnonzero(abs(dist - dist[guess]) < EPS8).min()
        order[loop] = index
        dist[index] = -1.0
    return lmn[order]


def _distances(origin, kpt_cart, gvec):
    """|origin - (k + G)| for each G (rows) and k (columns), as kmesh.F90 computes it."""
    v = gvec[:, None, :] + kpt_cart[None, :, :]
    d = (origin[0] - v[..., 0])**2 + (origin[1] - v[..., 1])**2 + (origin[2] - v[..., 2])**2
    return np.sqrt(d)


def _shells(kpt_cart, gvec, search_shells, tol, chunk=512):
    """Distances and multiplicities of the neighbour shells of k-point 1, as
    kmesh_get finds them. Only the distances up to a limit are kept (in the
    order of kmesh_get: k-point outer, translation inner); the limit is doubled
    until it holds every shell."""
    span = np.sqrt(np.max(np.sum((kpt_cart - kpt_cart[0])**2, axis=1)))
    longest = np.sqrt(np.max(np.sum(gvec**2, axis=1))) + span
    limit = np.sqrt(np.min(np.sum(gvec[1:]**2, axis=1))) if len(gvec) > 1 else longest
    while True:
        # every distance is kept once the limit reaches the longest one
        complete = limit >= longest
        d = np.concatenate([
            (lambda dk: dk.ravel() if complete else dk[dk <= limit])(
                _distances(kpt_cart[0], kpt_cart[s:s + chunk], gvec).T)
            for s in range(0, len(kpt_cart), chunk)])
        dnn, multi = [], []
        dnn0, counter, eta = 0.0, 0, 99999999.0
        for _ in range(search_shells):
            vals = d[(d > tol) & (d > dnn0 + tol)]
            dnn1 = eta
            if len(vals):
                # only values within 2 tol of the smallest one can be counted
                if not complete and vals.min() + 2 * tol > limit:
                    break
                for dist in vals[vals <= vals.min() + 2 * tol]:
                    if dist < dnn1 - tol:
                        dnn1, counter = dist, 0
                    if dnn1 - tol < dist < dnn1 + tol:
                        counter += 1
            elif not complete:
                break
            dnn.append(dnn1)
            multi.append(counter)
            dnn0 = dnn1
        if len(dnn) == search_shells:
            return dnn, multi
        limit = min(2 * limit, longest)


def _neighbours(nkp, kpt_cart, gvec, shells, tol, chunk=27):
    """For each shell (distance, multiplicity), the first multiplicity points
    k + G at that distance from k-point nkp, as (G index, k index), in the
    order kmesh.F90 searches (translations outer, k-points inner); a shell
    may come out short when the supercell has too few points."""
    found = [[] for _ in shells]
    for start in range(0, len(gvec), chunk):
        d = _distances(kpt_cart[nkp], kpt_cart, gvec[start:start + chunk])
        for (dist, multi), f in zip(shells, found):
            if len(f) < multi:
                g, k = np.nonzero((d >= dist - tol) & (d <= dist + tol))
                f.extend(zip(g[:multi - len(f)] + start, k[:multi - len(f)]))
        if all(len(f) == multi for (_, multi), f in zip(shells, found)):
            break
    return found


def _bvectors(kpt_cart, gvec, dist, multi, tol):
    found = _neighbours(0, kpt_cart, gvec, [(dist, multi)], tol)[0]
    if len(found) < multi:
        raise NnkpError("not enough b-vectors found")
    return np.array([gvec[g] + kpt_cart[k] - kpt_cart[0] for g, k in found])


# second moments in the order of kmesh_get_amat: xx, xy, yy, xz, yz, zz
_MOMENTS = [(2, 0, 0), (1, 1, 0), (0, 2, 0), (1, 0, 1), (0, 1, 1), (0, 0, 2)]
_TARGET = np.array([1.0, 0.0, 1.0, 0.0, 0.0, 1.0])


def _moments(bvec):
    return np.array([np.sum(bvec[:, 0]**a * bvec[:, 1]**b * bvec[:, 2]**c) for a, b, c in _MOMENTS])


def _weights(bvecs, small):
    """Shell weights solving the B1 condition (least squares, by SVD), or None
    if a singular value is below small."""
    amat = np.array([_moments(b) for b in bvecs]).T
    if amat.shape[1] > amat.shape[0]:
        return None
    u, s, vt = np.linalg.svd(amat, full_matrices=False)
    if np.any(abs(s) < small):
        return None
    return vt.T @ ((u.T @ _TARGET) / s)


def _b1(bvecs, weights, tol):
    delta = sum(w * _moments(b) for b, w in zip(bvecs, weights))
    return np.all(abs(delta - _TARGET) <= tol)


def choose_shells(kpt_cart, gvec, dnn, multi, tol, shell_list=None, skip_b1=False):
    """Shells (indices into dnn) and their weights, as kmesh_shell_automatic or,
    with shell_list (1-based), kmesh_shell_fixed choose them."""
    if shell_list is not None:
        shells = [s - 1 for s in shell_list]
        if max(shells) >= len(dnn):
            raise NnkpError("shell_list refers to shell {} beyond search_shells".format(max(shell_list)))
        bvecs = [_bvectors(kpt_cart, gvec, dnn[s], multi[s], tol) for s in shells]
        w = _weights(bvecs, EPS7)
        if w is None:
            raise NnkpError("the shells of shell_list give a very small singular value")
        if not skip_b1 and not _b1(bvecs, w, tol):
            raise NnkpError("the shells of shell_list do not satisfy the B1 condition")
        return shells, w
    shells, bvecs = [], []
    for shell in range(len(dnn)):
        bv = _bvectors(kpt_cart, gvec, dnn[shell], multi[shell], tol)
        parallel = False
        for prev in bvecs:
            for b in bv:
                for c in prev:
                    delta = np.dot(b, c) / math.sqrt(np.dot(b, b) * np.dot(c, c))
                    parallel |= abs(abs(delta) - 1.0) < EPS6
        if parallel:
            continue
        w = _weights(bvecs + [bv], EPS8)
        if w is None:
            if not shells:
                raise NnkpError("the first shell gives a very small singular value")
            continue
        shells.append(shell)
        bvecs.append(bv)
        if _b1(bvecs, w, tol):
            return shells, w
    raise NnkpError("unable to satisfy the B1 condition with any of the first {} shells; "
                    "try a larger search_shells".format(len(dnn)))


def _mesh_neighbours(kpt_latt, mp_grid, lmn, first, recip, tol):
    """The neighbours of every k-point on a regular mesh and the largest offset
    of a k-point from it, or None if the k-points are not on a mesh to well
    within tol. There the neighbours of k are k + b for the b-vectors b of
    k-point 1 (first: their (G index, k index) per shell), and kmesh_get's
    search finds them in the order of G (as in lmn), then of the k index; this
    gives the same lists without the search."""
    mp = np.array(mp_grid)
    n = (kpt_latt - kpt_latt[0]) * mp
    ni = np.rint(n).astype(int)
    offset = _frac_to_cart((n - ni) / mp, recip)
    delta = np.sqrt(np.max(np.sum(offset**2, axis=1)))
    if 4 * delta >= tol:
        return None
    r = ni % mp
    key = (r[:, 0] * mp[1] + r[:, 1]) * mp[2] + r[:, 2]
    index = np.full(int(np.prod(mp)), -1)
    index[key] = np.arange(len(ni))
    if len(ni) != len(index) or np.any(index < 0):
        return None
    size = np.max(lmn)
    rank = np.full((2 * size + 1,) * 3, -1)
    rank[tuple((lmn + size).T)] = np.arange(len(lmn))
    out = []
    for shell in first:
        ranks, ks, gs = [], [], []
        for g, k in shell:
            t = ni + ni[k] + lmn[g] * mp            # k + b in mesh units
            rt = t % mp
            k2 = index[(rt[:, 0] * mp[1] + rt[:, 1]) * mp[2] + rt[:, 2]]
            gv = (t - ni[k2]) // mp
            if np.any(abs(gv) > size):
                return None
            ranks.append(rank[tuple((gv + size).T)])
            ks.append(k2)
            gs.append(gv)
        ranks, ks, gs = np.array(ranks).T, np.array(ks).T, np.array(gs).transpose(1, 0, 2)
        if np.any(ranks < 0):
            return None
        order = np.lexsort((ks, ranks), axis=1)
        rows = np.arange(len(ni))[:, None]
        out.append((ks[rows, order], gs[rows, order]))
    return out, delta


def _isolated(kpt_cart, gvec, shells, margin, chunk=27):
    """True if, seen from k-point 1, no point but those of each shell (distance,
    multiplicity) is within margin of its distance. The offsets of the k-points
    from the mesh change a distance by at most twice the largest one, so with
    margin = tol + 4 offsets no other point can enter kmesh_get's window at any
    k-point."""
    span = np.sqrt(np.max(np.sum((kpt_cart - kpt_cart[0])**2, axis=1)))
    gnorm = np.sqrt(np.sum(gvec**2, axis=1))
    reach = max(dist for dist, _ in shells) + margin + span + 1e-8
    count = [0] * len(shells)
    for start in range(0, len(gvec), chunk):
        if np.min(gnorm[start:]) > reach:
            break
        d = _distances(kpt_cart[0], kpt_cart, gvec[start:start + chunk])
        for i, (dist, _) in enumerate(shells):
            count[i] += np.count_nonzero(abs(d - dist) <= margin)
    return all(c == multi for c, (_, multi) in zip(count, shells))


def nnkpts(real_lattice, kpt_latt, tol=1e-6, search_shells=36, search_supcell_size=5,
           shell_list=None, skip_b1=False, mp_grid=None):
    """The neighbours k+b of each k-point: nnlist (1-based k-point) and nncell (G),
    in wannier90's order, and the shells used (number, distance, multiplicity,
    weight)."""
    recip = recip_lattice(real_lattice)
    kpt_cart = _frac_to_cart(kpt_latt, recip)
    lmn = _supercell(recip, search_supcell_size)
    gvec = _frac_to_cart(lmn.astype(float), recip)
    dnn, multi = _shells(kpt_cart, gvec, search_shells, tol)
    shells, weights = choose_shells(kpt_cart, gvec, dnn, multi, tol, shell_list, skip_b1)
    nntot = sum(multi[s] for s in shells)
    if nntot > 12:
        raise NnkpError("found {} nearest neighbours (more than 12); check the unit cell, "
                        "or give the shells with shell_list".format(nntot))
    nnlist = np.zeros((len(kpt_latt), nntot), dtype=int)
    nncell = np.zeros((len(kpt_latt), nntot, 3), dtype=int)
    first = _neighbours(0, kpt_cart, gvec, [(dnn[s], multi[s]) for s in shells], tol)
    mesh = None if mp_grid is None else _mesh_neighbours(kpt_latt, mp_grid, lmn, first, recip, tol)
    if mesh is not None:
        mesh, delta = mesh
        if not _isolated(kpt_cart, gvec, [(dnn[s], multi[s]) for s in shells], tol + 4 * delta + 1e-12):
            mesh = None
    if mesh is not None:
        # the distances must pass kmesh_get's test, or the search decides
        for s, (k2, g) in zip(shells, mesh):
            v = _frac_to_cart(g.astype(float), recip) + kpt_cart[k2]
            d = np.sqrt((kpt_cart[:, None, 0] - v[..., 0])**2 + (kpt_cart[:, None, 1] - v[..., 1])**2
                        + (kpt_cart[:, None, 2] - v[..., 2])**2)
            if np.any((d < dnn[s] - tol) | (d > dnn[s] + tol)):
                mesh = None
                break
    if mesh is not None:
        nnlist[:] = np.concatenate([k for k, _ in mesh], axis=1) + 1
        nncell[:] = np.concatenate([g for _, g in mesh], axis=1)
        used = [(s + 1, dnn[s], multi[s], w) for s, w in zip(shells, weights)]
        return nnlist, nncell, used
    for nkp in range(len(kpt_latt)):
        nn = 0
        found = _neighbours(nkp, kpt_cart, gvec, [(dnn[s], multi[s]) for s in shells], tol)
        for s, f in zip(shells, found):
            if len(f) != multi[s]:
                raise NnkpError("k-point {} has {} neighbours in shell {}, not {}; the k-points "
                                "are not a regular mesh".format(nkp + 1, len(f), s + 1, multi[s]))
            for g, k in f:
                nnlist[nkp, nn] = k + 1
                nncell[nkp, nn] = lmn[g]
                nn += 1
    used = [(s + 1, dnn[s], multi[s], w) for s, w in zip(shells, weights)]
    return nnlist, nncell, used


# ---- writing

def write_nnkp(file_nnkp, real_lattice, kpt_latt, projs, auto_projections, num_wann,
               nnlist, nncell, exclude_bands, spinors, now=None):
    """Write the nnkp file in wannier90's format (kmesh_write). calc_only_A is
    always F: wannier90.x does not take it from the win file."""
    recip = recip_lattice(real_lattice)
    now = now or datetime.datetime.now()
    month = "JanFebMarAprMayJunJulAugSepOctNovDec"[3 * now.month - 3:3 * now.month]
    out = []
    out.append("# File written on {:2d}{}{:4d} at {:%H:%M:%S} \n".format(now.day, month, now.year, now))
    out.append("calc_only_A  :  F\n")
    for name, lat in (("real_lattice", real_lattice), ("recip_lattice", recip)):
        out.append("begin {}".format(name))
        out.extend("".join("{:12.7f}".format(x) for x in row) for row in lat)
        out.append("end {}\n".format(name))
    out.append("begin kpoints")
    out.append("{:6d}".format(len(kpt_latt)))
    out.extend("".join("{:14.8f}".format(x) for x in k) for k in kpt_latt)
    out.append("end kpoints\n")
    name = "spinor_projections" if spinors else "projections"
    out.append("begin {}".format(name))
    out.append("{:6d}".format(len(projs)))
    for p in projs:
        out.append("".join("{:10.5f} ".format(x) for x in p.site) + "  " +
                   "{:3d}{:3d}{:3d}".format(p.l, p.m, p.radial))
        out.append("  " + "".join("{:11.7f}".format(x) for x in p.z) + " " +
                   "".join("{:11.7f}".format(x) for x in p.x) + " {:7.2f}".format(p.zona))
        if spinors:
            out.append("  {:3d} ".format(p.s) + "".join("{:11.7f}".format(x) for x in p.s_qaxis))
    out.append("end {}\n".format(name))
    if auto_projections:
        out.append("begin auto_projections")
        out.append("{:6d}".format(num_wann))
        out.append("{:6d}".format(0))
        out.append("end auto_projections\n")
    out.append("begin nnkpts")
    out.append("{:4d}".format(nnlist.shape[1]))
    for nkp in range(nnlist.shape[0]):
        for nn in range(nnlist.shape[1]):
            out.append("{:8d}{:8d}   ".format(nkp + 1, nnlist[nkp, nn]) +
                       "".join("{:4d}".format(g) for g in nncell[nkp, nn]))
    out.append("end nnkpts\n")
    out.append("begin exclude_bands")
    out.append("{:4d}".format(len(exclude_bands)))
    out.extend("{:4d}".format(b) for b in exclude_bands)
    out.append("end exclude_bands")
    with open(file_nnkp, "w") as fp:
        fp.write("\n".join(out) + "\n")


def make_nnkp(prefix, file_nnkp=None, log=None, projections=True):
    """Read prefix.win and write prefix.nnkp (or file_nnkp); return a dict of
    what was written. With projections=False the projections, auto_projections and
    num_wann of prefix.win are not used, and prefix.nnkp has no projections."""
    log = log or logging.getLogger(__name__)
    win = Win(prefix, log=log)
    for keyword, why in (("kmesh_shell_from_file", "b-vectors from a file"),
                         ("gamma_only", "gamma_only"),
                         ("higher_order_nearest_shells", "higher-order b-vectors")):
        if _logical(win, keyword):
            raise NnkpError("{} = .true. ({}) is not supported; use wannier90.x -pp".format(keyword, why))
    if win._get_param_keyword("higher_order_n", 1, dtype=int) != 1:
        raise NnkpError("higher_order_n > 1 is not supported; use wannier90.x -pp")
    if projections and win._get_param_keyword("select_projections", None, dtype=str) is not None:
        raise NnkpError("select_projections is not supported; use wannier90.x -pp")

    num_wann = win._get_param_keyword("num_wann", None, dtype=int) if projections else 0
    if projections and (num_wann is None or num_wann <= 0):
        raise NnkpError("num_wann must be given and greater than zero")
    if win.num_bands < num_wann:
        raise NnkpError("num_bands must be greater than or equal to num_wann")
    if len(win.mp_grid) != 3 or min(win.mp_grid) < 1:
        raise NnkpError("mp_grid must be three numbers greater than zero")

    real_lattice = read_lattice(win)
    b, det = _inv3(real_lattice)
    inv_lattice = b / det
    kpt_latt = read_kpoints(win, win.mp_grid)
    spinors = _logical(win, "spinors")
    exclude = win._get_param_keyword("exclude_bands", None, dtype=str)
    exclude_bands = [] if exclude is None else _range_vector("exclude_bands", exclude)

    tol = win._get_param_keyword("kmesh_tol", "1e-6", dtype=_fortran_float)
    search_shells = win._get_param_keyword("search_shells", 36, dtype=int)
    supcell = win._get_param_keyword("search_supcell_size", 5, dtype=int)
    shell_list = win._get_param_keyword("shell_list", None, dtype=str)
    if shell_list is not None:
        shell_list = _range_vector("shell_list", shell_list)
    num_shells = win._get_param_keyword("num_shells", None, dtype=int)
    if num_shells is not None and num_shells != len(shell_list or []):
        raise NnkpError("num_shells (obsolete) does not agree with shell_list")
    if tol < 0 or search_shells < 0:
        raise NnkpError("kmesh_tol and search_shells must be positive")
    if supcell < 1:
        # the translations are then only G = 0, and k - b is never found
        raise NnkpError("search_supcell_size must be at least 1")
    skip_b1 = _logical(win, "skip_b1_tests")

    auto = projections and _logical(win, "auto_projections")
    block = win._find_block("projections") if projections else None
    projs = []
    if block is not None:
        if auto:
            raise NnkpError("cannot specify both auto_projections and a projections block")
        labels, atoms_cart = read_atoms(win, real_lattice)
        projs = read_projections(block, labels, atoms_cart, inv_lattice, num_wann, spinors, log)

    nnlist, nncell, shells = nnkpts(real_lattice, kpt_latt, tol, search_shells, supcell,
                                    shell_list, skip_b1, win.mp_grid)
    file_nnkp = file_nnkp or prefix + ".nnkp"
    write_nnkp(file_nnkp, real_lattice, kpt_latt, projs, auto, num_wann, nnlist, nncell,
               exclude_bands, spinors)
    return {"file": file_nnkp, "num_kpts": len(kpt_latt), "mp_grid": [int(n) for n in win.mp_grid],
            "nntot": nnlist.shape[1],
            "shells": shells, "num_proj": len(projs), "auto_projections": auto,
            "exclude_bands": exclude_bands}


def main(argv=None, for_cli=False):
    if argv is None:
        argv = sys.argv[1:]
    progname = "symwannier nnkp" if for_cli else "python make_nnkp.py"

    parser = argparse.ArgumentParser(
        prog=progname,
        description="Write prefix.nnkp from prefix.win, as wannier90.x -pp prefix does.")
    parser.add_argument("-o", "--output", metavar="FILE",
                        help="File to write (default: prefix.nnkp)")
    parser.add_argument("--no-projections", action="store_true",
                        help="Write no projections, for a run of pw2wannier90.x without Amn "
                             "(write_amn = .false.); those of prefix.win and num_wann are not used")
    parser.add_argument("prefix", help="Prefix of prefix.win")
    args = parser.parse_args(argv)

    with _console_logging() as log:
        _report_start(progname, argv)
        _section("Input")
        log.info("Reading %s.win", args.prefix)
        try:
            info = make_nnkp(args.prefix, args.output, log=log, projections=not args.no_projections)
        except (NnkpError, ValueError, FileNotFoundError) as e:
            log.error("%s", e)
            sys.exit(1)
        mp_grid = info["mp_grid"]
        log.info("  %-12s %d x %d x %d (%d k-points)", "k-mesh", *mp_grid, info["num_kpts"])
        log.info("  %-12s %s", "projections",
                 "auto_projections" if info["auto_projections"] else info["num_proj"] or "none")
        if info["exclude_bands"]:
            log.info("  %-12s %s", "exclude", _ranges(info["exclude_bands"]))

        _section("b-vectors")
        log.info("  shell   |b| (1/Ang)  vectors  weight (Ang^2)")
        for shell, dist, multi, w in info["shells"]:
            log.info("  %5d  %12.6f  %7d  %14.6f", shell, dist, multi, w)
        log.info("  %d neighbours of each k-point", info["nntot"])

        _section("Output")
        log.info("Output written:")
        log.info("  %s", info["file"])
        _report_end()


def _ranges(values):
    """1 2 3 7 -> "1-3, 7"."""
    out = []
    for v in values:
        if out and v == out[-1][1] + 1:
            out[-1][1] = v
        else:
            out.append([v, v])
    return ", ".join(str(a) if a == b else "{}-{}".format(a, b) for a, b in out)


if __name__ == "__main__":
    main()
