"""Rotation matrices of wannier90's projections, as pw2wannier90.x writes them to
prefix.isym, made from the win file: for projections other than those of the DFT run.

A projection is a combination of real harmonics (l <= 3) on its center, times a spinor.
rotmat[g, m, n] = <g_m| g |g_n>, with (g f)(r) = f(g^-1 r) and, for spinors, the matrices of
prefix.isym (pw2wannier90.x get_rotation_matrix).
"""

import numpy as np


def real_harmonics(l, r):
    """The 2l+1 real harmonics of wannier90 (mr = 1 .. 2l+1) at the unit vectors r[n, 3]."""
    x, y, z = r[:, 0], r[:, 1], r[:, 2]
    fpi = 4 * np.pi
    if l == 0:
        return np.full((len(r), 1), 1 / np.sqrt(fpi))
    if l == 1:
        c = np.sqrt(3 / fpi)
        return np.stack([c * z, c * x, c * y], axis=1)
    if l == 2:
        return np.stack([np.sqrt(1.25 / fpi) * (3 * z * z - 1),
                         np.sqrt(15 / fpi) * x * z,
                         np.sqrt(15 / fpi) * y * z,
                         np.sqrt(3.75 / fpi) * (x * x - y * y),
                         np.sqrt(3.75 / fpi) * 2 * x * y], axis=1)
    if l == 3:
        c1 = 0.25 * np.sqrt(10.5 / np.pi)
        c2 = 0.25 * np.sqrt(105 / np.pi)
        c3 = 0.25 * np.sqrt(17.5 / np.pi)
        return np.stack([0.25 * np.sqrt(7 / np.pi) * (5 * z * z - 3) * z,
                         c1 * (5 * z * z - 1) * x,
                         c1 * (5 * z * z - 1) * y,
                         c2 * z * (x * x - y * y),
                         c2 * 2 * x * y * z,
                         c3 * (x ** 3 - 3 * x * y * y),
                         c3 * (3 * x * x * y - y ** 3)], axis=1)
    raise ValueError("l = {}: only s, p, d and f shells".format(l))


def axes_matrix(zaxis, xaxis):
    """pw2wannier90.x set_u_matrix: the rows are the unit vectors x, y = z x x, z of
    the local axes, so that an orbital of the local axes at r is Y(u r)."""
    z = np.asarray(zaxis, dtype=float) / np.linalg.norm(zaxis)
    x = np.asarray(xaxis, dtype=float) / np.linalg.norm(xaxis)
    if abs(np.dot(x, z)) > 1e-6:
        raise ValueError("xaxis and zaxis are not orthogonal")
    return np.array([x, np.cross(z, x), z])


# the position of each shell in a list of all real harmonics, s to f
_FIRST = {0: 0, 1: 1, 2: 4, 3: 9}
_NUM = 16

_S, _PZ, _PX, _PY, _DZ2, _DX2Y2 = 0, 1, 2, 3, 4, 7
_B2, _B3, _B6, _B12 = (1 / np.sqrt(x) for x in (2, 3, 6, 12))
# ylm_wannier's hybrids, l = -1 .. -5
_SP2 = [{_S: _B3, _PX: -_B6, _PY: _B2}, {_S: _B3, _PX: -_B6, _PY: -_B2}, {_S: _B3, _PX: 2*_B6}]
_HYBRIDS = {
    -1: [{_S: _B2, _PX: _B2}, {_S: _B2, _PX: -_B2}],
    -2: _SP2,
    -3: [{_S: .5, _PX: .5, _PY: .5, _PZ: .5}, {_S: .5, _PX: .5, _PY: -.5, _PZ: -.5},
         {_S: .5, _PX: -.5, _PY: .5, _PZ: -.5}, {_S: .5, _PX: -.5, _PY: -.5, _PZ: .5}],
    -4: _SP2 + [{_PZ: _B2, _DZ2: _B2}, {_PZ: -_B2, _DZ2: _B2}],
    -5: [{_S: _B6, _PX: -_B2, _DZ2: -_B12, _DX2Y2: .5}, {_S: _B6, _PX: _B2, _DZ2: -_B12, _DX2Y2: .5},
         {_S: _B6, _PY: -_B2, _DZ2: -_B12, _DX2Y2: -.5}, {_S: _B6, _PY: _B2, _DZ2: -_B12, _DX2Y2: -.5},
         {_S: _B6, _PZ: -_B2, _DZ2: _B3}, {_S: _B6, _PZ: _B2, _DZ2: _B3}],
}


def _angular(l, m):
    c = np.zeros(_NUM)
    if l >= 0:
        c[_FIRST[l] + m - 1] = 1
    else:
        for i, x in _HYBRIDS[l][m - 1].items():
            c[i] = x
    return c


def harmonics_rotation(rot):
    """R [16, 16] with Y_j(rot r) = sum_i Y_i(r) R_ij for the real harmonics s to f."""
    p = np.random.default_rng(20261218).normal(size=(96, 3))
    p = p / np.linalg.norm(p, axis=1)[:, None]
    out = np.zeros((_NUM, _NUM))
    for l, i in _FIRST.items():
        s = slice(i, i + 2*l + 1)
        out[s, s] = np.linalg.lstsq(real_harmonics(l, p), real_harmonics(l, p @ np.asarray(rot).T),
                                    rcond=None)[0]
    return out


def spinor(qaxis, sign):
    """pw2wannier90.x spinor: the state of spin sign along qaxis."""
    if np.linalg.norm(qaxis) < 1e-6:
        raise ValueError("a spin quantization axis of length zero")
    x, y, z = np.asarray(qaxis, dtype=float) / np.linalg.norm(qaxis)
    half, phase = np.arccos(np.clip(z, -1, 1)) / 2, np.exp(1j * np.arctan2(y, x))
    if sign > 0:
        return np.array([np.cos(half), phase * np.sin(half)])
    return np.array([-np.conj(phase) * np.sin(half), np.cos(half)])


def operation_matrices(sym, a):
    """g on the real harmonics s to f [nsym, 16, 16], and on the spin [nsym, 2, 2] (None without
    spinors); for time reversal the coefficients are conjugated first."""
    a = np.asarray(a, dtype=float)
    ang = np.array([harmonics_rotation(np.linalg.inv(a) @ s @ a) for s in sym.s])
    if not sym.spinors:
        return ang, None
    spin = np.conj(sym.u_spin).swapaxes(1, 2)
    return ang, np.array([u @ sym.uspin_T if t == 1 else u for u, t in zip(spin, sym.t_rev)])


def rotation_matrices(projections, sym, a, tol=1e-3):
    """rotmat [nsym, n, n] of the projections (make_nnkp.Projection) and their centers.

    a : lattice vectors (rows). Raises ValueError if the projections are not closed
    under the operations of sym.
    """
    n = len(projections)
    centers = np.array([p.site for p in projections], dtype=float)
    # functions of different radial parts are taken as independent
    radial = [(p.radial, round(p.zona, 8)) for p in projections]
    alike = np.array([[r1 == r2 for r2 in radial] for r1 in radial])
    ang = np.array([harmonics_rotation(axes_matrix(p.z, p.x)) @ _angular(p.l, p.m)
                    for p in projections])
    spin = None
    if projections[0].s is not None:
        spin = np.array([spinor(p.s_qaxis, p.s) for p in projections])
    # the same function twice (also in another cell), or two that are not orthogonal
    d = ang @ ang.T
    if spin is not None:
        d = d * (np.conj(spin) @ spin.T)
    apart = centers[None, :] - centers[:, None]
    here = np.all(np.abs(apart - np.round(apart)) < tol, axis=2)
    bad = np.argwhere(np.triu(here & alike & (np.abs(d) > 1e-5), 1))
    if len(bad):
        raise ValueError("projections {} and {} at ({:.5f} {:.5f} {:.5f}) are not orthogonal "
                         "(the same orbital given twice, or overlapping hybrids or spins)".format(*(bad[0] + 1), *centers[bad[0][0]]))
    a = np.asarray(a, dtype=float)
    out = np.zeros([sym.nsym, n, n], dtype=complex)
    for g in range(sym.nsym):
        # g^-1 r = rot r for a Cartesian column r
        rot = np.linalg.inv(a) @ sym.s[g] @ a
        d = ang @ harmonics_rotation(rot) @ ang.T
        if spin is not None:
            right = spin
            if sym.t_rev[g] == 1:
                right = np.conj(spin) @ sym.uspin_T.T
            d = d * (np.conj(spin) @ np.conj(sym.u_spin[g]).T @ right.T)
        images = np.array([sym.apply_r(g, c) for c in centers])
        shift = images[None, :] - centers[:, None]                   # [m, n, 3]
        there = np.all(np.abs(shift - np.round(shift)) < tol, axis=2)
        for i in np.flatnonzero(~np.any(there, axis=0)):
            raise ValueError(
                "the projection centers are not closed under the symmetry: ({:.5f} {:.5f} {:.5f}) "
                "needs also its image ({:.5f} {:.5f} {:.5f})".format(*centers[i], *(images[i] % 1.0)))
        d = np.where(there & alike, d, 0)
        dev = np.abs(np.conj(d.T) @ d - np.eye(n))
        if np.max(dev) > 1e-5:
            i = int(np.argmax(np.max(dev, axis=0)))
            raise ValueError(
                "symmetry operation {} takes projection {} (l = {}, mr = {}) out of the "
                "projections; add the other orbitals of its shell".format(
                    g + 1, i + 1, projections[i].l, projections[i].m))
        d[np.abs(d) < 1e-10] = 0
        out[g] = d
    return out, centers
