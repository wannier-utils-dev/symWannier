"""A change of basis within whole orbital shells of the projections (--basis FILE).

The win file keeps ordinary projections (e.g. "Ce: f" with spinors), so that
wannier90.x -pp and pw2wannier90.x need no change; this module turns the
projections of a whole shell on one site into another orthonormal set of the same
shell: |j, m_j> states, the cubic combinations of them, the orbitals in other local
axes, or any unitary matrix. The trial functions g_n go to g'_a = sum_n g_n C_na,
so that

    A'(k) = A(k) C                         (Amn = <psi_mk|g_n>)
    D'(g) = C^dagger D(g) C                (rotation matrix of the projections)
    D'(g) = C^dagger D(g) C^*              (g with time reversal)

with C unitary and block diagonal in the shells: the projections of a shell share
their centre, so the centres and the lattice shifts of the symmetry operations are
those of the shell. The second form follows from the expansion of Amn.symmetrize_expand,
which conjugates after the rotation for an operation with time reversal.

The file has one line per shell (several shells of one species in turn):

    site : shell : transform ...

site is an atom label of atoms_frac / atoms_cart in the win file (every atom with
that label), f=x,y,z (crystal) or c=x,y,z (Cartesian, Angstrom); shell is s, p, d,
f or l=0..3. The transforms:

    j                  |j, m_j>, j = l - 1/2 then l + 1/2 (spinors)
    j-cubic            the same states in combinations of the cubic double group
    z=a,b,c x=a,b,c    local axes, as in wannier90's projections (Cartesian)
    matrix=FILE        any unitary matrix: lines "row col re im", 1-based, rows the
                       projections of the shell in the order of prefix.nnkp,
                       columns the new functions; entries not given are zero

Axes and j / j-cubic combine: the states are then built in the local axes, with the
spin turned together with the orbitals. Axes alone turn the orbitals only, as
wannier90's projections do; the spin stays quantized along z. A line

    legacy-sort-ud

puts all "up" functions (m_j > 0, or spin up) before all "down" ones, as the
sort_ud keyword of a modified wannier90 3.x did, to reproduce its order.

A line

    centre [: shell] : site : num=N [: cutoff=A] [: window=lo,hi]

asks for N functions at centre (an atom label, f= or c=, as above) and at every
centre of its orbit, made of the projections (of the shell, if given) within A
Angstrom of it (by default the nearest shell of projection centres), chosen by
symmetry and by the Bloch states with energies in window (eV; all bands by
default); see site_functions.py. Such lines need symwannier wannierize -s / -S.
The changes within shells of the file apply first: the functions are then made of
the new projections, and take their labels where they carry the same matrices.

The |j, m_j> and cubic states are those of the modified pw2wannier90.x
(jylm_wannier, l = -99 .. -87) with their phases, so that results can be compared
with it: within a j, the states run m_j = j, -j, j-1, -(j-1), ... (mr = 1, 2, ...
with spin up, then down, as wannier90 orders spinor projections).
"""

import os
import logging

import numpy as np


# ----------------------------------------------------------------------------------
# wannier90's real harmonics (pw2wannier90.x ylm_wannier), l = 0 .. 3, of unit vectors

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


def _ylm(l, m):
    """Y_lm (m >= 0) as coefficients of the real harmonics, with the signs of
    pw2wannier90.x's yl1m1 .. yl3m3: Y_l1 = -(x-like + i y-like)/sqrt2, Y_l2 =
    +(...)/sqrt2, Y_l3 = -(...)/sqrt2."""
    v = np.zeros(2 * l + 1, dtype=complex)
    if m == 0:
        v[0] = 1
        return v
    sign = -1 if m % 2 else 1
    v[2 * m - 1] = sign / np.sqrt(2)
    v[2 * m] = sign * 1j / np.sqrt(2)
    return v


# ----------------------------------------------------------------------------------
# the |j, m_j> and cubic states of the modified pw2wannier90.x (jylm_wannier)

_J = {-99: (3, 3.5), -98: (3, 2.5), -97: (2, 2.5), -96: (2, 1.5), -95: (1, 1.5),
      -94: (1, 0.5), -93: (0, 0.5), -89: (3, 3.5), -88: (3, 2.5), -87: (2, 2.5)}

# the cubic double-group representation of each state (mr) of a code
_GAMMA = {-93: [6], -94: [6], -95: [8, 8], -96: [8, 8], -87: [7, 8, 8], -88: [7, 8, 8],
          -89: [6, 7, 8, 8]}

# the codes of a whole shell, j = l - 1/2 first
_SHELL_CODES = {"j": {0: [-93], 1: [-94, -95], 2: [-96, -97], 3: [-98, -99]},
                "j-cubic": {0: [-93], 1: [-94, -95], 2: [-96, -87], 3: [-88, -89]}}


def _legacy_state(code, mr, spin):
    """The state (l, mr) = (code, mr) with spin_eig = spin of jylm_wannier, as an
    array [2, 2l+1]: its up and down components in the real harmonics."""
    l = _J[code][0]
    # m > l: zero, only so that the tables below can be written for all l at once
    Y = {m: _ylm(l, m) if m <= l else np.zeros(2 * l + 1, dtype=complex) for m in range(4)}
    cY = {m: np.conj(v) for m, v in Y.items()}
    zero = np.zeros(2 * l + 1, dtype=complex)
    r = np.sqrt
    s1o3, s2o3, s3o4 = 1 / r(3), r(2) / r(3), r(3) / 2
    s1o5, s2o5, s3o5, s4o5 = 1 / r(5), r(2) / r(5), r(3) / r(5), 2 / r(5)
    s1o6, s5o6 = 1 / r(6), r(5) / r(6)
    s1o7, s2o7, s3o7, s4o7, s5o7, s6o7 = 1 / r(7), r(2) / r(7), r(3) / r(7), 2 / r(7), r(5) / r(7), r(6) / r(7)
    s5o12, s7o12 = r(5) / r(12), r(7) / r(12)
    up = dn = None
    if code < -90:
        table = {
            (-99, 1): (Y[3], zero),
            (-99, 2): (s6o7 * Y[2], s1o7 * Y[3]),
            (-99, 3): (s5o7 * Y[1], s2o7 * Y[2]),
            (-99, 4): (s4o7 * Y[0], s3o7 * Y[1]),
            (-98, 1): (s1o7 * Y[2], -s6o7 * Y[3]),
            (-98, 2): (s2o7 * Y[1], -s5o7 * Y[2]),
            (-98, 3): (s3o7 * Y[0], -s4o7 * Y[1]),
            (-97, 1): (Y[2], zero),
            (-97, 2): (s4o5 * Y[1], s1o5 * Y[2]),
            (-97, 3): (s3o5 * Y[0], s2o5 * Y[1]),
            (-96, 1): (s1o5 * Y[1], -s4o5 * Y[2]),
            (-96, 2): (s2o5 * Y[0], -s3o5 * Y[1]),
            (-95, 1): (Y[1], zero),
            (-95, 2): (s2o3 * Y[0], s1o3 * Y[1]),
            (-94, 1): (s1o3 * Y[0], -s2o3 * Y[1]),
            (-93, 1): (Y[0], zero),
        }
        up, dn = table[(code, mr)]
        if spin == -1:
            # jylm_wannier: "for down spin, i.e., jz<0 state"
            if (code + 100) % 4 // 2 + mr % 2 == 1:
                up, dn = -np.conj(dn), np.conj(up)
            else:
                up, dn = np.conj(dn), -np.conj(up)
        return np.array([up, dn])
    # the cubic states, written out for both spins; n1 = (-conjg(yl.m1)) and
    # n3 = (-conjg(yl3m3)) as in the Fortran
    if code == -87:
        n1 = -cY[1]
        table = {
            (-87, 1, 1): (s1o6 * Y[2] - s5o6 * s1o5 * cY[2], -s5o6 * s4o5 * n1),
            (-87, 1, -1): (-s5o6 * s4o5 * Y[1], -s5o6 * s1o5 * Y[2] + s1o6 * cY[2]),
            (-87, 2, 1): (s1o6 * s4o5 * Y[1], s1o6 * s1o5 * Y[2] + s5o6 * cY[2]),
            (-87, 2, -1): (-s5o6 * Y[2] - s1o6 * s1o5 * cY[2], -s1o6 * s4o5 * n1),
            (-87, 3, 1): (s3o5 * Y[0], s2o5 * Y[1]),
            (-87, 3, -1): (s2o5 * n1, s3o5 * Y[0]),
        }
        up, dn = table[(code, mr, spin)]
        return np.array([up, dn])
    n1, n3 = -cY[1], -cY[3]
    table = {
        (-89, 1, 1): (s7o12 * s4o7 * Y[0], s7o12 * s3o7 * Y[1] + s5o12 * n3),
        (-89, 1, -1): (-s5o12 * Y[3] - s7o12 * s3o7 * n1, -s7o12 * s4o7 * Y[0]),
        (-89, 2, 1): (s3o4 * s6o7 * Y[2] - 0.5 * s2o7 * cY[2], s3o4 * s1o7 * Y[3] - 0.5 * s5o7 * n1),
        (-89, 2, -1): (-0.5 * s5o7 * Y[1] + s3o4 * s1o7 * n3, -0.5 * s2o7 * Y[2] + s3o4 * s6o7 * cY[2]),
        (-89, 3, 1): (0.5 * s6o7 * Y[2] + s3o4 * s2o7 * cY[2], 0.5 * s1o7 * Y[3] + s3o4 * s5o7 * n1),
        (-89, 3, -1): (s3o4 * s5o7 * Y[1] + 0.5 * s1o7 * n3, s3o4 * s2o7 * Y[2] + 0.5 * s6o7 * cY[2]),
        (-89, 4, 1): (s7o12 * Y[3] - s5o12 * s3o7 * n1, -s5o12 * s4o7 * Y[0]),
        (-89, 4, -1): (-s5o12 * s4o7 * Y[0], -s5o12 * s3o7 * Y[1] + s7o12 * n3),
        (-88, 1, 1): (s1o6 * s1o7 * Y[2] - s5o6 * s5o7 * cY[2], -s1o6 * s6o7 * Y[3] + s5o6 * s2o7 * n1),
        (-88, 1, -1): (-s5o6 * s2o7 * Y[1] + s1o6 * s6o7 * n3, s5o6 * s5o7 * Y[2] - s1o6 * s1o7 * cY[2]),
        (-88, 2, 1): (s1o6 * s2o7 * Y[1] + s5o6 * s6o7 * n3, -s1o6 * s5o7 * Y[2] - s5o6 * s1o7 * cY[2]),
        (-88, 2, -1): (-s5o6 * s1o7 * Y[2] - s1o6 * s5o7 * cY[2], s5o6 * s6o7 * Y[3] + s1o6 * s2o7 * n1),
        (-88, 3, 1): (s3o7 * Y[0], -s4o7 * Y[1]),
        (-88, 3, -1): (s4o7 * n1, -s3o7 * Y[0]),
    }
    up, dn = table[(code, mr, spin)]
    return np.array([up, dn])


def _fraction(x):
    """3.5 -> "7/2"."""
    n = int(round(2 * x))
    return "{}/2".format(n) if n % 2 else str(n // 2)


def shell_states(kind, l):
    """The states of a whole shell for kind "j" or "j-cubic": a list of (state [2,
    2l+1], spin sign, label), in the order of the module docstring."""
    states = []
    for code in _SHELL_CODES[kind][l]:
        j = _J[code][1]
        for mr in range(1, _num_mr(code) + 1):
            for spin in (1, -1):
                sign = "+" if spin == 1 else "-"
                label = "j={}".format(_fraction(j))
                if kind == "j-cubic":
                    label += " Gamma{}".format(_GAMMA[code][mr - 1])
                if code < -90:
                    label += " m_j={}{}".format(sign, _fraction(j - (mr - 1)))
                else:
                    label += " " + sign
                states.append((_legacy_state(code, mr, spin), spin, label))
    return states


def _num_mr(code):
    """The number of mr of a code, as jylm_wannier checks it."""
    return (abs(code) % 10 - 1) // 2


# ----------------------------------------------------------------------------------
# rotations

def axes_matrix(zaxis, xaxis):
    """pw2wannier90.x set_u_matrix: the rows are the unit vectors x, y = z x x, z of
    the local axes, so that an orbital of the local axes at r is Y(u r)."""
    z = np.asarray(zaxis, dtype=float)
    x = np.asarray(xaxis, dtype=float)
    if np.linalg.norm(z) < 1e-6 or np.linalg.norm(x) < 1e-6:
        raise ValueError("an axis of length zero")
    z = z / np.linalg.norm(z)
    x = x / np.linalg.norm(x)
    if abs(np.dot(x, z)) > 1e-6:
        raise ValueError("xaxis and zaxis are not orthogonal")
    return np.array([x, np.cross(z, x), z])


def spin_rotation(rot):
    """An SU(2) matrix of the proper rotation rot (3x3, acting on column vectors)."""
    from scipy.spatial.transform import Rotation
    qx, qy, qz, qw = Rotation.from_matrix(rot).as_quat()
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    return qw * np.eye(2) - 1j * (qx * sx + qy * sy + qz * sz)


_POINTS = None


def _sample_points():
    """Unit vectors to fit the change of basis on (fixed, so that it is reproducible)."""
    global _POINTS
    if _POINTS is None:
        p = np.random.default_rng(20261218).normal(size=(96, 3))
        _POINTS = p / np.linalg.norm(p, axis=1)[:, None]
    return _POINTS


# ----------------------------------------------------------------------------------
# the file

_SHELLS = {"s": 0, "p": 1, "d": 2, "f": 3}


def _vector(text, what):
    try:
        v = np.array([float(x) for x in text.split(",")])
    except ValueError:
        v = None
    if v is None or v.shape != (3,):
        raise ValueError("{}: {!r} is not three numbers separated by commas".format(what, text))
    return v


def _unitarity_error(c):
    """max |C^dagger C - 1|; infinite for entries that are not finite (nan would
    compare false with any threshold)."""
    if not np.all(np.isfinite(c)):
        return np.inf
    return np.abs(np.conj(c.T) @ c - np.eye(c.shape[1])).max()


def _read_matrix(path, n):
    m = np.zeros((n, n), dtype=complex)
    with open(path) as fp:
        for line in fp:
            words = line.split("#")[0].split("!")[0].split()
            if not words:
                continue
            if len(words) != 4:
                raise ValueError("{}: {!r} is not \"row col re im\"".format(path, line.strip()))
            i, j = int(words[0]), int(words[1])
            if not (1 <= i <= n and 1 <= j <= n):
                raise ValueError("{}: row or column out of 1..{} in {!r}".format(path, n, line.strip()))
            m[i - 1, j - 1] = float(words[2]) + 1j * float(words[3])
    return m


class BasisChange:
    """The change of basis of the projections and how to apply it. Read it with
    read_basis.

    In general a new function is a finite combination of the projections g_n of
    the run, also of other cells R,

        g'_a(r) = sum_(n,R) g_n(r - R) C_R[n, a],

    given as parts = {R: C_R} (num_proj x num_wann). Then

        A'(k) = sum_R exp(-2 pi i k.R) A(k) C_R

    at every k, and the rotation matrices of the new functions follow from those of
    the projections (apply_rotmat). A change within shells (--basis FILE) has the
    single part R = 0 with C square and unitary: D'(g) = C^dagger D(g) C."""

    def __init__(self, matrix, labels, spins, shells, sort_ud=False, parts=None, centers=None):
        if parts is None:
            parts = {(0, 0, 0): matrix}
        self.parts = {tuple(int(x) for x in R): np.asarray(c, dtype=complex) for R, c in parts.items()}
        self.matrix = self.parts.get((0, 0, 0)) if matrix is None else matrix  # g'_a = sum_n g_n C_na
        self.sort_ud = sort_ud        # columns reordered across shells (and sites)
        self.labels = labels          # of the new functions; None where unchanged
        self.spins = spins
        self.shells = shells          # (description, column indices) for the log
        self.new_centers = None if centers is None else np.asarray(centers, dtype=float)
        first = next(iter(self.parts.values()))
        self.num_proj, self.num_wann = first.shape
        # within the cell and the centres: the rotation matrices are C^dagger D C
        self.local = list(self.parts) == [(0, 0, 0)] and self.new_centers is None
        self.sites = []               # site lines, to be built from Amn (site_functions)

    def apply_amn(self, amn, kpoints=None):
        """A'(k) = sum_R exp(-2 pi i k.R) A(k) C_R, for amn[k, band, n] at kpoints
        (crystal)."""
        out = 0
        for R, c in self.parts.items():
            a = np.einsum("kmn,na->kma", amn, c, optimize=True)
            if R != (0, 0, 0):
                a = a * np.exp(-2j * np.pi * (np.asarray(kpoints, dtype=float) @ np.array(R)))[:, None, None]
            out = out + a
        return out

    def apply_rotmat(self, rotmat, t_rev, sym=None, rshift=None):
        """The rotation matrices of the new functions, D'(g)[isym, b, a]:
        g g'_a = sum_b g'_b(r - L) D'_ba, L the lattice vector by which g takes the
        centre of a to that of b. Within the cell and the centres this is
        C^dagger D(g) C, or C^dagger D(g) C^* for g with time reversal; otherwise it is
        found in real space from D(g) and the lattice shifts rshift of the
        projections (Amn._lattice_shifts), which needs sym and the new centres."""
        if self.local:
            c = self.matrix
            ch = np.conj(c.T)
            out = np.empty_like(rotmat)
            for isym in range(rotmat.shape[0]):
                out[isym] = ch @ rotmat[isym] @ (np.conj(c) if t_rev[isym] == 1 else c)
            # entries that are zero by the block structure stay exactly zero; the others
            # keep their rounding
            return out
        funcs = self._functions()
        norms = [sum(abs(v) ** 2 for v in f.values()) for f in funcs]
        out = np.zeros([rotmat.shape[0], self.num_wann, self.num_wann], dtype=complex)
        for isym in range(rotmat.shape[0]):
            s = np.asarray(sym.s[isym])
            for a, f in enumerate(funcs):
                image = {}
                for (n, R), v in f.items():
                    v = np.conj(v) if t_rev[isym] == 1 else v
                    R2 = tuple(int(x) for x in rshift[isym, n] + np.array(R) @ s)
                    for m in np.nonzero(rotmat[isym, :, n])[0]:
                        key = (m, R2)
                        image[key] = image.get(key, 0) + rotmat[isym, m, n] * v
                ga = sym.apply_r(isym, self.new_centers[a])
                for b, h in enumerate(funcs):
                    L = ga - self.new_centers[b]
                    if not np.allclose(L, np.round(L), atol=1e-4):
                        continue
                    L = np.round(L).astype(int)
                    out[isym, b, a] = sum(np.conj(v) * image.get((n, tuple(int(x) for x in np.array(R) + L)), 0)
                                          for (n, R), v in h.items()) / norms[b]
            dev = np.abs(out[isym].conj().T @ out[isym] - np.eye(self.num_wann)).max()
            if dev > 1e-6:
                raise ValueError("the new functions are not closed under symmetry operation {} "
                                 "(deviation from unitarity {:.1e}): give a whole orbit of "
                                 "centres".format(isym + 1, dev))
        return out

    def _functions(self):
        """The new functions as {(n, R): coefficient}."""
        funcs = [dict() for _ in range(self.num_wann)]
        for R, c in self.parts.items():
            for n, a in zip(*np.nonzero(np.abs(c) > 1e-14)):
                funcs[a][(int(n), R)] = c[n, a]
        return funcs

    def apply_centers(self, centers):
        """The centre of each new function: the one given, or that of the projections
        it is made of."""
        if self.new_centers is not None:
            return self.new_centers.copy()
        if centers is None:
            return None
        out = np.empty_like(centers)
        for a in range(self.num_wann):
            rows = np.nonzero(np.abs(self.matrix[:, a]) > 1e-12)[0]
            out[a] = centers[rows[0]]
            if not np.allclose(centers[rows], centers[rows[0]], atol=1e-6):
                raise ValueError("the new function {} mixes projections on different centres"
                                 .format(a + 1))
        return out

    def log_summary(self, log):
        """Which initial projection each column is (the minimization may mix them)."""
        for text, cols in self.shells:
            log.info("basis: %s", text)
            for a in cols:
                log.info("  projection %3d  %s", a + 1, self.labels[a])


def read_basis(file_basis, nnkp, win=None, log=None):
    """The BasisChange of file_basis for the projections of nnkp (prefix.nnkp).

    win (a Win) gives the atom labels; it is needed only when the file names atoms.
    """
    log = log or logging.getLogger(__name__)
    proj = getattr(nnkp, "proj", None) or []
    if not proj:
        raise ValueError("{}: prefix.nnkp has no projections (auto_projections, e.g. "
                         "atom_proj, is not supported by --basis)".format(file_basis))
    num_wann = len(proj)
    spinors = bool(getattr(nnkp, "spinors", False))
    matrix = np.eye(num_wann, dtype=complex)
    labels = [None] * num_wann
    spins = [p["spin"] for p in proj]
    shells = []
    taken = set()
    sort_ud = False
    atoms = None
    sites = []
    base = os.path.dirname(os.path.abspath(file_basis))
    with open(file_basis) as fp:
        lines = fp.readlines()
    for nline, raw in enumerate(lines, 1):
        text = raw.split("#")[0].split("!")[0].strip()
        if not text:
            continue
        where = "{}:{}".format(file_basis, nline)
        if text.lower() == "legacy-sort-ud":
            if not spinors:
                raise ValueError("{}: legacy-sort-ud needs spinors".format(where))
            sort_ud = True
            continue
        fields = [f.strip() for f in text.split(":")]
        if len(fields) >= 2 and all(fields) and "site" in [f.lower() for f in fields[1:3]]:
            sites.append(_site_request(fields, where, nnkp, win, base))
            continue
        if len(fields) < 3 or not all(fields):
            raise ValueError("{}: {!r} is not \"site : shell : transform\"".format(where, text))
        site, shell, options = fields[0], fields[1].lower(), fields[2:]
        if shell in _SHELLS:
            l = _SHELLS[shell]
        elif shell.startswith("l=") and shell[2:].strip() in ("0", "1", "2", "3"):
            l = int(shell[2:])
        else:
            raise ValueError("{}: shell {!r} is not s, p, d, f or l=0..3".format(where, fields[1]))
        # the transform
        kind, zaxis, xaxis, matfile = None, None, None, None
        for opt in options:
            o = opt.lower()
            if o in ("j", "j-cubic"):
                if kind is not None:
                    raise ValueError("{}: more than one of j, j-cubic, matrix".format(where))
                kind = o
            elif o.startswith("z="):
                zaxis = _vector(opt[2:], where)
            elif o.startswith("x="):
                xaxis = _vector(opt[2:], where)
            elif o.startswith("matrix="):
                if kind is not None:
                    raise ValueError("{}: more than one of j, j-cubic, matrix".format(where))
                kind = "matrix"
                matfile = opt[len("matrix="):].strip()
                if not os.path.isabs(matfile):
                    matfile = os.path.join(base, matfile)
            else:
                raise ValueError("{}: unknown transform {!r} (j, j-cubic, z=, x=, matrix=)".format(where, opt))
        axes = zaxis is not None or xaxis is not None
        if kind == "matrix" and axes:
            raise ValueError("{}: matrix= does not combine with z= or x=".format(where))
        if kind is None and not axes:
            raise ValueError("{}: no transform".format(where))
        if kind in ("j", "j-cubic") and not spinors:
            raise ValueError("{}: {} needs spinors".format(where, kind))
        u_new = axes_matrix(zaxis if zaxis is not None else [0, 0, 1],
                            xaxis if xaxis is not None else [1, 0, 0]) if axes else np.eye(3)
        # the sites
        if site.lower().startswith("f="):
            positions, name = [_vector(site[2:], where)], site
        elif site.lower().startswith("c="):
            positions, name = [_vector(site[2:], where) @ np.linalg.inv(nnkp.a)], site
        else:
            if atoms is None:
                if win is None:
                    raise ValueError("{}: the atom label {!r} needs prefix.win".format(where, site))
                symbols, frac, cart = win._read_atoms()
                if frac is None:
                    frac = cart @ np.linalg.inv(nnkp.a) if len(symbols) else np.zeros([0, 3])
                atoms = (symbols, frac)
            positions = [p for s, p in zip(*atoms) if s.lower() == site.lower()]
            name = site
            if not positions:
                raise ValueError("{}: no atom {!r} in atoms_frac / atoms_cart of the win file"
                                 .format(where, site))
        for pos in positions:
            cols = _shell_columns(proj, pos, l, spinors, where, name)
            if taken & set(cols):
                raise ValueError("{}: the {} shell at {} is given more than once".format(where, shell, name))
            taken |= set(cols)
            c, new_labels, new_spins = _shell_matrix(proj, cols, l, spinors, kind, u_new, axes,
                                                     matfile, where)
            matrix[np.ix_(cols, cols)] = c
            for a, col in enumerate(cols):
                labels[col] = new_labels[a]
                spins[col] = new_spins[a]
            desc = "{} {} shell at ({}): {}".format(
                name, "spdf"[l], ", ".join("{:.5f}".format(x) for x in pos), " : ".join(options))
            shells.append((desc, cols))
    if sites and sort_ud:
        raise ValueError("{}: site lines do not combine with legacy-sort-ud".format(file_basis))
    if not shells and not sort_ud and not sites:
        raise ValueError("{}: no shell to change".format(file_basis))
    for i, p in enumerate(proj):
        if labels[i] is None:
            labels[i] = "{} l={} mr={}{}".format("projection", p["l"], p["mr"],
                                                "" if p["spin"] is None else (" up" if p["spin"] == 1 else " down"))
    if sites:
        # the changes within shells first; the site lines then combine the new projections
        bc = BasisChange(matrix, labels, spins, shells)
        bc.sites = sites
        return bc
    if sort_ud and any(s is None for s in spins):
        raise ValueError("{}: legacy-sort-ud needs up or down for every function, which "
                         "matrix= does not give".format(file_basis))
    if sort_ud:
        order = [i for i in range(num_wann) if spins[i] == 1] + [i for i in range(num_wann) if spins[i] != 1]
        matrix = matrix[:, order]
        labels = [labels[i] for i in order]
        spins = [spins[i] for i in order]
        inverse = np.argsort(order)
        shells = [(d, [int(inverse[c]) for c in cols]) for d, cols in shells]
        shells.append(("legacy-sort-ud: up first, then down", []))
    return BasisChange(matrix, labels, spins, shells, sort_ud=sort_ud)


def _site_request(fields, where, nnkp, win, base):
    """A line "centre [: shell] : site : num=N [: cutoff=A] [: window=lo,hi]": the
    functions at centre made by site_functions.site_functions."""
    site = fields[0]
    shell = fields[1].lower() if fields[1].lower() != "site" else None
    options = fields[3:] if shell is not None else fields[2:]
    req = {"where": where, "name": site, "l": None, "num": None, "cutoff": None, "window": None}
    if shell is not None:
        if shell in _SHELLS:
            req["l"] = _SHELLS[shell]
        elif shell.startswith("l=") and shell[2:].strip() in ("0", "1", "2", "3"):
            req["l"] = int(shell[2:])
        else:
            raise ValueError("{}: shell {!r} is not s, p, d, f or l=0..3".format(where, fields[1]))
    for opt in options:
        o = opt.lower()
        try:
            if o.startswith("num="):
                req["num"] = int(o[4:])
            elif o.startswith("cutoff="):
                req["cutoff"] = float(o[7:])
            elif o.startswith("window="):
                lo, hi = (float(x) for x in o[7:].split(","))
                req["window"] = (lo, hi)
            else:
                raise ValueError
        except ValueError:
            raise ValueError("{}: unknown or bad site option {!r} (num=, cutoff=, window=)"
                             .format(where, opt)) from None
    if req["num"] is None or req["num"] < 1:
        raise ValueError("{}: a site line needs num=N (N >= 1)".format(where))
    if site.lower().startswith("f="):
        req["positions"] = [_vector(site[2:], where)]
    elif site.lower().startswith("c="):
        req["positions"] = [_vector(site[2:], where) @ np.linalg.inv(nnkp.a)]
    else:
        if win is None:
            raise ValueError("{}: the atom label {!r} needs prefix.win".format(where, site))
        symbols, frac, cart = win._read_atoms()
        if frac is None:
            frac = cart @ np.linalg.inv(nnkp.a) if len(symbols) else np.zeros([0, 3])
        req["positions"] = [p for s_, p in zip(symbols, frac) if s_.lower() == site.lower()]
        if not req["positions"]:
            raise ValueError("{}: no atom {!r} in atoms_frac / atoms_cart of the win file"
                             .format(where, site))
    return req


def _shell_columns(proj, pos, l, spinors, where, name):
    """The projections of the whole l shell at pos, checked to be one complete shell."""
    cols = [i for i, p in enumerate(proj)
            if p["l"] == l and np.all(np.abs((p["center"] - pos) - np.round(p["center"] - pos)) < 1e-4)]
    shell = "spdf"[l]
    if not cols:
        raise ValueError("{}: no {} projection at {} in prefix.nnkp".format(where, shell, name))
    want = {(mr, s) for mr in range(1, 2 * l + 2) for s in ((1, -1) if spinors else (None,))}
    have = [(proj[i]["mr"], proj[i]["spin"]) for i in cols]
    if len(have) != len(want) or set(have) != want:
        raise ValueError("{}: the {} projections at {} are not one whole shell (each mr{} once): "
                         "{} of them".format(where, shell, name, " and spin" if spinors else "", len(cols)))
    first = proj[cols[0]]
    for i in cols:
        p = proj[i]
        if (p["r"] != first["r"] or abs(p["zona"] - first["zona"]) > 1e-8
                or np.abs(p["zaxis"] - first["zaxis"]).max() > 1e-8
                or np.abs(p["xaxis"] - first["xaxis"]).max() > 1e-8):
            raise ValueError("{}: the {} projections at {} differ in r, zona or axes".format(where, shell, name))
        if spinors:
            q = p["qaxis"] / np.linalg.norm(p["qaxis"])
            if not np.allclose(q, [0, 0, 1], atol=1e-6):
                raise ValueError("{}: the {} projections at {} have a spin axis other than z; "
                                 "--basis needs spinors quantized along z".format(where, shell, name))
    return cols


def _shell_matrix(proj, cols, l, spinors, kind, u_new, axes, matfile, where):
    """C of one shell (rows: the projections cols, in their order; columns: the new
    functions), their labels and spin signs."""
    n = len(cols)
    if kind == "matrix":
        c = _read_matrix(matfile, n)
        if _unitarity_error(c) > 1e-6:
            raise ValueError("{}: the matrix of {} is not unitary (max |C^dagger C - 1| = {:.1e} "
                             "> 1e-6)".format(where, matfile, _unitarity_error(c)))
        return c, ["matrix column {}".format(a + 1) for a in range(n)], [None] * n
    pts = _sample_points()
    nspin = 2 if spinors else 1
    # the old functions: Y_mr(u r) in the axes of each projection, times up or down
    phi = np.zeros((nspin, len(pts), n), dtype=complex)
    for a, i in enumerate(cols):
        s = 0 if not spinors or proj[i]["spin"] == 1 else 1
        u_old = axes_matrix(proj[i]["zaxis"], proj[i]["xaxis"])
        phi[s, :, a] = real_harmonics(l, pts @ u_old.T)[:, proj[i]["mr"] - 1]
    # the new functions
    y_new = real_harmonics(l, pts @ u_new.T)
    if kind in ("j", "j-cubic"):
        states = shell_states(kind, l)
        u_spin = spin_rotation(u_new.T) if axes else np.eye(2)
        psi = np.zeros((2, len(pts), n), dtype=complex)
        for a, (state, _, _) in enumerate(states):
            psi[:, :, a] = u_spin @ (state @ y_new.T)
        labels = [lab for _, _, lab in states]
        spins = [s for _, s, _ in states]
    else:
        # the same functions in the new axes; the spin is not turned
        psi = np.zeros_like(phi)
        for a, i in enumerate(cols):
            s = 0 if not spinors or proj[i]["spin"] == 1 else 1
            psi[s, :, a] = y_new[:, proj[i]["mr"] - 1]
        labels = ["{} mr={}{} in z=({}) x=({})".format(
            "spdf"[l], proj[i]["mr"], "" if not spinors else (" up" if proj[i]["spin"] == 1 else " down"),
            ",".join("{:g}".format(v) for v in u_new[2]), ",".join("{:g}".format(v) for v in u_new[0]))
            for i in cols]
        spins = [proj[i]["spin"] for i in cols]
    a_mat = phi.reshape(-1, n)
    b_mat = psi.reshape(-1, n)
    c, *_ = np.linalg.lstsq(a_mat, b_mat, rcond=None)
    if np.max(np.abs(a_mat @ c - b_mat)) > 1e-8:
        raise ValueError("{}: the new functions are not in the span of the shell".format(where))
    if _unitarity_error(c) > 1e-8:
        raise ValueError("{}: the change of basis is not unitary".format(where))
    return c, labels, spins
