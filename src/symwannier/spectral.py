"""Initial projections from the overlaps alone (wannierize --target).

Amn is normally <psi_mk|g_n> with trial orbitals g_n of the DFT code. Here only the
centers t_n of the projections and their rotation matrices (prefix.isym) are used,
and the functions are the most localized ones about t_n that the bands can make: the
lowest eigenvectors of P V P, with P the projector on the bands and

    V(r) = sum_b w_b |1 - exp(-i b.(r - t))|^2  ->  |r - t|^2  for small b,

b running over the whole shell of prefix.nnkp (b and -b), for which
sum_b w_b b_i b_j = delta_ij. On the coefficients C(k) of a function (one Bloch sum
per k-point) it needs only the overlaps M(k,b) = <u_k|u_k+b>:

    (L C)(k) = sum_b 2 w_b [ C(k) - exp(i b.t) M(k,b) C(k+b) ].

That a weight function gives localized functions by an eigenvalue problem is known
(W. E, T. Li and J. Lu, PNAS 107, 1273 (2010)). The M(k,b) are used as they are, not
their unitary parts, which would be another operator.

The functions must also transform as the projections do. A(k) = [C_1(k), C_2(k), ..]
does if A(k) = d(g) A(k) W(g)^dagger for the little group, with the other k-points of
the star given by it (Amn.symmetrize_Gk, Amn.symmetrize_expand). The average over G_k
projects on such A, for each irreducible part of the projections, and commutes with L.
So the unknowns are the A(k) of the irreducible k-points. Operations with time reversal
make this average linear over the real numbers only; the real and imaginary parts are
then the unknowns. No character table is needed.
"""

import itertools
import logging

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh


class SpectralError(ValueError):
    """No usable initial projections for the requested centers and representations.

    reason: "representations" (the bands do not contain those of the projections), "frozen
    bands" (they have representations that the projections do not have), "dependent" (the
    localized functions are linearly dependent at a k-point) or "error".
    """

    def __init__(self, message, reason="error"):
        super().__init__(message)
        self.reason = reason


def link_weights(nnkp):
    """Weights w_b >= 0 of the b-vectors, sum_b w_b b_i b_j = delta_ij over b and -b.

    Returns (w, isotropic). The finite-difference weights of nnkp are taken if none is
    negative: V must not be. Otherwise w_b is proportional to 1/|b|^2, which keeps
    the symmetry of the shells and the trace of the sum, but not each element.
    """
    b = nnkp.bvec
    for v, wv in zip(b, nnkp.wb):
        opposite = np.all(np.isclose(b, -v), axis=1)
        if not np.any(opposite) or not np.allclose(nnkp.wb[opposite], wv):
            raise SpectralError("the initial projections from Mmn need -b for every b-vector, with "
                                "the same weight")
    if np.all(nnkp.wb > -1e-10):
        w = np.maximum(nnkp.wb, 0)
    else:
        w = 3 / len(b) / np.sum(b**2, axis=1)
    return w, bool(np.allclose(np.einsum("b,bi,bj->ij", w, b, b), np.eye(3), atol=1e-6))


class LocalizationOperator:
    """L on A(k), k in rows, for columns that are combinations of the projections.

    Parameters
    ----------
    mmn : ndarray, [len(rows), nb, num_bands, num_bands]
        Overlaps of the k-points rows.
    neighbors : ndarray, [len(rows), nb]
        Index of k+b in the full mesh.
    weights : ndarray, [nb]
    bvec, centers : ndarray
        In Cartesian coordinates.
    basis : ndarray, [num_wann, dim]
        Columns of A in terms of the projections: A(k) = a(k) basis^dagger.
    """

    def __init__(self, mmn, rows, neighbors, weights, bvec, centers, basis):
        self.mmn, self.rows, self.neighbors, self.w = mmn, rows, neighbors, weights
        phase = np.exp(1j * bvec @ centers.T)                        # [nb, num_wann]
        self.phase = np.einsum("nd,bn,ne->bde", np.conj(basis), phase, basis)
        self.bound = 4 * np.sum(weights)                             # max of V

    def __call__(self, a):
        """L a on the k-points rows; a on the full mesh, [nk, num_bands, dim]."""
        hop = (self.mmn @ a[self.neighbors]) @ self.phase
        return 2 * np.sum(self.w) * a[self.rows] - 2 * np.einsum("b,kbmn->kmn", self.w, hop)


def lowest_functions(mmn, kb2k, weights, bvec, center, window=None, num=1, v0=None, tol=2e-4):
    """The num most localized functions about a center (Cartesian) without any symmetry:
    eigenvalues, and C(k) as [nk, num_bands, num] with sum_k |C(k)|^2 = 1.

    mmn is that of the full mesh; window [nk, num_bands]: the bands to take; v0
    [nk, num_bands, :]: functions to start from; tol as in BlockLocalization.lowest.
    """
    solver = BlockLocalization(mmn, kb2k, weights, bvec, window, single=False)
    e, c = solver.lowest([center], num, tol, None if v0 is None else v0[:, :, None], needed=1)
    return e[0], c[:, :, 0]


class BlockLocalization:
    """The most localized functions about given centers, without any symmetry: the lowest
    eigenvectors of P V_t P. Unlike ARPACK, many functions at once: with one at a time,
    reading M(k,b) from the memory takes most of the time.

    single: in single precision, for starting functions, with a copy of M(k,b) in which
    those of all b act in one matrix product.
    """

    columns = 64        # of the functions calculated together, about

    def __init__(self, mmn, kb2k, weights, bvec, window=None, single=True):
        self.args = mmn, kb2k, weights, bvec
        self.window = window
        self.nk, self.nb, self.num_bands = mmn.shape[:3]
        inside = np.ones((self.nk, self.num_bands), dtype=bool) if window is None else window
        self.real, self.complex = (np.float32, np.complex64) if single else (float, complex)
        self.inside = inside.astype(self.real)[:, :, None]
        self.size = int(np.sum(inside))
        self.m = None
        if not single:
            return
        # w_b M(k,b) of all b side by side: [nk, num_bands, nb*num_bands]
        self.m = np.empty((self.nk, self.num_bands, self.nb * self.num_bands), dtype=np.complex64)
        for k in range(self.nk):
            self.m[k] = np.hstack(list(mmn[k] * weights[:, None, None]))

    def _apply(self, x, phase):
        """V x for x [centers, nk*num_bands, l], phase = exp(ib.t) [nb, centers]."""
        num, _, l = x.shape
        x = x.transpose(1, 0, 2).reshape(self.nk, self.num_bands, num * l)
        phase = np.repeat(phase, l, axis=1)[:, None, :]
        mmn, kb2k, weights, _ = self.args
        out = 2 * self.real(np.sum(weights)) * x
        for i in range(0, self.nk, 16):
            k = slice(i, i + 16)
            y = x[kb2k[k]] * phase                      # [16, nb, num_bands, :]
            if self.m is None:
                out[k] -= 2 * np.einsum("b,kbmn->kmn", weights, mmn[k] @ y)
            else:
                out[k] -= 2 * (self.m[k] @ y.reshape(len(y), -1, num * l))
        out *= self.inside
        return out.reshape(-1, num, l).transpose(1, 0, 2)

    def _dense(self, center, num):
        """Of all functions, [nk*num_bands, num]."""
        mmn, kb2k, weights, bvec = self.args
        ks, bands = np.nonzero(self.inside[:, :, 0])
        at = [np.flatnonzero(ks == k) for k in range(self.nk)]
        h = 2 * np.sum(weights) * np.eye(len(ks), dtype=complex)
        for ib, (w, phase) in enumerate(zip(weights, np.exp(1j * bvec @ center))):
            for k, kb in enumerate(kb2k[:, ib]):
                h[np.ix_(at[k], at[kb])] -= 2 * w * phase * mmn[k, ib][np.ix_(bands[at[k]], bands[at[kb]])]
        e, v = np.linalg.eigh((h + _dagger(h)) / 2)
        c = np.zeros((self.nk, self.num_bands, num), dtype=complex)
        c[ks, bands] = v[:, :num]
        return e[:num], c.reshape(-1, num)

    def lowest(self, centers, num, tol=1e-3, x0=None, extra=4, maxiter=100, seed=1234,
               needed=None):
        """Values [centers, num] and functions C(k) [nk, num_bands, centers, num] with
        sum_k |C(k)|^2 = 1, for centers in Cartesian coordinates.

        LOBPCG (A. V. Knyazev, SIAM J. Sci. Comput. 23, 517 (2001)), for each center with extra
        more functions, until |V C - C value| of all num is below tol times the smallest value
        of its center (their values have an error of the second order), or these
        do not decrease any more. x0: functions to start from, in the form of those returned. needed: how many of
        num to converge, all by default; the others help from one call to the next.
        """
        centers = np.asarray(centers)
        needed = num if needed is None else needed
        nt, l = len(centers), num + extra
        step = max(1, self.columns // l)
        if nt > step:       # those that converge slowly do not hold up the others
            parts = [self.lowest(centers[i:i+step], num, tol, None if x0 is None else x0[:, :, i:i+step],
                                 extra, maxiter, seed + i, needed) for i in range(0, nt, step)]
            return np.concatenate([v for v, _ in parts]), np.concatenate([x for _, x in parts], axis=2)
        shape = (self.nk, self.num_bands, nt, num)
        if self.size <= max(200, 6 * l):
            pairs = [self._dense(t, num) for t in centers]
            return (np.array([e for e, _ in pairs]),
                    np.stack([c for _, c in pairs], axis=1).astype(self.complex).reshape(shape))
        phase = np.exp(1j * self.args[3] @ centers.T).astype(self.complex)
        rng = np.random.default_rng(seed)
        x = rng.normal(size=(self.nk, self.num_bands, nt, l)).astype(self.complex)
        if x0 is not None:
            x[..., :x0.shape[3]] = x0
        x = (x * self.inside[:, :, :, None]).reshape(-1, nt, l).transpose(1, 0, 2)
        basis, image = x, self._apply(x, phase)         # functions S and V S, [centers, :, :]
        sums = []
        for step in range(maxiter):
            values, c = _rayleigh_ritz(basis, image, l)
            x, vx = basis @ c, image @ c
            fresh = step % 20 == 19         # the errors of image add up
            if fresh:
                vx = self._apply(x, phase)
            r = vx - x * values[:, None].astype(self.real)
            sums.append(np.sum(values[:, :needed], axis=1))
            # at the accuracy of M(k,b) the values decrease no more
            if (np.all(np.linalg.norm(r, axis=1)[:, :needed] < tol * values[:, :1])
                    or step >= 5 and np.all(sums[-6] - sums[-1] < 1e-6 * sums[-1])):
                break
            more = [], []
            if step and not fresh:          # the part of the step without the last functions
                c[:, :l] = 0
                more = [basis @ c], [image @ c]
            r -= x @ (_dagger(x) @ r)
            r /= np.maximum(np.linalg.norm(r, axis=1, keepdims=True), 1e-30)
            basis = np.concatenate([x, r] + more[0], axis=2)
            image = np.concatenate([vx, self._apply(r, phase)] + more[1], axis=2)
        return values[:, :num], x[:, :, :num].transpose(1, 0, 2).reshape(shape)


def _dagger(a):
    return np.conj(a).swapaxes(-1, -2)


def _rayleigh_ritz(s, vs, num, eps=1e-6):
    """The num lowest values in the span of the columns of s [:, size, n], which may be nearly
    dependent, and the coefficients [:, n, num]."""
    g, h = ((_dagger(s) @ y).astype(complex) for y in (s, vs))
    d = 1 / np.sqrt(np.maximum(np.einsum("tii->ti", g).real, 1e-300))
    g, h = (d[:, :, None] * y * d[:, None, :] for y in (g, h))
    e, v = np.linalg.eigh((g + _dagger(g)) / 2)
    values, coefficients = [], []
    for t in range(len(s)):
        keep = e[t] > eps * e[t, -1]
        q = v[t][:, keep] / np.sqrt(e[t, keep])
        x = _dagger(q) @ h[t] @ q
        value, c = np.linalg.eigh((x + _dagger(x)) / 2)
        values.append(value[:num])
        coefficients.append(d[t][:, None] * (q @ c[:, :num]))
    return np.array(values), np.array(coefficients).astype(s.dtype)


def band_matrices(sym):
    """The operations of G_k and their matrices on the bands, for each irreducible k."""
    if sym is None:
        return None
    groups = [sym.little_group(iks) for iks in range(sym.nks)]
    return [(ops, sym.repmat[iks, ops]) for iks, ops in enumerate(groups)]


class SymmetryAction:
    """The conditions of the symmetry on a(k), A(k) = a(k) basis^dagger.

    As Amn.symmetrize_Gk and Amn.symmetrize_expand, for columns in basis, with the
    matrices prepared once. Without symmetry, every k-point is independent. With window
    [number of these k-points, num_bands], a(k) is zero outside it. bands: the result of
    band_matrices(sym), shared by the representations.
    """

    def __init__(self, amn, basis, bands=None, window=None):
        self.sym = sym = amn.sym
        self.window = None if window is None else window[:, :, None]
        self.num_bands = amn.num_bands
        self.antiunitary = False
        if sym is None:
            self.star = np.ones(amn.nk)
            return
        self.star = np.bincount(sym.equiv, minlength=sym.nks).astype(float)
        self.antiunitary = bool(np.any(sym.t_rev == 1))
        rmat, rshift, _ = amn.projection_sym_mat()

        def rotation(iks, isym):
            w = rmat[isym] * np.exp(-2j*np.pi * rshift[isym] @ sym.irr_kpoints[iks])
            right = np.conj(basis) if sym.t_rev[isym] == 1 else basis
            return np.conj(basis.T) @ w @ right

        self.full = np.array([rotation(iks, isym) for iks, isym in zip(sym.equiv, sym.equiv_sym)])
        self.conj_full = sym.t_rev[sym.equiv_sym] == 1
        self.little = [(d, np.array([rotation(iks, g) for g in ops]), sym.t_rev[ops] == 1)
                       for iks, (ops, d) in enumerate(bands or band_matrices(sym))]

    def expand(self, a):
        """a(k) of the full mesh from the irreducible k-points."""
        if self.sym is None:
            return a
        out = a[self.sym.equiv] @ self.full
        out[self.conj_full] = np.conj(out[self.conj_full])
        return out

    def project(self, a):
        """The average over G_k, inside the window."""
        if self.window is not None:
            a = a * self.window
        if self.sym is None:
            return a
        out = np.empty_like(a)
        for iks, (d, w, conj) in enumerate(self.little):
            x = a[iks] @ w
            x[conj] = np.conj(x[conj])
            out[iks] = np.mean(d @ x, axis=0)
        return out if self.window is None else out * self.window


def _same_center(centers):
    return np.all(np.abs(centers[:, None] - centers[None]) < 1e-3, axis=2)


def commuting_part(amn, h):
    """The part of h [num_wann, num_wann] that is diagonal in the centers and commutes
    with the symmetry of the projections: A(k) h then transforms as A(k) does."""
    h = h * _same_center(amn.projection_centers)
    if amn.sym is None:
        return h
    # the phases of the lattice shifts cancel, as h does not connect centers
    h = np.conj(amn.sym.rotmat).swapaxes(1, 2) @ h @ amn.sym.rotmat
    anti = amn.sym.t_rev == 1
    h[anti] = np.conj(h[anti])
    return np.mean(h, axis=0)


def split_projections(amn, seed=1234):
    """Split the projections into irreducible parts under the symmetry.

    A part is a matrix X [num_wann, dim] of orthonormal columns: one irreducible
    representation (corepresentation with time reversal) of the site group, on every
    center of the orbit. They are the eigenspaces of a random Hermitian matrix, diagonal
    in the centers, averaged over the group.

    Returns a list of channels, one for each inequivalent representation and orbit: the
    list of its copies, brought to the same basis.
    """
    return irreducible_parts(lambda h: commuting_part(amn, h), amn.num_wann,
                             np.random.default_rng(seed))


def irreducible_parts(commuting, n, rng):
    """The channels of split_projections for any group; commuting(h) is the part of a
    matrix h [n, n] that commutes with it.

    Numbers drawn at random can be nearly equal, or nearly zero, by chance: with many bands
    and k-points this happens. So each part is checked, and drawn again if it fails.
    """

    def draw(hermitian):
        h = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
        return commuting(h + np.conj(h.T) if hermitian else h)

    for _ in range(20):
        e, v = np.linalg.eigh(draw(True))
        cuts = np.flatnonzero(np.diff(e) > 1e-6 * max(1.0, np.max(np.abs(e)))) + 1
        parts = np.split(v, cuts, axis=1)
        # on an irreducible part, every Hermitian matrix that commutes is a number
        check = draw(True)
        if all(np.max(np.abs(h - np.trace(h) / len(h) * np.eye(len(h)))) < 1e-3
               for h in (np.conj(x.T) @ check @ x for x in parts)):
            break
    else:
        raise SpectralError("the representations could not be split into irreducible parts: the "
                            "matrices of prefix.isym are not accurate enough")
    links = [draw(False) for _ in range(4)]
    channels = []
    for x in parts:
        for copies in channels:
            if copies[0].shape != x.shape:
                continue
            t = max((np.conj(x.T) @ link @ copies[0] for link in links), key=np.linalg.norm)
            scale = np.linalg.norm(t) / np.sqrt(x.shape[1])
            if scale > 1e-3:      # an intertwiner, a multiple of a unitary matrix
                copies.append(x @ t / scale)
                break
        else:
            channels.append([x])
    return channels


class _Channel:
    """The lowest functions of one representation, for all its copies, and some more: up to
    extra, or as many as there are if every."""

    def __init__(self, amn, copies, make_operator, make_action, same, rng, extra, tol, maxiter, every=False):
        self.copies = copies
        self.basis = basis = copies[0]
        self.same = same
        self.op = make_operator(basis)
        self.act = make_action(basis)
        self.shape = (len(self.act.star), amn.num_bands, basis.shape[1])
        self.root = np.sqrt(self.act.star)[:, None, None]
        self.real = self.act.antiunitary
        size = int(np.prod(self.shape)) * (2 if self.real else 1)
        # the functions that do not transform as required are put at 0, all others below
        self.shift = 1.1 * self.op.bound
        self._check(rng, size)
        need = len(copies)
        num = min(size, need + extra)
        if every:
            need = num
            if self.real:       # the pairs C, iC
                num = min(size, 2 * num)
        v0 = self._pack(self.act.project(self._unpack(self._random(rng, size))))
        while True:
            self.values, self.seeds, self.residuals = [], [], []
            for val, vec in zip(*self._lowest(size, num, v0, tol, maxiter)):
                if val < -0.01 * self.shift:
                    self._add(vec, val)
            if len(self.seeds) >= need or num == size or (every and num >= 4 * need):
                break
            num = min(size, 2 * num)     # e.g. pairs C, iC with time reversal
        if len(self.seeds) < len(copies):
            raise SpectralError(
                "the bands contain only {} of the {} sets of functions with the requested "
                "representation: they do not support these projections".format(len(self.seeds), need),
                "representations")

    def _check(self, rng, size, thr=1e-3):
        """The eigenvalue problem needs a projector and a Hermitian operator."""
        x, y = (self._unpack(v / np.linalg.norm(v)) for v in self._random(rng, (2, size)))
        px = self.act.project(x)
        if np.linalg.norm(self._pack(self.act.project(px) - px)) > thr:
            raise SpectralError("the average over the little groups is not a projection: the "
                                "matrices of the bands and of the projections in prefix.isym do "
                                "not belong to the same (double) group")
        x, y = self._pack(x), self._pack(y)
        if abs(np.vdot(x, self._apply(y)) - np.vdot(self._apply(x), y)) > thr * self.shift:
            raise SpectralError("the localization operator is not Hermitian: the overlaps do not "
                                "fulfil M(k+b,-b) = M(k,b)^dagger or the symmetry of prefix.isym")

    def _random(self, rng, size):
        """Random vectors of the eigenvalue problem; complex without time reversal."""
        x = rng.normal(size=size)
        return x if self.real else x + 1j*rng.normal(size=size)

    def _pack(self, a):
        x = (a * self.root).ravel()
        return np.concatenate([x.real, x.imag]) if self.real else x

    def _unpack(self, x):
        if self.real:
            x = x[:len(x)//2] + 1j*x[len(x)//2:]
        return x.reshape(self.shape) / self.root

    def _apply(self, x):
        a = self.act.project(self._unpack(np.ravel(x)))
        return self._pack(self.act.project(self.op(self.act.expand(a)) - self.shift * a))

    def _lowest(self, size, num, v0, tol, maxiter):
        dtype = float if self.real else complex
        if size <= 200 or num >= size - 1:
            h = np.array([self._apply(e) for e in np.eye(size, dtype=dtype)]).T
            e, v = np.linalg.eigh((h + np.conj(h.T)) / 2)
        else:
            op = LinearOperator((size, size), matvec=self._apply, dtype=dtype)
            e, v = eigsh(op, k=num, which="SA", v0=v0.astype(dtype), tol=tol, maxiter=maxiter,
                         ncv=min(size, max(2*num + 1, 40)))
        order = np.argsort(e)[:num]
        return e[order], v[:, order].T

    def _add(self, x, val):
        """Keep a function if it is independent of those found, over the numbers that
        commute with the representation (a complex or quaternionic factor)."""
        residual = np.linalg.norm(self._apply(x) - val * x)
        a = self.act.project(self._unpack(x))
        star = self.act.star[:, None, None]
        dim = self.shape[2]
        a = a * np.sqrt(dim / np.sum(star * np.abs(a)**2))
        for b in self.seeds:
            # overlaps of the functions on the same center in the same cell
            s = np.sum(star * (np.conj(b).swapaxes(1, 2) @ a), axis=0)
            s = np.conj(self.basis.T) @ ((self.basis @ s @ np.conj(self.basis.T)) * self.same) @ self.basis
            a = a - b @ s
        norm = np.sqrt(np.sum(star * np.abs(a)**2) / dim)
        if norm < 0.1:
            return
        self.seeds.append(a / norm)
        self.values.append(float(val + self.shift))
        self.residuals.append(float(residual))

    def columns(self, choice):
        """A(k) of all copies from the seeds of choice, in terms of the projections."""
        return sum(self.seeds[i] @ np.conj(x.T) for i, x in zip(choice, self.copies))


def check_representations(action, num_wann, frozen=None, seed=1234, thr=1e-4):
    """Irreducible k-points where the bands cannot hold the projections, or the projections
    not the frozen bands.

    With m the multiplicities of the representations of G_k, m(frozen) <= m(projections) <=
    m(window) is needed. A random A(k) that fulfils the symmetry has the largest rank
    possible: num_wann if the second holds, and its rows of the frozen bands are independent
    if the first does. action: SymmetryAction with the unit matrix as basis.
    """
    rng = np.random.default_rng(seed)
    shape = (len(action.star), action.num_bands, num_wann)
    bands = np.ones(shape[0], dtype=bool)
    froz = np.zeros(shape[0], dtype=bool) if frozen is None else np.any(frozen, axis=1)
    # a single draw can be nearly singular by chance: only what fails in all of them counts
    for _ in range(8):
        a = action.project(rng.normal(size=shape) + 1j*rng.normal(size=shape))
        s = np.linalg.svd(a, compute_uv=False)
        bands &= s[:, num_wann - 1] <= thr * s[:, 0]
        for iks in np.flatnonzero(froz):
            f = frozen[iks]
            froz[iks] = (np.sum(f) > num_wann
                         or np.linalg.svd(a[iks, f], compute_uv=False)[-1] <= thr * s[iks, 0])
        if not np.any(bands) and not np.any(froz):
            break
    return np.flatnonzero(bands), np.flatnonzero(froz)


def _check_window(sym, rows, mask, name, thr=1e-3):
    """The window must be the same over each star and hold whole multiplets."""
    if not np.array_equal(mask, mask[rows][sym.equiv]):
        raise SpectralError("the {} window differs within a star of k-points".format(name))
    ik, _, m, n, v = sym.repmat.entries()
    inside = mask[rows]
    cut = (np.abs(v) > thr) & (inside[ik, m] != inside[ik, n])
    if np.any(cut):
        raise SpectralError(
            "the {} window cuts a degenerate multiplet at the irreducible k-points {}: move its "
            "bounds".format(name, ", ".join(str(i + 1) for i in np.unique(ik[cut]))))


def _polar(m):
    """The unitary part of a matrix, or of a stack of them."""
    u, _, v = np.linalg.svd(m, full_matrices=False)
    return u @ v


def _orbits(amn, same):
    """The projections in sets that sit on equivalent centers."""
    link = same.copy()
    if amn.sym is not None:
        link |= np.any(np.abs(amn.sym.rotmat) > 1e-6, axis=0)
    sets, left = [], np.ones(len(link), dtype=bool)
    while np.any(left):
        x = np.zeros(len(link), dtype=bool)
        x[np.argmax(left)] = True
        while True:
            new = x | np.any(link[:, x], axis=1) | np.any(link[x], axis=0)
            if np.array_equal(new, x):
                break
            x = new
        sets.append(np.flatnonzero(x))
        left &= ~x
    return sets


def _hermitian_forms(m, weights, thr=1e-8):
    """Hermitian H_j with sum_kb w_b |x^dagger M(k,b) x|^2 = sum_j (x^dagger H_j x)^2."""
    d = m.shape[-1]
    m = (m * np.sqrt(weights)[None, :, None, None]).reshape(-1, d, d)
    # sum_n x_n^dagger M x_n over a unitary matrix is the trace: a constant is left out
    m = m - np.trace(m, axis1=1, axis2=2)[:, None, None] / d * np.eye(d)
    mdag = np.conj(m).swapaxes(1, 2)
    h = np.concatenate([(m + mdag) / 2, (m - mdag) / 2j]).reshape(-1, d*d)
    # H.real + H.imag holds a Hermitian H; an orthonormal change of the list leaves the sum
    x = h.real + h.imag
    e, v = np.linalg.eigh(x.T @ x)
    keep = e > thr * max(e[-1], 1e-300)
    x = (v[:, keep] * np.sqrt(e[keep])).T.reshape(-1, d, d)
    xt = x.swapaxes(1, 2)
    return (x + xt) / 2 + 0.5j * (x - xt)


def combine_parts(amn, mmn_wann, weights, seed=1234, num_starts=30, num_iter=300):
    """The constant unitary W, commuting with the symmetry, for the smallest spread.

    The eigenvectors leave free the relative phases of inequivalent representations on
    a center (signs with time reversal) and the mixing of equivalent ones. This matters
    if a projection has parts in several of them, as sp3 or, with spin-orbit coupling,
    p orbitals (j = 1/2 and 3/2). From several random W, sum w_b |M_nn(k,b)|^2 is
    maximized (the smallest Omega_OD), by W -> unitary part of its gradient; the result
    of smallest Omega is taken.

    mmn_wann : overlaps of the orthonormalized functions, [nk, nb, num_wann, num_wann].
    """
    nnkp, sym = amn.nnkp, amn.sym
    same = _same_center(amn.projection_centers)
    rng = np.random.default_rng(seed)
    phase = np.exp(1j * nnkp.bvec @ (amn.projection_centers @ nnkp.a).T)        # [nb, num_wann]
    result = np.eye(amn.num_wann, dtype=complex)
    for orbit in _orbits(amn, same):
        # W on one center gives that on the others
        on = np.flatnonzero(same[orbit[0]])
        d = len(on)
        if d == 1:
            continue
        num_centers = len(orbit) // d
        if sym is None:
            rot, anti = np.eye(d)[None], np.zeros(1, dtype=bool)
        else:
            rot = sym.rotmat[:, on][:, :, on]
            stay = np.linalg.norm(rot, axis=(1, 2)) > 1e-6
            rot, anti = rot[stay], sym.t_rev[stay] == 1

        def commuting(h):
            h = np.conj(rot).swapaxes(1, 2) @ h @ rot
            h[anti] = np.conj(h[anti])
            return np.mean(h, axis=0)

        m = mmn_wann[:, :, on][:, :, :, on] * phase[None, :, None, on]

        def omega(w):
            mnn = np.einsum("mn,kbml,ln->kbn", np.conj(w), m, w, optimize=True)
            im = np.angle(mnn)
            r = np.einsum("b,ba,kbn->an", weights, nnkp.bvec, im) / amn.nk
            r2 = np.einsum("b,kbn->", weights, 1 - np.abs(mnn)**2 + im**2) / amn.nk
            return r2 - np.sum(r**2)

        forms = _hermitian_forms(m, weights / amn.nk)

        def diagonal(w):
            hw = forms @ w
            x = np.einsum("mn,jmn->jn", np.conj(w), hw).real
            return np.sum(x**2), np.einsum("jmn,jn->mn", hw, x)

        best, best_w = omega(np.eye(d)), np.eye(d)
        bound = np.sum(np.linalg.norm(forms, ord=2, axis=(1, 2))**2)
        for start in range(num_starts):
            w = np.eye(d) if start == 0 else _polar(commuting(
                rng.normal(size=(d, d)) + 1j*rng.normal(size=(d, d))))
            value, grad = diagonal(w)
            shift = 1e-3 * bound
            for _ in range(num_iter):
                new = _polar(commuting(grad) + shift * w)
                new_value, new_grad = diagonal(new)
                if new_value < value:       # with a shift of bound it cannot decrease
                    if shift > bound:
                        break
                    shift *= 4
                    continue
                gain = new_value - value
                w, value, grad = new, new_value, new_grad
                if gain <= 1e-9 * bound:
                    break
            om = omega(w)
            if om < best - 1e-6 * abs(best):
                best, best_w = om, w
        block = np.zeros_like(result)
        block[np.ix_(on, on)] = best_w
        block = num_centers * commuting_part(amn, block)
        result[np.ix_(orbit, orbit)] = block[np.ix_(orbit, orbit)]
    return result


# choices of functions tried when the lowest ones are linearly dependent
MAX_CHOICES = 200


def spectral_amn(amn, mmn, rows, kb2k, rotate_mmn, *, window=None, frozen=None,
                 kd=None, extra=2, min_singular=1e-3, tol=1e-9,
                 maxiter=None, seed=1234, log=None):
    """Fill amn with the most localized functions about the projection centers.

    Parameters
    ----------
    amn : Amn
        Without data (Amn.blank); set on return.
    mmn : ndarray, [len(rows), nb, num_bands, num_bands]
        Overlaps of the k-points rows.
    rows : ndarray
        The irreducible k-points in the full mesh (sym.iks2ik), all without symmetry.
    kb2k : ndarray, [nk, nb]
    rotate_mmn : callable
        U(k)^dagger M(k,b) U(k+b) on the full mesh for given U(k).
    window, frozen : ndarray[bool], [nk, num_bands], optional
        The outer and frozen windows of the disentanglement. Needed if there are more
        bands than functions; the functions are made of the bands of the outer window.
    kd : KDist, optional
        With MPI: the functions are calculated on rank 0, the only one to need mmn.
    extra : int
        Functions calculated beyond those needed for each representation. They are used
        only if the lowest ones are linearly dependent at some k-point.
    min_singular : float
        Smallest singular value accepted for A(k), whose columns have the norm 1 on
        average over the k-points.
    tol, maxiter, seed
        Of the eigensolver (ARPACK), and of its starting vector.

    Returns
    -------
    dict
        Diagnostics, for prefix.json.
    """
    result = error = None
    if kd is None or kd.is_root:
        try:
            result = _localized_functions(amn, mmn, rows, kb2k, window, frozen, extra, min_singular,
                                          tol, maxiter, seed, log or logging.getLogger(__name__))
        except Exception as e:
            if kd is None or kd.serial:
                raise
            error = str(e), getattr(e, "reason", "error")
    if kd is not None and not kd.serial:     # an error is raised on every rank
        result, error = kd.comm.bcast((result, error), root=0)
        if error is not None:
            raise SpectralError(*error)
    a, info = result
    full = a if amn.sym is None else amn.symmetrize_expand(a)
    # the outputs of rotate_mmn are the same on every rank, and so is W
    a = a @ combine_parts(amn, rotate_mmn(_polar(full)), link_weights(amn.nnkp)[0], seed)
    amn.set_amn(a)
    return info


def _localized_functions(amn, mmn, rows, kb2k, window, frozen, extra, min_singular, tol,
                         maxiter, seed, log):
    """The functions of spectral_amn before combine_parts: A(k) of the k-points rows, and
    the diagnostics."""
    nnkp, sym = amn.nnkp, amn.sym
    if window is None and amn.num_bands != amn.num_wann:
        raise SpectralError("num_bands = {} and num_wann = {}: the outer window is needed".format(
            amn.num_bands, amn.num_wann))
    if amn.projection_centers is None:
        raise SpectralError("the initial projections from Mmn need the centers of the projections "
                            "(begin projections in prefix.win)")
    if window is None and sym is not None and np.any(sym.cut_bands):
        raise SpectralError("the bands are not closed under the symmetry (degenerate multiplets "
                            "cut by num_bands): they are not an isolated group")
    if window is not None:
        if sym is not None:
            for name, mask in (("outer", window), ("frozen", frozen)):
                if mask is not None:
                    _check_window(sym, rows, mask, name)
        window = window[rows]
        frozen = None if frozen is None or not np.any(frozen) else frozen[rows]
    bands = band_matrices(sym)
    if sym is not None:
        for bad, text in zip(check_representations(
                SymmetryAction(amn, np.eye(amn.num_wann), bands, window), amn.num_wann, frozen, seed),
                ("the bands{} do not contain the representations of the projections at the "
                 "irreducible k-points {}: no Wannier functions of these bands have the requested "
                 "centers and symmetry",
                 "the frozen bands{} have representations that the projections do not have at the "
                 "irreducible k-points {}: narrow the frozen window or change the projections")):
            if len(bad):
                raise SpectralError(text.format(
                    "" if window is None or text.startswith("the frozen") else " of the outer window",
                    ", ".join("{} ({:.4f} {:.4f} {:.4f})".format(i + 1, *sym.irr_kpoints[i])
                              for i in bad[:4])
                    + (", ... ({} in all)".format(len(bad)) if len(bad) > 4 else "")),
                    "frozen bands" if text.startswith("the frozen") else "representations")

    w, isotropic = link_weights(nnkp)
    if not isotropic:
        log.info("  the weights of the b-vectors are not isotropic (negative finite-difference "
                 "weights replaced, or no isotropic ones)")
    if sym is None:     # with symmetry, Mmn.check_bands compares them in run()
        for ib, v in enumerate(nnkp.bvec):
            opposite = np.argmin(np.linalg.norm(nnkp.bvec + v, axis=1))
            back = np.conj(mmn[kb2k[:, ib], opposite]).swapaxes(1, 2)
            dev = np.abs(mmn[:, ib] - back)
            if window is not None:
                dev = dev * window[:, :, None] * window[kb2k[:, ib]][:, None, :]
            if np.max(dev) > 1e-3:
                raise SpectralError("the overlaps do not fulfil M(k+b,-b) = M(k,b)^dagger")
    centers = amn.projection_centers @ nnkp.a
    same = _same_center(amn.projection_centers)
    rng = np.random.default_rng(seed)

    def make_operator(basis):
        return LocalizationOperator(mmn, rows, kb2k[rows], w, nnkp.bvec, centers, basis)

    def make_action(basis):
        return SymmetryAction(amn, basis, bands, window)

    channels = [_Channel(amn, copies, make_operator, make_action, same, rng, extra, tol, maxiter)
                for copies in split_projections(amn, seed)]

    def build(choices):
        a = np.sqrt(amn.nk) * sum(c.columns(i) for c, i in zip(channels, choices))
        return a, np.linalg.svd(a, compute_uv=False)

    # the lowest ones; if they are dependent somewhere, the best of the other choices
    choice = [tuple(range(len(c.copies))) for c in channels]
    a, s = build(choice)
    replaced = False
    tried = ""
    if np.min(s) < min_singular:
        options = itertools.product(*(itertools.combinations(range(len(c.seeds)), len(c.copies))
                                      for c in channels))
        tried = ", also with the next functions"
        for num, other in enumerate(options):
            if num == MAX_CHOICES:
                tried += " (only {} choices of them were tried)".format(MAX_CHOICES)
                break
            a2, s2 = build(other)
            if np.min(s2) > np.min(s):
                choice, a, s, replaced = list(other), a2, s2, True
    ik = int(np.argmin(np.min(s, axis=1)))
    k = nnkp.kpoints[rows[ik]]
    if np.min(s) < min_singular:
        raise SpectralError(
            "the most localized functions about the projection centers are linearly dependent "
            "at k = ({:.4f} {:.4f} {:.4f}): smallest singular value {:.1e} < {:.0e}{}. {}".format(
                k[0], k[1], k[2], np.min(s), min_singular,
                tried if extra else "",
                "The representations agree at every k-point of the mesh, so either these "
                "functions are a poor start, or the bands have an obstruction or a mismatch at "
                "a k-point not in the mesh" if sym is not None else
                "The bands may not support these centers; the representations are not known "
                "without prefix.isym"), "dependent")
    if replaced:
        log.warning("initial projections from Mmn: the lowest functions are linearly dependent; "
                    "others are used (%s)", choice)
    if sym is not None:
        a = amn._symmetrize_Gk_internal(a)
    info = {"isotropic_weights": isotropic, "min_singular_value": float(np.min(s)),
            "max_condition_number": float(np.max(s[:, 0] / s[:, -1])),
            "lowest_functions": not replaced, "functions": []}
    log.info("  %12s  %-24s  %17s  %9s", "dim x copies", "center c (crystal)", "<(r-c)^2> [Ang^2]", "residual")
    for c, chosen in zip(channels, choice):
        first = int(np.flatnonzero(np.linalg.norm(c.basis, axis=1) > 1e-6)[0])
        center = amn.projection_centers[first]
        on_center = np.sum(np.abs(c.basis[same[first]])**2)       # dimension on one center
        for i in chosen:
            log.info("  %12s  (%7.4f %7.4f %7.4f)  %17.6f  %9.1e",
                     "{} x {}".format(int(round(on_center)), len(c.copies)), *center,
                     c.values[i], c.residuals[i])
            info["functions"].append({
                "center_crystal": center.tolist(), "dimension": int(round(on_center)),
                "orbit": int(round(c.basis.shape[1] / on_center)),
                "copies": len(c.copies), "value": c.values[i], "residual": c.residuals[i]})
    if max(f["residual"] for f in info["functions"]) > 1e-4:
        log.warning("initial projections from Mmn: the residual of the eigenvectors is large; the "
                    "overlaps may not have the symmetry of prefix.isym")
    log.info("  smallest singular value of A(k)  %.4f at k = (%.4f %.4f %.4f)", np.min(s), *k)
    log.info("  largest condition number of A(k) %.2f", info["max_condition_number"])
    a, before, after = joint_functions(amn, a, mmn, rows, kb2k[rows], w, window)
    info["localization_orthonormal"] = after / amn.num_wann
    log.info("  <(r-c)^2> per function, of the orthonormal functions")
    log.info("    before their joint minimization  %.6f Ang^2", before / amn.num_wann)
    log.info("    after                            %.6f Ang^2", after / amn.num_wann)
    return a, info


def joint_functions(amn, a, mmn, rows, neighbors, weights, window=None, tol=1e-5, max_iter=300):
    """Orthonormal functions A(k) with the smallest sum of <V>, each about its own center,
    from the orthonormalized a. Returns (A, sum of <V> before, after).

    The lowest functions of each representation are found without the others: those of atoms
    next to each other can be nearly the same, and their orthonormalization spoils them.
    Steps along the gradient, with momentum (Y. Nesterov, 1983) and back to orthonormal
    columns, keep the symmetry. The outer window is kept, the frozen one is not regarded.
    """
    nnkp, sym = amn.nnkp, amn.sym
    phase = np.exp(1j * nnkp.bvec @ (amn.projection_centers @ nnkp.a).T)       # [nb, num_wann]
    star = np.ones(len(rows)) if sym is None else np.bincount(sym.equiv, minlength=len(rows))
    star = (star / np.sum(star))[:, None, None]
    diagonal = 2 * np.sum(weights)

    def evaluate(u):
        """sum of <V>, and V u."""
        full = u if sym is None else amn.symmetrize_expand(u)
        g = diagonal * u
        for ib, w in enumerate(weights):
            g -= 2 * w * (mmn[:, ib] @ full[neighbors[:, ib]]) * phase[ib]
        if window is not None:
            g *= window[:, :, None]
        return float(np.sum(star * (np.conj(u) * g).real)), g

    u = _polar(a)
    value, g = evaluate(u)
    first, last, momentum, small, shift = value, u, 0, 0, diagonal
    for _ in range(max_iter):
        new = _polar(u - g / shift + momentum / (momentum + 3) * (u - last))
        new_value, new_g = evaluate(new)
        if new_value > value:
            if momentum:                # again without it
                momentum = 0
                continue
            shift *= 2
            if shift > 100 * diagonal:
                break
            continue
        small = small + 1 if value - new_value < tol * value else 0
        u, last, value, g, momentum = new, u, new_value, new_g, momentum + 1
        if small == 5:
            break
    if sym is not None:
        u = _polar(amn._symmetrize_Gk_internal(u))
    return u, first, value
