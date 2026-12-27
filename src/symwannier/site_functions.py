"""Trial functions centred on any point, built from the projections of a run.

The projections g_n of prefix.nnkp (e.g. atomic orbitals on the atoms) and their
rotation matrices in prefix.isym fix how the space group acts on the finite
combinations of them, also of other cells,

    w(r) = sum_(n,R) c_(n,R) g_n(r - R).

For a centre w0, the projections within a cutoff of it (the cluster) span a space
on which the site group of w0 acts (with time reversal, antiunitarily). It is
split into its irreducible parts numerically, without tables: the eigenspaces of
a random Hermitian matrix averaged over the group. Parts that carry the same
representation are brought to the same basis (an intertwiner), so that any real
combination of them carries it as well. The functions at w0 are the combinations
of largest weight in the target Bloch states,

    weight = sum_k sum_(m in target) |sum_(n,R) c_(n,R) exp(-2 pi i k.R) A_mn(k)|^2,

the k-points of the whole mesh, summed with the images of the functions on the
other centres of the orbit of w0, which carry the images of the functions at w0
under the operations that take w0 there. The result is a BasisChange (basis.py):
Amn and the rotation matrices of the new functions follow from it.

At an atom with a cutoff below the distance to its neighbours, the cluster is the
atom's own shells: the parts are then its crystal-field (with spin-orbit coupling,
double-group) states, e.g. Gamma7 and Gamma8 of an f shell at a cubic site.
"""

import numpy as np

from symwannier.basis import BasisChange


def _key(R):
    return tuple(int(x) for x in np.round(R))


def _translations(a, d, radius):
    """Every lattice vector R (crystal) with |(R - d) a| <= radius, enumerated
    coordinate by coordinate inside the ellipsoid (Fincke-Pohst): the work and memory
    go with the number of such R, also for a skew cell."""
    # |x a|^2 = |u x|^2 for a column x, u upper: a^T = Q u (QR, without forming the
    # Gram matrix a a^T, whose conditioning is the square of that of a)
    u = np.linalg.qr(np.asarray(a, dtype=float).T, mode="r")
    # about (volume of the sphere) / (volume of the cell) of them
    estimate = 4 / 3 * np.pi * radius ** 3 / abs(np.prod(np.diag(u)))
    if estimate > 1e6:
        raise ValueError("about {:.0e} lattice vectors lie within {} Angstrom: the cell or the "
                         "cutoff is not reasonable".format(estimate, radius))
    out = []
    nodes = [0]

    def descend(i, fixed, left):
        # coordinates i+1.. fixed; |u_ii x_i + sum_(j>i) u_ij x_j|^2 <= left
        shift = sum(u[i, j] * (fixed[j] - d[j]) for j in fixed)
        r = np.sqrt(max(left, 0.0)) / abs(u[i, i])
        centre = d[i] - shift / u[i, i]
        for Ri in range(int(np.ceil(centre - r - 1e-9)), int(np.floor(centre + r + 1e-9)) + 1):
            nodes[0] += 1
            if len(out) > 1e6 or nodes[0] > 1e7:
                raise ValueError("more than 1e6 lattice vectors lie within {} Angstrom: the cell "
                                 "or the cutoff is not reasonable".format(radius))
            rest = left - (u[i, i] * (Ri - d[i]) + shift) ** 2
            if rest < -1e-9:
                continue
            f = dict(fixed)
            f[i] = Ri
            if i == 0:
                out.append(np.array([f[0], f[1], f[2]]))
            else:
                descend(i - 1, f, rest)

    descend(2, {}, radius ** 2)
    return out


def image(f, isym, rotmat, rshift, sym, L=(0, 0, 0)):
    """g f for f = {(n, R): c}, moved by -L: g g_n(r - R) = sum_m g_m(r - R') D_mn(g)
    with R' = rshift[g, n] + R s(g); the coefficients are conjugated for g with time
    reversal."""
    s = np.asarray(sym.s[isym])
    anti = sym.t_rev[isym] == 1
    out = {}
    for (n, R), c in f.items():
        c = np.conj(c) if anti else c
        R2 = _key(rshift[isym, n] + np.array(R) @ s - np.array(L))
        for m in np.nonzero(rotmat[isym, :, n])[0]:
            key = (int(m), R2)
            out[key] = out.get(key, 0) + rotmat[isym, m, n] * c
    return out


class SiteSpace:
    """The cluster of projections around a centre and the action of its site group."""

    def __init__(self, amn, centre, cutoff=None, columns=None, tol=1e-4):
        self.amn = amn
        self.sym = sym = amn.sym
        self.rotmat = amn.rotmat()
        self.pos = np.asarray(amn.projection_centers, dtype=float)
        self.rshift = amn._lattice_shifts(self.rotmat, self.pos)
        self.centre = np.asarray(centre, dtype=float)
        a = np.asarray(amn.nnkp.a, dtype=float)
        cols = range(self.pos.shape[0]) if columns is None else columns
        if cutoff is None:
            # the nearest shell of projection centres: within the distance of any image
            bound = min(np.linalg.norm((self.pos[n] + np.round(self.centre - self.pos[n]) - self.centre) @ a)
                        for n in cols)
            cutoff = min(np.linalg.norm((self.pos[n] + np.array(R) - self.centre) @ a)
                         for n in cols for R in _translations(a, self.centre - self.pos[n], bound + tol))
        self.cutoff = cutoff
        self.keys = []
        for n in cols:
            for R in _translations(a, self.centre - self.pos[n], cutoff + tol):
                if np.linalg.norm((self.pos[n] + np.array(R) - self.centre) @ a) <= cutoff + tol:
                    self.keys.append((int(n), _key(R)))
        if not self.keys:
            raise ValueError("no projection within {} Angstrom of {}".format(cutoff, list(self.centre)))
        self.index = {k: i for i, k in enumerate(self.keys)}
        # the site group: g w0 = w0 + L
        self.ops, self.shifts = [], []
        for g in range(sym.nsym):
            L = sym.apply_r(g, self.centre) - self.centre
            if np.allclose(L, np.round(L), atol=tol):
                self.ops.append(g)
                self.shifts.append(np.round(L))
        self.anti = [sym.t_rev[g] == 1 for g in self.ops]
        self.D = [self._matrix(g, L) for g, L in zip(self.ops, self.shifts)]

    def _matrix(self, g, L):
        """g on the cluster: column j is g (cluster function j) - the coefficients of
        an antiunitary g act on the conjugate."""
        d = np.zeros((len(self.keys), len(self.keys)), dtype=complex)
        for j, key in enumerate(self.keys):
            for key2, c in image({key: 1.0}, g, self.rotmat, self.rshift, self.sym, L).items():
                if key2 not in self.index:
                    raise ValueError("the cluster around {} is not closed under the site "
                                     "group: choose another cutoff".format(list(self.centre)))
                d[self.index[key2], j] = c
        return d

    def parts(self, seed=1):
        """The irreducible parts: a list of matrices Q (orthonormal columns)."""
        rng = np.random.default_rng(seed)
        n = len(self.keys)
        h = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        h = h + h.conj().T
        hbar = sum(d @ (np.conj(h) if anti else h) @ d.conj().T for d, anti in zip(self.D, self.anti))
        hbar = (hbar + hbar.conj().T) / 2
        e, v = np.linalg.eigh(hbar)
        scale = max(1.0, np.abs(e).max())
        out, i = [], 0
        while i < n:
            j = i + 1
            while j < n and abs(e[j] - e[i]) < 1e-8 * scale:
                j += 1
            out.append(v[:, i:j])
            i = j
        for q in out:
            for d, anti in zip(self.D, self.anti):
                x = d @ (np.conj(q) if anti else q)
                if np.linalg.norm(x - q @ (q.conj().T @ x)) > 1e-6:
                    raise ValueError("a part of the cluster is not invariant (degenerate "
                                     "random spectrum); try another seed")
        return out

    def rep(self, q):
        """The matrices of the site group on the part q: g q = q G(g) (for an
        antiunitary g, g acting on the coefficients conjugated)."""
        return [q.conj().T @ d @ (np.conj(q) if anti else q) for d, anti in zip(self.D, self.anti)]

    def align(self, q1, q2):
        """q2 in the basis that carries the same matrices as q1 (an intertwiner), or
        None when the two parts carry different representations."""
        if q1.shape[1] != q2.shape[1]:
            return None
        g1, g2 = self.rep(q1), self.rep(q2)
        rng = np.random.default_rng(2)
        d = q1.shape[1]
        r = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        t = sum(a @ (np.conj(r) if anti else r) @ b.conj().T for a, b, anti in zip(g1, g2, self.anti))
        if np.linalg.norm(t) < 1e-8 * len(self.ops):
            return None
        # t g2 = g1 t: q2 t^dagger carries g1 once t is made unitary
        u, sv, vh = np.linalg.svd(t)
        if sv.min() < 1e-6 * sv.max():
            return None
        q = q2 @ (u @ vh).conj().T
        if max(np.abs(a - b).max() for a, b in zip(self.rep(q), g1)) > 1e-6:
            return None
        return q


def site_functions(amn, eig, centre, num, cutoff=None, window=None, columns=None, labels=None, log=None,
                   criterion="fraction", spread=None):
    """The BasisChange to num functions at each centre of the orbit of centre (crystal),
    combinations of the projections within cutoff (Angstrom) of it (by default the
    nearest shell of projection centres), chosen by their weight in the Bloch states
    with energies in window (eV; all bands when None).

    criterion "fraction" divides that weight by the weight in all the bands of the
    file, an estimate of the norm of the function (the projections of neighbouring
    sites overlap); "weight" takes the weight alone, as "fraction" does when every
    band of the file is a target.

    amn is an Amn read with the symmetry (the expanded Amn of the whole mesh), eig
    the energies of the whole mesh. columns restricts the projections that may
    enter (e.g. one shell). Returns (BasisChange, report): report["parts"] the
    representations found, (dimension, copies); report["chosen"] the functions in
    the order chosen, (dimension, gain in the score per function, part).

    The functions are chosen one part at a time, each the real combination of the
    copies of a representation that raises the score of the whole set most.

    spread(x, centres), when given, is the spread Omega of the trial functions of the
    columns x [nk, band, function] (projections on the bands, orthonormalized) with
    the guiding centres centres (crystal): the copies of a representation are then
    combined so as to make Omega of the set smallest, which the score cannot do for
    functions that span the same space (e.g. hybrids of one atom pointing towards
    the centre or away from it)."""
    sym = amn.sym
    space = SiteSpace(amn, centre, cutoff, columns)
    kpts = np.asarray(amn.nnkp.kpoints, dtype=float)
    a = amn.amn
    mask = np.ones(a.shape[:2], dtype=bool) if window is None else (eig >= window[0]) & (eig <= window[1])
    if criterion == "fraction" and mask.all():
        # every band of the file is a target: the fraction is 1 for any function
        criterion = "weight"

    # the orbit: one operation for each centre of the home cell
    centre = np.asarray(centre, dtype=float)
    centres, cosets = [], []
    for g in range(sym.nsym):
        x = sym.apply_r(g, centre)
        x0 = x - np.floor(x + 1e-6)
        if not any(np.allclose(x0, y, atol=1e-4) for y in centres):
            centres.append(x0)
            cosets.append((g, np.round(x - x0)))

    def column(f):
        col = np.zeros(a.shape[:2], dtype=complex)
        for (n, R), c in f.items():
            col += c * np.exp(-2j * np.pi * (kpts @ np.array(R)))[:, None] * a[:, :, n]
        return col

    def functions_of(vec):
        f0 = {key: vec[i] for i, key in enumerate(space.keys) if abs(vec[i]) > 1e-12}
        return [image(f0, g, space.rotmat, space.rshift, sym, L) for g, L in cosets]

    # group the parts by representation, aligned to the first of each group
    groups = []
    for q in space.parts():
        for grp in groups:
            qa = space.align(grp[0], q)
            if qa is not None:
                grp.append(qa)
                break
        else:
            groups.append([q])

    # the score of a set of functions (with the images on the orbit): the nuclear
    # norm of their projections on the target bands, sum_k sum_i sigma_i(A_k)/nk; it
    # grows with the weight in the target and falls for functions that depend on one
    # another (e.g. the same orbital put on several centres). Each function counts with
    # its norm 1 in the projections or, when the file has bands besides the target, in
    # all the bands of the file (the projections of neighbouring sites overlap)
    fraction = criterion == "fraction"
    nk = len(kpts)

    raw = {}

    def stack(grp, alpha):
        """The columns [nk, nb, nfunc] of the functions of sum_i alpha_i grp[i], in all
        the bands of the file. They are linear in alpha (the copies are orthonormal):
        the columns of each copy are made once."""
        key = id(grp)
        if key not in raw:
            raw[key] = [np.stack([column(f) for b in range(qq.shape[1]) for f in functions_of(qq[:, b])],
                                 axis=2) for qq in grp]
        alpha = np.asarray(alpha, dtype=complex if cplx else float) / np.linalg.norm(alpha)
        q = sum(al * qq for al, qq in zip(alpha, grp))
        # the image of sum_i alpha_i f_i under an operation with time reversal is
        # sum_i conj(alpha_i) (g f_i): the centres reached so take conj(alpha)
        anti = np.tile([sym.t_rev[g] == 1 for g, _ in cosets], q.shape[1])
        x = sum(np.where(anti, np.conj(al), al)[None, None, :] * xx for al, xx in zip(alpha, raw[key]))
        if fraction:
            norm = np.sqrt(np.sum(np.abs(x) ** 2, axis=(0, 1)) / nk)
            # a function with no weight in the bands of the file stays zero
            x = x / np.where(norm > 1e-12, norm, 1.0)[None, None, :]
        return q, x

    def score(x):
        if x is None or x.shape[2] == 0:
            return 0.0
        return np.sum(np.linalg.svd(x * mask[:, :, None], compute_uv=False)) / nk

    orbit_centres = np.array(centres)
    warned = []

    def spread_of(x, centres_x):
        """The spread of the trial functions x, orthonormalized in the target bands, or
        in all the bands of the file at k-points where they do not stay independent
        in the target (the orthonormalization would otherwise be arbitrary)."""
        xm = x * mask[:, :, None]
        sv = np.linalg.svd(xm, compute_uv=False)
        if np.all(sv[:, -1] > 1e-6 * np.maximum(sv[:, 0], 1e-300)):
            x = xm
        elif not warned:
            warned.append(True)
            if log is not None:
                # usual for combinations tried that hardly enter the target bands
                log.debug("site functions at (%s): for some combinations tried the functions "
                          "do not stay independent in the target bands; their spread is taken "
                          "in all the bands", ", ".join("{:.5f}".format(v) for v in centre))
        return spread(x, centres_x)

    # with an antiunitary operation in the site group (time reversal) the copies, as
    # aligned, combine with real coefficients; without, with complex ones
    cplx = not any(space.anti)

    def best_alpha(grp, base, base_c, use_spread=True, prev=(), seeds=()):
        """The combination of the copies grp, orthogonal to the combinations prev
        chosen before, that, together with the columns base (centres base_c), gives
        the smallest spread, or the largest score without spread; returns (score of
        the set, combination). seeds are combinations to start from as well."""
        # the combinations left: an orthonormal basis p of the complement of prev
        p = np.eye(len(grp))
        if len(prev):
            u, sv, _ = np.linalg.svd(np.array(prev).T)
            p = u[:, len(prev):]
        m = p.shape[1]
        by_spread = use_spread and spread is not None

        def param(al):
            # parameters of a combination of the m left: real, or (real, imaginary) parts
            return np.concatenate([al.real, al.imag]) if cplx else np.asarray(al).real

        def comb(be):
            return be[:m] + 1j * be[m:] if cplx else be

        starts_seed = [param(p.conj().T @ sd) for sd in seeds
                       if np.linalg.norm(p.conj().T @ sd) > 0.5]

        def f(be):
            al = p @ (comb(be) / np.linalg.norm(be))
            q, x = stack(grp, al)
            x = x if base is None else np.concatenate([base, x], axis=2)
            if not by_spread:
                return -score(x)
            return spread_of(x, np.concatenate([base_c, np.tile(orbit_centres, (q.shape[1], 1))]))

        def on_sphere(t):
            # hyperspherical angles t (m - 1 of them) -> a unit vector of m components
            al, sin = np.zeros(m), 1.0
            for i, ti in enumerate(t):
                al[i] = sin * np.cos(ti)
                sin *= np.sin(ti)
            al[-1] = sin
            return al

        if m == 1:
            al = param(np.ones(1))
        elif m == 2 and not cplx:
            # -al gives the same functions: theta in [0, pi); a scan, then a refinement
            from scipy.optimize import minimize_scalar
            thetas = np.linspace(0, np.pi, 24, endpoint=False)
            vals = [f(on_sphere([t])) for t in thetas]
            t0 = thetas[int(np.argmin(vals))]
            r = minimize_scalar(lambda t: f(on_sphere([t])), bounds=(t0 - np.pi / 24, t0 + np.pi / 24),
                                method="bounded", options={"xatol": 1e-5})
            al = on_sphere([r.x if r.fun < min(vals) else t0])
            for sd in starts_seed:
                if f(sd) < f(al):
                    al = sd
        else:
            from scipy.optimize import minimize
            starts = [param(e) for e in np.eye(m)] + [param(np.ones(m) / np.sqrt(m))] + starts_seed
            al, best = None, np.inf
            # from the best start and from every seed: a seed (the choice of a smaller
            # cluster) keeps the result from getting worse as the cluster grows
            for a0 in [min(starts, key=f)] + starts_seed:
                r = minimize(f, a0, method="Nelder-Mead",
                             options={"xatol": 1e-5, "fatol": 1e-8, "maxiter": 200 * len(a0)})
                for cand, val in ((r.x, r.fun), (a0, f(a0))):
                    if val < best:
                        al, best = cand, val
        al = p @ (comb(al) / np.linalg.norm(al))
        _, x = stack(grp, al)
        return score(x if base is None else np.concatenate([base, x], axis=2)), al

    # the choice for the cluster one shell smaller, as starting points: with many copies
    # of a representation the search alone can end in a poor local minimum
    seeds = {}
    a_cell = np.asarray(amn.nnkp.a, dtype=float)
    shells = np.unique(np.round([np.linalg.norm((space.pos[n] + np.array(R) - space.centre) @ a_cell)
                                 for n, R in space.keys], 4))
    inner_size = 0 if len(shells) < 2 else sum(
        1 for n, R in space.keys
        if np.linalg.norm((space.pos[n] + np.array(R) - space.centre) @ a_cell) <= shells[-2] + 1e-4)
    if spread is not None and 0 < inner_size < len(space.keys):
        try:
            _, inner = site_functions(amn, eig, centre, num, shells[-2], window, columns, labels,
                                      None, criterion, spread)
        except ValueError:
            inner = None
        if inner is not None:
            for keys_in, qb in inner["blocks"]:
                emb = np.zeros((len(space.keys), qb.shape[1]), dtype=complex)
                for i, key in enumerate(keys_in):
                    emb[space.index[key]] = qb[i]
                for ig, grp in enumerate(groups):
                    qa = space.align(grp[0], emb) if grp[0].shape[1] == emb.shape[1] else None
                    if qa is not None:
                        al = np.array([np.trace(qq.conj().T @ qa) for qq in grp]) / qa.shape[1]
                        if np.linalg.norm(al) > 1e-6:
                            # a global phase is free; with time reversal the rest is real
                            al = al * np.conj(al[np.argmax(np.abs(al))]) / np.abs(al).max()
                            if not cplx:
                                al = al.real
                            seeds.setdefault(ig, []).append(al / np.linalg.norm(al))

    def build(allowed):
        """Parts one at a time, each the one (among allowed, a count per group) with the
        largest gain in the score; returns (chosen blocks, report, columns, centres)."""
        allowed = list(allowed)
        chosen, total, base, current = [], 0, None, 0.0
        used = [[] for _ in groups]   # the combinations of each group chosen so far
        base_centres = np.zeros((0, 3))
        report = []
        while total < num:
            trial = []
            for ig, grp in enumerate(groups):
                d = grp[0].shape[1]
                if total + d > num or len(used[ig]) >= min(len(grp), allowed[ig]):
                    continue
                sc, al = best_alpha(grp, base, base_centres, prev=used[ig], seeds=seeds.get(ig, ()))
                trial.append(((sc - current) / d, ig, al))
            if not trial:
                break
            gain, ig, al = max(trial, key=lambda t: t[0])
            used[ig].append(al)
            q, x = stack(groups[ig], al)
            base = x if base is None else np.concatenate([base, x], axis=2)
            base_centres = np.concatenate([base_centres, np.tile(orbit_centres, (q.shape[1], 1))])
            current = score(base)
            chosen.append(q)
            total += q.shape[1]
            report.append((q.shape[1], gain / len(cosets), ig))
        return chosen, report, base, base_centres

    # the sets of parts with num functions: counts per group, at most its copies
    combos = []

    def enumerate_counts(ig, left, counts):
        if len(combos) > 50:
            return
        if left == 0:
            combos.append(counts + [0] * (len(groups) - len(counts)))
            return
        if ig == len(groups):
            return
        d = groups[ig][0].shape[1]
        for c in range(min(len(groups[ig]), left // d), -1, -1):
            enumerate_counts(ig + 1, left - c * d, counts + [c])

    enumerate_counts(0, num, [])
    if spread is not None and len(combos) > 50 and log is not None:
        log.info("site functions at (%s): more than 50 sets of representations make %d "
                 "functions; they are chosen one part at a time",
                 ", ".join("{:.5f}".format(x) for x in centre), num)
    if spread is not None and 1 < len(combos) <= 50:
        # each set built as above, the one with the smallest spread kept: a part chosen
        # for its gain alone can block a better set (e.g. A1 + E instead of A1 + T2)
        best = None
        for counts in combos:
            ch, rp, xb, cb = build(counts)
            if sum(qi.shape[1] for qi in ch) != num:
                continue
            val = spread_of(xb, cb)
            if best is None or val < best[0]:
                best = (val, ch, rp)
        chosen, report = (best[1], best[2]) if best is not None else ([], [])
    else:
        chosen, report, _, _ = build([len(g) for g in groups])
    total = sum(qi.shape[1] for qi in chosen)
    for d, gain, ig in report:
        if log is not None and gain < 1e-3:
            log.warning("site functions at (%s): a part of dimension %d adds little (%.1e) to the "
                        "set: the cluster may not hold enough functions of the target",
                        ", ".join("{:.5f}".format(x) for x in centre), d, gain)
    if fraction and log is not None and total == num:
        # other parts that would do as well: the choice is not fixed by the bands
        rest = [best_alpha(grp, None, None, use_spread=False)[0] / (grp[0].shape[1] * len(cosets))
                for grp in groups]
        near = sum(1 for r in rest if r > 1 - 1e-3)
        if near > len(chosen):
            log.warning("site functions at (%s): %d of the parts lie (within 0.1%%) wholly in the "
                        "target bands, more than are chosen, so that the choice does not favour "
                        "local functions; a smaller cutoff (now %.3f Angstrom, %d projections) "
                        "avoids this", ", ".join("{:.5f}".format(x) for x in centre), near,
                        space.cutoff, len(space.keys))
    if total != num:
        raise ValueError("{} functions at ({}) cannot be made of whole parts of dimensions {}"
                         .format(num, ", ".join("{:.5f}".format(x) for x in centre),
                                 sorted(set(g[0].shape[1] for g in groups))))
    # each part in the basis of projections on the centre that carry the same matrices
    # (e.g. the cubic states of --basis j-cubic): the same up to a phase, by Schur's lemma
    names_b = []
    for i, qi in enumerate(chosen):
        qi, ref = _reference(space, qi, labels)
        chosen[i] = qi
        names_b += ref if ref is not None else [
            "part {} function {}".format(report[i][2] + 1, b + 1) for b in range(qi.shape[1])]
    q = np.hstack(chosen)
    funcs, new_centres, names = [], [], []
    per_centre = [functions_of(q[:, b]) for b in range(q.shape[1])]
    for ic, x0 in enumerate(centres):
        for b in range(q.shape[1]):
            funcs.append(per_centre[b][ic])
            new_centres.append(x0)
            names.append("({}) {}".format(", ".join("{:.5f}".format(v) for v in x0), names_b[b]))
    parts = {}
    nproj = space.rotmat.shape[1]
    for i, f in enumerate(funcs):
        for (n, R), c in f.items():
            parts.setdefault(R, np.zeros((nproj, len(funcs)), dtype=complex))[n, i] = c
    bc = BasisChange(None, names, [None] * len(funcs), [], parts=parts, centers=new_centres)
    return bc, {"parts": [(g[0].shape[1], len(g)) for g in groups], "chosen": report,
                "blocks": [(space.keys, qi) for qi in chosen],
                "ncluster": len(space.keys), "cutoff": space.cutoff}


def _reference(space, q, labels):
    """q in the basis of a block of consecutive projections on the centre itself that
    is invariant and carries the same matrices, with their labels ("like ..."), or
    (q, None) when there is none."""
    if labels is None:
        return q, None
    d = q.shape[1]
    own = [i for i, (n, R) in enumerate(space.keys)
           if np.allclose(space.pos[n] + np.array(R), space.centre, atol=1e-4)]
    for start in range(len(own) - d + 1):
        block = own[start:start + d]
        if [space.keys[i][0] for i in block] != list(range(space.keys[block[0]][0],
                                                          space.keys[block[0]][0] + d)):
            continue
        e = np.zeros((len(space.keys), d), dtype=complex)
        e[block, np.arange(d)] = 1
        if any(np.linalg.norm(x - e @ (e.conj().T @ x)) > 1e-6
               for x in (dd @ e for dd in space.D)):
            continue
        qa = space.align(e, q)
        if qa is not None:
            return qa, ["like " + labels[space.keys[i][0]] for i in block]
    return q, None


def build_sites(requests, amn, eig, log=None, spread=None, labels=None):
    """One BasisChange for the site lines of a basis file (basis.read_basis): the
    functions of each line in turn, on all the centres of their orbits. labels, of
    the projections, name the functions that carry the matrices of a block of them."""
    nproj = amn.rotmat().shape[1]
    proj_labels = labels
    parts, labels, centres = {}, [], []
    for req in requests:
        done = []    # the centres of this line so far: other atoms of its label may be on them
        columns = None
        if req["l"] is not None:
            columns = [i for i, p in enumerate(amn.nnkp.proj) if abs(p["l"]) == req["l"] and p["l"] >= 0]
            if not columns:
                raise ValueError("{}: no projection with l = {}".format(req["where"], req["l"]))
        for pos in req["positions"]:
            pos = np.asarray(pos, dtype=float)
            if any(np.allclose(pos - np.floor(pos + 1e-6), c, atol=1e-4) for c in done):
                continue   # on the orbit of an earlier position of the line
            bc, report = site_functions(amn, eig, pos, req["num"], req["cutoff"], req["window"],
                                        columns, labels=proj_labels, log=log, spread=spread)
            done.extend(list(bc.new_centers))
            if log is not None:
                log.info("site functions at %s (%s): %d per centre, %d centres, from %d "
                         "projections within %.3f Angstrom", req["name"],
                         ", ".join("{:.5f}".format(x) for x in pos), req["num"],
                         bc.num_wann // req["num"], report["ncluster"], report["cutoff"])
                log.info("    representations (dimension x copies): %s",
                         ", ".join("{}x{}".format(d, m) for d, m in report["parts"]))
                for d, gain, ig in report["chosen"]:
                    log.info("    chosen: part %d (dimension %d), score gain %.4f per function",
                             ig + 1, d, gain)
            offset = len(labels)
            for R, c in bc.parts.items():
                parts.setdefault(R, np.zeros((nproj, 0), dtype=complex))
            for R in parts:
                c = bc.parts.get(R, np.zeros((nproj, bc.num_wann), dtype=complex))
                pad = np.zeros((nproj, offset - parts[R].shape[1]), dtype=complex)
                parts[R] = np.hstack([parts[R], pad, c])
            labels += ["{} {}".format(req["name"], x) for x in bc.labels]
            centres += list(bc.new_centers)
    n = len(labels)
    parts = {R: np.hstack([c, np.zeros((nproj, n - c.shape[1]), dtype=complex)]) for R, c in parts.items()}
    return BasisChange(None, labels, [None] * n, [("site functions", list(range(n)))],
                       parts=parts, centers=centres)


def compose(first, then):
    """The BasisChange of then (in the functions of the change within shells first)
    in the projections of the run: C_R = C_first C_then,R."""
    parts = {R: first.matrix @ c for R, c in then.parts.items()}
    return BasisChange(None, then.labels, then.spins, then.shells, parts=parts,
                       centers=then.new_centers)
