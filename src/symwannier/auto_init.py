"""Initial projections from the overlaps alone, without centers, orbitals or symmetry.

About every point t of a grid in the cell, the most localized functions that the bands can
make are the lowest eigenvectors of P V_t P (spectral.py), V_t(r) ~ |r - t|^2. Together they
are far more than num_wann functions and not independent. As the columns of the density
matrix in SCDM (A. Damle, L. Lin and L. Ying, JCTC 11, 1463 (2015)), num_wann of them are
picked by pivoting: each time the function with the largest

    exp(-<V> / scale) * (norm of the part not in the span of those picked, mean over k).

Only the overlaps M(k,b) are needed, not the wave functions. The functions have no
symmetry: not for symmetry-adapted Wannier functions.
"""

import itertools
import logging

import numpy as np

from symwannier.spectral import BlockLocalization, SpectralError, _polar, link_weights

SPACING = 1.3               # of the grid (Ang), at most
MIN_GRID = 4                # points along a lattice vector, at least
OFFSET = (0.13, 0.29, 0.41)     # of the grid, in its steps: no special positions
LEVELS = 12                 # functions about each point
SCALES = (0.25, 0.5, 1.0, 2.0, 4.0)     # of <V>, in units of its smallest value


def center_grid(a):
    """Points of the cell, in crystal coordinates."""
    n = np.maximum(MIN_GRID, np.ceil(np.linalg.norm(a, axis=1) / SPACING - 1e-6)).astype(int)
    return np.array([(np.array(i) + OFFSET) / n for i in itertools.product(*(range(m) for m in n))])


def pick(values, functions, num, scale):
    """Indices of num functions [nk, num_bands, :], by pivoting."""
    weight = np.exp(-(values - np.min(values)) / scale)
    left = np.sum(np.abs(functions)**2, axis=1, dtype=float)     # [nk, :], norm^2 not in the span
    q = np.zeros(functions.shape[:2] + (num,), dtype=complex)    # orthonormal, of those picked
    chosen = []
    for n in range(num):
        score = weight * np.mean(left, axis=0)
        score[chosen] = -1
        i = int(np.argmax(score))
        chosen.append(i)
        x = functions[:, :, i].astype(complex)
        for _ in range(2):
            x -= np.einsum("kmn,kn->km", q[:, :, :n], np.einsum("kmn,km->kn", np.conj(q[:, :, :n]), x))
        q[:, :, n] = x / np.maximum(np.linalg.norm(x, axis=1, keepdims=True), 1e-300)
        left -= np.abs((np.conj(q[:, None, :, n]) @ functions)[:, 0])**2
    return chosen


def orthonormal(a, frozen=None):
    """U(k) next to A(k); with frozen bands, in the subspace that the disentanglement starts
    from: the frozen bands and the best of the others (Wannierize.dis_project)."""
    u = _polar(a)
    if frozen is None or not np.any(frozen):
        return u
    num = a.shape[2]
    out = np.empty_like(u)
    for k, f in enumerate(frozen):
        rest = u[k] * ~f[:, None]
        n = num - np.sum(f)
        basis = np.hstack([np.eye(len(f))[:, f], np.linalg.svd(rest, full_matrices=False)[0][:, :n]])
        out[k] = basis @ _polar(np.conj(basis.T) @ a[k])
    return out


def spread(u, mmn, kb2k, weights, bvec, centers):
    """Omega and the centers (Cartesian) of U(k), those given choose the branch."""
    m = np.einsum("kmn,kbml,kbln->kbn", np.conj(u), mmn, u[kb2k], optimize=True)
    phase = bvec @ centers.T
    angle = np.angle(m * np.exp(1j * phase)) - phase
    r = -np.einsum("b,bi,kbn->ni", weights, bvec, angle) / len(m)
    return float(np.einsum("b,kbn->", weights, 1 - np.abs(m)**2 + angle**2) / len(m) - np.sum(r**2)), r


def auto_amn(nnkp, mmn, kb2k, num_wann, window=None, frozen=None, kd=None, min_singular=1e-3, seed=1234, log=None):
    """A(k) of num_wann localized functions, and their centers (crystal coordinates).

    Parameters
    ----------
    mmn : ndarray, [nk, nb, num_bands, num_bands]
        Overlaps of the full mesh; with MPI needed on rank 0 only, where all is calculated.
    window, frozen : ndarray[bool], [nk, num_bands], optional
        The outer window of the disentanglement: the functions are made of its bands. The
        frozen one enters the comparison of the scales.

    Returns
    -------
    (A, centers, info)
    """
    result = error = None
    if kd is None or kd.is_root:
        try:
            result = _auto_amn(nnkp, mmn, kb2k, num_wann, window, frozen, min_singular, seed,
                               log or logging.getLogger(__name__))
        except Exception as e:
            if kd is None or kd.serial:
                raise
            error = str(e), getattr(e, "reason", "error")
    if kd is not None and not kd.serial:     # an error is raised on every rank
        result, error = kd.comm.bcast((result, error), root=0)
        if error is not None:
            raise SpectralError(*error)
    return result


def _auto_amn(nnkp, mmn, kb2k, num_wann, window, frozen, min_singular, seed, log):
    if frozen is not None and np.max(np.sum(frozen, axis=1)) > num_wann:
        raise SpectralError("the frozen window holds more than num_wann = {} bands".format(num_wann))
    nk, num_bands = len(mmn), mmn.shape[2]
    w, _ = link_weights(nnkp)
    grid = center_grid(nnkp.a)
    solver = BlockLocalization(mmn, kb2k, w, nnkp.bvec, window)
    levels = min(LEVELS, solver.size)
    # single precision: only a start, and there are many of them in large cells
    log.info("  %d functions about %d points of the cell (%.2f GB)", len(grid) * levels, len(grid),
             8e-9 * nk * num_bands * len(grid) * levels)
    values, functions = solver.lowest(grid @ nnkp.a, levels, tol=0.1, seed=seed)
    functions = functions.reshape(nk, num_bands, -1) * np.float32(np.sqrt(nk))
    values = values.ravel()
    centers = np.repeat(grid, levels, axis=0)

    best = None
    for scale in SCALES:
        chosen = pick(values, functions, num_wann, scale * max(np.min(values), 1e-6))
        a = functions[:, :, chosen].astype(complex)
        s = float(np.min(np.linalg.svd(a, compute_uv=False)))
        if s < min_singular:
            continue
        omega, r = spread(orthonormal(a, frozen), mmn, kb2k, w, nnkp.bvec, centers[chosen] @ nnkp.a)
        log.debug("  scale %.2f: smallest singular value %.4f, Omega %.4f", scale, s, omega)
        if best is None or omega < best[0]:
            best = omega, s, scale, chosen, r @ np.linalg.inv(nnkp.a)
    if best is None:
        raise SpectralError("no {} linearly independent functions were found among the {} localized "
                            "ones: the bands may have no such Wannier functions".format(
                                num_wann, len(values)), "dependent")
    omega, s, scale, chosen, r = best
    log.info("  %-28s  %17s", "picked, about c (crystal)", "<(r-c)^2> [Ang^2]")
    for i in chosen:
        log.info("  (%7.4f %7.4f %7.4f)     %17.6f", *centers[i], values[i])
    log.info("  smallest singular value of A(k) %.4f, Omega %.4f Ang^2%s", s, omega,
             "" if window is None else " before the disentanglement")
    info = {"points": len(grid), "functions": len(values), "scale": scale, "min_singular_value": s,
            "omega": omega, "points_crystal": centers[chosen].tolist(),
            "centers_crystal": r.tolist(),
            "values": values[chosen].tolist()}
    return functions[:, :, chosen].astype(complex), r, info
