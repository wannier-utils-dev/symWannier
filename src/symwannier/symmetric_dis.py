"""The choice of the disentangled subspace under the site symmetry (-S).

At each step of the disentanglement (Souza, Marzari and Vanderbilt) the subspace at k is
spanned by the frozen bands and the eigenvectors of largest eigenvalue of a Hermitian matrix
Z(k) of the other bands of the outer window. These need not have the representations of the
projections, and the steps can leave the symmetric subspaces by rounding errors. Here, at an
irreducible k-point, the best states are taken for each representation of the little group
G_k, as many as the projections have and the frozen bands do not give (R. Sakuma, Phys. Rev.
B 87, 235109 (2013) imposes the same condition by iteration).

The states of one representation are the matrices a [bands, dim] with a = d(g) a w(g) for
all g of G_k (complex conjugated for time reversal), w the matrices of the projections:
Z on an orthonormal basis of them is a small matrix, whose eigenvectors are the choice.
"""

import numpy as np

from symwannier.spectral import SymmetryAction, _check_window, irreducible_parts


class SymmetricSubspace:
    """The states allowed at each irreducible k-point; select() chooses among them.

    Raises ValueError if the windows do not allow a subspace with the symmetry.
    """

    def __init__(self, amn, index_win, index_froz, seed=1234):
        sym = amn.sym
        rng = np.random.default_rng(seed)
        for name, mask in (("outer", index_win), ("frozen", index_froz)):
            _check_window(sym, sym.iks2ik, mask, name)
        cut = np.any(sym.cut_bands & index_win[sym.iks2ik], axis=1)
        if np.any(cut):
            raise ValueError("num_bands cuts degenerate multiplets of the outer window at the "
                             "irreducible k-points {}".format(
                                 ", ".join(str(i + 1) for i in np.flatnonzero(cut))))
        action = SymmetryAction(amn, np.eye(amn.num_wann))
        self.channels = []
        for iks, (d, w, anti) in enumerate(action.little):
            ik = sym.iks2ik[iks]
            froz = np.flatnonzero(index_froz[ik])
            free = np.flatnonzero(index_win[ik] & ~index_froz[ik])
            self.channels.append(self._channels(iks, d, w, anti, froz, free, amn.num_wann, rng))

    def _channels(self, iks, d, w, anti, froz, free, num_wann, rng):
        """[(basis of the allowed a on the bands free, dim, number of real or complex
        directions to take, number of copies to take, real or not)] for each
        representation."""

        def commuting(h):
            h = np.conj(w).swapaxes(1, 2) @ h @ w
            h[anti] = np.conj(h[anti])
            return np.mean(h, axis=0)

        out, left = [], num_wann - len(froz)
        for copies in irreducible_parts(commuting, num_wann, rng):
            x = copies[0]
            dim = x.shape[1]
            right = np.where(anti[:, None, None], np.conj(x), x)
            wx = np.conj(x.T) @ w @ right
            # directions per copy: 1, or the real dimension 1, 2, 4 of the matrices that
            # commute with a representation with time reversal
            own = np.where(anti[:, None, None], wx, np.conj(wx)).swapaxes(1, 2)
            per_copy = len(_allowed(own, wx, anti, rng))
            in_froz = len(_allowed(d[:, froz][:, :, froz], wx, anti, rng)) // per_copy
            basis = _allowed(d[:, free][:, :, free], wx, anti, rng)
            need = len(copies) - in_froz
            if need < 0 or need * per_copy > len(basis):
                raise ValueError(
                    "at irreducible k-point {} the projections have {} times a representation of "
                    "dimension {}, the frozen bands {} times and the other bands of the outer window "
                    "{} times".format(iks + 1, len(copies), dim, in_froz, len(basis) // per_copy))
            left -= need * dim
            if need:
                out.append((basis, dim, need * per_copy, need, bool(np.any(anti))))
        if left != 0:
            raise ValueError("at irreducible k-point {} the frozen bands have representations that "
                             "the projections do not have".format(iks + 1))
        return out

    def select(self, iks, z):
        """The subspace of largest trace of z, a Hermitian matrix on the bands of the outer
        window that are not frozen, at an irreducible k-point; orthonormal columns."""
        out = [np.zeros((len(z), 0), dtype=complex)]
        for basis, dim, num, need, real in self.channels[iks]:
            h = np.einsum("imn,jmn->ij", np.conj(basis), z @ basis, optimize=True)
            if real:
                h = h.real
            v = np.linalg.eigh((h + np.conj(h.T)) / 2)[1][:, ::-1][:, :num]
            a = np.einsum("ij,imn->mjn", v, basis, optimize=True).reshape(len(z), -1)
            out.append(np.linalg.svd(a, full_matrices=False)[0][:, :need * dim])
        return np.hstack(out)


def _allowed(d, w, anti, rng, thr=1e-3):
    """An orthonormal basis [num, bands, dim] of the a with a = d(g) a w(g): over the real
    numbers with time reversal (some anti), else over the complex numbers."""
    n, dim = d.shape[1], w.shape[1]
    if n == 0:
        return np.zeros((0, 0, dim), dtype=complex)
    real = bool(np.any(anti))
    # at most n/dim independent copies, times 4 real directions; the average over the group
    # of random matrices spans them all, with some more so that no direction is weak by chance
    num = (n // dim + 10) * (4 if real else 1)
    a = rng.normal(size=(num, 1, n, dim)) + 1j * rng.normal(size=(num, 1, n, dim))
    x = a @ w
    x[:, anti] = np.conj(x[:, anti])
    x = np.mean(d @ x, axis=1).reshape(num, -1)
    if real:
        x = np.hstack([x.real, x.imag])
    _, s, v = np.linalg.svd(x, full_matrices=False)
    v = v[s > thr * np.sqrt(n * dim)]
    if real:
        v = v[:, :n*dim] + 1j * v[:, n*dim:]
    return v.reshape(-1, n, dim)
