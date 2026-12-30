"""The disentanglement under the site symmetry (symmetric_dis.py), used with -S."""
import logging

import numpy as np
import pytest

from symwannier.symmetric_dis import SymmetricSubspace, _allowed
from symwannier.targets import TargetComparison, subspace_asymmetry
from symwannier.wannierize import Wannierize


@pytest.mark.parametrize("variational", [False, True])
@pytest.mark.parametrize("material, omega_i", [("graphene", 2.906275), ("Sn", 11.660877),
                                               ("Ni_atom_proj", 3.668781), ("Sb", 10.561761)])
def test_same_subspace_where_it_was_symmetric(material, omega_i, variational, run_wannier):
    """Omega_I of the unconstrained disentanglement, with an exactly symmetric subspace;
    Sn has spin-orbit coupling, the others time reversal."""
    wann, _ = run_wannier(material, lsite_sym=True, num_iter=0, variational=variational)
    assert wann._dis_symmetric is not None and wann._dis_converged
    assert np.isclose(wann._dis_history[-1][1], omega_i, atol=1e-6)
    assert subspace_asymmetry(wann.sym, wann.Umat_opt) < 1e-8
    u = wann.Umat_opt
    assert np.allclose(np.conj(u).swapaxes(1, 2) @ u, np.eye(wann.num_wann), atol=1e-10)
    for ik in range(wann.nk):       # frozen bands inside, nothing outside the window
        p = u[ik] @ np.conj(u[ik].T)
        assert np.allclose(np.diag(p)[wann.index_froz[ik]], 1)
        assert np.max(np.abs(u[ik][~wann.index_win[ik]]), initial=0) == 0


def test_the_symmetry_is_not_lost(copy_inputs, tmp_path):
    """Three As p functions of the four valence bands of GaAs, no windows: the unconstrained
    disentanglement ends in an asymmetric subspace and Omega = 22."""
    copy_inputs("GaAs", tmp_path)
    data = TargetComparison(str(tmp_path / "GaAs"))
    r = data.compare("As p", ["As:p"], minimize=True)
    assert r["status"] == "converged"
    assert np.isclose(r["omega"], 8.536111, atol=1e-4)
    wann = data.candidate(["As:p"])
    wann.run()
    omega = [w for _, w, _ in wann._dis_history]
    assert np.all(np.diff(omega) < 1e-9)        # Omega_I goes down to the end
    assert subspace_asymmetry(wann.sym, wann.Umat_opt) < 1e-8


@pytest.mark.parametrize("material", ["Sn", "Ni_atom_proj"])
def test_best_subspace_for_each_step(material, run_wannier):
    """select() gives the largest trace among the symmetric subspaces: random ones of
    the same representations are not better, and the unconstrained bound holds."""
    wann, _ = run_wannier(material, lsite_sym=True, num_iter=0)
    sub, sym = wann._dis_symmetric, wann.sym
    rng = np.random.default_rng(1)
    for iks in range(sym.nks):
        ik = sym.iks2ik[iks]
        n, need = wann.len_nfroz[ik], wann.num_wann - wann.ndimfroz[ik]
        def symmetric(iks=iks, ik=ik, n=n):
            h = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
            h = h + np.conj(h.T)
            free = np.flatnonzero(wann.index_nfroz[ik])
            out = np.zeros_like(h)
            ops = sym.little_group(iks)
            for g in ops:
                d = sym.repmat[iks, g][np.ix_(free, free)]
                out += d @ (np.conj(h) if sym.t_rev[g] == 1 else h) @ np.conj(d.T) / len(ops)
            return out
        z = symmetric()
        best = sub.select(iks, z)
        assert best.shape == (n, need)
        value = np.trace(np.conj(best.T) @ z @ best).real
        assert value <= np.sum(np.linalg.eigvalsh(z)[::-1][:need]) + 1e-9
        for _ in range(5):
            v = sub.select(iks, symmetric())
            assert np.trace(np.conj(v.T) @ z @ v).real <= value + 1e-9


def test_dimension_of_the_commutants():
    """The real dimension of the matrices that commute with a representation with time
    reversal: 1 for T^2 = 1, 4 for a Kramers pair, 2 for a pair e^{+-i a} joined by T."""
    rng = np.random.default_rng(0)
    one, sy = np.eye(2, dtype=complex), np.array([[0, -1], [1, 0]], dtype=complex)
    c3 = np.diag(np.exp([2j * np.pi / 3, -2j * np.pi / 3]))
    swap = np.array([[0, 1], [1, 0]], dtype=complex)

    def dimension(unitary, t):
        w = np.array(unitary + [u @ t for u in unitary])
        anti = np.array([False] * len(unitary) + [True] * len(unitary))
        own = np.where(anti[:, None, None], w, np.conj(w)).swapaxes(1, 2)
        return len(_allowed(own, w, anti, rng))

    assert dimension([np.eye(1, dtype=complex)], np.eye(1, dtype=complex)) == 1
    assert dimension([one, -one], sy) == 4
    # with T^2 = 1 the pair is one real representation of C3: rotations commute
    assert dimension([one, c3, c3 @ c3], swap) == 2


def test_cut_multiplets_leave_it_unconstrained(run_wannier, caplog):
    with caplog.at_level(logging.WARNING):
        wann, _ = run_wannier("Ni_atom_proj", lsite_sym=True, num_iter=0, keep_cut_bands=True)
    assert wann._dis_symmetric is None
    assert "not constrained to the symmetry: num_bands cuts" in caplog.text


def test_not_without_site_symmetry(run_wannier):
    wann, _ = run_wannier("graphene", lsym=True, num_iter=0)
    assert wann._dis_symmetric is None
