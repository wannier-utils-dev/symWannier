"""The variational minimization of the spread (-V, variational.py): gradients, the
symmetry expansion and constraints, the frozen window, whole runs against the
two-step minimization, and the report."""
import json
import os

import numpy as np
import pytest

from symwannier.wannierize import Wannierize
from symwannier.variational import (
    AntiHermParam,
    Variational,
    _dag,
    cayley,
    cayley_grad,
)


@pytest.fixture
def setup_wann(copy_inputs, tmp_path):
    """Build a Wannierize instance up to the starting gauge (no minimization)."""
    def _setup(material: str, lsite_sym: bool = False):
        copy_inputs(material, tmp_path)
        cwd = os.getcwd()
        try:
            os.chdir(tmp_path)
            wann = Wannierize(prefix=material, lsym=True, lsite_sym=lsite_sym,
                              variational=True)
            if wann.disentangle:
                wann.dis_window()
                wann.dis_project()
                wann.dis_extract()
            wann.init_Umat_and_Mmn()
        finally:
            os.chdir(cwd)
        return wann
    return _setup


def _umat(wann):
    if wann.disentangle:
        return np.matmul(wann.Umat_opt, wann.Umat)
    return wann.Umat


def test_cayley_is_unitary_and_gradient_is_exact():
    """Cayley transform, anti-Hermitian packing and their gradients."""
    rng = np.random.default_rng(1)
    nk, n = 3, 5
    par = AntiHermParam(nk, n)
    p = rng.standard_normal(par.size)*0.4
    a = par.unpack(p)
    assert np.allclose(a, -_dag(a))
    q = cayley(a)
    assert np.allclose(np.matmul(_dag(q), q), np.eye(n))

    c = rng.standard_normal((nk, n, n)) + 1j*rng.standard_normal((nk, n, n))

    def f(x):
        return float(np.real(np.einsum("kab,kab->", np.conj(c), cayley(par.unpack(x)))))

    grad = par.pack_grad(cayley_grad(par.unpack(p), c))
    h = 1e-6
    for i in rng.choice(par.size, size=10, replace=False):
        e = np.zeros(par.size)
        e[i] = h
        num = (f(p+e) - f(p-e))/(2*h)
        assert num == pytest.approx(grad[i], abs=1e-6)


@pytest.mark.parametrize("material", ["diamond", "graphene"])
def test_omega_matches_calc_omega(setup_wann, material):
    """The variational spread is the same functional as calc_omega."""
    wann = setup_wann(material)
    var = Variational(wann, use_irr=False, site_sym=False)
    umat = _umat(wann)
    omega, _, gk = var.omega_and_grad(umat)
    omega_ref = wann.calc_omega(wann.update_Mmn_by_Umat(wann.mmn0, umat))
    assert omega == pytest.approx(omega_ref, rel=1e-12)
    assert np.sum(gk)/wann.nk == pytest.approx(omega_ref, rel=1e-12)


@pytest.mark.parametrize("material", ["diamond", "graphene"])
def test_gradient_matches_steepest_descent_direction(setup_wann, material):
    """The analytic gradient reproduces dW of R1_Eq.(52): dW = -antiherm(U^dag grad)."""
    wann = setup_wann(material)
    var = Variational(wann, use_irr=False, site_sym=False)
    umat = _umat(wann)
    _, grad, _ = var.omega_and_grad(umat)
    wann.mmn = wann.update_Mmn_by_Umat(wann.mmn0, umat)
    wann.calc_omega(wann.mmn)
    dw = wann.calc_dw()
    ug = np.matmul(_dag(umat), grad)
    assert np.allclose(dw, -(ug - _dag(ug))/2, atol=1e-12)


@pytest.mark.parametrize("material, use_irr, site_sym", [
    ("diamond", False, False),
    ("diamond", True, True),
    ("graphene", False, False),
    ("graphene", True, True),
])
def test_gradient_finite_difference(setup_wann, material, use_irr, site_sym):
    """Gradient of the parametrized objective against central finite differences."""
    wann = setup_wann(material, lsite_sym=site_sym)
    var = Variational(wann, use_irr=use_irr, site_sym=site_sym)
    rng = np.random.default_rng(0)
    h = 1e-6
    for p in [np.zeros(var.size), rng.standard_normal(var.size)*0.05]:
        _, grad = var.fun(p)
        for i in rng.choice(var.size, size=8, replace=False):
            e = np.zeros(var.size)
            e[i] = h
            num = (var.fun(p+e)[0] - var.fun(p-e)[0])/(2*h)
            assert num == pytest.approx(grad[i], abs=1e-6)


@pytest.mark.parametrize("material", ["diamond", "graphene"])
def test_omega_star_equals_full_bz_sum(setup_wann, material):
    """The sum over the stars of the irreducible k-points is the full-BZ spread."""
    wann = setup_wann(material, lsite_sym=True)
    var = Variational(wann)
    umat = _umat(wann)
    omega, _, gk = var.omega_and_grad(umat)
    star_sum = np.add.reduceat(gk[var.star_order], var.star_start)
    assert np.sum(star_sum)/wann.nk == pytest.approx(omega, rel=1e-12)
    omega_star, rows = var.star_table(umat)
    assert omega_star == pytest.approx(omega, rel=1e-12)
    assert len(rows) == wann.sym.nks and sum(r[1] for r in rows) == wann.nk


@pytest.mark.parametrize("material", ["diamond", "graphene"])
def test_expand_reproduces_symmetrize_expand(setup_wann, material):
    """The vectorized symmetry expansion agrees with Amn.symmetrize_expand."""
    wann = setup_wann(material, lsite_sym=True)
    var = Variational(wann)
    u_irr = _umat(wann)[wann.sym.iks2ik]
    assert np.allclose(var._expand(u_irr), wann.amn.symmetrize_expand(u_irr))


@pytest.mark.parametrize("material", ["diamond", "graphene"])
def test_site_symmetry_is_preserved(setup_wann, material):
    """Moving along the parameters keeps the gauge symmetry adapted."""
    wann = setup_wann(material, lsite_sym=True)
    var = Variational(wann)
    rng = np.random.default_rng(3)
    u_irr0 = np.matmul(var.V0, var.X0)
    res0 = np.max(np.abs(wann.amn._symmetrize_Gk_internal(u_irr0) - u_irr0))
    for scale in [0.1, 0.5]:
        p = rng.standard_normal(var.size)*scale
        u_full, cache = var._gauge_from_params(p)
        u_irr = np.matmul(cache["v"], cache["x"])
        res = np.max(np.abs(wann.amn._symmetrize_Gk_internal(u_irr) - u_irr))
        assert res < max(10*res0, 1e-8)
        assert np.allclose(np.matmul(_dag(u_full), u_full), np.eye(var.nw), atol=1e-8)


def test_frozen_bands_are_kept(setup_wann):
    """Prop. 3.1 of R4: the frozen bands stay inside the Wannier subspace (graphene:
    diamond has no disentanglement)."""
    wann = setup_wann("graphene", lsite_sym=True)
    assert wann.disentangle and np.any(wann.index_froz)
    var = Variational(wann)
    assert var.has_Y
    rng = np.random.default_rng(5)
    u_full, _ = var._gauge_from_params(rng.standard_normal(var.size)*0.3)
    for k in range(wann.nk):
        uf = u_full[k][wann.index_froz[k]]
        nf = uf.shape[0]
        if nf:
            assert np.allclose(np.matmul(uf, np.conj(uf).T), np.eye(nf), atol=1e-8)


@pytest.mark.parametrize("material", ["diamond", "graphene"])
@pytest.mark.parametrize("lsite_sym", [False, True])
def test_variational_spread_not_worse_than_two_step(run_wannier, material, lsite_sym):
    """The direct minimization does not end above the two-step result."""
    ref, _ = run_wannier(material, lsym=True, lsite_sym=lsite_sym, num_iter=200)
    var, workdir = run_wannier(material, lsym=True, lsite_sym=lsite_sym,
                               num_iter=200, variational=True)
    omega_ref = np.sum(ref.spreads)
    omega_var = np.sum(var.spreads)
    assert omega_var <= omega_ref + 1e-6
    assert np.all(var.spreads > 0)
    assert (workdir / var.file_hr_dat).exists()
    assert (workdir / var.file_tb_dat).exists()


def test_variational_diamond_reference(run_wannier):
    """Reference values of the variational run for diamond."""
    wann, _ = run_wannier("diamond", lsym=True, lsite_sym=True, num_iter=200,
                          variational=True)
    assert np.sum(wann.spreads) == pytest.approx(2.33178045, rel=1e-6)
    assert np.allclose(wann.spreads, wann.spreads[0], rtol=1e-6)
    expected_centers = np.array([
        [0.0, 0.0, 0.0],
        [-0.806995, 0.806995, 0.0],
        [0.0, 0.806995, 0.806995],
        [-0.806995, 0.0, 0.806995],
    ])
    assert np.allclose(wann.r, expected_centers, atol=1e-5)


def test_variational_without_symmetry(copy_inputs, tmp_path):
    """The variational run also works on plain (full-BZ) mmn/amn/eig files."""
    from symwannier import expand_wannier_inputs

    copy_inputs("diamond", tmp_path)
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        expand_wannier_inputs.main(["diamond"])
        ref = Wannierize(prefix="diamond", lsym=True)
        ref.win.num_iter = 200
        ref.run()
        wann = Wannierize(prefix="diamond", lsym=False, variational=True)
        assert wann.sym is None
        wann.win.num_iter = 200
        wann.run()
    finally:
        os.chdir(cwd)

    assert np.sum(wann.spreads) <= np.sum(ref.spreads) + 1e-8
    assert np.sum(wann.spreads) == pytest.approx(2.33178045, rel=1e-6)


def _prefer_time_reversed_ops(sym):
    """Return equiv_sym choosing a time-reversal operation for every k where possible."""
    sks = np.einsum("sab,kb->ksa", sym.s, sym.irr_kpoints)
    sks[:, sym.t_rev == 1, :] *= -1
    new = sym.equiv_sym.copy()
    for ik, k in enumerate(sym.full_kpoints):
        kdiff = sks[sym.equiv[ik]] - k
        match = np.all(np.isclose(kdiff, np.round(kdiff)), axis=1)
        cand = np.flatnonzero(match & (sym.t_rev == 1))
        if len(cand):
            new[ik] = cand[0]
    return new


@pytest.mark.parametrize("material", ["diamond", "graphene"])
def test_time_reversal_branch_of_expansion(setup_wann, material):
    """Exercise the complex-conjugation branch of _expand/_reduce.

    The default equiv_sym never selects a time-reversal operation, so it is
    replaced by one that does wherever possible; the expansion must still agree
    with Amn.symmetrize_expand and the gradient with finite differences.
    """
    wann = setup_wann(material, lsite_sym=True)
    wann.sym.equiv_sym = _prefer_time_reversed_ops(wann.sym)
    var = Variational(wann)
    assert np.sum(var.conj_k) > 0

    u_irr = np.matmul(var.V0, var.X0)
    assert np.allclose(var._expand(u_irr), wann.amn.symmetrize_expand(u_irr))

    rng = np.random.default_rng(7)
    h = 1e-6
    for p in [np.zeros(var.size), rng.standard_normal(var.size)*0.05]:
        _, grad = var.fun(p)
        for i in rng.choice(var.size, size=8, replace=False):
            e = np.zeros(var.size)
            e[i] = h
            num = (var.fun(p+e)[0] - var.fun(p-e)[0])/(2*h)
            assert num == pytest.approx(grad[i], abs=1e-6)


def test_mpi_is_refused(copy_inputs, tmp_path):
    """-V does not distribute the k-points: more than one rank stops at once."""
    class _FakeComm:
        def Get_rank(self):
            return 0

        def Get_size(self):
            return 2

    copy_inputs("diamond", tmp_path)
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        with pytest.raises(ValueError, match="does not support MPI"):
            Wannierize(prefix="diamond", lsym=True, variational=True, comm=_FakeComm())
    finally:
        os.chdir(cwd)


def test_cli_report_and_json(copy_inputs, tmp_path):
    """main(-S -V): the report, the star table, and prefix.json; --minimizer is refused."""
    from symwannier.wannierize import main
    copy_inputs("diamond", tmp_path)
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        with pytest.raises(SystemExit):
            main(["-S", "-V", "--minimizer", "cg", "diamond"])
        main(["-S", "-V", "diamond"])
    finally:
        os.chdir(cwd)
    out = tmp_path / "symwan_sa"
    log = (out / "diamond.log").read_text()
    data = json.loads((out / "diamond.json").read_text())
    assert "== Spread minimization (variational) ==" in log
    assert "WARNING: the variational minimization (-V) is experimental" in log
    assert log.count("Omega (star sum) =") == 2
    assert "converged after" in log
    par = data["parameters"]
    assert par["variational"] is True and par["minimizer"] == "variational"
    mini = data["minimization"]
    assert mini["status"] == "converged"
    assert [h["iteration"] for h in mini["history"]] == list(range(len(mini["history"])))
    assert mini["history"][-1]["omega"] == pytest.approx(data["spread"]["omega"], abs=1e-6)
    assert data["spread"]["omega"] == pytest.approx(2.33178045, rel=1e-6)


def test_default_json_says_not_variational(run_wannier):
    """Without -V, prefix.json records variational = false and the minimizer used."""
    wann, workdir = run_wannier("diamond", lsym=True, num_iter=5)
    with open(workdir / wann.file_json) as fp:
        par = json.load(fp)["parameters"]
    assert par["variational"] is False and par["minimizer"] == "cg"


def test_subspace_kept_symmetric_with_an_inconsistent_top_band(setup_wann):
    """Fe with SOC, outer window up to the last band: at one irreducible k-point the
    repmat of the top band has a wrong phase, so that the average over G_k is no
    projector there. The subspace is then frozen at that k-point, and a step keeps
    the site symmetry."""
    wann = setup_wann("Fe_atom_proj", lsite_sym=True)
    var = Variational(wann)
    assert var.has_Y
    frozen = ~np.any(var.parY.mask, axis=(1, 2))
    assert 0 < np.sum(frozen) < var.nkv
    rng = np.random.default_rng(3)
    a = var.parY.unpack(rng.standard_normal(var.parY.size))
    p1 = var._project_y(a)
    assert np.allclose(var._project_y(p1), p1, atol=1e-10)
    u_irr0 = np.matmul(var.V0, var.X0)
    res0 = np.max(np.abs(wann.amn._symmetrize_Gk_internal(u_irr0) - u_irr0))
    _, cache = var._gauge_from_params(rng.standard_normal(var.size)*0.1)
    u_irr = np.matmul(cache["v"], cache["x"])
    res = np.max(np.abs(wann.amn._symmetrize_Gk_internal(u_irr) - u_irr))
    assert res < max(10*res0, 1e-8)


def test_a_run_without_a_step_is_not_converged(setup_wann, monkeypatch):
    """An L-BFGS-B run that makes no step (failed line search) is "stalled"."""
    import scipy.optimize
    wann = setup_wann("diamond")
    var = Variational(wann)

    def no_step(fun, x0, **kwargs):
        omega, _ = fun(x0)
        return scipy.optimize.OptimizeResult(x=x0, fun=omega, nit=0, success=False,
                                             message="ABNORMAL_TERMINATION_IN_LNSRCH")
    monkeypatch.setattr(scipy.optimize, "minimize", no_step)
    assert var.run(10) == ("stalled", 0)
