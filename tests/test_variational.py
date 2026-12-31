"""The variational minimization of the spread (-V, variational.py): gradients, the
symmetry expansion and constraints, the frozen window, whole runs against the
two-step minimization, and the report."""
import json
import os
import re

import numpy as np
import pytest

from symwannier.mmn import irr_link
from symwannier.wannierize import Wannierize
from symwannier.variational import (
    AntiHermParam,
    StiefelVariational,
    Variational,
    _dag,
    _sandwich,
    _sparse_cols,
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
    # the overlaps follow the operations of the immn file: expand them first
    wann.mmn0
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
        main(["-S", "-V", "--log-level", "DEBUG", "-o", "debug", "diamond"])
    finally:
        os.chdir(cwd)
    out = tmp_path / "symwan_sa"
    log = (out / "diamond.log").read_text()
    data = json.loads((out / "diamond.json").read_text())
    assert "== Spread minimization (variational) ==" in log
    assert "WARNING: the variational minimization (-V) is experimental" in log
    assert "star sum" not in log        # a check, with DEBUG only
    assert (tmp_path / "debug" / "diamond.log").read_text().count("Omega (star sum) =") == 2
    assert "\n\n\n" not in log         # one blank line between the parts
    assert "converged after" in log
    par = data["parameters"]
    assert par["variational"] is True and par["minimizer"] == "variational"
    assert par["variational_ibz"] is True
    assert re.search("spread evaluated on +the irreducible k-points", log)
    assert "Omega, irreducible k-points - full mesh = " in log
    mini = data["minimization"]
    assert mini["status"] == "converged"
    assert [h["iteration"] for h in mini["history"]] == list(range(len(mini["history"])))
    assert mini["history"][-1]["omega"] == pytest.approx(data["spread"]["omega"], abs=1e-6)
    assert data["spread"]["omega"] == pytest.approx(2.33178045, rel=1e-6)


@pytest.mark.parametrize("args, full_mesh, num_iter", [
    (["-s"], False, None), (["-S"], True, None), (["-S"], False, 0),
    (["-s", "--variational-method", "stiefel"], False, 0)])
def test_report_of_the_other_paths(copy_inputs, tmp_path, monkeypatch, args, full_mesh, num_iter):
    """The setup is printed without the irreducible k-points, when they are given up, and
    without iterations."""
    from symwannier.wannierize import main
    copy_inputs("diamond", tmp_path)
    if full_mesh:
        monkeypatch.setattr(Variational, "ibz_thr", -1.0)
    if num_iter is not None:
        text = re.sub(r"(?m)^\s*num_iter.*$", "", (tmp_path / "diamond.win").read_text())
        (tmp_path / "diamond.win").write_text(text + "\nnum_iter = {}\n".format(num_iter))
    main(args + ["-V", "-o", str(tmp_path / "out"), str(tmp_path / "diamond")])
    log = (tmp_path / "out" / "diamond.log").read_text()
    where = "the irreducible k-points" if args == ["-S"] and not full_mesh else "the full k-mesh"
    assert re.search("spread evaluated on +" + where, log)
    assert ("Omega, irreducible k-points" in log) == (where != "the full k-mesh")
    assert "\n\n\n" not in log


def test_default_json_says_not_variational(run_wannier):
    """Without -V, prefix.json records variational = false and the minimizer used."""
    wann, workdir = run_wannier("diamond", lsym=True, num_iter=5)
    with open(workdir / wann.file_json) as fp:
        par = json.load(fp)["parameters"]
    assert par["variational"] is False and par["minimizer"] == "cg"
    assert par["variational_method"] is None
    assert par["variational_ibz"] is None
    assert par["disentanglement_ibz"] is None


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


def _scripted_runs(monkeypatch, var, runs, gnorm=0.0):
    """L-BFGS-B replaced by runs that visit the given Omega, one per iteration;
    each run is (omegas, success); the gradient has the norm gnorm. Returns the
    number of runs started."""
    import scipy.optimize
    state = {"omega": None, "runs": 0}

    def fun(p):
        g = np.zeros_like(p)
        g[0] = gnorm
        var._last = (p.tobytes(), None, state["omega"], gnorm, None)
        return state["omega"], g
    monkeypatch.setattr(var, "fun", fun)
    monkeypatch.setattr(var, "_anchor", lambda p: None)
    state["omega"] = runs[0][0][0] + 1.0       # the starting point
    it = iter(runs)

    def minimize(f, x0, callback=None, **kwargs):
        omegas, success = next(it)
        state["runs"] += 1
        x = x0.copy()
        for n, omega in enumerate(omegas):
            x[0] += 1e-3
            state["omega"] = omega
            callback(x.copy())
        return scipy.optimize.OptimizeResult(x=x, fun=state["omega"], nit=len(omegas),
                                             success=success, message="scripted")
    monkeypatch.setattr(scipy.optimize, "minimize", minimize)
    return state


def test_the_minimization_stops_when_omega_stops_decreasing(setup_wann, monkeypatch):
    """Fe with SOC stopped 2e-6 Ang^2 too early: an L-BFGS-B run ended by one
    iteration that lowered Omega little, and the next, short run changed Omega by
    less than omega_thr. Now the decrease over the last conv_window iterations
    decides, across runs."""
    var = Variational(setup_wann("diamond"))
    thr, w = var.omega_thr, var.conv_window
    steady = list(10 - 1e-7*np.arange(30))                  # 1e-7 per iteration
    run1 = steady + [steady[-1] - 1e-10]                     # one weak iteration ends it
    run2 = [run1[-1] - 1e-9*(i+1) for i in range(3)]          # a short run: 3e-9 in all
    more = [run2[-1] - 1e-7*(i+1) for i in range(20)]         # Omega goes on decreasing
    flat = [more[-1] - 1e-10*(i+1) for i in range(30)]        # until it stops
    state = _scripted_runs(monkeypatch, var, [(run1, False), (run2, False), (more + flat, False)])
    status, niter = var.run(1000)
    assert status == "converged" and state["runs"] == 3
    # the first window of conv_window flat iterations with a decrease below omega_thr
    assert niter == len(run1) + len(run2) + len(more) + w
    assert var.stop_reason == "the change of Omega < {:.1e} Ang^2 over {} iterations".format(thr, w)


def test_a_run_ended_by_ftol_needs_a_next_run_without_a_step(setup_wann, monkeypatch):
    """L-BFGS-B's own test (the last relative decrease below ftol) does not by
    itself mean converged: Omega may go on decreasing from there. A next run that
    makes no step does (as in diamond, at rounding level within conv_window
    iterations)."""
    for gnorm, expected in [(0.0, "converged"), (1e-6, "stalled")]:
        var = Variational(setup_wann("diamond"))
        state = _scripted_runs(monkeypatch, var, [([5.0, 4.0, 3.0], True), ([], False)],
                               gnorm=gnorm)
        assert var.run(1000) == (expected, 3) and state["runs"] == 2
        assert var.stall_gnorm == pytest.approx(gnorm)
        if expected == "converged":
            assert var.stop_reason.startswith("L-BFGS-B: Omega changed by rounding only")
    var = Variational(setup_wann("diamond"))
    more = [3.0 - 0.1*(i+1) for i in range(5)]
    state = _scripted_runs(monkeypatch, var, [([5.0, 4.0, 3.0], True), (more, False), ([], False)])
    assert var.run(1000) == ("stalled", 8) and state["runs"] == 3


# the spread and its gradient from the irreducible k-points (R5_Sec.S6.3-S6.4)

IBZ_MATERIALS = ["diamond", "graphene", "GaAs", "Fe_atom_proj"]


@pytest.mark.parametrize("material", IBZ_MATERIALS)
def test_ibz_spread_equals_full_mesh(setup_wann, material):
    """For a symmetry-adapted gauge the spread, its parts and the parameter gradient
    from the irreducible k-points equal those on the full k-mesh (GaAs and Fe have
    antiunitary images; Fe has spinors and a frozen window)."""
    wann = setup_wann(material, lsite_sym=True)
    var = Variational(wann)
    assert var.ibz and var.ibz_diff < Variational.ibz_thr
    full = Variational(wann, ibz=False)
    rng = np.random.default_rng(11)
    for scale in [0.0, 0.05]:
        p = rng.standard_normal(var.size)*scale
        omega, grad = var.fun(p)
        omega_f, grad_f = full.fun(p)
        assert omega == pytest.approx(omega_f, abs=1e-8)
        # the full-mesh gradient relies on the +-b pairing of the expanded overlaps,
        # which GaAs and Fe satisfy to ~1e-7 only (see the finite-difference test)
        assert np.max(np.abs(grad - grad_f)) < 1e-6 * max(1.0, np.max(np.abs(grad_f)))
        u_irr, _ = var._irr_gauge_from_params(p)
        _, _, parts = var.omega_and_grad_irr(u_irr)
        mmn = wann.update_Mmn_by_Umat(wann.mmn0, var._expand(u_irr))
        assert wann.calc_omega(mmn) == pytest.approx(omega, abs=1e-8)
        assert np.allclose(parts, wann.calc_omega_detail(mmn), atol=1e-8)


@pytest.mark.parametrize("material", ["diamond", "graphene", "GaAs"])
def test_ibz_gradient_finite_difference(setup_wann, material):
    """The gradient from the irreducible k-points against finite differences."""
    wann = setup_wann(material, lsite_sym=True)
    var = Variational(wann, ibz=True)
    rng = np.random.default_rng(2)
    # rounding dominates the central difference below h ~ 1e-5 (GaAs)
    h = 1e-4
    for p in [np.zeros(var.size), rng.standard_normal(var.size)*0.05]:
        _, grad = var.fun(p)
        for _ in range(6):
            d = rng.standard_normal(var.size)
            d /= np.linalg.norm(d)
            num = (var.fun(p + h*d)[0] - var.fun(p - h*d)[0])/(2*h)
            assert num == pytest.approx(grad @ d, abs=1e-9)


def test_ibz_falls_back_for_a_non_symmetric_start(setup_wann, caplog):
    """Ni: a multiplet cut by num_bands leaves the starting gauge not symmetry
    adapted, so the irreducible k-points do not give the full-mesh spread and the
    spread is evaluated on the full k-mesh."""
    wann = setup_wann("Ni_atom_proj", lsite_sym=True)
    with caplog.at_level("WARNING"):
        var = Variational(wann)
    assert not var.ibz and var.ibz_diff > Variational.ibz_thr
    assert "evaluated on the full k-mesh" in caplog.text
    with pytest.raises(ValueError):
        Variational(wann, ibz=True, site_sym=False, use_irr=True)


def test_ibz_and_full_mesh_runs_agree(setup_wann):
    """Graphene -S -V (subspace and gauge): the same minimum either way. How the
    minimization stops depends on the SciPy version: with SciPy 1.15 L-BFGS-B makes
    no further step once Omega is at rounding, with a gradient of 3e-8 ("stalled");
    the stopping rule itself is tested with scripted runs above."""
    omegas = []
    for ibz in [True, False]:
        wann = setup_wann("graphene", lsite_sym=True)
        var = Variational(wann, ibz=ibz)
        status, _ = var.run(200)
        assert status in ("converged", "stalled")
        omegas.append(var.finalize())
    assert omegas[0] == pytest.approx(omegas[1], abs=1e-7)


def test_ibz_points_at_the_branch_cut_use_the_full_mesh(setup_wann):
    """Fe: symmetry puts some M_nn on the branch cut of Im ln, where the rebuilt and
    the full-mesh M_nn (equal to ~1e-8) can take different branches (Omega 2e-3
    apart); such points are evaluated on the full k-mesh."""
    wann = setup_wann("Fe_atom_proj", lsite_sym=True)
    var = Variational(wann)
    full = Variational(wann, ibz=False)
    assert var.ibz
    p = np.random.default_rng(3).standard_normal(var.size)*0.2
    omega, grad = var.fun(p)
    assert var.near_cut and var.n_near_cut == 1
    omega_f, grad_f = full.fun(p)
    assert omega == omega_f and np.array_equal(grad, grad_f)


def test_ibz_spreads_printed_during_the_minimization(run_wannier, monkeypatch):
    """With num_print_cycles the centres and spreads printed at an iteration are
    those of that iteration, also when the spread comes from the irreducible k."""
    seen = []
    orig = Wannierize.show_spreads

    def show(self):
        if self._history:
            seen.append((float(np.sum(self.spreads.real)), self._history[-1][1]))
        return orig(self)
    monkeypatch.setattr(Wannierize, "show_spreads", show)
    wann, _ = run_wannier("diamond", lsite_sym=True, variational=True, num_iter=3,
                          win_extra="num_print_cycles = 1")
    assert wann.variational_ibz
    printed = [s for s in seen[:-1]]
    assert len(printed) >= 2
    for spread_sum, omega in printed:
        assert spread_sum == pytest.approx(omega, abs=1e-10)


# -S -V without the overlaps of the full mesh in memory: the disentanglement from
# the irreducible k-points, and the full-mesh overlaps built a block at a time

def _run_dis(run_wannier, monkeypatch, material, irr):
    """-S -V run; irr = False disentangles on the full k-mesh, as before."""
    if not irr:
        # the choice of the subspace (symmetric_dis.py) is the same
        monkeypatch.setattr(Wannierize, "_setup_dis_irr", lambda self: self._setup_dis_symmetry())
    wann, workdir = run_wannier(material, lsite_sym=True, variational=True)
    monkeypatch.undo()
    return wann, workdir


@pytest.mark.parametrize("material", ["graphene", "Sn", "Fe_atom_proj"])
def test_disentanglement_from_the_irreducible_kpoints(run_wannier, monkeypatch, material):
    """Omega_I and the final spread as on the full k-mesh, and the overlaps of the
    full mesh are never held. Sn has a multiplet cut by num_bands in the outer
    window, which leaves Omega_I 3e-9 from that on the full mesh; Fe has
    time-reversed images and a frozen window that varies over the k-points."""
    full, _ = _run_dis(run_wannier, monkeypatch, material, irr=False)
    irr, workdir = _run_dis(run_wannier, monkeypatch, material, irr=True)
    assert full.disentanglement_ibz is None and irr.disentanglement_ibz is True
    assert irr._mmn0 is None
    assert irr.dis_irr_diff < Wannierize.dis_irr_thr
    assert irr._dis_history[-1][1] == pytest.approx(full._dis_history[-1][1], abs=1e-8)
    assert np.sum(irr.spreads.real) == pytest.approx(np.sum(full.spreads.real), abs=1e-7)
    with open(workdir / irr.file_json) as fp:
        assert json.load(fp)["parameters"]["disentanglement_ibz"] is True


def test_disentanglement_repeated_on_the_full_mesh(run_wannier, monkeypatch, caplog):
    """Ni: a multiplet cut by num_bands puts Omega_I from the irreducible k-points
    6e-5 away from that on the full mesh; the disentanglement is then repeated on
    the full k-mesh and gives the result of the full mesh. Without the constraint of
    symmetric_dis.py, which makes the two agree."""
    symmetric, _ = _run_dis(run_wannier, monkeypatch, "Ni_atom_proj", irr=True)
    assert symmetric.disentanglement_ibz is True and symmetric.dis_irr_diff < 1e-10
    monkeypatch.setattr(Wannierize, "symmetric_dis", False)
    full, _ = _run_dis(run_wannier, monkeypatch, "Ni_atom_proj", irr=False)
    monkeypatch.setattr(Wannierize, "symmetric_dis", False)     # _run_dis undoes it
    with caplog.at_level("WARNING"):
        irr, _ = _run_dis(run_wannier, monkeypatch, "Ni_atom_proj", irr=True)
    assert irr.disentanglement_ibz is False and irr.dis_irr_diff > Wannierize.dis_irr_thr
    assert "the disentanglement is repeated on the full k-mesh" in caplog.text
    assert irr._dis_history == full._dis_history
    assert np.sum(irr.spreads.real) == pytest.approx(np.sum(full.spreads.real), abs=1e-12)


@pytest.mark.parametrize("material", ["graphene", "Ni_atom_proj"])
def test_mmn_expand_on_demand(test_data_dir, tmp_path, copy_inputs, material):
    """Mmn(expand=False).expand gives the overlaps of Mmn() and check_bands the
    same bands (Ni: multiplets cut by num_bands)."""
    from symwannier.eig import Eig
    from symwannier.mmn import Mmn
    from symwannier.nnkp import Nnkp
    from symwannier.sym import Sym
    copy_inputs(material, tmp_path)
    prefix = str(tmp_path / material)
    nnkp = Nnkp(prefix + ".nnkp")
    sym = Sym(file_sym=prefix + ".isym", nnkp=nnkp)
    eig = Eig(prefix + ".ieig", sym=sym).eig
    full = Mmn(prefix + ".immn", nnkp=nnkp, sym=sym)
    lazy = Mmn(prefix + ".immn", nnkp=nnkp, sym=sym, expand=False)
    assert lazy.mmn is None and full.mmn_irr is None
    assert np.array_equal(lazy.kb2k, full.kb2k)
    assert np.array_equal(lazy.expand(range(nnkp.nk)), full.mmn)
    assert np.array_equal(lazy.expand([3, 1], [2]), full.mmn[[3, 1]][:, [2]])
    n_full, e_full = full.check_bands(eig=eig)
    n_lazy, e_lazy = lazy.check_bands(eig=eig)
    assert np.array_equal(n_full, n_lazy) and e_full == e_lazy
    with pytest.raises(RuntimeError):
        full.expand([0])
    lazy.write_mmn(str(tmp_path / "lazy.mmn"))
    full.write_mmn(str(tmp_path / "full.mmn"))
    assert (tmp_path / "lazy.mmn").read_text() == (tmp_path / "full.mmn").read_text()


def test_blocks_of_the_full_mesh(setup_wann, monkeypatch):
    """Without mmn0, the full-mesh spread, gradient and overlaps built a block of
    k-points at a time equal those from mmn0."""
    monkeypatch.setattr(Wannierize, "mmn0_block", 5)
    wann = setup_wann("graphene", lsite_sym=True)
    var = Variational(wann, ibz=False)
    p = np.random.default_rng(5).standard_normal(var.size)*0.1
    u = var._expand(var._irr_gauge_from_params(p)[0])
    mmn0 = wann.mmn0
    omega, grad, gk = var.omega_and_grad(u)
    mmn = wann.rotate_mmn0(u)
    wann.mmn0 = None
    assert len(wann.mmn0_blocks()) > 1
    omega_b, grad_b, gk_b = var.omega_and_grad(u)
    assert omega_b == pytest.approx(omega, abs=1e-12)
    assert np.allclose(grad_b, grad, atol=1e-12) and np.allclose(gk_b, gk, atol=1e-12)
    assert np.allclose(wann.rotate_mmn0(u), mmn, atol=1e-13)
    assert wann._mmn0 is None
    assert np.array_equal(wann.mmn0, mmn0)


def test_blocks_by_bytes(setup_wann, monkeypatch):
    """The blocks of the full mesh hold at most mmn0_block_bytes of overlaps (at
    least one k-point each)."""
    wann = setup_wann("graphene", lsite_sym=True)
    wann.mmn0 = None
    per_k = wann.nb * wann.num_bands**2 * 16
    for limit, n in [(3*per_k, 3), (3*per_k - 1, 2), (1, 1), (10**12, Wannierize.mmn0_block)]:
        monkeypatch.setattr(Wannierize, "mmn0_block_bytes", limit)
        blocks = wann.mmn0_blocks()
        assert [b.stop - b.start for b in blocks[:-1]] == [n] * (len(blocks) - 1)
        assert blocks[0].start == 0 and blocks[-1].stop == wann.nk
        assert all(b.stop == c.start for b, c in zip(blocks, blocks[1:]))


@pytest.mark.parametrize("material", ["graphene", "Fe_atom_proj"])
def test_one_copy_of_the_irreducible_overlaps(run_wannier, monkeypatch, material):
    """-S -V: the disentanglement and the minimization use the overlaps read, not
    copies; they equal the expanded ones to rounding (the representation matrix
    of the identity); the iterations of the disentanglement free M0 U_opt."""
    created = []
    orig = Variational.__init__

    def init(self, *args, **kwargs):
        orig(self, *args, **kwargs)
        created.append(self)
    monkeypatch.setattr(Variational, "__init__", init)
    wann, _ = run_wannier(material, lsite_sym=True, variational=True)
    monkeypatch.undo()
    reader = wann._mmn_reader
    assert wann._mmn0 is None and wann.mmn0U is None
    assert created[0].irr_mmn0 is reader.mmn_irr and wann._mmn0_irr is reader.mmn_irr
    assert reader.irr_overlaps() is reader.mmn_irr
    assert np.allclose(reader.expand(wann.sym.iks2ik), reader.mmn_irr, rtol=0, atol=1e-13)


@pytest.mark.parametrize("variational", [False, True])
def test_omega_i_after_the_run(run_wannier, variational):
    """calc_womegaI after run(), which frees M0 U_opt: Omega_I of the subspace,
    that of the last iteration of the disentanglement without -V."""
    wann, _ = run_wannier("graphene", lsite_sym=True, variational=variational)
    assert wann.mmn0U is None
    omega_i = wann.calc_womegaI()
    if not variational:
        assert omega_i == pytest.approx(wann._dis_history[-1][1], abs=1e-12)
    m = wann.rotate_mmn0(wann.Umat_opt)
    full = wann.num_wann * np.sum(wann.wb) - np.einsum(
        "b,kbmn,kbmn->", wann.wb, m, np.conj(m)).real/wann.nk
    assert omega_i == pytest.approx(full, abs=1e-8)


def test_irreducible_overlaps_expanded_if_not_their_own(test_data_dir, tmp_path, copy_inputs,
                                                         monkeypatch):
    """Mmn.irr_overlaps expands when a link of an irreducible k-point is not built
    from itself by the identity (here: a phase)."""
    from symwannier import mmn as mmn_module
    from symwannier.nnkp import Nnkp
    from symwannier.sym import Sym
    copy_inputs("graphene", tmp_path)
    prefix = str(tmp_path / "graphene")
    nnkp = Nnkp(prefix + ".nnkp")
    sym = Sym(file_sym=prefix + ".isym", nnkp=nnkp)
    lazy = mmn_module.Mmn(prefix + ".immn", nnkp=nnkp, sym=sym, expand=False)
    assert lazy.irr_overlaps() is lazy.mmn_irr
    orig = mmn_module.irr_link

    def link(sym_, nnkp_, bvec_equiv, ikf, ibf):
        lk = orig(sym_, nnkp_, bvec_equiv, ikf, ibf)
        if ikf == sym_.iks2ik[-1] and ibf == 1:
            lk["phase"] = -lk["phase"]
        return lk
    monkeypatch.setattr(mmn_module, "irr_link", link)
    m = lazy.irr_overlaps()
    assert m is not lazy.mmn_irr
    assert np.array_equal(m, lazy.expand(sym.iks2ik))
    assert np.allclose(m[-1, 1], -lazy.mmn_irr[-1, 1], atol=1e-13)
    monkeypatch.undo()
    # a representation matrix of the identity that is not the unit matrix
    sym.repmat[sym.equiv[lazy.kb2k[sym.iks2ik[0], 0]], 0, 0, 0] *= -1
    m = lazy.irr_overlaps()
    assert m is not lazy.mmn_irr and np.array_equal(m, lazy.expand(sym.iks2ik))
    with pytest.raises(RuntimeError):
        mmn_module.Mmn(prefix + ".immn", nnkp=nnkp, sym=sym).irr_overlaps()


# the symmetry matrices by their nonzero entries (block monomial)

def test_sparse_products_equal_the_dense_ones():
    """_sparse_cols and _sandwich: sum_h w_h D_h C_h[A] D_h^dagger as with dense
    matrices, for D_h with one to three nonzero entries per row and conjugations."""
    rng = np.random.default_rng(4)
    nk, nh, n = 3, 4, 7
    d = np.zeros([nk, nh, n, n], dtype=complex)
    for k in range(nk):
        for h in range(nh):
            d[k, h, np.arange(n), rng.permutation(n)] = np.exp(1j*rng.uniform(0, 6, n))
    d[0, 1, 2, :3] = rng.standard_normal(3)       # rows with 3 and 2 entries
    d[2, 3, 5, [0, 6]] = 1e-9, 0.5
    d[1, 0, :3, 4] = rng.standard_normal(3)       # a column with 3 entries
    idx, val, cnt = _sparse_cols(d)
    assert np.array_equal(cnt, np.sum(d != 0, axis=-2))
    assert idx.shape == (nk, nh, np.max(cnt), n) and np.max(cnt) >= 3
    assert np.max(np.sum(d != 0, axis=-1)) >= 3
    rebuilt = np.zeros_like(d)
    np.put_along_axis(rebuilt, idx, val, axis=-2)
    assert np.array_equal(rebuilt, d)

    a = rng.standard_normal([nk, n, n]) + 1j*rng.standard_normal([nk, n, n])
    conj = rng.random([nk, nh]) < 0.5
    wght = rng.random([nk, nh])
    ac = np.repeat(a[:, None], nh, axis=1)
    ac[conj] = np.conj(ac[conj])
    dense = np.einsum("kh,khmn->kmn", wght, d @ ac @ _dag(d))
    sparse = _sandwich(a, _sparse_cols(d.swapaxes(-1, -2)), conj, wght)
    assert np.allclose(sparse, dense, rtol=0, atol=1e-13)


# Riemannian L-BFGS on the Stiefel manifold (experimental)

@pytest.mark.parametrize("material, lsite_sym", [("diamond", False), ("graphene", False),
                                                 ("GaAs", False), ("graphene", True),
                                                 ("GaAs", True), ("Sb", True),
                                                 ("Fe_atom_proj", True)])
def test_stiefel_gradient_and_retraction(setup_wann, material, lsite_sym):
    """The Riemannian gradient against finite differences along the retraction; the
    retraction stays on the manifold (X unitary, V orthonormal with the frozen bands)
    and, with -S, symmetry adapted. (Not Sn: its outer window holds bands of a
    multiplet cut by num_bands at Gamma, where the expanded M(k,b) is not
    M(k+b,-b)^dagger, so that no gradient formula applies there; test_mmn_symmetry.py.)
    Fe_atom_proj has the subspace frozen at one irreducible k-point (the top band of
    the window)."""
    var = StiefelVariational(setup_wann(material, lsite_sym=lsite_sym))
    if material == "graphene":
        # k-points with all Wannier functions frozen, and with free ones
        assert np.any(var.nfroz == var.nw) and np.any(var.nfroz < var.nw)
    var.nfev = 0
    v, x = var.V0, var.X0
    omega, g, _, _ = var._fg(v, x)
    rng = np.random.default_rng(4)
    # rounding dominates the central difference below h ~ 1e-5
    h = 1e-4
    for _ in range(3):
        t = rng.standard_normal(v.shape) + 1j*rng.standard_normal(v.shape)
        xi = var._proj(v, x, t)
        xi /= np.sqrt(var._inner(xi, xi))
        # a projector (to the accuracy of the representation matrices, ~1e-10)
        assert np.allclose(var._proj(v, x, xi), xi, atol=1e-8)
        fp = var._fg(*var._retract(v, x, h*xi))[0]
        fm = var._fg(*var._retract(v, x, -h*xi))[0]
        # the expanded M(k,b) is M(k+b,-b)^dagger to ~1e-7 only, which the gradient
        # formula on the full mesh assumes (1e-8 off for GaAs; the Cayley gradient
        # is off as much)
        assert (fp - fm)/(2*h) == pytest.approx(var._inner(g, xi), abs=1e-7 if not var.ibz else 1e-9)
        vn, xn = var._retract(v, x, 0.3*xi)
        assert np.allclose(np.matmul(_dag(xn), xn), np.eye(var.nw), atol=1e-12)
        assert np.allclose(np.matmul(_dag(vn), vn), np.eye(var.nw), atol=1e-12)
        assert np.allclose(vn[var.V0 == 1], 1, atol=1e-12)   # the frozen columns
        if lsite_sym:
            # no more than the starting gauge breaks it (Sb: 1e-3, a multiplet cut by
            # num_bands)
            sym_res = lambda u: np.max(np.abs(var.w.amn._symmetrize_Gk_internal(u) - u))
            res0 = sym_res(np.matmul(v, x))
            assert sym_res(np.matmul(vn, xn)) < max(10*res0, 1e-8)


@pytest.mark.parametrize("material, lsite_sym", [("graphene", False), ("Sn", False),
                                                 ("GaAs", False), ("graphene", True),
                                                 ("GaAs", True), ("Sb", True)])
def test_stiefel_and_cayley_runs_agree(setup_wann, material, lsite_sym):
    """Riemannian L-BFGS on the Stiefel manifold and L-BFGS-B on the Cayley
    parameters reach the same spread; the gauge keeps the frozen bands."""
    omegas = []
    for cls in [StiefelVariational, Variational]:
        wann = setup_wann(material, lsite_sym=lsite_sym)
        var = cls(wann)
        status, _ = var.run(500)
        assert status in ("converged", "stalled")
        omegas.append(var.finalize())
        if cls is StiefelVariational and wann.disentangle:
            umat = np.matmul(wann.Umat_opt, wann.Umat)
            for k in range(wann.nk):
                froz = wann.index_froz[k]
                proj = np.matmul(umat[k], _dag(umat[k]))[froz][:, froz]
                assert np.allclose(proj, np.eye(np.sum(froz)), atol=1e-10)
    assert omegas[0] == pytest.approx(omegas[1], abs=1e-7)


def test_cli_stiefel(copy_inputs, tmp_path):
    """main(-S -V --variational-method stiefel): the report and prefix.json;
    --variational-method needs -V."""
    from symwannier.wannierize import main
    copy_inputs("graphene", tmp_path)
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        with pytest.raises(SystemExit):
            main(["-S", "--variational-method", "stiefel", "graphene"])
        main(["-S", "-V", "--variational-method", "stiefel", "graphene"])
    finally:
        os.chdir(cwd)
    out = tmp_path / "symwan_sa"
    log = (out / "graphene.log").read_text()
    data = json.loads((out / "graphene.json").read_text())
    assert "Riemannian L-BFGS on the Stiefel manifold" in " ".join(log.split())
    par = data["parameters"]
    assert par["variational"] is True and par["variational_method"] == "stiefel"
    assert par["variational_ibz"] is True
    assert data["minimization"]["status"] in ("converged", "stalled")
    assert data["spread"]["omega"] == pytest.approx(3.6560409501, abs=1e-7)


def test_variational_method_is_checked():
    with pytest.raises(ValueError, match="variational_method"):
        Wannierize(prefix="none", variational=True, variational_method="qr")


@pytest.mark.parametrize("material", ["diamond", "graphene"])
def test_stiefel_spread_not_worse_than_two_step(run_wannier, material):
    """The Stiefel minimization (-S -V) does not end above the two-step result."""
    ref, _ = run_wannier(material, lsym=True, lsite_sym=True, num_iter=200)
    var, _ = run_wannier(material, lsym=True, lsite_sym=True, num_iter=200,
                         variational=True, variational_method="stiefel")
    assert np.sum(var.spreads) <= np.sum(ref.spreads) + 1e-6


def test_stiefel_window_needs_omega_flat(setup_wann, monkeypatch):
    """The Armijo condition allows a rise of Omega within rounding (round_tol
    |Omega|); rises that add up to more than omega_thr over the window are not
    convergence."""
    var = StiefelVariational(setup_wann("diamond"))
    omega0, rise = 1e4, 0.9e-8           # each rise within 1e-12 * 1e4
    assert rise < var.round_tol*omega0 and var.conv_window*rise > var.omega_thr
    calls = [0]

    def fg(v, x):
        calls[0] += 1
        return omega0 + rise*(calls[0] - 1), np.zeros_like(np.matmul(v, x)), np.matmul(v, x), None
    monkeypatch.setattr(var, "_fg", fg)
    var.nfev = 0
    assert var.run(30) == ("not converged", 30)


def test_stiefel_without_symmetry(copy_inputs, tmp_path):
    """The Stiefel minimization on plain (full-BZ) mmn/amn/eig files."""
    from symwannier import expand_wannier_inputs

    copy_inputs("graphene", tmp_path)
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        expand_wannier_inputs.main(["graphene"])
        wann = Wannierize(prefix="graphene", lsym=False, variational=True,
                          variational_method="stiefel")
        assert wann.sym is None
        wann.win.num_iter = 500
        wann.run()
    finally:
        os.chdir(cwd)
    assert np.sum(wann.spreads) == pytest.approx(3.6560409501, abs=1e-6)


@pytest.mark.parametrize("material", ["graphene", "Fe_atom_proj"])
def test_stiefel_sparse_z_projection(setup_wann, material):
    """_project_z by the nonzero entries equals the dense mean_h D_h C_h[Z] S_h."""
    var = StiefelVariational(setup_wann(material, lsite_sym=True))
    assert var.has_Y and var.gk_drows is not None
    smat, dmat = var.gk_dense()
    rng = np.random.default_rng(6)
    z = rng.standard_normal((var.nkv, var.nnmax, var.nw)) + 1j*rng.standard_normal((var.nkv, var.nnmax, var.nw))
    zc = z[:, None].repeat(dmat.shape[1], axis=1)
    zc[var.gk_conj] = np.conj(zc[var.gk_conj])
    dense = np.einsum("kh,khij,khjn,khnm->kim", var.gk_wght, dmat, zc, smat)
    assert np.allclose(var._project_z(z), dense, atol=1e-12)


@pytest.mark.parametrize("material", ["graphene", "Fe_atom_proj"])
def test_little_group_matrices_by_nonzero_entries(setup_wann, material):
    """S_h and D_h kept by their nonzero entries give back the matrices from the
    rotations of the projections and the representation matrices of the bands."""
    wann = setup_wann(material, lsite_sym=True)
    var = Variational(wann)
    smat, dmat = var.gk_dense()
    sym = wann.sym
    Rmat, Rshift, _ = wann.amn.projection_sym_mat()
    for iks in range(var.nkv):
        k = sym.irr_kpoints[iks]
        for ih, isym in enumerate(sym.little_group(iks)):
            t = Rmat[isym] * np.exp(-2j*np.pi*np.einsum("a,na->n", k, Rshift[isym]))[None, :]
            assert np.allclose(smat[iks, ih], np.conj(t) if sym.t_rev[isym] == 1 else t, atol=1e-14)
            if dmat is not None:
                rows = var.yrows[iks, var.yrmask[iks]]
                d = sym.repmat[iks, isym][np.ix_(rows, rows)]
                assert np.allclose(dmat[iks, ih, :len(rows), :len(rows)], d, atol=1e-14)


@pytest.mark.parametrize("material", ["graphene", "Sn", "Fe_atom_proj"])
def test_expansion_matrices_by_nonzero_entries(setup_wann, material):
    """T and W of the expansion, kept by their nonzero entries, equal the matrices
    formed densely (Fe_atom_proj: with antiunitary operations)."""
    wann = setup_wann(material, lsite_sym=True)
    var = Variational(wann)
    sym, nw, nb = wann.sym, var.nw, wann.nnkp.nb
    Rmat, Rshift, _ = wann.amn.projection_sym_mat()

    def rot(isym, iks):
        phase = np.einsum("a,na->n", sym.irr_kpoints[iks], Rshift[isym])
        return Rmat[isym] * np.exp(-2j*np.pi*phase)[None, :]

    t = np.array([rot(sym.equiv_sym[k], sym.equiv[k]) for k in range(var.nk)])
    assert np.allclose(var._tmat_at(np.arange(var.nk)), t, atol=1e-14)

    bvec_equiv = sym.kpoint_equiv_info(wann.nnkp.bvec_crys)
    idx, val = var.wcols
    n_anti = 0
    for ikf in range(var.nk):
        for ibf in range(nb):
            lk = irr_link(sym, wann.nnkp, bvec_equiv, ikf, ibf)
            x = np.linalg.inv(rot(lk["isym"], sym.equiv[lk["ikbi"]])) @ t[lk["ikbf"]]
            x = np.linalg.inv(t[lk["ikbi"]]) @ (np.conj(x) if lk["conj_h"] else x)
            n_anti += bool(lk["conj_h"] or lk["conj_b"])
            w = np.zeros((nw, nw), dtype=complex)
            for r in range(idx.shape[2]):
                w[idx[ikf, ibf, r], np.arange(nw)] += val[ikf, ibf, r]
            assert np.allclose(w, np.conj(x) if lk["conj_b"] else x, atol=1e-13)
    assert (n_anti > 0) == (material == "Fe_atom_proj")


def test_expansion_in_blocks(setup_wann):
    """The products with T do not depend on the number of k-points taken at a time,
    and _reduce is the adjoint of _expand."""
    wann = setup_wann("Fe_atom_proj", lsite_sym=True)
    var = Variational(wann)
    u = np.matmul(var.V0, var.X0)
    omega, grad, _ = var.omega_and_grad_irr(u)
    full = var._expand(u)
    rng = np.random.default_rng(3)
    g = rng.standard_normal(full.shape) + 1j*rng.standard_normal(full.shape)
    red = var._reduce(g)
    assert np.vdot(g, full).real == pytest.approx(np.vdot(red, u).real, rel=1e-12)
    var.tblock_bytes = 3 * 16 * var.nw**2       # 3 k-points at a time
    assert len(var._tblocks(var.nk)) > 1
    assert np.allclose(var._expand(u), full, atol=1e-13)
    assert np.allclose(var._reduce(g), red, atol=1e-12)
    omega_b, grad_b, _ = var.omega_and_grad_irr(u)
    assert omega_b == pytest.approx(omega, abs=1e-12)
    assert np.allclose(grad_b, grad, atol=1e-12)
