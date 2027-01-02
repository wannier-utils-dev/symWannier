"""Initial projections picked from Mmn without projections (auto_init.py)."""
import json
import logging

import numpy as np
import pytest

from symwannier import auto_init
from symwannier.auto_init import auto_amn, center_grid, orthonormal, pick
from symwannier.make_nnkp import make_nnkp
from symwannier.nnkp import Nnkp
from symwannier.spectral import SpectralError
from symwannier.sym import Sym
from symwannier.wannierize import Wannierize, main

LOG = logging.getLogger("test_auto_init")


@pytest.fixture
def make(copy_inputs, tmp_path):
    def _make(material, **kwargs):
        copy_inputs(material, tmp_path)
        (tmp_path / (material + ".iamn")).unlink(missing_ok=True)       # not needed
        kwargs.setdefault("minimizer", "lbfgs")
        return Wannierize(str(tmp_path / material), lsym=True, auto="free", log=LOG, **kwargs)
    return _make


@pytest.mark.parametrize("material, omega", [
    ("diamond", 2.331781), ("GaAs", 7.160583), ("GaAs_soc", 14.339802), ("graphene", 3.656055)])
def test_same_spread_as_from_amn(material, omega, make):
    w = make(material)
    w.win.num_iter = 500
    w.run()
    assert w._min_status == "converged"
    assert np.isclose(sum(w.omega_parts), omega, atol=2e-5)


def test_projections_of_the_input_are_not_used(copy_inputs, tmp_path):
    """Neither their number nor their places: those of prefix.win and prefix.nnkp removed."""
    copy_inputs("diamond", tmp_path)
    prefix = tmp_path / "diamond"
    ref = Wannierize(str(prefix), lsym=True, auto="free", log=LOG).amn.amn
    text = prefix.with_suffix(".win").read_text().lower()
    i, j = text.index("begin projections"), text.index("end projections")
    prefix.with_suffix(".win").write_text(text[:i] + text[j + len("end projections"):])
    prefix.with_suffix(".iamn").unlink()
    w = Wannierize(str(prefix), lsym=True, auto="free", log=LOG)
    assert np.allclose(w.amn.amn, ref)


@pytest.mark.parametrize("material", ["GaAs", "GaAs_soc"])
def test_files_of_a_run_without_projections(material, make, remove_projections, tmp_path):
    make(material)
    prefix = str(tmp_path / material)
    make_nnkp(prefix)               # with the digits of the file without projections
    ref = Wannierize(prefix, lsym=True, auto="free", log=LOG).amn.amn
    remove_projections(prefix)
    nnkp = Nnkp(prefix + ".nnkp")
    assert nnkp.num_wann == 0
    assert Sym(prefix + ".isym", nnkp=nnkp).rotmat.shape[1:] == (0, 0)
    w = Wannierize(prefix, lsym=True, auto="free", log=LOG)
    assert np.allclose(w.amn.amn, ref)


@pytest.mark.parametrize("options", [{"target": "win"}, {"auto": "free"}])
def test_operations_without_time_reversal(options, copy_inputs, tmp_path):
    """prefix.isym without antiunitary operations: the inversion of diamond still gives
    the whole mesh, so that the functions are the same. This stopped with an error."""
    copy_inputs("diamond", tmp_path)
    prefix = str(tmp_path / "diamond")
    spreads = []
    for antiunitary in (True, False):
        if not antiunitary:
            _remove_time_reversal(prefix + ".isym")
        w = Wannierize(prefix, lsym=True, log=LOG, **options)
        assert np.any(w.sym.t_rev == 1) == antiunitary
        w.run()
        spreads.append(sum(w.omega_parts))
    assert np.isclose(*spreads, atol=1e-7)


def _remove_time_reversal(file_isym):
    """Write file_isym without its second half, the operations with time reversal."""
    lines = open(file_isym).read().splitlines()
    nsym, spinors = (int(x) for x in lines[1].split())
    assert spinors == 0
    size, half = 7, nsym // 2
    ops = [lines[2 + size*i:2 + size*(i + 1)] for i in range(nsym)]
    assert [int(op[5]) for op in ops] == [0]*half + [1]*half
    rest = lines[2 + size*nsym:]
    out = [lines[0], "%d 0" % half] + [x for op in ops[:half] for x in op]

    def blocks(start, count, key):
        """The blocks (header, entries) of operations up to half."""
        kept = []
        for _ in range(count):
            head = [int(x) for x in rest[start].split()]
            if head[key] <= half:
                kept.append(rest[start:start + 1 + head[-1]])
            start += 1 + head[-1]
        return kept, start

    i = next(i for i, x in enumerate(rest) if x.strip().lower().startswith("representation"))
    nbnd, nblocks = (int(x) for x in rest[i + 1].split())
    rep, end = blocks(i + 2, nblocks, 1)
    out += rest[:i + 1] + ["%d %d" % (nbnd, len(rep))] + [x for b in rep for x in b]
    j = next(i for i, x in enumerate(rest) if x.strip().lower().startswith("rotation"))
    rot, end2 = blocks(j + 2, nsym, 0)
    out += rest[end:j + 2] + [x for b in rot for x in b] + rest[end2:]
    open(file_isym, "w").write("\n".join(out) + "\n")


def test_gauge_of_the_bands(make):
    """A(k) -> G(k)^dagger A(k) for another basis of the bands: the same functions."""
    w = make("GaAs")
    rng = np.random.default_rng(3)
    g = np.linalg.qr(rng.normal(size=(w.nk, 4, 4)) + 1j * rng.normal(size=(w.nk, 4, 4)))[0]
    mmn = np.conj(g).swapaxes(1, 2)[:, None] @ w.mmn0 @ g[w.kb2k]
    _, r1, info1 = auto_amn(w.nnkp, w.mmn0, w.kb2k, 4, log=LOG)
    _, r2, info2 = auto_amn(w.nnkp, mmn, w.kb2k, 4, log=LOG)
    assert np.isclose(info1["omega"], info2["omega"], atol=1e-4)
    assert np.allclose(r1, r2, atol=1e-3)


def test_grid_of_centers():
    a = np.diag([2.0, 5.2, 7.0])
    grid = center_grid(a)
    assert len(grid) == 4 * 4 * 6 and np.all((grid >= 0) & (grid < 1))


def test_pick_prefers_localized_and_independent_functions():
    f = np.zeros((2, 3, 4), dtype=complex)
    f[:, 0, 0] = f[:, 0, 1] = 1         # the same function twice
    f[:, 1, 2] = 1
    f[:, 2, 3] = 1
    assert pick(np.array([1.0, 1.1, 2.0, 3.0]), f, 2, 1.0) == [0, 2]
    assert sorted(pick(np.array([1.0, 1.1, 2.0, 3.0]), f, 3, 1.0)) == [0, 2, 3]


def test_orthonormal_keeps_the_frozen_bands():
    rng = np.random.default_rng(0)
    a = rng.normal(size=(5, 6, 3)) + 1j * rng.normal(size=(5, 6, 3))
    frozen = np.zeros((5, 6), dtype=bool)
    frozen[1:3, 0] = frozen[2, 4] = frozen[4, :3] = True
    u = orthonormal(a, frozen)
    assert np.allclose(np.conj(u).swapaxes(1, 2) @ u, np.eye(3))
    for k in range(5):
        assert np.allclose(np.linalg.norm(u[k][frozen[k]], axis=1), 1)


def test_functions_stay_in_the_outer_window(make):
    w = make("graphene")
    w.dis_window()
    a, _, info = auto_amn(w.nnkp, w.mmn0, w.kb2k, w.num_wann, w.index_win, w.index_froz, log=LOG)
    assert not np.any(a[~w.index_win]) and info["min_singular_value"] > 0.01
    with pytest.raises(SpectralError, match="frozen window"):
        auto_amn(w.nnkp, w.mmn0, w.kb2k, 2, w.index_win, w.index_froz | True, log=LOG)


def test_dependent_functions_are_refused(make, monkeypatch):
    w = make("diamond")
    monkeypatch.setattr(auto_init, "center_grid", lambda a: np.zeros((1, 3)))
    monkeypatch.setattr(auto_init, "LEVELS", 1)
    with pytest.raises(SpectralError, match="linearly independent"):
        auto_amn(w.nnkp, w.mmn0, w.kb2k, 1 + 1, log=LOG)


def test_refused_options(copy_inputs, tmp_path):
    copy_inputs("diamond", tmp_path)
    prefix = str(tmp_path / "diamond")
    with pytest.raises(ValueError, match="-S"):
        Wannierize(prefix, auto="atoms", log=LOG)
    with pytest.raises(ValueError, match="not both"):
        Wannierize(prefix, auto="free", target="win", log=LOG)
    with pytest.raises(ValueError, match="export_amn"):
        Wannierize(prefix, lsym=True, auto="free", export_amn=True, log=LOG)
    copy_inputs("Ni_atom_proj", tmp_path, dis_froz_proj=True)
    with pytest.raises(ValueError, match="dis_froz_proj"):
        Wannierize(str(tmp_path / "Ni_atom_proj"), lsym=True, auto="free", log=LOG)


def test_command_line(copy_inputs, tmp_path):
    copy_inputs("graphene", tmp_path)
    main(["-s", "--auto", "free", "--minimizer", "lbfgs", str(tmp_path / "graphene")])
    with open(tmp_path / "symwan" / "graphene.json") as fp:
        data = json.load(fp)
    assert data["parameters"]["initial_projections"] == "--auto free"
    info = data["initial_projections"]
    assert len(info["centers_crystal"]) == len(info["values"]) == 5


def test_variational(make):
    w = make("graphene", variational=True)
    w.run()
    assert sum(w.omega_parts) < 3.6561


def test_irreducible_variables_need_symmetry(make):
    from symwannier.variational import Variational
    w = make("diamond")
    w.Umat = w.amn.Umat()
    with pytest.raises(ValueError, match="their symmetry"):
        Variational(w, use_irr=True, site_sym=False)
