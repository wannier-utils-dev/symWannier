"""symwannier compare-targets: candidate projections for the bands of one run."""
import json
import logging

import numpy as np
import pytest

from symwannier.targets import TargetComparison, compare_targets, main, read_target, read_targets, subspace_asymmetry
from symwannier.wannierize import Wannierize

TARGETS = """
[As sp3]
As:sp3
[bond s]     # the four bonds of the cell
f=0.125,0.125,0.125:s
f=0.125,0.125,0.625:s
f=0.125,0.625,0.125:s
f=0.625,0.125,0.125:s
[As s, Ga p]
As:s
Ga:p
[one bond]
f=0.125,0.125,0.125:s
[As s]
As:s
"""


@pytest.fixture
def gaas(copy_inputs, tmp_path):
    copy_inputs("GaAs", tmp_path)
    (tmp_path / "GaAs.iamn").unlink()
    (tmp_path / "list").write_text(TARGETS)
    return tmp_path


def test_read_targets(tmp_path):
    f = tmp_path / "list"
    f.write_text(TARGETS)
    t = read_targets(f)
    assert [n for n, _ in t] == ["As sp3", "bond s", "As s, Ga p", "one bond", "As s"]
    assert len(t[1][1]) == 4 and t[2][1] == ["As:s", "Ga:p"]
    for text, match in (("As:s\n", "before the first"), ("[a]\n[b]\nAs:s\n", "no projections"),
                        ("[a]\nAs:s\n[a]\nAs:p\n", "more than once"), ("", "no candidates"),
                        ("[a\nAs:s\n", "is not")):
        f.write_text(text)
        with pytest.raises(ValueError, match=match):
            read_targets(f)


def test_results_are_those_of_wannierize(gaas):
    """Each candidate gives what a run of its own gives, whatever came before it."""
    targets = read_targets(gaas / "list")
    results = {r["name"]: r for r in compare_targets(str(gaas / "GaAs"), targets, minimize=True)}
    assert results["As s, Ga p"]["reason"] == "representations"
    assert not results["one bond"]["possible"] and "needs also its image" in results["one bond"]["message"]
    for name in ("As sp3", "bond s"):
        r = results[name]
        assert r["status"] == "converged" and r["num_wann"] == 4
        assert np.isclose(r["omega"], 7.160577, atol=1e-5)
    own = Wannierize(str(gaas / "GaAs"), lsite_sym=True, target="win")
    own.run()
    assert np.isclose(results["As sp3"]["omega_start"], own._history[0][1], atol=1e-9)
    assert np.isclose(results["As sp3"]["min_singular_value"], own.spectral_info["min_singular_value"])
    assert results["bond s"]["max_center_shift"] < results["As sp3"]["max_center_shift"]
    # one of four bands
    assert results["As s"]["num_wann"] == 1 and results["As s"]["omega"] < 1.7
    assert results["As s"]["max_center_shift"] < 1e-6


def test_the_data_are_not_changed(gaas):
    data = TargetComparison(str(gaas / "GaAs"))
    mmn, rotmat = data.mmn0.copy(), data.sym.rotmat.copy()
    first = data.compare("a", ["As:sp3"])
    data.compare("b", ["As:s"])
    assert np.array_equal(data.mmn0, mmn) and np.array_equal(data.sym.rotmat, rotmat)
    assert data.num_wann == 4 and data.win.num_wann == 4
    again = data.compare("a", ["As:sp3"])
    assert again == first


def test_asymmetric_subspace_is_reported(gaas, monkeypatch):
    """Three p functions of the four valence bands without windows: without the constraint
    the disentanglement leaves the symmetric subspace."""
    monkeypatch.setattr(Wannierize, "symmetric_dis", False)
    data = TargetComparison(str(gaas / "GaAs"))
    assert data.compare("As p", ["As:p"])["omega"] < 9
    assert data.compare("As p", ["As:p"], minimize=True)["status"] == "asymmetric subspace"
    wann = data.candidate(["As:p"])
    wann.win.dis_num_iter = wann.win.num_iter = 0
    wann.run()
    u = wann.Umat_opt.copy()
    assert subspace_asymmetry(wann.sym, u) < 1e-5
    # one k-point that is not irreducible
    ik = np.setdiff1d(np.arange(wann.nk), wann.sym.iks2ik)[-1]
    u[ik] = np.eye(4)[:, :3]
    assert subspace_asymmetry(wann.sym, u) > 0.01


def test_more_functions_than_bands(gaas):
    r = compare_targets(str(gaas / "GaAs"), [("a", ["As:sp3", "Ga:sp3"])])[0]
    assert not r["possible"] and "8 projections for 4 bands" in r["message"]


def test_frozen_bands(copy_inputs, tmp_path):
    copy_inputs("graphene", tmp_path)
    r = compare_targets(str(tmp_path / "graphene"), [("pz", ["C:pz"]), ("twice", ["C:pz", "f=0,0,0:pz"])])
    assert r[0]["reason"] == "frozen bands"
    assert "the same orbital given twice" in r[1]["message"]


def test_command(gaas, capsys):
    main(["-o", str(gaas / "out.json"), str(gaas / "GaAs"), str(gaas / "list")])
    out = capsys.readouterr().out
    assert "As s, Ga p no: representations" in " ".join(out.split())
    assert "Why not" in out and "one bond: the projection centers" in " ".join(out.split())
    results = json.loads((gaas / "out.json").read_text())
    assert [r["possible"] for r in results] == [True, True, False, False, True]
    assert logging.getLogger("symwannier").level == logging.NOTSET
    with pytest.raises(SystemExit):
        main([str(gaas / "GaAs"), str(gaas / "missing")])


def test_read_target(tmp_path):
    f = tmp_path / "list"
    f.write_text(TARGETS)
    assert read_target("{}:As s".format(f)) == ("As s", ["As:s"])
    with pytest.raises(ValueError, match="has 5 targets: give one"):
        read_target(str(f))
    with pytest.raises(ValueError, match="no target .Ga s."):
        read_target("{}:Ga s".format(f))
    f.write_text("[one]\nAs:s\n")
    assert read_target(str(f)) == ("one", ["As:s"])


def test_wannierize_from_a_file(gaas):
    prefix = str(gaas / "GaAs")
    w = Wannierize(prefix, lsite_sym=True, target="{}:bond s".format(gaas / "list"))
    w.run()
    assert np.isclose(sum(w.omega_parts), 7.160577, atol=1e-5)
    data = json.loads((gaas / "symwan_sa" / "GaAs.json").read_text())["initial_projections"]
    assert data["target"] == "bond s" and len(data["lines"]) == 4
    with pytest.raises(ValueError, match="has 1 functions, but num_wann = 4"):
        Wannierize(prefix, lsite_sym=True, target="{}:As s".format(gaas / "list"))
