"""Bands of multiplets cut by num_bands are left out of the outer window, k-point by
k-point (Wannierize.drop_incomplete_bands)."""
import numpy as np
import pytest

from symwannier.nnkp import Nnkp
from symwannier.sym import Sym
from symwannier.variational import StiefelVariational
from symwannier.wannierize import Wannierize


def warnings(caplog):
    return [r.getMessage() for r in caplog.records if r.levelname == "WARNING"]


@pytest.fixture
def setup(copy_inputs, tmp_path, monkeypatch):
    def _setup(material, **kw):
        copy_inputs(material, tmp_path)
        monkeypatch.chdir(tmp_path)
        kw.setdefault("lsym", True)
        return Wannierize(prefix=material, **kw)
    return _setup


@pytest.mark.parametrize("material, bands", [
    # irreducible k-point: bands, from 1
    ("graphene", {7: [16]}),
    ("Sn", {1: [23, 24]}),
    ("Sb", {16: [24], 36: [24]}),
    ("Ni_atom_proj", {2: [25], 4: [25], 5: [25]}),
    ("GaAs", {}),
])
def test_incomplete_bands_of_the_file(test_data_dir, material, bands):
    """Found from the norms in the file: Sb at 16 and Ni at 4 and 5 are hidden from
    cut_bands by the rescaling of the diagonal. The rest is closed under G_k."""
    nnkp = Nnkp(str(test_data_dir / f"{material}.nnkp"))
    sym = Sym(file_sym=str(test_data_dir / f"{material}.isym"), nnkp=nnkp)
    found = {int(i) + 1: (np.flatnonzero(sym.incomplete_bands[i]) + 1).tolist()
             for i in np.flatnonzero(np.any(sym.incomplete_bands, axis=1))}
    assert found == bands
    assert not np.any(sym.cut_bands & ~sym.incomplete_bands)
    for iks in range(sym.nks):
        keep = ~sym.incomplete_bands[iks]
        for h in sym.little_group(iks):
            d = sym.repmat[iks, h]
            assert np.allclose(d[np.ix_(keep, ~keep)], 0, atol=1e-6)
            dk = d[np.ix_(keep, keep)]
            assert np.allclose(np.conj(dk.T) @ dk, np.eye(len(dk)), atol=1e-6)


def test_bands_mixed_with_incomplete_ones_are_found(test_data_dir):
    """Complete-looking bands below an incomplete one, mixed with it (bands 2-4 of
    GaAs at Gamma are a triplet), go with it; a low band that loses norm on its own
    does not."""
    nnkp = Nnkp(str(test_data_dir / "GaAs.nnkp"))
    sym = Sym(file_sym=str(test_data_dir / "GaAs.isym"), nnkp=nnkp)
    h = [h for h in sym.little_group(0) if h != 0][0]
    c, s = np.cos(0.3), np.sin(0.3)
    d = np.eye(4)
    d[np.ix_([1, 3], [1, 3])] = [[c, -s], [s, c]]
    d[3, 3] *= 0.5                      # band 4 incomplete, mixed with band 2
    d[0, 0] = 0.99                      # band 1: inaccurate
    for m in range(4):
        for n in range(4):
            sym.repmat[0, h, m, n] = d[m, n]
    sym._find_incomplete_bands()
    assert np.flatnonzero(sym.incomplete_bands[0]).tolist() == [1, 2, 3]


@pytest.mark.parametrize("material", ["Sb", "Ni_atom_proj"])
def test_the_bands_left_are_symmetric(setup, material, caplog):
    """Without the incomplete bands the disentangled subspace is symmetric and the
    overlaps are reproduced: no warning; the bands are named in the log."""
    wann = setup(material, lsite_sym=True, variational=True)
    wann.dis_window()
    win0 = wann.index_win.copy()
    caplog.clear()
    with caplog.at_level("INFO"):
        wann.drop_incomplete_bands()
        wann.check_unreproduced_bands()
    assert "bands left out of the outer window" in caplog.text
    assert not [w for w in warnings(caplog) if "multiplet" in w]
    sym = wann.sym
    assert np.array_equal(win0 & ~wann.index_win, sym.incomplete_bands[sym.equiv])
    assert np.array_equal(wann.ndimwin, np.sum(wann.index_win, axis=1))
    assert np.array_equal(wann.index_nfroz, wann.index_win & ~wann.index_froz)
    assert np.array_equal(wann.len_nfroz, np.sum(wann.index_nfroz, axis=1))

    def asymmetry():
        wann._setup_dis_irr()
        wann.dis_project()
        wann.dis_extract()
        dev = 0
        for iks in range(sym.nks):
            v = wann.Umat_opt[sym.iks2ik[iks]]
            p = v @ np.conj(v.T)
            for h in sym.little_group(iks):
                d = sym.repmat[iks, h]
                dev = max(dev, np.max(np.abs(
                    d @ (np.conj(p) if sym.t_rev[h] == 1 else p) @ np.conj(d.T) - p)))
        return dev

    assert asymmetry() < 1e-4
    wann.dis_window()                   # with them it is not, if not constrained
    wann.symmetric_dis = False
    assert asymmetry() > 1e-3


def test_kept_in_the_frozen_window_or_if_too_few(setup, caplog):
    wann = setup("Sn", lsite_sym=True)
    e = wann.eig.eig
    wann.win.dis_froz_max = float(np.max(e))
    wann.win.has_dis_froz_window = True
    wann.dis_window()
    win0 = wann.index_win.copy()
    caplog.clear()
    wann.drop_incomplete_bands()
    assert np.array_equal(wann.index_win, win0)
    assert any("in the frozen window" in w for w in warnings(caplog))

    wann.win.has_dis_froz_window = False
    wann.dis_window()
    wann.num_wann = wann.num_bands - 1
    caplog.clear()
    wann.drop_incomplete_bands()
    assert np.array_equal(wann.index_win, win0)
    assert any("fewer than num_wann" in w for w in warnings(caplog))


def test_nothing_to_drop(setup, caplog):
    """graphene: the incomplete band is outside dis_win_max already."""
    wann = setup("graphene", lsym=True)
    wann.dis_window()
    win0 = wann.index_win.copy()
    caplog.clear()
    with caplog.at_level("INFO"):
        wann.drop_incomplete_bands()
    assert np.array_equal(wann.index_win, win0) and wann._dropped_bands is None
    assert "left out" not in caplog.text


def test_run_leaves_them_out(setup):
    """Ni_atom_proj -S: the final U is symmetric at every irreducible k-point."""
    wann = setup("Ni_atom_proj", lsite_sym=True)
    wann.run()
    sym = wann.sym
    assert np.max(np.abs(wann.Umat[~wann.index_win])) < 1e-12
    u = wann.Umat[sym.iks2ik]
    assert np.max(np.abs(wann.amn._symmetrize_Gk_internal(u) - u)) < 1e-8


def test_weakly_mixed_bands_go_together(test_data_dir):
    """A band that loses almost no norm itself is taken out with the incomplete band
    it is mixed with, however weakly."""
    nnkp = Nnkp(str(test_data_dir / "graphene.nnkp"))
    sym = Sym(file_sym=str(test_data_dir / "graphene.isym"), nnkp=nnkp)
    h = [h for h in sym.little_group(6) if h != 0][0]
    sym.repmat[6, h, 15, 3] = 8.4e-4            # band 16 at K, the incomplete one
    sym._find_incomplete_bands()
    keep = ~sym.incomplete_bands[6]
    assert not keep[3] and not keep[15]
    for h in sym.little_group(6):
        assert np.max(np.abs(sym.repmat[6, h][np.ix_(~keep, keep)])) < 1e-6


def test_a_kept_incomplete_band_stops_the_subspace(setup, caplog):
    """Sb, band 24 of irreducible k-point 16: the rescaling hides it from cut_bands. If
    it cannot be left out, -S -V optimizes the gauge only."""
    wann = setup("Sb", lsite_sym=True, variational=True)
    sym = wann.sym
    wann.dis_window()
    star = sym.equiv == 15
    wann.index_win[star] = False
    wann.index_win[np.ix_(star, [0, 1, 2, 3, 4, 5, 6, 23])] = True    # num_wann bands
    wann.index_nfroz = wann.index_win & ~wann.index_froz
    wann.len_nfroz = np.sum(wann.index_nfroz, axis=1)
    wann.ndimwin = np.sum(wann.index_win, axis=1)
    wann.drop_incomplete_bands()
    assert np.all(wann.index_win[star, 23]) and not np.any(wann.index_win[sym.equiv == 35, 23])
    wann.dis_project()
    wann.dis_extract()
    wann.init_Umat_and_Mmn()
    caplog.clear()
    assert not StiefelVariational(wann).has_Y
    assert any("only the unitary part" in w for w in warnings(caplog))


def test_runs_do_not_share_the_bands_left_out(setup):
    """run() with keep_cut_bands after a run without it: nothing is left out."""
    wann = setup("Ni_atom_proj", lsite_sym=True)
    wann.win.num_iter = 0
    wann.run()
    assert np.any(wann._dropped_bands)
    wann.keep_cut_bands = True
    wann.run()
    assert wann._dropped_bands is None and np.all(wann.index_win)


def test_projectability_window(copy_inputs, tmp_path, monkeypatch, caplog):
    """dis_froz_proj: left out of the projectability window; kept if frozen by it."""
    copy_inputs("Ni_atom_proj", tmp_path, dis_froz_proj=True)
    monkeypatch.chdir(tmp_path)
    wann = Wannierize(prefix="Ni_atom_proj", lsym=True)
    sym = wann.sym
    wann.dis_window_projectability(dis_proj_min=0.0, dis_proj_max=0.9)
    assert np.all(wann.index_win)
    wann.drop_incomplete_bands()
    assert np.array_equal(~wann.index_win, sym.incomplete_bands[sym.equiv])

    wann.projectability[sym.equiv == 1, 24] = 0.95     # band 25 at irreducible k-point 2
    wann.dis_window_projectability(dis_proj_min=0.0, dis_proj_max=0.9)
    caplog.clear()
    wann.drop_incomplete_bands()
    assert np.all(wann.index_win[sym.equiv == 1, 24])
    assert not np.any(wann.index_win[sym.equiv == 3, 24])
    assert any("k-points 2; " in w and "frozen" in w for w in warnings(caplog))
