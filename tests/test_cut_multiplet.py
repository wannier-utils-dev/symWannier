"""Degenerate multiplets cut by num_bands, and the outer window.

graphene has num_bands = 16, which cuts the multiplet of band 16 at K (its partner
is band 17). The symmetry expansion cannot reproduce that band, nor its images at
the other k-points, all of which lie at 17.76 eV and above, while the outer window
of graphene.win ends at dis_win_max = 12 eV.
"""
import os
import re

import numpy as np
import pytest

from symwannier.nnkp import Nnkp
from symwannier.sym import Sym
from symwannier.amn import Amn
from symwannier.mmn import Mmn
from symwannier.eig import Eig
from symwannier.wannierize import Wannierize

K_POINT = 7     # the irreducible k-point (1/3, 1/3, 0) of graphene.isym
CUT_BAND = 16


def read(test_data_dir, material):
    nnkp = Nnkp(file_nnkp=str(test_data_dir / f"{material}.nnkp"))
    sym = Sym(file_sym=str(test_data_dir / f"{material}.isym"), nnkp=nnkp)
    return nnkp, sym


def warnings(caplog):
    return [r.getMessage() for r in caplog.records if r.levelname == "WARNING"]


def test_amn_gk_check_leaves_out_cut_multiplets(test_data_dir, caplog):
    """The G_k deviation of graphene's Amn (3e-3) is all band 16 at K.

    Left out, as a band repmat cannot symmetrize, the rest is G_k symmetric to 1e-5,
    and band 16 at K is reported as left out instead.
    """
    nnkp, sym = read(test_data_dir, "graphene")
    assert np.argwhere(sym.cut_bands).tolist() == [[K_POINT - 1, CUT_BAND - 1]]

    with caplog.at_level("INFO"):
        amn = Amn(file_amn=str(test_data_dir / "graphene.iamn"), nnkp=nnkp, sym=sym)

    assert "Amn is not symmetric under G_k" not in caplog.text
    assert "excluding 1 Bloch states at 1 irreducible k-points whose degenerate multiplets are cut by num_bands" in caplog.text

    # the deviation returned is the one of the bands checked; with band 16 it is 3e-3
    a = amn.amn[sym.iks2ik]
    assert amn.check_symmetry_Gk(a) < 1e-4
    sym.cut_bands[:] = False
    assert amn.check_symmetry_Gk(a) > 1e-3


def test_amn_gk_check_still_catches_wrong_centres(test_data_dir, caplog):
    """The two carbon pz centres swapped make Amn really asymmetric (3e-1).

    Leaving the cut multiplet out must not hide that: the warning is still given.
    """
    nnkp, sym = read(test_data_dir, "graphene")
    nnkp.nw2r = nnkp.nw2r[[1, 0, 2, 3, 4]]
    with caplog.at_level("WARNING"):
        Amn(file_amn=str(test_data_dir / "graphene.iamn"), nnkp=nnkp, sym=sym)
    assert "Amn is not symmetric under G_k" in caplog.text


def test_amn_gk_check_still_catches_a_complete_multiplet(test_data_dir, caplog):
    """An error in a band whose multiplet is complete is still found at K."""
    nnkp, sym = read(test_data_dir, "graphene")
    amn = Amn(file_amn=str(test_data_dir / "graphene.iamn"), nnkp=nnkp, sym=sym)
    a = amn.amn[sym.iks2ik]
    a[K_POINT - 1, 2, 0] += 0.1
    caplog.clear()
    with caplog.at_level("WARNING"):
        assert amn.check_symmetry_Gk(a) > 1e-4
    assert "Amn is not symmetric under G_k" in caplog.text


def check_bands(test_data_dir, material, caplog, **kw):
    nnkp, sym = read(test_data_dir, material)
    mmn = Mmn(file_mmn=str(test_data_dir / f"{material}.immn"), nnkp=nnkp, sym=sym)
    eig = Eig(str(test_data_dir / f"{material}.ieig"), sym=sym)
    caplog.clear()
    with caplog.at_level("INFO"):
        n_bands, e_max = mmn.check_bands(eig=eig.eig, **kw)
    return n_bands, e_max, eig


def test_check_bands_of_a_full_bz_mmn_without_symmetry(test_data_dir, tmp_path, caplog):
    nnkp, sym = read(test_data_dir, "H")
    Mmn(file_mmn=str(test_data_dir / "H.immn"), nnkp=nnkp, sym=sym).write_mmn(str(tmp_path / "H.mmn"))
    mmn = Mmn(file_mmn=str(tmp_path / "H.mmn"), nnkp=nnkp)
    with caplog.at_level("INFO"):
        n_bands, e_max = mmn.check_bands()
    assert np.all(n_bands == mmn.num_bands) and e_max is None


def test_cut_bands_outside_the_window_are_one_line_of_info(test_data_dir, caplog):
    """graphene.win stops the outer window at 12 eV, below every band not reproduced."""
    n_bands, e_max, eig = check_bands(test_data_dir, "graphene", caplog, window=(-30.0, 12.0))

    assert warnings(caplog) == []
    info = [m for m in caplog.messages if "cuts degenerate multiplets" in m]
    assert len(info) == 1
    assert "outside the outer window" in info[0]

    # the same numbers as before: the report changes, the result does not
    assert n_bands.min() == 15
    assert e_max == pytest.approx(17.1456, abs=1e-3)
    assert np.all(eig.eig[np.arange(16)[None, :] >= n_bands[:, None]] > 12.0)


def test_cut_bands_inside_the_window_are_warned_about(test_data_dir, caplog):
    check_bands(test_data_dir, "graphene", caplog, window=(-30.0, 20.0))

    text = "\n".join(warnings(caplog))
    assert "does not reproduce the highest bands" in text
    # repmat, at K: one row of the table, under the one WARNING
    assert re.search(rf"^ +{K_POINT} +\( *0\.33333, *0\.33333, *0\.00000\) +[0-9.]+ +{CUT_BAND}$", text, flags=re.M)
    assert len(warnings(caplog)) == 1
    assert "are inside the outer window; dis_win_max = 20" in text
    assert "set dis_win_max below this value" in text


def test_without_a_window_every_band_counts(test_data_dir, caplog):
    """The old behaviour, for callers that do not give the window."""
    check_bands(test_data_dir, "graphene", caplog)
    assert any("does not reproduce the highest bands" in m for m in warnings(caplog))


def test_dis_win_max_not_set(test_data_dir, tmp_path, copy_inputs, caplog):
    """Sn.win has no dis_win_max: the window reaches the highest eigenvalue, as in
    wannier90, and the placeholder 100000 is not quoted."""
    copy_inputs("Sn", tmp_path)
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        with caplog.at_level("WARNING"):
            wann = Wannierize(prefix="Sn", lsym=True, log_level="WARNING")
            wann.dis_window()
            wann.check_unreproduced_bands()
    finally:
        os.chdir(cwd)

    assert not wann.win.has_dis_win_max
    text = "\n".join(warnings(caplog))
    assert "100000" not in text
    assert "dis_win_max is not set" in text
    assert "highest eigenvalue, {:.4f} eV".format(np.max(wann.eig.eig)) in text


def run_graphene(tmp_path, copy_inputs, win_extra="", **kw):
    copy_inputs("graphene", tmp_path)
    if win_extra:
        win = tmp_path / "graphene.win"
        lines = [l for l in win.read_text().splitlines()
                 if not any(l.strip().startswith(k) for k in win_extra)]
        lines += ["{} = {}".format(k, v) for k, v in win_extra.items()]
        win.write_text("\n".join(lines) + "\n")
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        wann = Wannierize(prefix="graphene", **kw)
        wann.dis_window()
        wann.check_unreproduced_bands()
    finally:
        os.chdir(cwd)
    return wann


def test_wannierize_graphene_gives_no_warning(tmp_path, copy_inputs, caplog):
    with caplog.at_level("WARNING"):
        run_graphene(tmp_path, copy_inputs, lsym=True)
    assert warnings(caplog) == []


def test_expand_uses_the_window_of_the_win_file(tmp_path, copy_inputs, caplog):
    """symwannier expand reads dis_win_max from prefix.win, as wannier90.x will."""
    from symwannier.expand_wannier_inputs import main as expand_main

    copy_inputs("graphene", tmp_path)
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        with caplog.at_level("INFO"):
            expand_main(["graphene"])
        assert warnings(caplog) == []
        assert "outside the outer window" in caplog.text

        win = tmp_path / "graphene.win"
        win.write_text(win.read_text().replace("dis_win_max =  12", "dis_win_max = 20"))
        caplog.clear()
        with caplog.at_level("INFO"):
            expand_main(["graphene"])
        assert "are inside the outer window; dis_win_max = 20" in "\n".join(warnings(caplog))
    finally:
        os.chdir(cwd)


def test_expand_warns_about_a_win_file_it_cannot_read(tmp_path, copy_inputs, monkeypatch, caplog):
    from symwannier.expand_wannier_inputs import main as expand_main

    copy_inputs("graphene", tmp_path)
    win = tmp_path / "graphene.win"
    win.write_text(win.read_text() + "\nend kpoints\n")
    monkeypatch.chdir(tmp_path)
    with caplog.at_level("INFO"):
        expand_main(["graphene"])
    assert any("graphene.win could not be read" in w for w in warnings(caplog))
    assert (tmp_path / "graphene.amn").exists()


def fe_projectability(tmp_path, copy_inputs):
    copy_inputs("Fe_atom_proj", tmp_path, dis_froz_proj=True)
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        wann = Wannierize(prefix="Fe_atom_proj", lsym=True, log_level="WARNING")
    finally:
        os.chdir(cwd)
    return wann


def test_projectability_window_decides(tmp_path, copy_inputs, caplog):
    """dis_froz_proj: the bands not reproduced lie inside Fe_atom_proj's dis_win_max = 100 eV,
    but the projectability window (index_win) leaves them out: no warning."""
    wann = fe_projectability(tmp_path, copy_inputs)
    wann.dis_window_projectability()
    caplog.clear()
    with caplog.at_level("INFO"):
        wann.check_unreproduced_bands()
    assert warnings(caplog) == []
    assert "they are outside the outer window" in caplog.text


def test_projectability_window_includes_its_bounds(tmp_path, copy_inputs, caplog):
    """The projectability window takes in a band at dis_win_max exactly; so does the check."""
    wann = fe_projectability(tmp_path, copy_inputs)
    n_bands, _ = wann._mmn_for_band_check.check_bands(eig=wann.eig.eig)
    k = np.flatnonzero(n_bands < wann.num_bands)
    e_bad = np.min(wann.eig.eig[k, n_bands[k]])       # the lowest band not reproduced
    wann.win.dis_win_max = e_bad
    wann.dis_window_projectability(dis_proj_min=0.0, dis_proj_max=0.9)
    caplog.clear()
    with caplog.at_level("WARNING"):
        wann.check_unreproduced_bands()
    assert "are inside the outer window" in "\n".join(warnings(caplog))


def test_ceiling_counts_cut_multiplets(test_data_dir, caplog):
    """A band of a cut multiplet that Mmn alone would pass (a loose thr) still lowers
    the ceiling and the count of good bands."""
    nnkp, sym = read(test_data_dir, "graphene")
    mmn = Mmn(file_mmn=str(test_data_dir / "graphene.immn"), nnkp=nnkp, sym=sym)
    eig = Eig(str(test_data_dir / "graphene.ieig"), sym=sym)
    caplog.clear()
    with caplog.at_level("WARNING"):
        n_bands, e_max = mmn.check_bands(eig=eig.eig, thr=1e9)
    assert n_bands.min() == 16                              # Mmn finds nothing
    bad = sym.cut_bands[sym.equiv]                          # band 16 at K and its images
    k = np.flatnonzero(np.any(bad, axis=1))
    assert e_max == pytest.approx(np.min(eig.eig[k, CUT_BAND - 2]))
    assert "as few as 15 of 16 are reproduced" in "\n".join(warnings(caplog))


def test_used_without_eig_names_no_energy(test_data_dir, caplog):
    nnkp, sym = read(test_data_dir, "graphene")
    mmn = Mmn(file_mmn=str(test_data_dir / "graphene.immn"), nnkp=nnkp, sym=sym)
    caplog.clear()
    with caplog.at_level("INFO"):
        mmn.check_bands(used=np.zeros([mmn.nk, mmn.num_bands], dtype=bool))
    assert warnings(caplog) == []
    line = [m for m in caplog.messages if "cuts degenerate multiplets" in m]
    assert len(line) == 1 and "nan" not in line[0] and "eV" not in line[0]


def test_check_needs_the_window_first(tmp_path, copy_inputs):
    copy_inputs("graphene", tmp_path)
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        wann = Wannierize(prefix="graphene", lsym=True, log_level="WARNING")
    finally:
        os.chdir(cwd)
    with pytest.raises(RuntimeError, match="needs the outer window"):
        wann.check_unreproduced_bands()
