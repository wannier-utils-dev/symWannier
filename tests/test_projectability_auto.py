"""The thresholds of the projectability windows (dis_froz_proj), as wannier90's dis_proj_auto.

wannier90's develop (after 4.0.1) determines dis_proj_min and dis_proj_max by
multi-Otsu thresholding when the win file gives neither (dis_proj_auto, on by
default, dis_proj_auto_num_classes = 5); symWannier does the same.
"""
import itertools
import os

import numpy as np
import pytest

from symwannier.wannierize import Wannierize, _otsu_thresholds
from symwannier.win import Win


def _wannier90_search(values, num_classes, nbins=64):
    """wannier90's dis_otsu_thresholds (disentangle.F90), transcribed line by line:
    the exhaustive search over ascending cuts, the first maximum kept."""
    d = 1.0 / nbins
    counts = np.zeros(nbins, dtype=int)
    for v in np.clip(values, 0.0, 1.0):
        counts[min(max(int(v / d), 0), nbins - 1)] += 1
    npop = np.count_nonzero(counts)
    if npop < 3:
        return None, 0
    classes = min(num_classes, npop)
    ncut = classes - 1
    if npop == classes:
        return (np.flatnonzero(counts)[:ncut] + 0.5) * d, classes
    pcum, scum = {-1: 0.0}, {-1: 0.0}
    for k in range(nbins):
        pcum[k] = pcum[k - 1] + float(counts[k])
        scum[k] = scum[k - 1] + float(k) * float(counts[k])
    h = np.zeros([nbins, nbins])
    for a in range(nbins):
        for b in range(a, nbins):
            n = pcum[b] - pcum[a - 1]
            if n > 0:
                h[a, b] = (scum[b] - scum[a - 1]) ** 2 / n
    best, best_cuts = -1.0, None
    for cuts in itertools.combinations(range(nbins - 1), ncut):
        sigma, a = 0.0, 0
        for c in cuts:
            sigma = sigma + h[a, c]
            a = c + 1
        sigma = sigma + h[a, nbins - 1]
        if sigma > best:
            best, best_cuts = sigma, cuts
    return (np.array(best_cuts) + 0.5) * d, classes


def _cases():
    rng = np.random.default_rng(0)
    cases = []
    for _ in range(3):
        n = int(rng.integers(50, 300))
        v = np.concatenate([rng.beta(0.3, 3, n), rng.beta(5, 0.3, n), rng.uniform(0, 1, n // 5)])
        cases.append((v, 4))
    # few populated bins with empty ones between them: moving a cut inside a gap
    # leaves the variance unchanged, and the first cuts in ascending order must win
    for _ in range(4):
        bins = rng.choice(64, size=int(rng.integers(6, 12)), replace=False)
        v = np.repeat((bins + rng.uniform(0.1, 0.9, len(bins))) / 64, rng.integers(1, 30, len(bins)))
        cases.append((v, int(rng.integers(3, 5))))
    cases.append((np.repeat([0.02, 0.3, 0.31, 0.7, 0.99], 10), 5))   # fewer clusters than classes
    # 1.0 goes into the last bin, and values on bin edges into the bin above
    edges = np.array([0.0, 1 / 64, 2 / 64, 0.25, 0.5, 0.5, 40 / 64, 63 / 64, 1.0, 1.0, 1.0])
    cases.append((np.repeat(edges, 3), 4))
    return cases


@pytest.mark.parametrize("values, num_classes", _cases())
def test_otsu_thresholds_as_wannier90_searches(values, num_classes):
    thr, classes = _otsu_thresholds(values, num_classes)
    ref, ref_classes = _wannier90_search(values, num_classes)
    assert classes == ref_classes
    assert np.array_equal(thr, ref)


def test_otsu_thresholds_need_three_clusters():
    assert _otsu_thresholds(np.repeat([0.0, 1.0], 10), 5) == (None, 0)


@pytest.mark.parametrize(
    "material, dis_proj_min, dis_proj_max",
    [
        # wannier90.x of develop (after 4.0.1), from the full-BZ files of symwannier
        # expand, with dis_froz_proj = .true. and no thresholds: "Thresholds
        # determined automatically (multi-Otsu,  5 classes)"
        ("Ni_atom_proj", 0.05469, 0.88281),
        ("Fe_atom_proj", 0.05469, 0.86719),
    ],
)
def test_thresholds_of_wannier90(tmp_path, copy_inputs, material, dis_proj_min, dis_proj_max):
    copy_inputs(material, tmp_path, dis_froz_proj=True)
    win = tmp_path / f"{material}.win"
    lines = [l for l in win.read_text().splitlines() if not l.strip().startswith("dis_proj_m")]
    win.write_text("\n".join(lines) + "\n")
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        wann = Wannierize(prefix=material, lsym=True, log_level="ERROR")
        assert wann.projectability_disentangle
        wann.dis_window_projectability()
    finally:
        os.chdir(cwd)
    assert (wann.dis_proj_min_used, wann.dis_proj_max_used) == pytest.approx(
        (dis_proj_min, dis_proj_max), abs=5e-6)


def _win(tmp_path, text):
    (tmp_path / "x.win").write_text("num_wann = 4\nnum_bands = 8\nmp_grid = 2 2 2\n" + text)
    return Win(str(tmp_path / "x"))


def test_win_dis_proj_auto(tmp_path):
    win = _win(tmp_path, "")
    assert (win.dis_proj_auto, win.dis_proj_auto_num_classes) == (True, 5)
    win = _win(tmp_path, "dis_proj_auto_num_classes = 3\n")
    assert (win.dis_proj_auto, win.dis_proj_auto_num_classes) == (True, 3)
    # explicit thresholds turn it off
    win = _win(tmp_path, "dis_proj_min = 0.01\ndis_proj_max = 0.95\n")
    assert not win.dis_proj_auto


@pytest.mark.parametrize(
    "text, match",
    [
        ("dis_proj_auto = .true.\ndis_proj_min = 0.01\ndis_proj_max = 0.95\n", "incompatible"),
        ("dis_proj_min = 0.01\ndis_proj_max = 0.95\ndis_proj_auto_num_classes = 4\n", "disabled"),
        ("dis_proj_auto = .false.\ndis_proj_auto_num_classes = 4\n", "disabled"),
        ("dis_proj_auto_num_classes = 2\n", "between 3 and 8"),
        ("dis_proj_auto_num_classes = 9\n", "between 3 and 8"),
        ("dis_proj_min = 1.2\ndis_proj_max = 0.95\n", "not in"),
        ("dis_proj_min = 0.5\ndis_proj_max = 0.4\n", "below dis_proj_min"),
    ],
)
def test_win_dis_proj_auto_checks(tmp_path, text, match):
    """The checks of wannier90's w90_readwrite_read_dis_manifold."""
    with pytest.raises(ValueError, match=match):
        _win(tmp_path, text)


@pytest.mark.parametrize(
    "extra, match",
    [
        ("dis_proj_min = 0.01", "found dis_proj_min but not dis_proj_max"),
        ("dis_proj_max = 0.95", "found dis_proj_max but not dis_proj_min"),
        ("dis_proj_auto = .false.", "needs dis_proj_min and dis_proj_max"),
    ],
)
def test_projectability_windows_need_both_thresholds(tmp_path, extra, match):
    """dis_froz_proj: both thresholds or neither, and neither only with dis_proj_auto, as
    wannier90 checks them when it reads the win file; without dis_froz_proj, they are not
    used and not checked."""
    with pytest.raises(ValueError, match=match):
        _win(tmp_path, "dis_froz_proj = .true.\n" + extra + "\n")
    assert not _win(tmp_path, extra + "\n").dis_froz_proj


def test_dis_froz_proj_turns_the_projectability_windows_on(tmp_path, copy_inputs):
    """dis_froz_proj = .true. in the win file, and nothing else, decides it, as in wannier90."""
    for on in (False, True):
        d = tmp_path / str(on)
        d.mkdir()
        copy_inputs("Ni_atom_proj", d, dis_froz_proj=on)
        cwd = os.getcwd()
        try:
            os.chdir(d)
            wann = Wannierize(prefix="Ni_atom_proj", lsym=True, log_level="ERROR")
            assert wann.win.dis_froz_proj is on
            assert wann.projectability_disentangle is on
            wann.win.dis_num_iter = 1
            wann.win.num_iter = 0
            wann.run()
            assert hasattr(wann, "dis_proj_min_used") is on
        finally:
            os.chdir(cwd)


def _ni(tmp_path, copy_inputs, extra="", dis_froz_proj=True):
    copy_inputs("Ni_atom_proj", tmp_path, dis_froz_proj=dis_froz_proj)
    win = tmp_path / "Ni_atom_proj.win"
    win.write_text(win.read_text() + "\n" + extra + "\n")
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        wann = Wannierize(prefix="Ni_atom_proj", lsym=True, log_level="ERROR")
        assert wann.projectability_disentangle is dis_froz_proj
        return wann
    finally:
        os.chdir(cwd)


def test_arguments_take_precedence(tmp_path, copy_inputs):
    """An argument replaces its threshold; the other one comes from dis_proj_auto."""
    wann = _ni(tmp_path, copy_inputs)
    wann.dis_window_projectability(dis_proj_min=0.2)
    assert (wann.dis_proj_min_used, wann.dis_proj_max_used) == pytest.approx((0.2, 0.88281), abs=5e-6)


@pytest.mark.parametrize(
    "extra, kwargs, match, dis_froz_proj",
    [
        ("", dict(dis_proj_max=1.2), "not in", True),
        ("dis_proj_min = 0.1\ndis_proj_max = 0.9", dict(dis_proj_max=1.2), "not in", True),
        # dis_froz_proj with dis_proj_auto = .false. and no thresholds stops when the
        # win file is read; the method, called by itself, checks the same
        ("dis_proj_auto = .false.", dict(dis_proj_min=0.2), "needs dis_proj_min and dis_proj_max",
         False),
    ],
)
def test_arguments_are_checked(tmp_path, copy_inputs, extra, kwargs, match, dis_froz_proj):
    """An argument out of [0, 1] is refused rather than replaced by the win file, and one
    argument does not bring the automatic thresholds back with dis_proj_auto = .false."""
    wann = _ni(tmp_path, copy_inputs, extra, dis_froz_proj)
    with pytest.raises(ValueError, match=match):
        wann.dis_window_projectability(**kwargs)
