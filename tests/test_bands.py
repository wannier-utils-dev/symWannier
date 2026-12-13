"""Interpolated bands along kpoint_path (bands_plot), as wannier90's plot_interpolate_bands.

The references are wannier90.x 3.1's own files: restart = plot from symWannier's
prefix.chk, with bands_plot and use_ws_distance = .false.. Outside the test suite the
four files were found byte for byte the same for GaAs and diamond, Fe_atom_proj, Sn
(-s and -S) and Ni_atom_proj (-s), on paths with a break.
"""
import os
import re

import numpy as np
import pytest

from symwannier.eig import Eig
from symwannier.wannierize import Wannierize, _band_path, _fortran_e
from symwannier.win import Win

# GaAs_band.labelinfo.dat and GaAs_band.gnu written by wannier90.x 3.1
GAAS_LABELINFO = """\
L                               1         0.0000000000      0.5000000000      0.5000000000      0.5000000000
G                             101         0.9628045108      0.0000000000      0.0000000000      0.0000000000
X                             216         2.0745553977      0.5000000000      0.0000000000      0.5000000000
W                             274         2.6304308412      0.5000000000      0.2500000000      0.7500000000
L                             356         3.4165574324      0.5000000000      0.5000000000      0.5000000000
K                             427         4.0973630309      0.7500000000      0.3750000000      0.3750000000
G                             549         5.2765529177      0.0000000000      0.0000000000      0.0000000000
"""
GAAS_GNU = """\
set style data dots
set nokey
set xrange [0: 5.27655]
set yrange [ -6.10924 :  8.63169]
set arrow from  0.96280,  -6.10924 to  0.96280,   8.63169 nohead
set arrow from  2.07456,  -6.10924 to  2.07456,   8.63169 nohead
set arrow from  2.63043,  -6.10924 to  2.63043,   8.63169 nohead
set arrow from  3.41656,  -6.10924 to  3.41656,   8.63169 nohead
set arrow from  4.09736,  -6.10924 to  4.09736,   8.63169 nohead
set xtics ("L"  0.00000,"G"  0.96280,"X"  2.07456,"W"  2.63043,"L"  3.41656,"K"  4.09736,"G"  5.27655)
 plot "GaAs_band.dat"
"""


def read_band_dat(path):
    """[band, k, (x, E)] from prefix_band.dat."""
    blocks = open(path).read().split("\n  \n")
    return np.array([np.loadtxt(b.splitlines()) for b in blocks if b.strip()])


def run_gaas(tmp_path, copy_inputs):
    copy_inputs("GaAs", tmp_path)
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        wann = Wannierize(prefix="GaAs", lsym=True, log_level="WARNING")
        wann.run()
        eig = Eig(file_eig="GaAs.ieig", sym=wann.sym).eig
    finally:
        os.chdir(cwd)
    return wann, eig


def test_bands_gaas(tmp_path, copy_inputs):
    wann, eig = run_gaas(tmp_path, copy_inputs)
    out = tmp_path / wann.output_dir
    assert (out / "GaAs_band.labelinfo.dat").read_text() == GAAS_LABELINFO
    assert (out / "GaAs_band.gnu").read_text() == GAAS_GNU
    kpt = (out / "GaAs_band.kpt").read_text().splitlines()
    assert kpt[0] == "         549" and len(kpt) == 550
    assert kpt[1] == "    0.500000    0.500000    0.500000   1.0"

    bands = read_band_dat(out / "GaAs_band.dat")
    assert bands.shape == (4, 549, 2)
    assert np.all(np.diff(bands[0, :, 0]) >= 0)
    # GaAs has no disentanglement: at the path's points on the 4x4x4 mesh the bands
    # are those of the DFT calculation
    kpath = np.loadtxt(kpt[1:], usecols=(0, 1, 2))
    mesh = wann.kpts
    on_mesh = 0
    for ip, k in enumerate(kpath):
        d = (mesh - k) - np.round(mesh - k)
        ik = np.flatnonzero(np.all(np.abs(d) < 1e-8, axis=1))
        if len(ik):
            on_mesh += 1
            assert np.allclose(bands[:, ip, 1], np.sort(eig[ik[0]]), atol=2e-7)
    assert on_mesh >= 5   # L, G, X, W and the others of the path


def test_band_path_with_breaks():
    """Sb's path breaks twice (H_2 | H_0, S_0 | S_2); against wannier90.x's
    Sb_band.labelinfo.dat."""
    here = os.path.join(os.path.dirname(__file__), "inputs")
    win = Win(os.path.join(here, "Sb"))
    recip = 2 * np.pi * np.linalg.inv(win.unit_cell_cart).T
    path = _band_path(win.kpoint_path, recip, win.bands_num_points)
    ref = [("G", 1, 0.0), ("T", 101, 0.8382535323), ("H_2", 190, 1.5862259491),
           ("H_0", 191, 1.5862259491), ("L", 274, 2.2841869412), ("G", 379, 3.1645176566),
           ("S_0", 507, 4.2364648699), ("S_2", 508, 4.2364648699), ("F", 553, 4.6104510789),
           ("G", 673, 5.6150431055)]
    assert len(path["kpts"]) == 673
    assert [(l, i + 1) for l, i, _ in path["special"]] == [(l, i) for l, i, _ in ref]
    assert np.allclose([x for *_, x in path["special"]], [x for *_, x in ref], atol=1e-10)
    assert path["glabel"] == ["G", "T", "H_2|H_0", "L", "G", "S_0|S_2", "F", "G"]
    # a break: the next segment starts with a point of its own, at the same distance
    assert np.allclose(path["kpts"][189], [0.7586469078, 0.2413530922, 0.5])
    assert np.allclose(path["kpts"][190], [0.5, -0.2413530922, 0.2413530922])


def test_fortran_e():
    assert _fortran_e(0.0) == "  0.00000000E+00"
    assert _fortran_e(0.0083825353) == "  0.83825353E-02"
    assert _fortran_e(-5.971043) == " -0.59710430E+01"
    assert _fortran_e(9.999999999) == "  0.10000000E+02"
    assert _fortran_e(-0.0) == " -0.00000000E+00"


@pytest.mark.parametrize("keywords, message", [
    ("bands_plot = .true.\n", "needs a kpoint_path block"),
    ("bands_plot = .true.\nbands_plot_format = svg\n"
     "begin kpoint_path\nG 0 0 0 X 0.5 0 0\nend kpoint_path\n", "bands_plot_format"),
    ("bands_plot = .true.\nbands_num_points = 0\n"
     "begin kpoint_path\nG 0 0 0 X 0.5 0 0\nend kpoint_path\n", "bands_num_points"),
    ("bands_plot = .true.\n"
     "begin kpoint_path\nG 0 0 0 G 0 0 0\nG 0 0 0 X 0.5 0 0\nend kpoint_path\n", "no length"),
])
def test_bands_plot_input_errors(tmp_path, copy_inputs, keywords, message):
    copy_inputs("diamond", tmp_path)
    win = tmp_path / "diamond.win"
    win.write_text(win.read_text() + keywords)
    with pytest.raises(ValueError, match=message):
        Win(str(tmp_path / "diamond"))


# a path as wannier90.x 3.1 reads it ('x' in quotes): GaAs_band.labelinfo.dat with this path gave
# G 1, X 11, L 20, ABCDEFGHIJKLMNOPQRST 21 (at -0.0 0 0), W 32, and the tick L|ABCDEFGHIJKLMNOPQR
CASE_PATH = """bands_plot = .true.
bands_num_points = 10
begin kpoint_path
g 0.0 0.0 0.0  'x' 0.5 0.0 0.5
X 0.5 0.0 0.5  l 0.5 0.5 0.5
ABCDEFGHIJKLMNOPQRSTUVW -0.0 0.0 0.0  W 0.5 0.25 0.75
end kpoint_path
"""


def test_band_path_labels_as_wannier90(tmp_path, copy_inputs):
    """Labels in upper case (x and X are one point) and cut to 20 characters; -0.0 kept."""
    copy_inputs("GaAs", tmp_path)
    win = tmp_path / "GaAs.win"
    text = re.sub(r"(?is)begin kpoint_path.*?end kpoint_path", "", win.read_text())
    text = re.sub(r"(?im)^\s*bands_plot\s*=.*$", "", text)
    win.write_text(text + CASE_PATH)
    w = Win(str(tmp_path / "GaAs"))
    recip = 2 * np.pi * np.linalg.inv(w.unit_cell_cart).T
    path = _band_path(w.kpoint_path, recip, w.bands_num_points)
    assert [(l, i + 1) for l, i, _ in path["special"]] == [
        ("G", 1), ("X", 11), ("L", 20), ("ABCDEFGHIJKLMNOPQRST", 21), ("W", 32)]
    assert path["glabel"] == ["G", "X", "L|ABCDEFGHIJKLMNOPQR", "W"]
    assert np.signbit(path["kpts"][20][0])
    assert "{:12.6f}".format(path["kpts"][20][0]) == "   -0.000000"


def test_short_first_segment_is_a_segment(tmp_path, copy_inputs):
    copy_inputs("diamond", tmp_path)
    win = tmp_path / "diamond.win"
    win.write_text(win.read_text() + "bands_plot = .true.\nbegin kpoint_path\n"
                   "G 0.5 0 0 X 0.500004 0 0\nend kpoint_path\n")
    assert len(Win(str(tmp_path / "diamond")).kpoint_path) == 1
