"""Interpolated bands along kpoint_path (bands_plot), as wannier90's plot_interpolate_bands.

The references are wannier90.x's own files: restart = plot from symWannier's
prefix.chk, with bands_plot and write_hr, with use_ws_distance (its default) and
without. GaAs's win file is in Bohr: its references are those of wannier90.x 4.0.1,
whose Bohr (CODATA 2022) symWannier takes; the others are 3.1's. Outside the
test suite the four files and prefix_wsvec.dat were found byte for byte the same
for every input of tests/inputs (-s and -S), on paths with a break; for graphene's
6x6x1 mesh, after the k-points of the win file were written exactly (wannier90
takes 0.1666666667 for 1/6, symWannier the fraction).
"""
import hashlib
import itertools
import os
import re

import numpy as np
import pytest

from symwannier.eig import Eig
from symwannier.wannierize import Wannierize, _band_path, _fortran_e, _ws_shifts
from symwannier.win import Win

# GaAs_band.labelinfo.dat written by wannier90.x 4.0.1, and the special points and
# ranges of its GaAs_band.gnu (the same as those of 3.1 in their 5 decimals)
GAAS_LABELINFO = """\
L                               1         0.0000000000      0.5000000000      0.5000000000      0.5000000000
G                             101         0.9628045072      0.0000000000      0.0000000000      0.0000000000
X                             216         2.0745553901      0.5000000000      0.0000000000      0.5000000000
W                             274         2.6304308315      0.5000000000      0.2500000000      0.7500000000
L                             356         3.4165574198      0.5000000000      0.5000000000      0.5000000000
K                             427         4.0973630158      0.7500000000      0.3750000000      0.3750000000
G                             549         5.2765528982      0.0000000000      0.0000000000      0.0000000000
"""
GAAS_GNU_POINTS = [("L", "0.00000"), ("G", "0.96280"), ("X", "2.07456"), ("W", "2.63043"),
                   ("L", "3.41656"), ("K", "4.09736"), ("G", "5.27655")]
GAAS_GNU_YRANGE = ("-6.10924", "8.63169")


def read_band_dat(path):
    """[band, k, (x, E)] from prefix_band.dat."""
    blocks = open(path).read().split("\n  \n")
    return np.array([np.loadtxt(b.splitlines()) for b in blocks if b.strip()])


# GaAs_band.dat of wannier90.x 4.0.1, every 97th line, with use_ws_distance (the
# default) and without: [x, E] of band 1 at k-points 1, 98, ..., then band 2 ...
GAAS_BAND_LINES = list(range(0, 2201, 97))
GAAS_BAND_WS = """0.00000000E+00 -0.33467164E+01 0.93392037E+00 -0.51070433E+01 0.18715400E+01 -0.29117220E+01
0.28029952E+01 -0.26713943E+01 0.37329882E+01 -0.31429325E+01 0.46676270E+01 -0.40451687E+01
0.30809744E+00 0.19377631E+01 0.12431591E+01 0.62625585E+01 0.21799800E+01 0.81094467E+00
0.31097763E+01 0.11147756E+01 0.40398301E+01 0.10493788E+01 0.49769227E+01 0.57741115E+01
0.61619488E+00 0.72090180E+01 0.15525158E+01 0.58042500E+01 0.24866699E+01 0.42266041E+01
0.34165574E+01 0.64848388E+01 0.43486658E+01 0.36321010E+01
0.92429233E+00 0.76252713E+01 0.18618726E+01 0.50564050E+01 0.27934083E+01 0.48549421E+01
0.37233994E+01 0.60916002E+01 0.46579615E+01 0.68308908E+01"""
GAAS_BAND_NO_WS = """0.00000000E+00 -0.33467164E+01 0.93392037E+00 -0.51061108E+01 0.18715400E+01 -0.30008744E+01
0.28029952E+01 -0.26676401E+01 0.37329882E+01 -0.31051642E+01 0.46676270E+01 -0.40308745E+01
0.30809744E+00 0.20035265E+01 0.12431591E+01 0.62081344E+01 0.21799800E+01 0.81040045E+00
0.31097763E+01 0.10745651E+01 0.40398301E+01 0.87053625E+00 0.49769227E+01 0.57528381E+01
0.61619488E+00 0.72077292E+01 0.15525158E+01 0.58042660E+01 0.24866699E+01 0.42270673E+01
0.34165574E+01 0.64848388E+01 0.43486658E+01 0.38193688E+01
0.92429233E+00 0.76252137E+01 0.18618726E+01 0.50560166E+01 0.27934083E+01 0.47575900E+01
0.37233994E+01 0.60915037E+01 0.46579615E+01 0.68297963E+01"""
# sha256 of GaAs_wsvec.dat of wannier90.x 4.0.1 (the same as 3.1's) without its first line (the date)
GAAS_WSVEC_SHA256 = "2742df91afb10cbb1a97842a98d5afc8571e5d8e6d13d70ef9f50b017bf2539b"


def band_lines(path):
    """[x, E] of the lines GAAS_BAND_LINES of prefix_band.dat (the blank one left out)."""
    lines = open(path).read().split("\n")
    return np.array([lines[i].split() for i in GAAS_BAND_LINES if lines[i].strip()], dtype=float)


def run_gaas(tmp_path, copy_inputs, keywords=""):
    copy_inputs("GaAs", tmp_path)
    if keywords:
        with open(tmp_path / "GaAs.win", "a") as fp:
            fp.write(keywords)
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        wann = Wannierize(prefix="GaAs", lsym=True, log_level="WARNING")
        wann.run()
        eig = Eig(file_eig="GaAs.ieig", sym=wann.sym).eig
    finally:
        os.chdir(cwd)
    return wann, eig


def test_band_gnu_of_a_path_with_a_jump(tmp_path, copy_inputs):
    """The parts of the path on either side of a jump (X|K) are plotted apart."""
    copy_inputs("GaAs", tmp_path)
    win = tmp_path / "GaAs.win"
    text = win.read_text()
    start, end = text.index("Begin Kpoint_Path"), text.index("End Kpoint_Path")
    win.write_text(text[:start] + "Begin Kpoint_Path\n"
                   "L 0.5 0.5 0.5 G 0.0 0.0 0.0\n"
                   "G 0.0 0.0 0.0 X 0.5 0.0 0.5\n"
                   'K"1 0.75 0.375 0.375 G 0.0 0.0 0.0\n' + text[end:])
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        wann = Wannierize(prefix="GaAs", lsym=True, log_level="WARNING")
        wann.run()
    finally:
        os.chdir(cwd)
    gnu = (tmp_path / wann.output_dir / "GaAs_band.gnu").read_text()
    assert '\nset xtics ("L" x0, "G" x1, "X|K\\"1" x2, "G" x3)\n' in gnu
    bands = read_band_dat(tmp_path / wann.output_dir / "GaAs_band.dat")
    jump = int(np.flatnonzero(np.diff(bands[0, :, 0]) == 0)[0]) + 1
    assert gnu.endswith('\nplot "GaAs_band.dat" every ::0::{} with lines lc rgb "black", \\\n'
                        '     "" every ::{}::{} with lines lc rgb "black"\n'
                        .format(jump - 1, jump, bands.shape[1] - 1))


def test_bands_gaas(tmp_path, copy_inputs):
    wann, eig = run_gaas(tmp_path, copy_inputs)
    out = tmp_path / wann.output_dir
    assert (out / "GaAs_band.labelinfo.dat").read_text() == GAAS_LABELINFO
    gnu = (out / "GaAs_band.gnu").read_text()
    for i, (label, x) in enumerate(GAAS_GNU_POINTS):
        assert "\nx{} = {}    # {}\n".format(i, x, label) in gnu
    assert "\nxmin = x0\nxmax = x6\nymin = {}\nymax = {}\n".format(*GAAS_GNU_YRANGE) in gnu
    assert '\nset xtics ("L" x0, "G" x1, "X" x2, "W" x3, "L" x4, "K" x5, "G" x6)\n' in gnu
    assert [l for l in gnu.splitlines() if l.startswith("set arrow")] == [
        "set arrow from x{0}, ymin to x{0}, ymax nohead".format(i) for i in range(1, 6)]
    assert gnu.endswith('\nplot "GaAs_band.dat" with lines lc rgb "black"\n')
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

    # use_ws_distance, wannier90's default: against wannier90.x's band.dat and wsvec.dat
    ref = np.array(GAAS_BAND_WS.split(), dtype=float).reshape(-1, 2)
    assert np.allclose(band_lines(out / "GaAs_band.dat"), ref, rtol=0, atol=2e-7)
    wsvec = (out / "GaAs_wsvec.dat").read_text().split("\n", 1)
    assert re.fullmatch(r"## written on \d\d\w{3}\d{4} at \d\d:\d\d:\d\d  with use_ws_distance=\.true\.", wsvec[0])
    assert hashlib.sha256(wsvec[1].encode()).hexdigest() == GAAS_WSVEC_SHA256


def test_bands_gaas_without_ws_distance(tmp_path, copy_inputs):
    wann, _ = run_gaas(tmp_path, copy_inputs, "use_ws_distance = .false.\n")
    out = tmp_path / wann.output_dir
    ref = np.array(GAAS_BAND_NO_WS.split(), dtype=float).reshape(-1, 2)
    assert np.allclose(band_lines(out / "GaAs_band.dat"), ref, rtol=0, atol=2e-7)
    # as wannier90 writes it then: one shift, 0, for every R and pair
    wsvec = (out / "GaAs_wsvec.dat").read_text().splitlines()
    assert wsvec[0].endswith("  with use_ws_distance=.false.")
    assert wsvec[1:4] == ["   -3    1    1    1    1", "    1", "    0    0    0"]
    assert len(wsvec) == 1 + 3 * len(wann.ndegen) * wann.num_wann**2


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


def _ws_shifts_w90(r, a, mp_grid, size, tol):
    """wannier90's R_wz_sc for one vector r (Angstrom), loop by loop: the shifts of
    use_ws_distance in lattice vectors."""
    ainv = np.linalg.inv(a)
    loops = [range(-size[d] - 1, size[d] + 2) for d in range(3)]
    r_bz, d2_bz, t_bz = r, r @ r, np.zeros(3, dtype=int)
    f = r @ ainv
    for n in itertools.product(*loops):
        t = np.array(n) * mp_grid
        rt = (f + t) @ a
        if rt @ rt < d2_bz:
            r_bz, d2_bz, t_bz = rt, rt @ rt, t
    if d2_bz < tol**2:
        return [t_bz]
    f = r_bz @ ainv
    found = []
    for n in itertools.product(*loops):
        t = np.array(n) * mp_grid
        rt = (f + t) @ a
        if abs(np.sqrt(rt @ rt) - np.sqrt(d2_bz)) < tol:
            found.append(t_bz + t)
    return found


@pytest.mark.parametrize("mp_grid, size", [((4, 4, 3), (2, 2, 2)), ((3, 1, 2), (1, 3, 2))])
def test_ws_shifts_as_wannier90(mp_grid, size):
    """Shifts of use_ws_distance, against a loop-by-loop transcription of wannier90's
    ws_translate_dist, for centres outside the home cell, a mesh of one in a direction,
    a nondefault ws_search_size, ties (a square lattice), and the search in chunks."""
    a = np.array([[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.3, 0.4, 3.1]])
    centres = np.array([[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [-2.7, 3.9, 4.2], [0.5, -1.2, 7.0]])
    rng = np.random.default_rng(1)
    irvec = np.array(list(itertools.product(range(-2, 3), range(-1, 2), range(-1, 2))))
    irvec = irvec[rng.permutation(len(irvec))]
    tol = 1e-5
    mp_grid, size = np.array(mp_grid), np.array(size)

    ndeg, shifts = _ws_shifts(irvec, centres, a, mp_grid, size, tol)
    assert ndeg.shape == (len(irvec), len(centres), len(centres))
    assert len(shifts) == ndeg.sum()
    assert ndeg.max() > 1
    pos = 0
    for ir, r in enumerate(irvec):
        for i, j in itertools.product(range(len(centres)), repeat=2):
            ref = _ws_shifts_w90(-centres[i] + (r @ a + centres[j]), a, mp_grid, size, tol)
            assert ndeg[ir, i, j] == len(ref)
            np.testing.assert_array_equal(shifts[pos:pos + len(ref)], ref)
            pos += len(ref)

    for chunk in (1, 17, 100):
        ndeg_c, shifts_c = _ws_shifts(irvec, centres, a, mp_grid, size, tol, chunk=chunk)
        np.testing.assert_array_equal(ndeg_c, ndeg)
        np.testing.assert_array_equal(shifts_c, shifts)
