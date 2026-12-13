"""The lattice vectors R of prefix_hr.dat, as wannier90's hamiltonian_wigner_seitz.

The references are the R vectors and degeneracies of the prefix_hr.dat that
wannier90.x 3.1 writes (restart = plot, write_hr) from symWannier's prefix.chk. Before
the fix symWannier kept a point when its distance was within 1e-5 Ang^2 of the
smallest one, where wannier90 takes ws_distance_tol = 1e-5 Ang: Sb had 91 vectors
instead of 77 and graphene 43 instead of 39, and the interpolated bands moved by up
to 0.18 eV (Sb) and 0.017 eV (graphene).
"""
import shutil
import types

import numpy as np
import pytest

from symwannier.wannierize import Wannierize
from symwannier.win import Win

SB_NDEGEN = "12121111422241111111211121111212111121112111121211112111211111114222411112121"
SB_IRVEC = [
    [-3, 1, 1], [-2, 0, 0], [-2, 0, 1], [-2, 0, 2], [-2, 1, -1], [-2, 1, 0], [-2, 1, 1],
    [-2, 1, 2], [-2, 2, -2], [-2, 2, -1], [-2, 2, 0], [-2, 2, 1], [-2, 2, 2], [-1, -1, 0],
    [-1, -1, 1], [-1, -1, 2], [-1, 0, -1], [-1, 0, 0], [-1, 0, 1], [-1, 0, 2], [-1, 1, -2],
    [-1, 1, -1], [-1, 1, 0], [-1, 1, 1], [-1, 1, 2], [-1, 2, -2], [-1, 2, -1], [-1, 2, 0],
    [-1, 2, 1], [0, -2, 0], [0, -2, 1], [0, -2, 2], [0, -1, -1], [0, -1, 0], [0, -1, 1],
    [0, -1, 2], [0, 0, -2], [0, 0, -1], [0, 0, 0], [0, 0, 1], [0, 0, 2], [0, 1, -2],
    [0, 1, -1], [0, 1, 0], [0, 1, 1], [0, 2, -2], [0, 2, -1], [0, 2, 0], [1, -2, -1],
    [1, -2, 0], [1, -2, 1], [1, -2, 2], [1, -1, -2], [1, -1, -1], [1, -1, 0], [1, -1, 1],
    [1, -1, 2], [1, 0, -2], [1, 0, -1], [1, 0, 0], [1, 0, 1], [1, 1, -2], [1, 1, -1],
    [1, 1, 0], [2, -2, -2], [2, -2, -1], [2, -2, 0], [2, -2, 1], [2, -2, 2], [2, -1, -2],
    [2, -1, -1], [2, -1, 0], [2, -1, 1], [2, 0, -2], [2, 0, -1], [2, 0, 0], [3, -1, -1]]

GRAPHENE_NDEGEN = "211211111111111121111121111111111112112"
GRAPHENE_IRVEC = [
    [-3, -3, 0], [-3, -2, 0], [-3, -1, 0], [-3, 0, 0], [-2, -4, 0], [-2, -3, 0], [-2, -2, 0],
    [-2, -1, 0], [-2, 0, 0], [-2, 1, 0], [-1, -3, 0], [-1, -2, 0], [-1, -1, 0], [-1, 0, 0],
    [-1, 1, 0], [-1, 2, 0], [0, -3, 0], [0, -2, 0], [0, -1, 0], [0, 0, 0], [0, 1, 0],
    [0, 2, 0], [0, 3, 0], [1, -2, 0], [1, -1, 0], [1, 0, 0], [1, 1, 0], [1, 2, 0],
    [1, 3, 0], [2, -1, 0], [2, 0, 0], [2, 1, 0], [2, 2, 0], [2, 3, 0], [2, 4, 0],
    [3, 0, 0], [3, 1, 0], [3, 2, 0], [3, 3, 0]]


def irvec(win_path):
    w = types.SimpleNamespace(win=Win(str(win_path)[:-4]), nnkp=None)
    Wannierize.calc_irvec(w)
    return w.irvec, w.ndegen


@pytest.mark.parametrize("material, ref_irvec, ref_ndegen", [
    ("Sb", SB_IRVEC, SB_NDEGEN),
    ("graphene", GRAPHENE_IRVEC, GRAPHENE_NDEGEN),
], ids=["Sb", "graphene"])
def test_irvec_as_wannier90(test_data_dir, tmp_path, material, ref_irvec, ref_ndegen):
    shutil.copy(test_data_dir / f"{material}.win", tmp_path)
    r, ndegen = irvec(tmp_path / f"{material}.win")
    np.testing.assert_array_equal(r, ref_irvec)
    np.testing.assert_array_equal(ndegen, [int(c) for c in ref_ndegen])


def test_ws_distance_tol_is_read(test_data_dir, tmp_path):
    # 1e-5 Ang^2, the old tolerance on the squared distance, brings back Sb's 91 vectors
    shutil.copy(test_data_dir / "Sb.win", tmp_path)
    with open(tmp_path / "Sb.win", "a") as fp:
        fp.write("ws_distance_tol = 0.0031623\n")
    r, ndegen = irvec(tmp_path / "Sb.win")
    assert len(r) == 91
    assert abs(np.sum(1 / ndegen) - 64) < 1e-8


# wannier90.x 3.1 takes "1,0,0" as 1 in all three directions (it counts the values
# by the blanks), and stops on "1 0 0" and "1, 0, 0"
@pytest.mark.parametrize("value, expected", [("1", [1, 1, 1]), ("3 2, 1", [3, 2, 1]),
                                             ("1,0,0", [1, 1, 1])])
def test_ws_search_size(test_data_dir, tmp_path, value, expected):
    shutil.copy(test_data_dir / "Sb.win", tmp_path)
    with open(tmp_path / "Sb.win", "a") as fp:
        fp.write("ws_search_size = {}\n".format(value))
    win = Win(str(tmp_path / "Sb"))
    np.testing.assert_array_equal(win.ws_search_size, expected)
    # the search size does not change the cell for this lattice
    r, _ = irvec(tmp_path / "Sb.win")
    np.testing.assert_array_equal(r, SB_IRVEC)


@pytest.mark.parametrize("value", ["0", "2 2", "-1 2 2", "1 0 0", "1, 0, 0", "1,0 0"])
def test_ws_search_size_errors(test_data_dir, tmp_path, value):
    shutil.copy(test_data_dir / "Sb.win", tmp_path)
    with open(tmp_path / "Sb.win", "a") as fp:
        fp.write("ws_search_size = {}\n".format(value))
    with pytest.raises(ValueError):
        Win(str(tmp_path / "Sb"))


def test_irvec_found_again_for_another_lattice():
    def obj(a):
        win = types.SimpleNamespace(unit_cell_cart=a, mp_grid=np.array([4, 4, 1]),
                                    ws_search_size=np.array([2, 2, 2]), ws_distance_tol=1e-5)
        return types.SimpleNamespace(win=win, nnkp=None)
    square = np.diag([3.0, 3.0, 3.0])
    triangular = np.array([[3.0, 0, 0], [-1.5, 1.5 * np.sqrt(3), 0], [0, 0, 3.0]])
    fresh = obj(triangular)
    Wannierize.calc_irvec(fresh)
    w = obj(square)
    Wannierize.calc_irvec(w)
    assert len(w.irvec) == 25
    w.win.unit_cell_cart = triangular
    Wannierize.calc_irvec(w)
    assert len(w.irvec) == 19
    np.testing.assert_array_equal(w.irvec, fresh.irvec)
    np.testing.assert_array_equal(w.ndegen, fresh.ndegen)
