"""prefix_hr_irr.h5 (experimental, HDF5): H(R) of -S by its irreducible blocks, and
symwannier expand-hr, which writes prefix_hr.dat from it."""
import json
import os
import sys

import shutil

import numpy as np
import pytest

h5py = pytest.importorskip("h5py")

from symwannier.wannierize import main
from symwannier import hr_irr


def _read_hr(file_name):
    """The lines of hr.dat after the first: the header numbers, and (R, i, j, H)."""
    lines = [l.split() for l in open(file_name).read().split("\n")[1:] if l.strip()]
    head = [l for l in lines if len(l) != 7]
    rows = [l for l in lines if len(l) == 7]
    index = [l[:5] for l in rows]
    ham = np.array([float(l[5]) + 1j * float(l[6]) for l in rows])
    return head, index, ham


def _run(tmp_path, copy_inputs, material, args):
    copy_inputs(material, tmp_path)
    here = os.getcwd()
    try:
        os.chdir(tmp_path)
        main(args + [material])
    finally:
        os.chdir(here)
    return tmp_path / "symwan_sa"


def _relation_holds(data, ham):
    """The largest violation, over every operation alone, of
    H_ij(R) = sum_lm conj(D_li) D_mj H_lm(R s + T_b - T_a) (conjugated with time
    reversal), written out element by element: it pins the convention of D, s and
    the shifts T against H(R) of a run."""
    symm, mp_grid = data["symm"], data["mp_grid"]
    site = np.zeros(symm.num_wann, dtype=int)
    for a, orb in enumerate(symm.orbitals):
        site[orb] = a
    worst = 0.0
    for g in range(symm.nsym):
        D = symm.D[g]
        for R in np.ndindex(*mp_grid):
            for i in range(symm.num_wann):
                for j in range(symm.num_wann):
                    Rp = np.mod(np.array(R) @ symm.s[g] + symm.shift[g, site[j]] - symm.shift[g, site[i]], mp_grid)
                    rhs = D[:, i].conj() @ ham[tuple(Rp)] @ D[:, j]
                    if symm.t_rev[g]:
                        rhs = rhs.conj()
                    worst = max(worst, abs(ham[R][i, j] - rhs))
    return worst


@pytest.mark.parametrize("material, nblock, tol", [
    ("diamond", 28, 1e-12),         # four s functions on the bonds
    ("graphene", 62, 1e-9),         # its Amn was computed for centres of five decimals
    ("Sn", 8, 1e-12),               # spinors, sp3 on one site: complex D
    ("Fe_atom_proj", 13, 1e-12),    # spinors, magnetic: operations with time reversal
])
def test_expand_hr_gives_back_hr(tmp_path, copy_inputs, capsys, material, nblock, tol):
    """The blocks of prefix_hr_irr.h5 give back prefix_hr.dat: the same R vectors,
    degeneracies and indices, and H(R) to the precision of its symmetry; and the
    rebuilt H(R) obeys the relation of every operation of the file."""
    out = _run(tmp_path, copy_inputs, material, ["-S", "-H", "--write-hr-irr"])
    assert "{}_hr_irr.h5: {} blocks".format(material, nblock) in capsys.readouterr().out

    data = hr_irr.read(str(out / f"{material}_hr_irr.h5"))
    assert len(data["blocks"]) == nblock

    hr_irr.main(["-H", str(out / f"{material}_hr_irr.h5"), "-o", str(tmp_path / "back_hr.dat")])
    head, index, ham = _read_hr(out / f"{material}_hr.dat")
    head2, index2, ham2 = _read_hr(tmp_path / "back_hr.dat")
    assert head2 == head and index2 == index
    assert np.abs(ham2 - ham).max() < tol

    assert _relation_holds(data, data["ham"]) < 1e-12


def test_hr_irr_needs_site_symmetry(tmp_path, copy_inputs):
    with pytest.raises(ValueError, match="--write-hr-irr needs -S"):
        _run(tmp_path, copy_inputs, "diamond", ["-s", "--write-hr-irr"])


def test_hr_irr_refuses_a_hamiltonian_that_is_not_symmetric(tmp_path, copy_inputs):
    """Ni_atom_proj has a degenerate multiplet cut by num_bands inside the outer
    window, which (kept) leaves H(R) symmetric to 1e-4 eV only: its blocks cannot give it
    back, so prefix_hr_irr.h5 is not written, and the error comes after the other
    files are."""
    with pytest.raises(hr_irr.NotSymmetricError, match="below 86.1212 eV are reproduced by the symmetry expansion: set dis_win_max below this value"):
        _run(tmp_path, copy_inputs, "Ni_atom_proj", ["-S", "--write-hr-irr", "--keep-cut-bands"])
    out = tmp_path / "symwan_sa"
    assert not (out / "Ni_atom_proj_hr_irr.h5").exists()
    for name in ["hr.dat", "tb.dat", "wsvec.dat"]:
        assert (out / f"Ni_atom_proj_{name}").exists()


def test_hr_irr_of_ni_without_the_cut_bands(tmp_path, copy_inputs, capsys):
    """By default the cut bands are left out of the outer window at the k-points
    where they are cut: H(R) of the same inputs is symmetric."""
    out = _run(tmp_path, copy_inputs, "Ni_atom_proj", ["-S", "--write-hr-irr"])
    assert (tmp_path / "symwan_sa" / "Ni_atom_proj_hr_irr.h5").exists()
    out = capsys.readouterr().out
    dev = float(out.split("Ni_atom_proj_hr_irr.h5: ")[1].split("max deviation ")[1].split()[0])
    assert dev < 1e-8
    data = json.loads((tmp_path / "symwan_sa" / "Ni_atom_proj.json").read_text())
    assert data["parameters"]["num_bands_left_out"] > 0


def test_hr_irr_of_ni_with_the_outer_window_the_error_names(tmp_path, copy_inputs, capsys):
    """Ni_atom_proj with dis_win_max below the energy the error names (86.1212 eV):
    the cut multiplet leaves the outer window, H(R) is symmetric and the file is
    written."""
    copy_inputs("Ni_atom_proj", tmp_path)
    with open(tmp_path / "Ni_atom_proj.win", "a") as fp:
        fp.write("\ndis_win_max = 80.0\n")
    here = os.getcwd()
    try:
        os.chdir(tmp_path)
        main(["-S", "-H", "--write-hr-irr", "Ni_atom_proj"])
    finally:
        os.chdir(here)
    out = capsys.readouterr().out
    dev = float(out.split("Ni_atom_proj_hr_irr.h5: ")[1].split("max deviation ")[1].split()[0])
    assert dev < 1e-10
    data = hr_irr.read(str(tmp_path / "symwan_sa" / "Ni_atom_proj_hr_irr.h5"))
    head, index, ham = _read_hr(tmp_path / "symwan_sa" / "Ni_atom_proj_hr.dat")
    hr_irr.main(["-H", str(tmp_path / "symwan_sa" / "Ni_atom_proj_hr_irr.h5"), "-o", str(tmp_path / "back_hr.dat")])
    head2, index2, ham2 = _read_hr(tmp_path / "back_hr.dat")
    assert head2 == head and index2 == index and np.abs(ham2 - ham).max() < 1e-12
    assert len(data["blocks"]) == 8


def _toy(D, s=None, t_rev=None, shift=None, nsite=1, nwann=2):
    """A SiteSymmetry of one site, with the operations of the matrices D."""
    nsym = len(D)
    s = np.array([np.eye(3, dtype=int)] * nsym) if s is None else s
    return hr_irr.SiteSymmetry(s, np.zeros((nsym, 3)), np.zeros(nsym, dtype=int) if t_rev is None else t_rev,
                               D, [list(range(nwann))], [[0, 0, 0]], np.zeros((nsym, 1), dtype=int),
                               np.zeros((nsym, 1, 3), dtype=int) if shift is None else shift)


def _write_toy(path, symm, ham, mp_grid):
    irvec = np.array(list(np.ndindex(*mp_grid)))
    return hr_irr.write(str(path), symm, ham, irvec, np.ones(len(irvec), dtype=int),
                        mp_grid, "test", use_ws_distance=False)


def test_hr_irr_sees_an_operation_that_keeps_a_block_in_place(tmp_path):
    """An operation that takes a block to itself (here it swaps the two functions of
    the site) must leave its value unchanged: diag(1, 2) on R = 0 breaks it, though
    every block is reached from the stored one."""
    swap = np.array([np.eye(2), [[0, 1], [1, 0]]], dtype=complex)
    symm = _toy(swap)
    ham = np.zeros((1, 1, 1, 2, 2), dtype=complex)
    ham[0, 0, 0] = np.diag([1.0, 2.0])
    with pytest.raises(hr_irr.NotSymmetricError, match=r"deviation 5.0e-01 eV"):
        _write_toy(tmp_path / "x_hr_irr.h5", symm, ham, (1, 1, 1))
    assert not (tmp_path / "x_hr_irr.h5").exists()
    ham[0, 0, 0] = [[1.5, 0.2], [0.2, 1.5]]
    reps, dev = _write_toy(tmp_path / "x_hr_irr.h5", symm, ham, (1, 1, 1))
    assert len(reps) == 1 and dev < 1e-15


def test_hr_irr_sees_a_block_that_must_be_hermitian(tmp_path):
    """With mp_grid 2, R = (1, 0, 0) is -R modulo the mesh, so H(R) is Hermitian
    there by H(-R) = H(R)^dagger alone."""
    symm = _toy(np.array([np.eye(1)], dtype=complex), nwann=1)
    ham = np.zeros((2, 1, 1, 1, 1), dtype=complex)
    ham[0, 0, 0] = 1.0
    ham[1, 0, 0] = 0.3 + 0.1j
    with pytest.raises(hr_irr.NotSymmetricError):
        _write_toy(tmp_path / "x_hr_irr.h5", symm, ham, (2, 1, 1))
    ham[1, 0, 0] = 0.3
    reps, dev = _write_toy(tmp_path / "x_hr_irr.h5", symm, ham, (2, 1, 1))
    assert len(reps) == 2 and dev == 0


def test_hr_irr_order_three_with_complex_matrices_and_shifts(tmp_path):
    """A threefold axis (x, y, z) -> (y, z, x) acting on three sites, each with one
    function, with a complex phase in D and lattice shifts: H(R) made symmetric by
    the relation goes through the file unchanged, and a perturbed one is refused."""
    c3 = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]])        # x s = (x3, x1, x2)
    s = np.array([np.eye(3, dtype=int), c3, c3 @ c3])
    w = np.exp(2j * np.pi / 3)
    perm = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=complex)  # site a -> a + 1
    D = np.array([np.eye(3), w * perm, w**2 * perm @ perm])
    image = np.array([[0, 1, 2], [1, 2, 0], [2, 0, 1]])
    # centres in different cells, so that x_a s = x_A + T with T != 0
    centres = np.array([[0.1, 0.2, 0.3], [0.2, -0.7, 0.1], [0.3, 0.1, 1.2]])
    shift = np.array([[np.round(centres[a] @ s[g] - centres[image[g, a]]) for a in range(3)]
                      for g in range(3)]).astype(int)
    assert np.abs(shift).sum() > 0
    symm = hr_irr.SiteSymmetry(s, np.zeros((3, 3)), np.zeros(3, dtype=int), D, [[0], [1], [2]],
                               centres, image, shift)
    mp_grid = (3, 3, 3)
    rng = np.random.default_rng(7)
    raw = rng.normal(size=mp_grid + (3, 3)) + 1j * rng.normal(size=mp_grid + (3, 3))
    blocks = {(a, b, R): raw[R][a:a + 1, b:b + 1] for R in np.ndindex(*mp_grid)
              for a in range(3) for b in range(3)}
    # the mean over every route is the symmetric part of raw
    total = np.zeros_like(raw)
    for (a, b, R), X in blocks.items():
        for (A, B, Rp), Y in symm._routes(a, b, R, X, mp_grid):
            total[Rp][A, B] += Y[0, 0]
    ham = total / 6
    irvec = np.array(list(np.ndindex(*mp_grid)))
    reps, dev = hr_irr.write(str(tmp_path / "x_hr_irr.h5"), symm, ham, irvec,
                             np.ones(27, dtype=int), mp_grid, "test", use_ws_distance=False)
    assert dev < 1e-14
    data = hr_irr.read(str(tmp_path / "x_hr_irr.h5"))
    back, spread = data["symm"].expand(data["blocks"], mp_grid)
    assert np.abs(back - ham).max() < 1e-14 and spread < 1e-14
    assert _relation_holds(data, back) < 1e-14
    ham[1, 2, 0, 0, 1] += 1e-5
    with pytest.raises(hr_irr.NotSymmetricError):
        hr_irr.write(str(tmp_path / "y_hr_irr.h5"), symm, ham, irvec,
                     np.ones(27, dtype=int), mp_grid, "test", use_ws_distance=False)


def _set(f, path, x):
    """Replace the dataset at path by x."""
    del f[path]
    f.create_dataset(path, data=np.asarray(x))


def _broken(tmp_path, change):
    """A copy of x_hr_irr.h5 changed by change(f), f open for writing."""
    shutil.copy(tmp_path / "x_hr_irr.h5", tmp_path / "y_hr_irr.h5")
    with h5py.File(tmp_path / "y_hr_irr.h5", "r+") as f:
        change(f)
    return str(tmp_path / "y_hr_irr.h5")


@pytest.mark.parametrize("change, message", [
    (lambda f: f.attrs.__setitem__("version", 2), "format version 2"),
    (lambda f: f.attrs.__setitem__("format", "other"), "is not a"),
    (lambda f: (_set(f, "hamiltonian/blocks", [[1, 1, 0, 0, 0], [1, 1, 1, 0, 0], [1, 1, 1, 0, 0]]),
                _set(f, "hamiltonian/offsets", [0, 1, 2, 3]),
                _set(f, "hamiltonian/values", [[1.0, 0], [0.3, 0], [0.3, 0]])), "given twice"),
    (lambda f: (_set(f, "hamiltonian/blocks", np.zeros((0, 5), dtype=int)),
                _set(f, "hamiltonian/offsets", [0]),
                _set(f, "hamiltonian/values", np.zeros((0, 2)))), "do not cover"),
    (lambda f: (_set(f, "rvectors/R", [[0, 0, 0], [1, 0, 0], [0, 0, 5]]),
                _set(f, "rvectors/ndegen", [1, 1, 1])), "R vectors"),
    (lambda f: _set(f, "symmetry/D", 2 * f["symmetry/D"][()]), "not unitary"),
    (lambda f: _set(f, "symmetry/t_rev", [2]), "not 0 or 1"),
    (lambda f: _set(f, "symmetry/s", [-np.eye(3, dtype=int)]), "identity"),
    (lambda f: _set(f, "hamiltonian/values", [[1.0, 0], [np.nan, 0]]), "not finite"),
    (lambda f: f.attrs.__setitem__("use_ws_distance", 5), "use_ws_distance 5"),
    (lambda f: f.attrs.__delitem__("use_ws_distance"), "no attribute use_ws_distance"),
    (lambda f: f.__delitem__("sites/centres"), "no dataset sites/centres"),
    (lambda f: _set(f, "symmetry/shift", np.zeros((1, 3), dtype=int)), "has the shape"),
    (lambda f: _set(f, "hamiltonian/offsets", [0, 2, 2]), "has 2 values, not 1"),
    (lambda f: _set(f, "hamiltonian/values", f["hamiltonian/values"][()] * (1 + 1j)), "not of real numbers"),
    (lambda f: _set(f, "sites/centres", np.array([[b"0", b"0", b"0"]])), "not of real numbers"),
    (lambda f: f.attrs.__setitem__("version", 1.5), "attribute version"),
    (lambda f: f.attrs.__setitem__("num_wann", 1.5), "attribute num_wann"),
    (lambda f: f.attrs.__setitem__("use_ws_distance", "0"), "attribute use_ws_distance"),
    (lambda f: f.attrs.__setitem__("use_ws_distance", 0.5), "attribute use_ws_distance"),
    (lambda f: f.attrs.__setitem__("mp_grid", [2, 1]), "attribute mp_grid"),
    (lambda f: f.attrs.__setitem__("program", 3), "attribute program is not a string"),
])
def test_hr_irr_reader_refuses_a_broken_file(tmp_path, change, message):
    symm = _toy(np.array([np.eye(1)], dtype=complex), nwann=1)
    ham = np.zeros((2, 1, 1, 1, 1), dtype=complex)
    ham[0, 0, 0] = 1.0
    ham[1, 0, 0] = 0.3
    _write_toy(tmp_path / "x_hr_irr.h5", symm, ham, (2, 1, 1))
    assert hr_irr.read(str(tmp_path / "x_hr_irr.h5"))["blocks"]
    with pytest.raises(ValueError, match=message):
        hr_irr.read(_broken(tmp_path, change))


def test_hr_irr_writer_refuses_r_vectors_that_do_not_cover_the_mesh(tmp_path):
    """The writer checks the R list as the reader does, so it cannot write a file
    that the reader refuses."""
    symm = _toy(np.array([np.eye(1)], dtype=complex), nwann=1)
    ham = np.ones((1, 1, 1, 1, 1), dtype=complex)
    with pytest.raises(ValueError, match="do not cover the mesh once"):
        hr_irr.write(str(tmp_path / "x_hr_irr.h5"), symm, ham, np.zeros((1, 3), dtype=int),
                     np.array([2]), (1, 1, 1), "test", use_ws_distance=False)
    assert not (tmp_path / "x_hr_irr.h5").exists()


def test_hr_irr_writer_needs_use_ws_distance(tmp_path):
    """How H(k) is interpolated (use_ws_distance) is part of every file."""
    symm = _toy(np.array([np.eye(1)], dtype=complex), nwann=1)
    ham = np.ones((1, 1, 1, 1, 1), dtype=complex)
    with pytest.raises(ValueError, match="use_ws_distance is not given"):
        hr_irr.write(str(tmp_path / "x_hr_irr.h5"), symm, ham, np.zeros((1, 3), dtype=int),
                     np.ones(1, dtype=int), (1, 1, 1), "test")
    assert not (tmp_path / "x_hr_irr.h5").exists()


def test_hr_irr_reader_sees_a_damaged_file(tmp_path):
    """A byte changed in the stored values (as a bad copy would) is caught by the
    checksum of the dataset."""
    symm = _toy(np.array([np.eye(1)], dtype=complex), nwann=1)
    ham = np.zeros((2, 1, 1, 1, 1), dtype=complex)
    ham[0, 0, 0] = 1.0
    ham[1, 0, 0] = 0.3
    _write_toy(tmp_path / "x_hr_irr.h5", symm, ham, (2, 1, 1))
    with h5py.File(tmp_path / "x_hr_irr.h5", "r") as f:
        info = f["hamiltonian/values"].id.get_chunk_info(0)
    raw = bytearray((tmp_path / "x_hr_irr.h5").read_bytes())
    raw[info.byte_offset + info.size // 2] ^= 0xFF
    (tmp_path / "x_hr_irr.h5").write_bytes(bytes(raw))
    with pytest.raises(ValueError, match="cannot be read"):
        hr_irr.read(str(tmp_path / "x_hr_irr.h5"))


def test_hr_irr_reader_refuses_a_file_that_is_not_hdf5(tmp_path):
    (tmp_path / "x_hr_irr.h5").write_text("format symwannier_hr_irr\n")
    with pytest.raises(ValueError, match="not an HDF5 file"):
        hr_irr.read(str(tmp_path / "x_hr_irr.h5"))


def test_hr_irr_without_h5py_stops_before_the_run(tmp_path, copy_inputs, monkeypatch):
    monkeypatch.setitem(sys.modules, "h5py", None)
    with pytest.raises(ImportError, match=r"pip install symWannier\[hdf5\]"):
        _run(tmp_path, copy_inputs, "diamond", ["-S", "--write-hr-irr"])
    assert not (tmp_path / "symwan_sa" / "diamond_hr.dat").exists()


def test_show_hr(tmp_path, copy_inputs, capsys):
    """show-hr prints the header, the sites, the operations and the blocks; with
    --block, one block of H(R), also one that is not stored, equal to hr.dat."""
    out = _run(tmp_path, copy_inputs, "diamond", ["-S", "-H", "--write-hr-irr"])
    capsys.readouterr()
    hr_irr.main_show([str(out / "diamond_hr_irr.h5")])
    text = capsys.readouterr().out
    assert "format           symwannier_hr_irr version 1" in text
    assert "blocks           28 (28 of the 1024 H_ij(R mod mp_grid))" in text
    assert "symmetry: 96 operations" in text
    _, index, ham = _read_hr(out / "diamond_hr.dat")
    data = hr_irr.read(str(out / "diamond_hr_irr.h5"))
    stored = {(a + 1, b + 1) + R for a, b, R in data["blocks"]}
    for key in [(1, 1, 0, 0, 0), (2, 3, 1, 0, -1), (4, 1, -1, 1, 1)]:
        hr_irr.main_show([str(out / "diamond_hr_irr.h5"), "--block", *map(str, key)])
        lines = capsys.readouterr().out.split("\n")[1:]
        i, j, re_, im_ = lines[0].split()
        row = index.index([str(v) for v in key[2:]] + [i, j])   # hr.dat: R, then row and column
        assert abs(float(re_) + 1j * float(im_) - ham[row]) < 1e-12
    assert any(key not in stored for key in [(2, 3, 1, 0, -1), (4, 1, -1, 1, 1)])


def test_expand_hr_does_not_overwrite(tmp_path, copy_inputs):
    out = _run(tmp_path, copy_inputs, "diamond", ["-S", "--write-hr-irr"])
    with pytest.raises(SystemExit):
        hr_irr.main([str(out / "diamond_hr_irr.h5")])
    os.remove(out / "diamond_hr.dat")
    hr_irr.main([str(out / "diamond_hr_irr.h5")])
    assert (out / "diamond_hr.dat").exists()


def test_hr_irr_refuses_operations_that_are_not_a_group(tmp_path):
    """A twofold axis without its square (the identity), and an operation whose
    fractional translation does not take the site to its image."""
    two = np.diag([-1, -1, 1])
    symm = _toy(np.array([np.eye(1)], dtype=complex), s=np.array([two]), nwann=1)
    with pytest.raises(ValueError, match="identity"):
        symm.validate()
    symm = _toy(np.array([np.eye(1)] * 2, dtype=complex), s=np.array([np.eye(3, dtype=int), two]), nwann=1)
    symm.validate()
    symm.ft[1] = [0.5, 0, 0]
    with pytest.raises(ValueError, match="does not take site 1"):
        symm.validate()


def test_hr_irr_refuses_values_that_are_not_finite(tmp_path):
    symm = _toy(np.array([np.eye(1)], dtype=complex), nwann=1)
    ham = np.full((1, 1, 1, 1, 1), np.nan, dtype=complex)
    with pytest.raises(ValueError, match="not finite"):
        _write_toy(tmp_path / "x_hr_irr.h5", symm, ham, (1, 1, 1))
    with pytest.raises(ValueError, match="not finite"):
        symm.expand({(0, 0, (0, 0, 0)): np.full((1, 1), np.inf)}, (1, 1, 1))


@pytest.mark.parametrize("change, message", [
    (lambda f: f.attrs.__setitem__("ws_distance_tol", np.nan), "ws_distance_tol"),
    (lambda f: f.attrs.__setitem__("ws_distance_tol", 0.0), "ws_distance_tol"),
    (lambda f: f.attrs.__setitem__("ws_search_size", [0, 0, 0]), "ws_search_size"),
    (lambda f: f.attrs.__setitem__("ws_search_size", [2, 2]), "ws_search_size"),
    (lambda f: f.attrs.__delitem__("ws_search_size"), "needs unit_cell_cart"),
    (lambda f: f.__delitem__("unit_cell_cart"), "needs unit_cell_cart"),
    (lambda f: _set(f, "unit_cell_cart", [[2.0, 0, 0], [0, 2, 0], [0, 0, 0]]), "unit_cell_cart is not"),
    (lambda f: _set(f, "wannier_centres", np.zeros((2, 3))), "wannier_centres does not"),
])
def test_hr_irr_reader_refuses_unusable_ws_distance_data(tmp_path, change, message):
    """With use_ws_distance true, the lattice, the centres and the two parameters
    must be there and usable."""
    symm = _toy(np.array([np.eye(1)], dtype=complex), nwann=1)
    ham = np.ones((1, 1, 1, 1, 1), dtype=complex)
    hr_irr.write(str(tmp_path / "x_hr_irr.h5"), symm, ham, np.zeros((1, 3), dtype=int),
                 np.ones(1, dtype=int), (1, 1, 1), "test", unit_cell_cart=np.eye(3) * 2,
                 wannier_centres=np.zeros((1, 3)), use_ws_distance=True, ws_search_size=(2, 2, 2),
                 ws_distance_tol=1e-5)
    assert hr_irr.read(str(tmp_path / "x_hr_irr.h5"))["use_ws_distance"] is True
    with pytest.raises(ValueError, match=message):
        hr_irr.read(_broken(tmp_path, change))
