"""Where the output goes: wannier90's file names, in a directory of their own."""
import os

import numpy as np
import pytest

from symwannier.wannierize import Wannierize, main


def test_site_symmetry_writes_to_symwan_sa(run_wannier):
    """-S writes to symwan_sa/, not to symwan/ or next to the inputs."""
    wann, workdir = run_wannier("diamond", lsite_sym=True)

    assert (workdir / "symwan_sa" / "diamond_hr.dat").exists()
    assert (workdir / "symwan_sa" / "diamond_tb.dat").exists()
    assert not (workdir / "symwan").exists()
    assert not (workdir / "diamond_hr.dat").exists()
    for name in ("diamond_hr.dat", "diamond_tb.dat"):
        first = (workdir / "symwan_sa" / name).read_text().splitlines()[0]
        # wannier90's line, unchanged: TRIQS skips its five words to read hr.dat /
        # tb.dat, and TRIQS DFTTools takes a line of u.mat with two dots for data
        assert first.startswith(" written on ")
        assert len(first.split()) == 5 and "." not in first


def test_default_dir_is_next_to_the_inputs(tmp_path, copy_inputs):
    """With a prefix in another directory, symwan/ is made there, not in the cwd."""
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    copy_inputs("diamond", inputs)
    cwd = tmp_path / "elsewhere"
    cwd.mkdir()
    here = os.getcwd()
    try:
        os.chdir(cwd)
        Wannierize(prefix=os.path.join("..", "inputs", "diamond"), lsym=True, log_level="ERROR").run()
    finally:
        os.chdir(here)

    assert (inputs / "symwan" / "diamond_hr.dat").exists()
    assert (inputs / "symwan" / "diamond_tb.dat").exists()
    assert os.listdir(cwd) == []


def test_output_dir_option(tmp_path, copy_inputs):
    """--output-dir DIR writes there; '.' gives the place and names of wannier90.x."""
    copy_inputs("diamond", tmp_path)
    here = os.getcwd()
    try:
        os.chdir(tmp_path)
        main(["-s", "-H", "--output-dir", "out/run1", "diamond"])
        main(["-s", "-o", ".", "diamond"])
    finally:
        os.chdir(here)

    assert (tmp_path / "out" / "run1" / "diamond_hr.dat").exists()
    assert (tmp_path / "out" / "run1" / "diamond_tb.dat").exists()
    assert (tmp_path / "diamond_hr.dat").exists()
    assert (tmp_path / "diamond_tb.dat").exists()
    assert not (tmp_path / "symwan").exists()


def test_log_keeps_what_the_run_printed(tmp_path, copy_inputs):
    """main() keeps the output of the run in output_dir/prefix.log; the API does not."""
    copy_inputs("diamond", tmp_path)
    here = os.getcwd()
    try:
        os.chdir(tmp_path)
        main(["-s", "diamond"])
    finally:
        os.chdir(here)

    log = (tmp_path / "symwan" / "diamond.log").read_text()
    assert log.startswith(" symWannier ")
    assert " command: python wannierize.py -s diamond\n" in log
    assert "! Final:" in log
    assert log.rstrip().splitlines()[-1].startswith(" finished on ")


def test_log_keeps_the_error(tmp_path, copy_inputs):
    copy_inputs("diamond", tmp_path)
    os.remove(tmp_path / "diamond.immn")
    here = os.getcwd()
    try:
        os.chdir(tmp_path)
        with pytest.raises(FileNotFoundError):
            main(["-s", "diamond"])
    finally:
        os.chdir(here)

    log = (tmp_path / "symwan" / "diamond.log").read_text()
    assert "Traceback" in log and "FileNotFoundError" in log
    assert " finished on " not in log


def test_no_log_through_the_api(run_wannier):
    _, workdir = run_wannier("diamond", lsym=True)
    assert not (workdir / "symwan" / "diamond.log").exists()


def _xyz(path):
    lines = path.read_text().splitlines()
    rows = [(l.split()[0], [float(x) for x in l.split()[1:]]) for l in lines[2:]]
    return int(lines[0]), lines[1], rows


def test_centres_xyz(run_wannier):
    """write_xyz = .true. writes the centres and the atoms of atoms_frac, in Angstrom."""
    wann, workdir = run_wannier("diamond", lsym=True, win_extra="write_xyz = .true.")

    n, title, rows = _xyz(workdir / "symwan" / "diamond_centres.xyz")
    assert n == 4 + 2 == len(rows)
    assert title.startswith(" Wannier centres, written on ") and "symWannier" in title
    assert [r[0] for r in rows] == ["X"] * 4 + ["C"] * 2
    assert np.allclose([r[1] for r in rows[:4]], wann.r.real, atol=1e-8)
    frac = np.array([[-0.125, -0.125, -0.125], [0.125, 0.125, 0.125]])
    assert np.allclose([r[1] for r in rows[4:]], frac @ wann.nnkp.a, atol=1e-8)


def test_centres_xyz_atoms_cart(tmp_path, copy_inputs):
    """atoms_cart in Bohr, symbols in any case, species grouped in the order they
    first appear: as wannier90.x 3.1 writes the same win file (checked by hand)."""
    copy_inputs("diamond", tmp_path)
    win = tmp_path / "diamond.win"
    text = win.read_text()
    i, j = text.index("begin atoms_frac"), text.index("end atoms_frac") + len("end atoms_frac")
    win.write_text(text[:i] + "begin atoms_cart\nbohr\nc 1.0 2.0 3.0\nsi 1000.0 0.25 0.125\n"
                   "C -1.0 -2.0 -3.0\nend atoms_cart" + text[j:] + "\nwrite_xyz = .true.\n")
    here = os.getcwd()
    try:
        os.chdir(tmp_path)
        Wannierize(prefix="diamond", lsym=True, log_level="ERROR").run()
    finally:
        os.chdir(here)

    lines = (tmp_path / "symwan" / "diamond_centres.xyz").read_text().splitlines()
    assert lines[-3:] == [
        "C          0.52917721       1.05835442       1.58753163",
        "C         -0.52917721      -1.05835442      -1.58753163",
        "Si       529.17720859       0.13229430       0.06614715",
    ]
