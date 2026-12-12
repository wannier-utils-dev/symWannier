"""Where the output goes: wannier90's file names, in a directory of their own."""
import os

import pytest

from symwannier.wannierize import Wannierize, main


def test_site_symmetry_writes_to_symwan_sa(run_wannier):
    """-S writes to symwan_sa/, not to symwan/ or next to the inputs, and says so."""
    wann, workdir = run_wannier("diamond", lsite_sym=True)

    assert (workdir / "symwan_sa" / "diamond_hr.dat").exists()
    assert (workdir / "symwan_sa" / "diamond_tb.dat").exists()
    assert not (workdir / "symwan").exists()
    assert not (workdir / "diamond_hr.dat").exists()
    for name in ("diamond_hr.dat", "diamond_tb.dat"):
        first = (workdir / "symwan_sa" / name).read_text().splitlines()[0]
        assert first.startswith(" written on ")
        assert "by symWannier" in first and "(-S --minimizer cg)" in first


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
    assert "(-s -H --minimizer cg)" in (tmp_path / "out" / "run1" / "diamond_hr.dat").read_text().splitlines()[0]
    assert (tmp_path / "diamond_hr.dat").exists()
    assert (tmp_path / "diamond_tb.dat").exists()
    assert not (tmp_path / "symwan").exists()


def test_options_are_keyword_only():
    """Only prefix is positional: Wannierize("diamond", True) is refused at once,
    instead of being read against an order of arguments that may change."""
    with pytest.raises(TypeError):
        Wannierize("diamond", True)
