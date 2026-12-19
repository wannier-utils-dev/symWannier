"""Where the output goes: wannier90's file names, in a directory of their own."""
import io
import logging
import os
import re
import subprocess
import sys

import numpy as np
import pytest

from symwannier.wannierize import Wannierize, _ConsoleHandler, _Tee, main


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
    assert re.match(r"    =+ symWannier \S+ =+\n", log)
    assert "\n    command    python wannierize.py -s diamond\n" in log
    assert "!   Final:" in log
    assert log.rstrip().splitlines()[-1].startswith("    finished   ")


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
    assert "finished   " not in log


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
    assert title.startswith(" Wannier centres, written by symWannier on ")
    assert [r[0] for r in rows] == ["X"] * 4 + ["C"] * 2
    assert np.allclose([r[1] for r in rows[:4]], wann.r.real, atol=1e-8)
    frac = np.array([[-0.125, -0.125, -0.125], [0.125, 0.125, 0.125]])
    assert np.allclose([r[1] for r in rows[4:]], frac @ wann.nnkp.a, atol=1e-8)


def test_centres_xyz_atoms_cart(tmp_path, copy_inputs):
    """atoms_cart in Bohr, symbols in any case, species grouped in the order they
    first appear: as wannier90.x 3.1 writes the same win file (checked by hand), with
    the Bohr of wannier90 v4 (CODATA 2022)."""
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
        "Si       529.17721054       0.13229430       0.06614715",
    ]


def test_log_gets_the_messages_whatever_logging_is_set_up(tmp_path, copy_inputs):
    """With a root logger already set to WARNING, basicConfig does nothing; the log
    still gets the INFO messages of the run, and the logging set up before main()
    and sys.stdout are as they were afterwards."""
    import logging
    import sys

    copy_inputs("diamond", tmp_path)
    root = logging.getLogger()
    handler = logging.NullHandler()
    root.addHandler(handler)
    root_level = root.level
    root.setLevel(logging.WARNING)
    stdout = sys.stdout
    here = os.getcwd()
    try:
        os.chdir(tmp_path)
        main(["-s", "diamond"])
    finally:
        os.chdir(here)
        root.removeHandler(handler)
        root.setLevel(root_level)

    assert "Output written to symwan/" in (tmp_path / "symwan" / "diamond.log").read_text()
    assert logging.getLogger("symwannier").level == logging.NOTSET
    assert not logging.getLogger("symwannier").handlers
    assert sys.stdout is stdout


def _run_xyz(tmp_path, copy_inputs, atoms_block, extra=""):
    copy_inputs("diamond", tmp_path)
    win = tmp_path / "diamond.win"
    text = win.read_text()
    i, j = text.index("begin atoms_frac"), text.index("end atoms_frac") + len("end atoms_frac")
    win.write_text(text[:i] + atoms_block + text[j:] + "\nwrite_xyz = .true.\n" + extra)
    here = os.getcwd()
    try:
        os.chdir(tmp_path)
        wann = Wannierize(prefix="diamond", lsym=True, log_level="ERROR")
        wann.run()
    finally:
        os.chdir(here)
    return wann, (tmp_path / "symwan" / "diamond_centres.xyz").read_text().splitlines()


def test_centres_xyz_labels(tmp_path, copy_inputs):
    """Grouped by the whole label, written with the element symbol (wannier90 3.1)."""
    block = ("begin atoms_frac\nC_a 0 0 0\nsi 0.5 0 0\nc_b 0 0.5 0\nFe1 0 0 0.5\n"
             "C_A 0.5 0.5 0\nend atoms_frac")
    _, lines = _run_xyz(tmp_path, copy_inputs, block)
    assert int(lines[0]) == 4 + 5
    assert [l.split()[0] for l in lines[6:]] == ["C", "C", "Si", "C", "Fe"]
    # C_a and C_A are one species, written together, before si
    assert [float(l.split()[1]) for l in lines[6:8]] == pytest.approx(
        [0.0, 0.5 * -1.613990], abs=1e-8)


def test_centres_xyz_without_atoms(tmp_path, copy_inputs):
    """wannier90 allows a win file without atoms; the file then has the centres only."""
    _, lines = _run_xyz(tmp_path, copy_inputs, "")
    assert int(lines[0]) == 4 and len(lines) == 2 + 4


def test_centres_xyz_translate_home_cell(tmp_path, copy_inputs):
    wann, lines = _run_xyz(tmp_path, copy_inputs, "begin atoms_frac\nC 0 0 0\nend atoms_frac",
                           "translate_home_cell = .true.\n")
    centres = np.array([[float(x) for x in l.split()[1:]] for l in lines[2:6]])
    frac = np.linalg.solve(wann.nnkp.a.T, centres.T).T
    assert np.all(frac > -1e-8) and np.all(frac < 1 + 1e-8)
    # the same points up to lattice vectors
    shift = np.linalg.solve(wann.nnkp.a.T, (centres - wann.r.real).T).T
    assert np.allclose(shift, np.round(shift), atol=1e-6)
    assert not np.allclose(centres, wann.r.real, atol=1e-6)   # something was moved


def test_main_leaves_an_unconfigured_root_logger_as_it_was(tmp_path, copy_inputs):
    """basicConfig gives main() its console output; the handler and level it set
    are taken back at the end."""
    import logging

    copy_inputs("diamond", tmp_path)
    root = logging.getLogger()
    saved = list(root.handlers), root.level
    for h in saved[0]:             # pytest's own, so that basicConfig acts
        root.removeHandler(h)
    root.setLevel(logging.WARNING)
    here = os.getcwd()
    try:
        os.chdir(tmp_path)
        main(["-s", "--log-level", "DEBUG", "diamond"])
        assert root.handlers == [] and root.level == logging.WARNING
    finally:
        os.chdir(here)
        for h in root.handlers[:]:
            root.removeHandler(h)
        for h in saved[0]:
            root.addHandler(h)
        root.setLevel(saved[1])


def test_options_are_keyword_only():
    """Only prefix is positional: Wannierize("diamond", True) is refused at once,
    instead of being read against an order of arguments that may change."""
    with pytest.raises(TypeError):
        Wannierize("diamond", True)


class _Recorder:
    """A stream that records what is written to it, and its flushes, in a shared list."""
    def __init__(self, name, events):
        self.name, self.events = name, events

    def write(self, text):
        if text.strip():
            self.events.append((self.name, text.strip()))
        return len(text)

    def flush(self):
        self.events.append((self.name, "flush"))


def test_console_messages_keep_their_order_with_the_report(monkeypatch):
    """INFO goes to stdout, where the report is printed, so that the two keep their
    order when stdout is a file; WARNING goes to stderr once stdout is flushed. The
    console passes by main()'s tee: the log file has a handler of its own."""
    events = []
    monkeypatch.setattr(sys, "stdout", _Recorder("out", events))
    monkeypatch.setattr(sys, "stderr", _Recorder("err", events))
    logger = logging.getLogger("symwannier.test_console")
    logger.propagate = False
    logger.setLevel(logging.INFO)
    handler = _ConsoleHandler()
    logger.addHandler(handler)
    try:
        print("== Input ==")
        logger.info("Reading diamond.isym")
        logger.warning("something is off")
        assert [e for e in events if e[1] != "flush"] == [
            ("out", "== Input =="), ("out", "Reading diamond.isym"), ("err", "WARNING: something is off")]
        warning = events.index(("err", "WARNING: something is off"))
        assert ("out", "flush") in events[:warning]

        log = io.StringIO()
        monkeypatch.setattr(sys, "stdout", _Tee(_Recorder("out", events), log))
        info = "Mmn: M(k+b,-b) = M(k,b)^dagger after the symmetry expansion, for all 8 bands"
        logger.info(info)
        assert events[-2:] == [("out", info), ("out", "flush")]
        assert log.getvalue() == ""
    finally:
        logger.removeHandler(handler)


@pytest.mark.parametrize("status, expected", [
    ((0, b""), "abc1234"), ((0, b" M src/x.py\n"), "abc1234-dirty"), ((128, b""), None)])
def test_git_commit(monkeypatch, status, expected):
    from symwannier import wannierize
    src = os.path.dirname(os.path.abspath(wannierize.__file__))
    answers = {"rev-parse --show-toplevel": (0, os.path.dirname(os.path.dirname(src)).encode()),
               "rev-parse --short=7 HEAD": (0, b"abc1234\n"),
               "status --porcelain --untracked-files=no": status}

    def run(cmd, **kwargs):
        code, out = answers[" ".join(cmd[3:])]
        return subprocess.CompletedProcess(cmd, code, stdout=out, stderr=b"")
    monkeypatch.setattr(wannierize.subprocess, "run", run)
    wannierize._git_commit.cache_clear()
    try:
        assert wannierize._git_commit() == expected
    finally:
        wannierize._git_commit.cache_clear()


def test_git_commit_without_git(monkeypatch):
    from symwannier import wannierize

    def no_git(*args, **kwargs):
        raise FileNotFoundError("git")
    monkeypatch.setattr(wannierize.subprocess, "run", no_git)
    wannierize._git_commit.cache_clear()
    try:
        assert wannierize._git_commit() is None
    finally:
        wannierize._git_commit.cache_clear()


def test_git_commit_of_this_checkout():
    from symwannier import wannierize
    src = os.path.dirname(os.path.abspath(wannierize.__file__))
    if not os.path.exists(os.path.join(src, "..", "..", ".git")):
        pytest.skip("symwannier is not imported from a git checkout")
    wannierize._git_commit.cache_clear()
    assert re.fullmatch(r"[0-9a-f]{7,}(-dirty)?", wannierize._git_commit())


def test_a_second_run_moves_the_previous_output_aside(tmp_path, copy_inputs, monkeypatch):
    copy_inputs("diamond", tmp_path)
    monkeypatch.chdir(tmp_path)
    main(["-s", "diamond"])
    first = (tmp_path / "symwan" / "diamond_hr.dat").read_text()
    main(["-s", "diamond"])
    main(["-s", "diamond"])
    assert (tmp_path / "symwan.1" / "diamond_hr.dat").read_text() == first
    assert (tmp_path / "symwan.2" / "diamond.log").exists()
    assert not (tmp_path / "symwan.3").exists()
    log = (tmp_path / "symwan" / "diamond.log").read_text()
    assert "\n    previous   symwan/ moved to symwan.2/\n" in log


def test_the_output_is_not_moved_from_the_input_directory(tmp_path, copy_inputs, monkeypatch):
    from symwannier.wannierize import _move_previous_output
    copy_inputs("diamond", tmp_path)
    monkeypatch.chdir(tmp_path)
    (tmp_path / "empty").mkdir()
    (tmp_path / "sub").mkdir()
    assert _move_previous_output("empty", "diamond") is None          # nothing in it
    assert _move_previous_output(".", "diamond") is None              # -o .
    monkeypatch.chdir(tmp_path / "sub")
    assert _move_previous_output("..", "../diamond") is None          # holds the inputs and cwd
    assert (tmp_path / "diamond.win").exists() and (tmp_path / "empty").is_dir()
