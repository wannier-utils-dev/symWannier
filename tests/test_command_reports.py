"""The console report of symwannier nnkp, expand and expand-hr: the head of
wannierize's report, its sections and the files written. The commands run as
from the shell, so that the report is what the console shows (pytest takes the
log records otherwise)."""
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from symwannier import make_nnkp

INPUTS = Path(__file__).parent / "inputs"
# the source of this checkout, not an installed symwannier
SRC = str(Path(__file__).resolve().parents[1] / "src")


def _sections(out):
    """The section titles of a report, in order."""
    return re.findall(r"^ +=+ (.+?) =+$", out, flags=re.M)


def _symwannier(path, *args):
    """Run symwannier ARGS in path; its stdout."""
    env = dict(os.environ, PYTHONPATH=SRC + os.pathsep + os.environ.get("PYTHONPATH", ""))
    r = subprocess.run([sys.executable, "-c", "from symwannier.cli import main; main()"] + list(args),
                       cwd=path, env=env, capture_output=True, text=True, check=True)
    return r.stdout


def _check_head_and_end(out, command):
    assert _sections(out)[0].startswith("symWannier ")
    assert re.search(r"^ +command +{}$".format(re.escape(command)), out, flags=re.M)
    assert re.search(r"^ +finished +\d{4}-\d\d-\d\d \d\d:\d\d:\d\d$", out, flags=re.M)


def test_nnkp_report(tmp_path):
    shutil.copy(INPUTS / "nnkp" / "triclinic.win", tmp_path)
    out = _symwannier(tmp_path, "nnkp", "-o", "out.nnkp", "triclinic")
    _check_head_and_end(out, "symwannier nnkp -o out.nnkp triclinic")
    assert _sections(out)[1:] == ["Input", "b-vectors", "Output"]
    assert "Reading triclinic.win" in out
    assert re.search(r"^ +shell +\|b\| \(1/Ang\) +vectors +weight \(Ang\^2\)$", out, flags=re.M)
    assert re.search(r"Output written:\n +out\.nnkp\n", out)


def test_ranges():
    assert make_nnkp._ranges([4, 5, 6, 1]) == "4-6, 1"
    assert make_nnkp._ranges([1, 2, 3, 7]) == "1-3, 7"


def test_expand_report(tmp_path, copy_inputs):
    copy_inputs("diamond", tmp_path)
    out = _symwannier(tmp_path, "expand", "--dmn", "diamond")
    _check_head_and_end(out, "symwannier expand --dmn diamond")
    assert _sections(out)[1:] == ["Input", "Output", "Timing [s]"]
    assert "Reading diamond.isym" in out
    files = re.search(r"Output written:\n((?: +\S+\n)+)", out).group(1).split()
    assert files == ["diamond.eig", "diamond.amn", "diamond.mmn", "diamond.dmn"]
    for name in files:
        assert (tmp_path / name).exists()
    # the timing has its steps, with the files under them
    for name in ["total", "read", "immn", "check bands", "write", "mmn", "dmn"]:
        assert re.search(r"^ +{} +\d+\.\d\d +\d+\.\d%$".format(name), out, flags=re.M), name


def test_expand_spn_report(tmp_path, copy_inputs):
    """With --spn, prefix.ispn is read with the other inputs and prefix.spn written."""
    copy_inputs("Sn", tmp_path)
    shutil.copy(INPUTS / "Sn.ispn.gz", tmp_path)   # read as Sn.ispn
    out = _symwannier(tmp_path, "expand", "--spn", "Sn")
    files = re.search(r"Output written:\n((?: +\S+\n)+)", out).group(1).split()
    assert files == ["Sn.eig", "Sn.amn", "Sn.mmn", "Sn.spn"]
    assert out.index("Reading spn file") < out.index("= Output =")
    assert (tmp_path / "Sn.spn").exists()


def test_report_also_when_logging_is_set_up(tmp_path, capsys):
    """A caller that has set up logging (here: only warnings, to nowhere) still
    gets the rows of the report, and its logging as it was."""
    import logging
    root = logging.getLogger()
    saved = root.handlers, root.level
    null = logging.NullHandler()
    root.handlers = [null]
    root.setLevel(logging.WARNING)
    shutil.copy(INPUTS / "nnkp" / "triclinic.win", tmp_path)
    here = os.getcwd()
    try:
        os.chdir(tmp_path)
        make_nnkp.main(["triclinic"])
        assert root.handlers == [null] and root.level == logging.WARNING
    finally:
        os.chdir(here)
        root.handlers, root.level = saved
    out = capsys.readouterr().out
    assert "Reading triclinic.win" in out and re.search(r"Output written:\n +triclinic\.nnkp\n", out)


def test_make_nnkp_result_is_json(tmp_path):
    import json
    shutil.copy(INPUTS / "nnkp" / "triclinic.win", tmp_path)
    info = make_nnkp.make_nnkp(str(tmp_path / "triclinic"))
    json.dumps({k: v for k, v in info.items() if k != "shells"})


def test_expand_hr_report(tmp_path, copy_inputs):
    pytest.importorskip("h5py")
    copy_inputs("diamond", tmp_path)
    _symwannier(tmp_path, "wannierize", "-S", "--write-hr-irr", "diamond")
    h5 = os.path.join("symwan_sa", "diamond_hr_irr.h5")
    out = _symwannier(tmp_path, "expand-hr", h5, "-o", "back_hr.dat")
    _check_head_and_end(out, "symwannier expand-hr {} -o back_hr.dat".format(h5))
    assert _sections(out)[1:] == ["Input", "Output"]
    for name, value in [("num_wann", 4), ("blocks", 28), ("R vectors", 93)]:
        assert re.search(r"^ +{} +{}$".format(name, value), out, flags=re.M), name
    assert re.search(r"Output written:\n +back_hr\.dat\n", out)
    assert (tmp_path / "back_hr.dat").exists()
