"""What a run of wannierize prints: sections, wannier90-style tables and warnings."""
import os
import re

import pytest

from symwannier.wannierize import _fortran_e, main


def _run_main(tmp_path, copy_inputs, args, material="diamond", win_extra="", num_iter=None):
    copy_inputs(material, tmp_path)
    win = tmp_path / f"{material}.win"
    if num_iter is not None:
        win.write_text(re.sub(r"(?mi)^\s*num_iter\b.*$", f"num_iter = {num_iter}", win.read_text()))
    if win_extra:
        with open(win, "a") as fp:
            fp.write("\n" + win_extra + "\n")
    here = os.getcwd()
    try:
        os.chdir(tmp_path)
        main(args + [material])
    finally:
        os.chdir(here)
    out_dir = "symwan_sa" if "-S" in args else "symwan"
    return (tmp_path / out_dir / f"{material}.log").read_text()


def test_log_sections_and_tables(tmp_path, copy_inputs):
    log = _run_main(tmp_path, copy_inputs, ["-S"])

    titles = re.findall(r"^ \*-+ (.+?) -+\*$", log, flags=re.M)
    assert titles == ["INPUT", "PARAMETERS", "WANNIERISE", "FINAL STATE", "OUTPUT", "TIMING"]
    assert re.search(r"^  Number of Wannier functions +: 4$", log, flags=re.M)
    assert re.search(r"^  k-point mesh +: 4 x 4 x 4  \(64 k-points\)$", log, flags=re.M)
    assert "symmetry-adapted" in log

    # one CONV and one SPRD line per iteration, from 0, in wannier90.x's columns
    conv = [line for line in log.splitlines() if line.endswith("<-- CONV") and not line.startswith(" |") and not line.startswith(" +")]
    sprd = [line for line in log.splitlines() if line.endswith("<-- SPRD")]
    assert len(conv) == len(sprd) >= 2
    assert [int(line.split()[0]) for line in conv] == list(range(len(conv)))
    assert re.fullmatch(r" {6}0 {5}0\.234E\+01 {5}0\.0000000000 {8}2\.3378017416 +\d+\.\d\d  <-- CONV", conv[0])

    # the centres at the start and the end only; the last spread is the Final one
    assert log.count("  WF centre and spread    1  (") == 2
    final = float(re.search(r"! Final:\s+omega_tot =\s+(\S+)", log).group(1))
    total = float(re.search(r"Omega Total  =\s+(\S+)", log).group(1))
    assert total == pytest.approx(final, abs=1e-7)
    assert "Converged: RMS gradient" in log
    assert "WARNING" not in log

    # the timing in seconds, and the files written
    assert re.search(r"^  total +: +\d+\.\d\d s$", log, flags=re.M)
    assert "\n  diamond_hr.dat\n  diamond_tb.dat\n" in log
    # nothing about -P when -P is not used
    assert "projectability" not in log


def test_num_print_cycles_prints_the_centres(tmp_path, copy_inputs):
    log = _run_main(tmp_path, copy_inputs, ["-s"], win_extra="num_print_cycles = 1")
    cycles = re.findall(r"^ Cycle: +(\d+)$", log, flags=re.M)
    assert cycles and [int(c) for c in cycles] == list(range(1, len(cycles) + 1))
    assert log.count("  WF centre and spread    1  (") == len(cycles) + 2


def test_warning_when_the_spread_does_not_converge(tmp_path, copy_inputs):
    log = _run_main(tmp_path, copy_inputs, ["-s"], num_iter=1)
    assert re.search(r"^WARNING: the spread did not converge in num_iter = 1 iterations", log, flags=re.M)


def test_disentanglement_table(tmp_path, copy_inputs):
    log = _run_main(tmp_path, copy_inputs, ["-s", "-P"], material="Fe_atom_proj")
    dis = [line for line in log.splitlines() if line.endswith("<-- DIS") and line[1:7].strip().isdigit()]
    assert dis and [int(line.split()[0]) for line in dis] == list(range(1, len(dis) + 1))
    assert re.search(r"^        Final Omega_I +\d+\.\d{8} \(Ang\^2\)$", log, flags=re.M)
    assert re.search(r"^  Disentanglement +: projectability \(-P\)$", log, flags=re.M)
    assert "projectability stats" in log
    # the warnings of the inputs carry their level
    assert re.search(r"^WARNING: dis_win_max = 100 of Fe_atom_proj.win is above", log, flags=re.M)


@pytest.mark.parametrize("x, text", [
    (14.9400697, "0.149E+02"), (-0.5971893, "-0.597E+00"), (0.0, "0.000E+00"),
    (0.0999999, "0.100E+00"), (-7.63e-10, "-0.763E-09"), (1.0, "0.100E+01"),
])
def test_fortran_e(x, text):
    assert _fortran_e(x) == text
