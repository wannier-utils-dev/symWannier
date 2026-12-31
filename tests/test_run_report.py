"""What a run of wannierize reports: the sections of prefix.log and prefix.json."""
import json
import os
import re

import numpy as np
import pytest

from symwannier.wannierize import Wannierize, _window, main


def _run_main(tmp_path, copy_inputs, args, material="diamond", win_extra="", **keywords):
    """Run main() on a copy of the inputs, with the win keywords given set to new values."""
    copy_inputs(material, tmp_path)
    win = tmp_path / f"{material}.win"
    for key, value in keywords.items():
        text, n = re.subn(rf"(?mi)^\s*{key}\b.*$", f"{key} = {value}", win.read_text())
        assert n == 1, key
        win.write_text(text)
    if win_extra:
        with open(win, "a") as fp:
            fp.write("\n" + win_extra + "\n")
    here = os.getcwd()
    try:
        os.chdir(tmp_path)
        main(args + [material])
    finally:
        os.chdir(here)
    out_dir = tmp_path / ("symwan_sa" if "-S" in args else "symwan")
    return (out_dir / f"{material}.log").read_text(), json.loads((out_dir / f"{material}.json").read_text())


def _flat(log):
    """The log with every run of blanks and newlines as one blank: long lines are wrapped."""
    return " ".join(log.split())


def _table(log, header):
    """The rows of the table under the line that starts with header, up to a line that is not a row."""
    lines = log.splitlines()
    start = next(n for n, line in enumerate(lines) if line.strip().startswith(header))
    rows = []
    for line in lines[start + 1:]:
        if not re.match(r"^ +\d+ ", line):
            break
        rows.append(line.split())
    return rows


def test_log_sections_and_tables(tmp_path, copy_inputs):
    log, data = _run_main(tmp_path, copy_inputs, ["-S"])

    titles = re.findall(r"^    =+ (.+?) =+$", log, flags=re.M)
    assert titles[0].startswith("symWannier ")
    assert titles[1:] == ["Input", "Parameters", "Spread minimization", "Wannier functions", "Output", "Timing [s]"]
    assert re.search(r"^      num_wann +4$", log, flags=re.M)
    assert re.search(r"^      k-mesh +4 x 4 x 4 \(64 k-points, 8 irreducible\)$", log, flags=re.M)
    assert re.search(r"^      mode +symmetry-adapted \(-S\)$", log, flags=re.M)

    # one row per iteration from 0; the first has no change and no gradient
    rows = _table(log, "iter      Omega [Ang^2]")
    assert [int(r[0]) for r in rows] == list(range(len(rows)))
    assert rows[0][2:4] == ["-", "-"]
    assert "converged after {} iterations".format(len(rows) - 1) in log

    # the centres at the start and the end; the last Omega is the Final one
    assert log.count("        WF     x [Ang]") == 2
    final = float(re.search(r"!   Final:\s+omega_tot =\s+(\S+)", log).group(1))
    omega = float(re.search(r"^      Omega +(\S+) Ang\^2$", log, flags=re.M).group(1))
    assert omega == pytest.approx(final, abs=1e-7)
    assert "!   Initial:" in log
    assert "WARNING" not in log
    assert "-0.000000" not in log

    assert re.search(r"^      total +\d+\.\d\d +100\.0%$", log, flags=re.M)
    assert re.search(r"^        read mmn +\d+\.\d\d +\d+\.\d%$", log, flags=re.M)
    assert re.search(r"^        final U +\d+\.\d\d +\d+\.\d%$", log, flags=re.M)
    assert "other" not in log[log.index("Timing [s]"):]
    assert "\n      diamond_hr.dat\n      diamond_tb.dat\n      diamond_wsvec.dat\n      diamond.chk\n      diamond.json\n" in log
    # nothing about the projectability windows when they are not used
    assert "projectability" not in log

    # prefix.json holds the same
    assert data["parameters"]["mode"] == "symmetry-adapted (-S)"
    assert data["parameters"]["num_irreducible_kpoints"] == 8
    assert data["minimization"]["status"] == "converged"
    assert [h["iteration"] for h in data["minimization"]["history"]] == list(range(len(rows)))
    assert data["spread"]["omega"] == pytest.approx(final, abs=1e-7)
    parts = data["spread"]
    assert parts["omega_i"] + parts["omega_d"] + parts["omega_od"] == pytest.approx(parts["omega"])
    assert sum(data["wannier_functions"]["spreads"]) == pytest.approx(parts["omega"], abs=1e-10)
    assert len(data["wannier_functions"]["centres"]) == 4
    assert data["disentanglement"] is None
    assert data["files"] == ["diamond_hr.dat", "diamond_tb.dat", "diamond_wsvec.dat", "diamond.chk", "diamond.json"]


def test_num_print_cycles_prints_the_centres(tmp_path, copy_inputs):
    log, _ = _run_main(tmp_path, copy_inputs, ["-s"], win_extra="num_print_cycles = 1")
    cycles = [int(c) for c in re.findall(r"^      centers and spreads at iteration (\d+)$", log, flags=re.M)]
    assert cycles and cycles == list(range(1, len(cycles) + 1))
    assert log.count("        WF     x [Ang]") == len(cycles) + 2


def test_warning_when_the_spread_does_not_converge(tmp_path, copy_inputs):
    log, data = _run_main(tmp_path, copy_inputs, ["-s"], num_iter=1)
    assert re.search(r"^    WARNING: the spread did not converge in num_iter = 1 iterations", log, flags=re.M)
    assert data["minimization"]["status"] == "not converged"


def test_disentanglement_table(tmp_path, copy_inputs):
    log, data = _run_main(tmp_path, copy_inputs, ["-s"], material="Fe_atom_proj",
                          win_extra="dis_froz_proj = .true.")
    assert "== Disentanglement ==" in log
    rows = _table(log, "iter    Omega_I [Ang^2]")
    assert rows and [int(r[0]) for r in rows] == list(range(1, len(rows) + 1))
    assert re.search(r" converged after {} iterations: \|delta\| < 1\.0e-10 over 3 iterations, "
                     r"Omega_I = \d+\.\d{{10}} Ang\^2 ".format(len(rows)), _flat(log))
    # as wannier90: the last dis_conv_window = 3 deltas below dis_conv_tol, not the one before
    deltas = [abs(h["delta"]) for h in data["disentanglement"]["history"]]
    assert len(deltas) >= 3 and max(deltas[-3:]) < 1e-10 and (len(deltas) == 3 or deltas[-4] >= 1e-10)
    assert re.search(r"^      dis convergence +\|delta\| < 1\.0e-10 over 3 iterations$", log, flags=re.M)
    assert re.search(r"^      disentanglement +projectability \(dis_froz_proj\)$", log, flags=re.M)
    assert re.search(r"^      dis_proj_max +=", log, flags=re.M)
    # the bands the expansion does not reproduce are inside dis_win_max = 100 eV,
    # but the projectability window leaves them out: a line, not a warning
    assert re.search(r"^    num_bands = \d+ cuts degenerate multiplets at ", log, flags=re.M)
    assert re.search(r" num_bands = \d+ cuts degenerate multiplets at .*; they are "
                     r"outside the outer window ", _flat(log))
    assert "WARNING: the symmetry expansion" not in log

    # this input disentangles only (num_iter = 0): not run, which is not a failure
    assert data["parameters"]["num_iter"] == 0
    assert data["minimization"]["status"] == "not run"
    assert [h["iteration"] for h in data["minimization"]["history"]] == [0]
    assert "did not converge" not in log

    dis = data["disentanglement"]
    assert dis["converged"] is True
    assert len(dis["history"]) == len(rows)
    assert dis["history"][-1]["omega_i"] == pytest.approx(data["spread"]["omega_i"], abs=1e-8)
    params = data["parameters"]
    assert params["dis_win"] == [-20.0, 100.0]
    assert params["dis_froz"] == [-20.0, 25.4091]
    # the settings that change the result are recorded, the thresholds as used
    assert (params["dis_proj_min"], params["dis_proj_max"]) == (0.01, 0.90)
    assert params["dis_mix_ratio"] == 0.5
    assert (params["dis_conv_tol"], params["dis_conv_window"]) == (1e-10, 3)
    assert (params["conv_tol"], params["conv_window"]) == (1e-10, -1)
    assert params["snap_kp"] is True and params["guiding_centres"] is True


def test_no_disentanglement_iterations_and_a_large_window(tmp_path, copy_inputs):
    """dis_num_iter = 0 is reported as not run; an explicit bound of 100001 eV is kept."""
    log, data = _run_main(tmp_path, copy_inputs, ["-s"], material="Fe_atom_proj",
                          win_extra="dis_froz_proj = .true.", dis_num_iter=0, dis_win_max=100001)
    assert data["disentanglement"] == {"converged": None, "history": []}
    assert data["parameters"]["dis_win"] == [-20.0, 100001.0]
    assert re.search(r" outer window -20.0000 to 100001.0000 eV, projectability >= dis_proj_min, "
                     r"or -20.0000 to 25.4091 eV ", _flat(log))
    assert "did not converge" not in log


def test_window_bounds():
    """Only Win's default on its own side means no bound."""
    assert _window(-100000, 100000) == "-inf to +inf eV"
    assert _window(100000, 100001) == "100000.0000 to 100001.0000 eV"
    assert _window(-20, -100000) == "-20.0000 to -100000.0000 eV"


def test_second_run_reports_itself_only(run_wannier, monkeypatch):
    wann, workdir = run_wannier("diamond", lsym=True)
    monkeypatch.chdir(workdir)   # the output directory is relative to it
    wann.run()
    wann.write_json()
    data = json.loads((workdir / "symwan" / "diamond.json").read_text())
    assert data["files"] == ["diamond_hr.dat", "diamond_tb.dat", "diamond_wsvec.dat", "diamond.chk", "diamond.json"]
    iterations = [h["iteration"] for h in data["minimization"]["history"]]
    assert iterations == list(range(len(iterations)))


def _fe_energy_window(tmp_path, copy_inputs, run=True, proj=None, **keywords):
    """Fe_atom_proj with energy windows (-s), the frozen-window keywords set as given.

    Fe_atom_proj.win has dis_win_min = -20, dis_froz_min = -20, dis_froz_max = 25.4091;
    a keyword given as None is removed. proj = (dis_proj_min, dis_proj_max) runs the
    projectability windows (dis_froz_proj) with these thresholds instead.
    """
    tmp_path.mkdir()
    copy_inputs("Fe_atom_proj", tmp_path)
    win = tmp_path / "Fe_atom_proj.win"
    # 20 disentanglement iterations are enough to compare, and keep the test short
    keywords["dis_num_iter"] = 20
    if proj is not None:
        keywords["dis_froz_proj"] = ".true."
    lines = [l for l in win.read_text().splitlines()
             if not re.match(r"(?i)\s*({})\b".format("|".join(keywords)), l)]
    lines += [f"{k} = {v}" for k, v in keywords.items() if v is not None]
    win.write_text("\n".join(lines) + "\n")
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        wann = Wannierize(prefix="Fe_atom_proj", lsym=True, log_level="WARNING")
        if run:
            if proj is not None:
                wann.dis_window_projectability(dis_proj_min=proj[0], dis_proj_max=proj[1])
            else:
                wann.dis_window()
            wann.dis_project()
            wann.dis_extract()
    finally:
        os.chdir(cwd)
    return wann


def test_no_frozen_window_keywords_means_no_frozen_window(tmp_path, copy_inputs):
    """Without dis_froz_max (and dis_froz_min) there is no frozen window."""
    wann = _fe_energy_window(tmp_path / "a", copy_inputs, dis_froz_min=None, dis_froz_max=None)
    assert not wann.win.has_dis_froz_window
    assert not np.any(wann.index_froz)

    # the same as a frozen window that holds no band
    ref = _fe_energy_window(tmp_path / "b", copy_inputs, dis_froz_max=-19.9)
    assert not np.any(ref.index_froz)
    assert np.allclose(wann.Umat_opt, ref.Umat_opt, atol=1e-12)

    # the report and prefix.json name no frozen window
    here = os.getcwd()
    try:
        os.chdir(tmp_path / "a")
        main(["-s", "Fe_atom_proj"])
    finally:
        os.chdir(here)
    out = tmp_path / "a" / "symwan"
    log = (out / "Fe_atom_proj.log").read_text()
    data = json.loads((out / "Fe_atom_proj.json").read_text())
    assert re.search(r"^      disentanglement +energy windows$", log, flags=re.M)
    assert "frozen window" not in log
    assert data["parameters"]["dis_froz"] is None


@pytest.mark.parametrize("dis_froz_min", [None, -100])
def test_frozen_bands_come_from_the_outer_window(tmp_path, copy_inputs, dis_froz_min):
    """No band below the outer window is frozen: the semicore bands of Fe_atom_proj
    below dis_win_min = -20 eV stay out, whether dis_froz_min is not given (it then
    defaults to dis_win_min) or lies below dis_win_min."""
    wann = _fe_energy_window(tmp_path / "a", copy_inputs, dis_froz_min=dis_froz_min)
    if dis_froz_min is None:
        assert wann.win.dis_froz_min == wann.win.dis_win_min
    ref = _fe_energy_window(tmp_path / "b", copy_inputs)      # dis_froz_min = -20 as given
    assert np.array_equal(wann.index_froz, ref.index_froz)
    assert np.all(wann.index_froz <= wann.index_win)
    assert np.allclose(wann.Umat_opt, ref.Umat_opt, atol=1e-12)


def test_dis_froz_min_alone_is_an_error(tmp_path, copy_inputs):
    """dis_froz_min without dis_froz_max is an error, as in wannier90."""
    with pytest.raises(ValueError, match="dis_froz_min is given without dis_froz_max"):
        _fe_energy_window(tmp_path / "a", copy_inputs, run=False, dis_froz_max=None)


@pytest.mark.parametrize("keywords, message", [
    (dict(dis_win_min=10, dis_win_max=5), "dis_win_max = 5 is below dis_win_min = 10"),
    (dict(dis_froz_min=10, dis_froz_max=0), "dis_froz_max = 0 is below dis_froz_min = 10"),
    (dict(dis_froz_min=None, dis_froz_max=-30),
     r"dis_froz_max = -30 is below dis_froz_min = -20 \(dis_win_min, its default\)"),
])
def test_windows_upside_down_are_an_error(tmp_path, copy_inputs, keywords, message):
    """Inverted windows are an error, as in wannier90."""
    with pytest.raises(ValueError, match=message):
        _fe_energy_window(tmp_path / "a", copy_inputs, run=False, **keywords)


def test_window_bounds_belong_to_the_windows(tmp_path, copy_inputs):
    """A band exactly at a bound of either window is inside, as in wannier90."""
    wann = _fe_energy_window(tmp_path / "a", copy_inputs, run=False)
    eig = wann.eig.eig
    # bounds at eigenvalues of the first k-point, at the top of a multiplet
    top = [n for n in range(eig.shape[1] - 1) if eig[0, n+1] - eig[0, n] > 1e-3]
    nf = [n for n in top if n >= 9][0]
    nw = [n for n in top if n >= 30][0]
    wann.win.dis_froz_max = eig[0, nf]
    wann.win.dis_win_max = e_win = eig[0, nw]
    wann.dis_window()
    assert wann.index_froz[0, nf] and not wann.index_froz[0, nf+1]
    assert wann.index_win[0, nw] and not wann.index_win[0, nw+1]
    assert np.array_equal(wann.index_win, (eig >= wann.win.dis_win_min) & (eig <= e_win))

    # the lower bounds, at the bottom of a multiplet
    nb = [n + 1 for n in top if n + 1 >= 12][0]
    wann.win.dis_win_min = wann.win.dis_froz_min = eig[0, nb]
    wann.win.dis_froz_max = e_win
    wann.dis_window()
    assert wann.index_win[0, nb] and not wann.index_win[0, nb-1]
    assert wann.index_froz[0, nb] and not wann.index_froz[0, nb-1]


@pytest.mark.parametrize("keywords, message", [
    (dict(dis_win_max=0), r"the outer window holds \d+ states at k-point \d+, fewer than num_wann = 18"),
    (dict(dis_froz_max=40), r"the frozen window holds \d+ states at k-point \d+, more than num_wann = 18"),
])
def test_window_band_counts_are_checked(tmp_path, copy_inputs, keywords, message):
    """wannier90's dis_windows checks, instead of a shape mismatch in the projection."""
    with pytest.raises(ValueError, match=message):
        _fe_energy_window(tmp_path / "a", copy_inputs, **keywords)


@pytest.mark.parametrize("proj, message", [
    ((1.0, 1.0), r"the outer window holds \d+ states at k-point \d+, fewer than num_wann = 18; lower dis_proj_min"),
    ((0.0, 0.0), r"the frozen window holds \d+ states at k-point \d+, more than num_wann = 18; raise dis_proj_max"),
])
def test_window_band_counts_are_checked_with_projectability(tmp_path, copy_inputs, proj, message):
    """The same checks for dis_froz_proj, whose windows the projectability thresholds decide."""
    with pytest.raises(ValueError, match=message):
        _fe_energy_window(tmp_path / "a", copy_inputs, proj=proj, dis_froz_min=None, dis_froz_max=None)


def test_bounds_not_given_are_not_compared(tmp_path, copy_inputs):
    """A bound not given stands for the lowest or highest eigenvalue; its placeholder
    is not compared with the other bound."""
    wann = _fe_energy_window(tmp_path / "a", copy_inputs, run=False, dis_win_max=None, dis_win_min=200000)
    assert not wann.win.has_dis_win_max
    wann = _fe_energy_window(tmp_path / "b", copy_inputs, run=False,
                             dis_win_min=None, dis_froz_min=None, dis_froz_max=-200000)
    assert wann.win.dis_froz_max == -200000


NOT_READ = """
num_iterr = 30
restart = plot
wannier_plot = .true.
berry_task = ahc
begin slwf_centres
  1  0.0 0.0 0.0  dummy
end slwf_centres
"""


def test_win_settings_and_keywords_not_read(tmp_path, copy_inputs):
    """Every keyword symWannier reads is printed with the value used, as given or the
    default; the keywords of the win file it does not read are listed as they are,
    without a judgement, but for those that go into prefix.nnkp."""
    log, data = _run_main(tmp_path, copy_inputs, ["-s"], win_extra=NOT_READ + "num_print_cycles = 3")
    assert re.search(r"^        num_wann +4$", log, flags=re.M)                       # given
    assert re.search(r"^        num_print_cycles +3$", log, flags=re.M)
    assert re.search(r"^        dis_mix_ratio +0\.5  \(default\)$", log, flags=re.M)
    assert re.search(r"^        guiding_centres +\.true\. \(wannier90: \.false\.\)  \(default\)$", log, flags=re.M)
    assert re.search(r"^        kpoint_path +not given  \(default\)$", log, flags=re.M)
    # diamond.win has write_hr and write_tb, whose files symWannier always writes
    assert re.search(r" ignored keywords of diamond\.win: "
                     r"write_hr, write_tb, num_iterr, restart, wannier_plot, berry_task, slwf_centres "
                     r"\(hr\.dat and tb\.dat are always written\) ", _flat(log))

    win = data["parameters"]["win"]
    assert win["num_wann"] == {"value": "4", "given": True}
    assert win["num_print_cycles"] == {"value": "3", "given": True}
    assert win["dis_mix_ratio"] == {"value": "0.5", "given": False}
    assert data["parameters"]["win_not_read"] == ["write_hr", "write_tb", "num_iterr", "restart",
                                                  "wannier_plot", "berry_task", "slwf_centres"]


@pytest.mark.parametrize("material", ["Fe_atom_proj", "GaAs", "H", "Ni_atom_proj", "Sb", "Sn",
                                      "diamond", "graphene"])
def test_every_default_has_a_value(test_data_dir, material):
    """A keyword not given shows the default actually used, never a placeholder."""
    from symwannier.win import Win
    for key, value, given in Win(str(test_data_dir / material)).settings():
        assert value not in ("-", "None") and not value.startswith("-100000"), (key, value)


def test_settings_show_the_ws_search_size_used(tmp_path, copy_inputs, test_data_dir):
    """wannier90 reads ws_search_size = 3,2,1 as 3 in all three directions: the
    settings show the values used, not the text."""
    from symwannier.win import Win
    copy_inputs("diamond", tmp_path)
    with open(tmp_path / "diamond.win", "a") as fp:
        fp.write("\nws_search_size = 3,2,1\n")
    settings = {key: (value, given) for key, value, given in Win(str(tmp_path / "diamond")).settings()}
    assert settings["ws_search_size"] == ("3 3 3", True)
    settings = {key: (value, given) for key, value, given in Win(str(test_data_dir / "diamond")).settings()}
    assert settings["ws_search_size"] == ("2 2 2", False)


def test_conv_window_stops_the_minimization(tmp_path, copy_inputs):
    """conv_tol / conv_window as in wannier90: the minimization stops at the first
    iteration after which the last conv_window changes of Omega are all <= conv_tol."""
    log, data = _run_main(tmp_path, copy_inputs, ["-s"], win_extra="conv_window = 2\nconv_tol = 1e-3")
    assert re.search(r" convergence gradient < 1\.0e-04 Ang\^2, or the change of Omega "
                     r"< 1\.0e-03 Ang\^2 over 2 iterations ", _flat(log))
    omega = [h["omega"] for h in data["minimization"]["history"]]
    changes = np.abs(np.diff(omega))
    stop = next(n for n in range(2, len(changes) + 1) if max(changes[n - 2:n]) <= 1e-3)
    assert len(changes) == stop
    assert data["minimization"]["status"] == "converged"
    assert (" converged after {} iterations: the change of Omega < 1.0e-03 Ang^2 over 2 "
            "iterations ".format(stop)) in _flat(log)
    assert (data["parameters"]["conv_tol"], data["parameters"]["conv_window"]) == (1e-3, 2)


@pytest.mark.parametrize("window", [0, 1, 5])
def test_dis_conv_window(tmp_path, copy_inputs, window):
    """dis_conv_window as in wannier90: converged when |delta| < dis_conv_tol for the
    last dis_conv_window iterations; with 0, after the first."""
    log, data = _run_main(tmp_path, copy_inputs, ["-s"], material="graphene",
                          win_extra="dis_conv_window = {}\ndis_conv_tol = 1e-8".format(window))
    deltas = [abs(h["delta"]) for h in data["disentanglement"]["history"]]
    stop = next(n for n in range(max(window, 1), len(deltas) + 1)
                if all(d < 1e-8 for d in deltas[n - window:n]))
    assert len(deltas) == stop
    assert data["disentanglement"]["converged"] is True
    assert (data["parameters"]["dis_conv_tol"], data["parameters"]["dis_conv_window"]) == (1e-8, window)


@pytest.mark.parametrize("keyword, message", [("dis_conv_tol = -1", "dis_conv_tol must not be negative"),
                                              ("dis_conv_window = -1", "dis_conv_window must not be negative"),
                                              ("conv_tol = -1", "conv_tol must not be negative")])
def test_negative_convergence_keywords_are_errors(tmp_path, copy_inputs, keyword, message):
    with pytest.raises(ValueError, match=message):
        _run_main(tmp_path, copy_inputs, ["-s"], win_extra=keyword)


@pytest.mark.parametrize("material, keywords, message", [
    # Sn: exclude_bands = 1-10 leaves 24 bands in the files
    ("Sn", {"num_bands": 34}, "Sn.immn has 24 bands, but num_bands = 34 in Sn.win"),
    # GaAs gives no num_bands: num_wann = 4, as the files have; one more is wrong
    ("GaAs", {"num_wann": 3}, "GaAs.immn has 4 bands, but num_bands = 3 in GaAs.win"),
])
def test_num_bands_must_match_the_files(tmp_path, copy_inputs, material, keywords, message):
    """As wannier90: num_bands (num_wann when not given) is the number of bands in the
    files, which with exclude_bands is the number left."""
    with pytest.raises(ValueError, match=re.escape(message)):
        _run_main(tmp_path, copy_inputs, ["-s"], material=material, **keywords)


def test_num_bands_must_match_the_full_bz_files(tmp_path, copy_inputs):
    """The same check on the full-BZ prefix.mmn that symwannier expand writes."""
    from symwannier.expand_wannier_inputs import main as expand_main
    copy_inputs("GaAs", tmp_path)
    here = os.getcwd()
    try:
        os.chdir(tmp_path)
        expand_main(["GaAs"])
    finally:
        os.chdir(here)
    with pytest.raises(ValueError, match=re.escape("GaAs.mmn has 4 bands, but num_bands = 3 in GaAs.win")):
        _run_main(tmp_path, copy_inputs, [], material="GaAs", num_wann=3)


def test_layout_indents_wraps_and_keeps_the_mark():
    from symwannier.wannierize import _layout
    assert _layout("a\n\n  b") == "    a\n\n      b"
    assert _layout("! Final:  omega_tot =  1.0") == "!   Final:  omega_tot =  1.0"
    lines = _layout("  " + "word " * 30).split("\n")
    assert len(lines) > 1 and all(len(line) <= 90 for line in lines)
    assert lines[0].startswith("      word") and lines[1].startswith("          word")
    # a short line keeps its inner blanks (tables)
    # a long value stays in its column
    lines = _layout("  minimizer   " + "word " * 30, hang=12).split("\n")
    assert len(lines) > 1 and all(l.startswith(" " * 18 + "word") for l in lines[1:])
    assert _layout("   1    0.000000") == "       1    0.000000"


def test_timing_details_only_in_log(tmp_path, copy_inputs, monkeypatch):
    """The log file has the parts of each step in the timing, indented below
    it; the console handler leaves them out when main() writes a log file."""
    import io
    import logging
    from symwannier.wannierize import _ConsoleHandler, _Tee
    log, _ = _run_main(tmp_path, copy_inputs, ["-S"])
    in_log = log[log.index("Timing [s]"):]
    for step in ("total", "input", "spread minimization", "output"):
        assert re.search(rf"^      {step} +\d", in_log, flags=re.M), step
    for part in ("read mmn", "initial U", "final U", "hr.dat"):
        assert re.search(rf"^        {part} +\d", in_log, flags=re.M), part
    assert re.search(r"^          symmetrize U +\d", in_log, flags=re.M)

    def record(text, **extra):
        r = logging.LogRecord("t", logging.INFO, "", 0, text, None, None)
        r.__dict__.update(extra)
        return r

    handler = _ConsoleHandler()
    console = io.StringIO()
    # with the log file (main's tee in sys.stdout), and without it
    for stdout, shown in ((_Tee(console, io.StringIO()), ["step"]), (console, ["step", "part"])):
        console.seek(0)
        console.truncate()
        monkeypatch.setattr("sys.stdout", stdout)
        handler.emit(record("step"))
        handler.emit(record("part", detail=True))
        assert console.getvalue().split() == shown
