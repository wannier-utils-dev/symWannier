import logging
import time

from symwannier.timedata import TimeData


def test_show_all_nests_clocks(caplog):
    """A clock started inside another is listed under it, and the share of the
    total time is given."""
    log = logging.getLogger("test_timedata")
    td = TimeData(log=log)
    td.start_clock("outer")
    for _ in range(2):
        td.start_clock("inner")
        time.sleep(0.01)
        td.stop_clock("inner")
    td.stop_clock("outer")
    td.start_clock("second")
    td.stop_clock("second")
    with caplog.at_level(logging.INFO, logger="test_timedata"):
        td.show_all()
    lines = [r.getMessage() for r in caplog.records]
    names = [line.split()[0] for line in lines]
    assert names == ["total", "outer", "inner", "second"]
    indent = {line.split()[0]: len(line) - len(line.lstrip()) for line in lines}
    assert indent["inner"] == indent["outer"] + 2 == indent["second"] + 2
    assert "(2 calls)" in lines[2]
    assert all(line.endswith("%") for line in lines if "calls" not in line)
    value = {line.split()[0]: float(line.split()[1]) for line in lines}
    assert value["inner"] >= 0.02 - 0.005
    assert value["outer"] + value["second"] <= value["total"] + 0.005


def test_clock_by_path_and_after_an_exception(caplog):
    """The same name inside another clock is timed apart from the one outside
    it; a clock left running by an exception is stopped with the clock around
    it, so that later clocks are not listed under it; stopping a clock that
    does not run does nothing."""
    log = logging.getLogger("test_timedata")
    td = TimeData(log=log)
    td.start_clock("part")      # e.g. dis_extract() called directly first
    td.stop_clock("part")
    with td.clock("step"):
        with td.clock("part"):
            pass
    try:
        with td.clock("failing"):
            td.start_clock("left running")
            raise RuntimeError
    except RuntimeError:
        pass
    assert td.running == []
    with td.clock("later"):
        pass
    td.stop_clock("not running")
    with caplog.at_level(logging.INFO, logger="test_timedata"):
        td.show_all()
    lines = [r.getMessage() for r in caplog.records]
    shown = [(len(line) - len(line.lstrip()), line.split()[0]) for line in lines]
    assert shown == [(2, "total"), (2, "part"), (2, "step"), (4, "part"),
                     (2, "failing"), (4, "left"), (2, "later")]


def test_run_calls_post_process(tmp_path, copy_inputs, monkeypatch):
    """run() goes through post_process(), so that an override of it is used."""
    from symwannier.wannierize import Wannierize
    copy_inputs("diamond", tmp_path)
    monkeypatch.chdir(tmp_path)
    wann = Wannierize(prefix="diamond", lsym=True, log_level="WARNING", output_dir=str(tmp_path / "out"))
    called = []
    original = wann.post_process
    monkeypatch.setattr(wann, "post_process", lambda: (called.append(True), original()))
    wann.run()
    assert called == [True]
    assert ("spread minimization",) in wann.time.clock_total and wann.time.running == []
