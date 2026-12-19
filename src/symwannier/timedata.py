#!/usr/bin/env python

import contextlib
import time
import datetime
import logging

class TimeData:
    """Timing and profiling utilities for tracking execution time."""
    def __init__(self, log=None):
        """Initialize timing data structures.

        Parameters
        ----------
        log : logging.Logger, optional
            Logger instance.
        """
        self.log = log or logging.getLogger(__name__)
        if not self.log.handlers:
            logging.basicConfig(level=logging.INFO, format="%(message)s")
        self.start_time = time.time()
        self.start_datetime = datetime.datetime.now()
        # the clocks are kept by their path, the names of the clocks running
        # when one starts and its own: a clock started inside another is shown
        # under it, and timed apart from the same name elsewhere
        self.clock_count = {}
        self.clock_start = {}
        self.clock_total = {}
        self.running = []

    def start_clock(self, clock_name):
        path = (self.running[-1] if self.running else ()) + (clock_name,)
        self.clock_count[path] = self.clock_count.get(path, 0) + 1
        self.clock_start[path] = time.time()
        self.running.append(path)

    def stop_clock(self, clock_name):
        """Stop the last clock of this name that runs, and the clocks started
        inside it and left running (by an exception); nothing if none runs."""
        for i in range(len(self.running) - 1, -1, -1):
            if self.running[i][-1] == clock_name:
                now = time.time()
                for path in self.running[i:]:
                    self.clock_total[path] = now - self.clock_start[path] + self.clock_total.get(path, 0)
                del self.running[i:]
                return

    @contextlib.contextmanager
    def clock(self, clock_name):
        """with time.clock(name): ... times the block, also when it raises."""
        self.start_clock(clock_name)
        try:
            yield
        finally:
            self.stop_clock(clock_name)

    def show_clock(self, clock_name, depth=0, tot_time=None):
        """Display timing for a specific clock.

        Parameters
        ----------
        clock_name : str or tuple
            Name of a clock started outside every other, or its path.
        depth : int
            Indentation level (a clock inside another).
        tot_time : float, optional
            Total time, for the percentage.
        """
        path = (clock_name,) if isinstance(clock_name, str) else tuple(clock_name)
        total = self.clock_total.get(path, 0)
        count = self.clock_count[path]
        self._show_line(path[-1], total, depth, tot_time, "" if count == 1 else f"  ({count} calls)")

    def _show_line(self, name, value, depth, tot_time, note=""):
        label = "  " * depth + name
        percent = "" if not tot_time else f"  {100 * value / tot_time:5.1f}%"
        # the parts of a step are marked as detail (wannierize writes them only
        # to the log file)
        self.log.info(f"  {label:<24s} {value:8.2f}{percent}{note}", extra={"detail": depth > 0})

    def show_time(self):
        """Display total elapsed time."""
        tot_time = time.time() - self.start_time
        self._show_line("total", tot_time, 0, tot_time)

    def get_time(self):
        return time.time() - self.start_time

    def show_all(self):
        """Display all timing statistics, each clock under the one it ran in."""
        tot_time = time.time() - self.start_time
        self._show_line("total", tot_time, 0, tot_time)

        def show(parent):
            for path in self.clock_count:
                if path[:-1] == parent:
                    self.show_clock(path, len(parent), tot_time)
                    show(path)

        show(())

