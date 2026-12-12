#!/usr/bin/env python

import numpy as np
import os
import logging

class Win:
    """Reader for wannier90 .win input files."""
    def __init__(self, prefix, log=None):
        """Parse .win file and extract parameters.

        Parameters
        ----------
        prefix : str
            Prefix for .win file.
        log : logging.Logger, optional
            Logger instance.
        """
        self.log = log or logging.getLogger(__name__)
        if not self.log.handlers:
            logging.basicConfig(level=logging.INFO, format="%(message)s")
        file_win = prefix + ".win"
        if not os.path.exists(file_win):
            raise FileNotFoundError(f"win file not found: {file_win}")

        self._read_win_file(file_win)

    def _read_win_file(self, file_win):
        """Read and parse wannier90 .win file parameters."""
        with open (file_win) as fp:
            self.lines = fp.readlines()

        self.num_bands = self._get_param_keyword("num_bands", 0, dtype=int)
        self.num_wann = self._get_param_keyword("num_wann", 0, dtype=int)

        if self.num_bands > self.num_wann:
            self.dis_num_iter = self._get_param_keyword("dis_num_iter", 200, dtype=int)
        else:
            self.dis_num_iter = 0
        self.num_iter = self._get_param_keyword("num_iter", 200, dtype=int)
        self.dis_froz_min = self._get_param_keyword("dis_froz_min", -100000, dtype=float)
        dis_froz_max = self._get_param_keyword("dis_froz_max", None, dtype=float)
        self.has_dis_froz_window = dis_froz_max is not None
        self.dis_froz_max = +100000 if dis_froz_max is None else dis_froz_max
        self.dis_win_min = self._get_param_keyword("dis_win_min", -100000, dtype=float)
        self.dis_win_max = self._get_param_keyword("dis_win_max", +100000, dtype=float)
        dis_proj_min = self._get_param_keyword("dis_proj_min", None, dtype=float)
        dis_proj_max = self._get_param_keyword("dis_proj_max", None, dtype=float)
        if dis_proj_min is not None:
            self.dis_proj_min = dis_proj_min
        if dis_proj_max is not None:
            self.dis_proj_max = dis_proj_max
        self.dis_mix_ratio = self._get_param_keyword("dis_mix_ratio", 0.5, dtype=float)

        # True, False, or None when the win file does not mention it. The three are
        # distinguished because the default here is not wannier90's: see
        # Wannierize.guide_centres.
        guiding = self._get_param_keyword("guiding_centres", None, dtype=str)
        if guiding is None:
            self.guiding_centres = None
        else:
            self.guiding_centres = self._as_logical("guiding_centres", guiding)

        write_u = self._get_param_keyword("write_u_matrices", None, dtype=str)
        self.write_u_matrices = False if write_u is None else self._as_logical("write_u_matrices", write_u)

        p = self._get_param_keyword("mp_grid", dtype = str)
        if p is not None:
            self.mp_grid = np.array([ int(x) for x in p.split() ])
        else:
            raise Exception('mp_grid is not defined')

    @staticmethod
    def _as_logical(keyword, value):
        """A Fortran logical in any of the spellings wannier90 accepts.

        An unrecognized value raises rather than falling back to False: which way a
        logical lands can change the result, so a typo has to be visible.
        """
        v = value.strip().lower().strip(".")
        if v in ("true", "t"):
            return True
        if v in ("false", "f"):
            return False
        raise ValueError("{} = {} is not a logical value".format(keyword, value.strip()))

    def _get_param_keyword(self, keyword, default_value = None, dtype = int):
        data = None
        for line in self.lines:
            # wannier90 takes ! and # as comments wherever they appear in the line,
            # and lets a keyword be indented. Neither is handled by reading the raw
            # line: a trailing comment would be parsed as part of the value, silently
            # for a string keyword, and an indented keyword would be missed entirely.
            line = line.split("!")[0].split("#")[0].strip()
            # as in wannier90's param_get_keyword: the keyword is case-insensitive
            # and is followed by "=", ":" or a blank. A bare prefix match would also
            # take a longer keyword that begins with this one, and missed the
            # uppercase and "num_iter 50" spellings, leaving the default in place
            if not line.lower().startswith(keyword):
                continue
            rest = line[len(keyword):]
            if rest[:1] not in ("=", ":", " ", "\t", ""):
                continue
            # raised rather than asserted, so that python -O does not quietly take
            # the last one
            if data is not None:
                raise ValueError(keyword + " is defined more than once")
            rest = rest.strip()
            if rest[:1] in ("=", ":"):
                rest = rest[1:].strip()
            # wannier90 stops on a keyword without a value; the default must not
            # be used in its place
            if not rest:
                raise ValueError(keyword + " has no value")
            data = rest
        if data is None:
            data = default_value
        if data is None:
            return None
        return dtype(data)
