#!/usr/bin/env python

import numpy as np
import os
import logging

# wannier90's default (CODATA 2006), constants.F90
BOHR_ANGSTROM = 0.52917720859

# What is used when the win file does not give a keyword whose default is not a
# value of its own (the read passes None and decides later)
_DEFAULT_TEXT = {
    "num_bands": "num_wann",
    "dis_win_min": "lowest eigenvalue",
    "dis_win_max": "highest eigenvalue",
    "dis_froz_min": "dis_win_min",
    "dis_froz_max": "none",
    "dis_froz_proj": ".false.",
    "dis_proj_min": "dis_proj_auto",
    "dis_proj_max": "dis_proj_auto",
    "dis_proj_auto": ".true.",
    "dis_proj_auto_num_classes": "5",
    "guiding_centres": ".true. (wannier90: .false.)",
    "write_u_matrices": ".false.",
    "write_xyz": ".false.",
    "translate_home_cell": ".false.",
    "bands_plot": ".false.",
    "bands_plot_project": "none",
    "use_ws_distance": ".true.",
}
# Keywords and blocks that wannier90.x -pp turns into prefix.nnkp, from which
# symWannier and pw2wannier90.x take them: not listed as not read
_IN_NNKP = {
    "kpoints", "projections", "spinors", "spinor_projections", "auto_projections",
    "exclude_bands", "unit_cell_cart", "atoms_frac", "atoms_cart", "mp_grid",
    "kmesh_tol", "search_shells", "shell_list", "num_shells", "skip_b1_tests", "nnkpts",
    "higher_order_n", "higher_order_nearest_shells",
}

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

        self.file_win = file_win
        self._settings = {}     # keyword -> (value as given or the default, given)
        self._read_win_file(file_win)

    def _read_win_file(self, file_win):
        """Read and parse wannier90 .win file parameters."""
        with open (file_win) as fp:
            self.lines = fp.readlines()
        self._check_blocks(file_win)

        self.num_wann = self._get_param_keyword("num_wann", 0, dtype=int)
        # as in wannier90: num_wann when not given. With exclude_bands it counts the
        # bands left, which are those of the mmn/amn/eig files
        num_bands = self._get_param_keyword("num_bands", None, dtype=int)
        self.num_bands = self.num_wann if num_bands is None else num_bands

        if self.num_bands > self.num_wann:
            self.dis_num_iter = self._get_param_keyword("dis_num_iter", 200, dtype=int)
        else:
            self.dis_num_iter = 0
        self.num_iter = self._get_param_keyword("num_iter", 200, dtype=int)
        # wannier90 prints the centres every num_print_cycles iterations (1 by
        # default); symWannier prints them at the start and the end only, unless
        # the win file sets it
        self.num_print_cycles = self._get_param_keyword("num_print_cycles", 0, dtype=int)
        dis_win_min = self._get_param_keyword("dis_win_min", None, dtype=float)
        win_min_given = dis_win_min is not None
        self.dis_win_min = -100000 if dis_win_min is None else dis_win_min
        # as in wannier90: the frozen window is there only with dis_froz_max, and
        # its bottom is dis_win_min unless dis_froz_min says otherwise
        dis_froz_min = self._get_param_keyword("dis_froz_min", None, dtype=float)
        dis_froz_max = self._get_param_keyword("dis_froz_max", None, dtype=float)
        if dis_froz_min is not None and dis_froz_max is None:
            raise ValueError("{}: dis_froz_min is given but not dis_froz_max; "
                             "wannier90 rejects this too".format(file_win))
        self.has_dis_froz_window = dis_froz_max is not None
        froz_min_given = dis_froz_min is not None
        if dis_froz_min is None:
            dis_froz_min = self.dis_win_min if self.has_dis_froz_window else -100000
        self.dis_froz_min = dis_froz_min
        self.dis_froz_max = +100000 if dis_froz_max is None else dis_froz_max
        dis_win_max = self._get_param_keyword("dis_win_max", None, dtype=float)
        # without dis_win_max the outer window reaches the highest eigenvalue, as in
        # wannier90; +100000 stands for that, and must not be quoted as a value
        self.has_dis_win_max = dis_win_max is not None
        self.dis_win_max = +100000 if dis_win_max is None else dis_win_max
        # wannier90 stops on windows upside down. A bound not given stands for the
        # lowest or highest eigenvalue there, which the placeholders are not, so
        # only bounds given are compared
        if self.has_dis_win_max and win_min_given and self.dis_win_max < self.dis_win_min:
            raise ValueError("{}: dis_win_max = {:g} is below dis_win_min = {:g}".format(
                file_win, self.dis_win_max, self.dis_win_min))
        if (self.has_dis_froz_window and (froz_min_given or win_min_given)
                and self.dis_froz_max < self.dis_froz_min):
            raise ValueError("{}: dis_froz_max = {:g} is below dis_froz_min = {:g}{}".format(
                file_win, self.dis_froz_max, self.dis_froz_min,
                "" if froz_min_given else " (dis_win_min, its default)"))
        dis_proj_min = self._get_param_keyword("dis_proj_min", None, dtype=float)
        dis_proj_max = self._get_param_keyword("dis_proj_max", None, dtype=float)
        # wannier90 checks them as it reads them
        for name, value in (("dis_proj_min", dis_proj_min), ("dis_proj_max", dis_proj_max)):
            if value is not None and not 0 <= value <= 1:
                raise ValueError("{}: {} = {:g} is not in [0, 1]".format(file_win, name, value))
        if dis_proj_min is not None and dis_proj_max is not None and dis_proj_max < dis_proj_min:
            raise ValueError("{}: dis_proj_max = {:g} is below dis_proj_min = {:g}".format(
                file_win, dis_proj_max, dis_proj_min))
        if dis_proj_min is not None:
            self.dis_proj_min = dis_proj_min
        if dis_proj_max is not None:
            self.dis_proj_max = dis_proj_max
        # the thresholds from the projectabilities (multi-Otsu), as wannier90's
        # develop (after 4.0.1) has it: on unless dis_proj_min or dis_proj_max is given,
        # with the same checks (readwrite.F90, w90_readwrite_read_dis_manifold)
        auto = self._get_param_keyword("dis_proj_auto", None, dtype=str)
        num_classes = self._get_param_keyword("dis_proj_auto_num_classes", None, dtype=int)
        self.dis_proj_auto = True if auto is None else self._as_logical("dis_proj_auto", auto)
        if dis_proj_min is not None or dis_proj_max is not None:
            if auto is not None and self.dis_proj_auto:
                raise ValueError("{}: dis_proj_auto = .true. is incompatible with explicit "
                                 "dis_proj_min/dis_proj_max".format(file_win))
            self.dis_proj_auto = False
        if num_classes is not None and not self.dis_proj_auto:
            raise ValueError("{}: dis_proj_auto_num_classes is set but the automatic "
                             "thresholds are disabled".format(file_win))
        self.dis_proj_auto_num_classes = 5 if num_classes is None else num_classes
        if self.dis_proj_auto and not 3 <= self.dis_proj_auto_num_classes <= 8:
            raise ValueError("{}: dis_proj_auto_num_classes = {} must be between 3 and 8".format(
                file_win, self.dis_proj_auto_num_classes))
        # dis_froz_proj = .true. turns the projectability windows on, as in wannier90
        # (4.0 and later), which then wants both thresholds or neither, and neither
        # only with dis_proj_auto
        froz_proj = self._get_param_keyword("dis_froz_proj", None, dtype=str)
        self.dis_froz_proj = False if froz_proj is None else self._as_logical("dis_froz_proj", froz_proj)
        if self.dis_froz_proj:
            if (dis_proj_min is None) != (dis_proj_max is None):
                raise ValueError("{}: found {} but not {}: give both, or neither for "
                                 "dis_proj_auto".format(file_win, *(
                                     ("dis_proj_min", "dis_proj_max") if dis_proj_max is None
                                     else ("dis_proj_max", "dis_proj_min"))))
            if not self.dis_proj_auto and dis_proj_min is None:
                raise ValueError("{}: dis_froz_proj with dis_proj_auto = .false. needs "
                                 "dis_proj_min and dis_proj_max".format(file_win))
        self.dis_mix_ratio = self._get_param_keyword("dis_mix_ratio", 0.5, dtype=float)

        # convergence, with wannier90's defaults and checks. The disentanglement has
        # converged when delta has been below dis_conv_tol for dis_conv_window
        # iterations in a row; the spread minimization, when the change of Omega has
        # been below conv_tol for conv_window iterations, a test wannier90 makes only
        # for conv_window > 1 (by default it is -1, off). symWannier also stops the
        # minimization when the gradient is small, which wannier90 does not.
        self.dis_conv_tol = self._get_param_keyword("dis_conv_tol", 1e-10, dtype=float)
        self.dis_conv_window = self._get_param_keyword("dis_conv_window", 3, dtype=int)
        self.conv_tol = self._get_param_keyword("conv_tol", 1e-10, dtype=float)
        self.conv_window = self._get_param_keyword("conv_window", -1, dtype=int)
        if self.dis_conv_tol < 0:
            raise ValueError("dis_conv_tol must be positive")
        if self.dis_conv_window < 0:
            raise ValueError("dis_conv_window must be positive")
        if self.conv_tol < 0:
            raise ValueError("conv_tol must be positive")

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

        write_xyz = self._get_param_keyword("write_xyz", None, dtype=str)
        self.write_xyz = False if write_xyz is None else self._as_logical("write_xyz", write_xyz)
        if self.write_xyz:
            self.atoms_symbol, self.atoms_frac, self.atoms_cart = self._read_atoms()
        translate = self._get_param_keyword("translate_home_cell", None, dtype=str)
        self.translate_home_cell = False if translate is None else self._as_logical("translate_home_cell", translate)

        # interpolated bands along kpoint_path (wannier90's plot_interpolate_bands)
        bands_plot = self._get_param_keyword("bands_plot", None, dtype=str)
        self.bands_plot = False if bands_plot is None else self._as_logical("bands_plot", bands_plot)
        self.bands_num_points = self._get_param_keyword("bands_num_points", 100, dtype=int)
        self.bands_plot_format = self._get_param_keyword("bands_plot_format", "gnuplot", dtype=str).lower()
        self.bands_plot_mode = self._get_param_keyword("bands_plot_mode", "s-k", dtype=str).lower()
        self.bands_plot_project = self._get_param_keyword("bands_plot_project", None, dtype=str)
        self.kpoint_path = self._read_kpoint_path()
        self.unit_cell_cart = self._read_unit_cell()
        if self.bands_plot:
            if self.kpoint_path is None:
                raise ValueError("bands_plot = .true. needs a kpoint_path block")
            if "gnu" not in self.bands_plot_format and "xmgr" not in self.bands_plot_format:
                raise ValueError("bands_plot_format = {} is not recognised".format(self.bands_plot_format))
            if "s-k" not in self.bands_plot_mode and "cut" not in self.bands_plot_mode:
                raise ValueError("bands_plot_mode = {} is not recognised".format(self.bands_plot_mode))
            # wannier90 takes 0 as well, and draws nothing sensible from it
            if self.bands_num_points < 1:
                raise ValueError("bands_num_points must be positive")
            # the other segments are divided in proportion to the first one
            if np.array_equal(self.kpoint_path[0][1], self.kpoint_path[0][3]):
                raise ValueError("the first segment of kpoint_path has no length")

        p = self._get_param_keyword("mp_grid", dtype = str)
        if p is not None:
            # as wannier90 reads a vector: separated by blanks or commas
            self.mp_grid = np.array([ int(x) for x in p.replace(",", " ").split() ])
        else:
            raise Exception('mp_grid is not defined')

        # wannier90's default since 3.0: H_ij(R) is put at the R + T, T a supercell
        # vector, nearest to tau_j - tau_i, for the interpolated bands and wsvec.dat
        use_ws = self._get_param_keyword("use_ws_distance", None, dtype=str)
        self.use_ws_distance = True if use_ws is None else self._as_logical("use_ws_distance", use_ws)

        # the search for the lattice vectors of the Wigner-Seitz supercell, as in
        # wannier90: one integer for all three directions, or three
        self.ws_distance_tol = self._get_param_keyword("ws_distance_tol", 1e-5, dtype=float)
        # wannier90 counts the values by the blanks between them, so "3,2,1" is
        # one value, 3, for all three directions
        p = self._get_param_keyword("ws_search_size", "2", dtype=str)
        size = [int(x) for x in p.replace(",", " ").split()]
        if len(p.split()) == 1:
            if len(size) > 1:
                self.log.warning("ws_search_size = %s is read as %d in all three directions, "
                                 "as wannier90 reads it; separate the values by blanks", p, size[0])
            size = size[:1] * 3
        if len(p.split()) not in (1, 3) or len(size) != 3:
            raise ValueError("ws_search_size must be one integer or three")
        if min(size) <= 0:
            raise ValueError("ws_search_size must be positive")
        self.ws_search_size = np.array(size)
        # the values used, which "3,2,1" are not
        self._settings["ws_search_size"] = (" ".join(str(n) for n in size),
                                            self._settings["ws_search_size"][1])

    def settings(self):
        """The keywords and blocks symWannier read, in the order it read them: (keyword,
        value, given), the value as the win file gives it (ws_search_size: as read)
        or, when it does not, the default used."""
        return [(key, value, given) for key, (value, given) in self._settings.items()]

    def not_read(self):
        """The keywords and blocks of the win file that symWannier did not read, in the
        order of the file, but those that go into prefix.nnkp. Nothing is judged about
        them: they may matter to wannier90.x or postw90.x, or be typos."""
        found, block = [], None
        for line in self.lines:
            words = line.split("!")[0].split("#")[0].lower().split()
            if not words:
                continue
            if block is not None:
                if words[:2] == ["end", block]:
                    block = None
                continue
            if words[0] == "begin" and len(words) > 1:
                block = words[1]
                key = block
            else:
                key = words[0].split("=")[0].split(":")[0]
            if key not in self._settings and key not in _IN_NNKP and key not in found:
                found.append(key)
        return found

    def _check_blocks(self, file_win):
        """Every block, also those symWannier does not read, begins with "begin name"
        and ends with "end name", once in the file, and every line that starts with
        begin or end is one of these: a keyword glued to "end kpoints", as after
        appending a line to a file without a final newline, would be lost inside the
        block (wannier90 4.0.1 drops it too; its develop stops). Simpler than
        wannier90, which lets kpoint_path and explicit_kpath_labels have the labels
        BEGIN and END: refused here."""
        block, seen = None, set()
        for line in self.lines:
            words = line.split("!")[0].split("#")[0].lower().split()
            if not words:
                continue
            if block is not None and words == ["end", block]:
                block = None
            elif block is None and words[0] == "begin" and len(words) == 2:
                block = words[1]
                if block in seen:
                    raise ValueError("{}: found begin {} more than once".format(file_win, block))
                seen.add(block)
            elif words[0] in ("begin", "end"):
                raise ValueError("{}: {!r} is not a begin or end line of a block{}: "
                                 "\"begin name\" or \"end name\" and nothing else".format(
                                     file_win, line.strip(),
                                     "" if block is None else " (inside begin {})".format(block)))
        if block is not None:
            raise ValueError("{}: found begin {} but no end {} (\"end {}\" and nothing else "
                             "on its line)".format(file_win, block, block, block))

    def _get_block(self, name):
        """The lines between "begin name" and "end name", comments removed, or None."""
        block = self._find_block(name)
        self._settings[name] = ("given" if block is not None else "not given", block is not None)
        return block

    def _find_block(self, name):
        block = None
        for line in self.lines:
            line = line.split("!")[0].split("#")[0].strip()
            words = line.lower().split()
            if words == ["begin", name]:
                block = []
            elif words == ["end", name]:
                return block
            elif block is not None and line:
                block.append(line)
        if block is not None:
            raise ValueError("begin {} has no end {}".format(name, name))
        return None

    def _read_unit_cell(self):
        """The lattice vectors (rows) of unit_cell_cart in Angstrom, or None without the
        block. prefix.nnkp has them to 7 decimals only."""
        lines = self._get_block("unit_cell_cart")
        if lines is None:
            return None
        scale = 1.0
        if len(lines[0].split()) == 1:
            unit = lines.pop(0).lower()
            if unit.startswith("bohr"):
                scale = BOHR_ANGSTROM
            elif not unit.startswith("ang"):
                raise ValueError("unknown unit {} in unit_cell_cart".format(unit))
        return np.array([[float(x) for x in line.split()[:3]] for line in lines]).reshape(3, 3) * scale

    def _read_kpoint_path(self):
        """The segments of kpoint_path as (label, k, label, k), k in crystal coordinates,
        or None without the block. The labels are in upper case and cut to 20
        characters, as wannier90 has them (character(len=20), uppercased for the plot),
        so that x and X are one point of the path."""
        block = self._get_block("kpoint_path")
        if block is None:
            return None
        path = []
        for line in block:
            w = line.replace(",", " ").split()
            if len(w) < 8:
                raise ValueError("cannot read the kpoint_path line: {}".format(line))
            # a Fortran list-directed read also takes a label in quotes
            label = lambda s: s.strip("'\"").upper()[:20]
            path.append((label(w[0]), np.array(w[1:4], dtype=float),
                         label(w[4]), np.array(w[5:8], dtype=float)))
        return path

    def _read_atoms(self):
        """Atom symbols and positions from atoms_frac or atoms_cart.

        Returns (labels, frac, cart): one of frac and cart is None, and cart is in
        Angstrom, converted from Bohr when the block's first line says bohr. With
        neither block, as wannier90 allows, there are no atoms.
        """
        frac = self._get_block("atoms_frac")
        cart = self._get_block("atoms_cart")
        if frac is not None and cart is not None:
            raise ValueError("the win file gives both atoms_frac and atoms_cart")
        if frac is None and cart is None:
            return [], None, np.zeros([0, 3])
        lines = frac if frac is not None else cart
        scale = 1.0
        if cart is not None and lines and len(lines[0].split()) == 1:
            unit = lines.pop(0).lower()
            if unit.startswith("bohr"):
                scale = BOHR_ANGSTROM
            elif not unit.startswith("ang"):
                raise ValueError("unknown unit {} in atoms_cart".format(unit))
        symbols = [line.split()[0] for line in lines]
        pos = np.array([[float(x) for x in line.split()[1:4]] for line in lines]).reshape(-1, 3)
        if frac is not None:
            return symbols, pos, None
        return symbols, None, pos * scale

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
        if data is not None:
            self._settings[keyword] = (data, True)
        else:
            default = _DEFAULT_TEXT.get(keyword, default_value)
            self._settings[keyword] = ("-" if default is None else str(default), False)
            data = default_value
        if data is None:
            return None
        return dtype(data)
