# Changelog

## 2.0.0 (unreleased)

2.0.0 changes where `symwannier wannierize` writes its output, and several
defaults that can change the results. Check the first two sections before
updating scripts or comparing with results of 1.1.0.

### Changed: where the output goes (#26)

- `symwannier wannierize` writes its output with wannier90's file names to
  `symwan/` (`symwan_sa/` with `-S`) next to the input files.

  | 1.1.0 (next to the inputs) | 2.0.0 |
  |---|---|
  | `prefix_py_hr.dat` | `symwan/prefix_hr.dat` |
  | `prefix_py_tb.dat` | `symwan/prefix_tb.dat` |
  | `prefix_py_u.mat`, `prefix_py_u_dis.mat` | `symwan/prefix_u.mat`, `symwan/prefix_u_dis.mat` |

- `--output-dir DIR` (`-o DIR`) writes to DIR instead. `-o .` writes to the
  current directory, as wannier90.x does, and overwrites wannier90.x's files of
  the same name.
- `symwannier wannierize` renames an output directory that holds files of a
  previous run to `symwan.1/` (`symwan_sa.1/`, `DIR.1/` with `-o DIR`; `.2`,
  `.3`, ... if taken) before the run, unless it holds the input files or the
  current directory (#59).
- The first lines of the files are the same as in wannier90 (TRIQS parses
  them); the version and options of a run are recorded in `symwan/prefix.log`
  (#30).
- `Wannierize(...)` takes its options by keyword only: `Wannierize("Fe", True)`
  must become `Wannierize("Fe", lsym=True)` (#29).

### Changed: defaults and behavior that can change the results

- The spread is minimized by conjugate gradients with wannier90's line search
  (`--minimizer cg`, the default; `sd` and `lbfgs` are also available). 1.1.0
  used steepest descent with the step capped at 1, which could stop before
  convergence; converged runs give the same spread to 1e-8 (#21).
- With `-S`, every step of the minimization keeps the crystal symmetry (#21).
- After the little-group average, `U(k)` is projected onto the nearest unitary
  matrix. Before, it could deviate from unitarity by up to 4e-5, which affected
  hr.dat and tb.dat (#22).
- The branch of `Im ln M_nn` is chosen closest to the projection centers
  (wannier90's `guiding_centres`, on by default here; `guiding_centres = .false.`
  gives the principal branch) (#19).
- The k-points of the `.nnkp` file are rounded to the exact Monkhorst-Pack grid
  (`--snap-kp false` keeps them as written). This changes nothing for grids
  such as 4x4x4 or 8x8x8 whose k-points are exact with 8 decimals (#10).
- Amn is checked for little-group symmetry when it is read, with a warning,
  instead of being symmetrized (#15).
- win keywords are matched as in wannier90: case-insensitive, followed by `=`,
  `:` or a blank. 1.1.0 missed `num_iter 50` and `NUM_ITER = 50`. A keyword
  given twice or without a value is an error (#28).
- The R-vectors of `hr.dat` and `tb.dat` are chosen as in wannier90
  (`hamiltonian_wigner_seitz`, with `ws_distance_tol` and `ws_search_size` from
  the win file). 1.1.0 used a looser tolerance and found extra R-vectors (Sb:
  91 instead of 77), which changed the interpolated bands by up to 0.18 eV;
  H(k) on the k-mesh is unchanged. The lattice is taken from `unit_cell_cart`
  instead of the 7 decimals of `prefix.nnkp` (#39).
- The disentanglement stops as in wannier90, when delta has been below
  `dis_conv_tol` (1e-10) for `dis_conv_window` (3) consecutive iterations;
  Omega changes by less than 1e-8 Angstrom^2 for the test inputs.
  `dis_conv_tol`, `dis_conv_window`, `conv_tol` and `conv_window` are read from
  the win file (#44).
- `dis_froz_proj = .true.` in the win file, which 1.1.0 ignored, turns on
  projectability disentanglement, as in wannier90 4.0 (#50).
- With `dis_froz_proj = .true.` and neither `dis_proj_min` nor `dis_proj_max`,
  the thresholds are determined as in the development version of wannier90
  (`dis_proj_auto`: multi-Otsu thresholding of the projectabilities into
  `dis_proj_auto_num_classes` (5) classes). The rule of the development
  versions of symWannier nearly always gave `dis_proj_min` = 0.25; for
  Ni_atom_proj, Omega_I changes from 5.382 to 4.904 Angstrom^2, the value
  wannier90.x gives (#49).
- Bohr is converted to Angstrom with CODATA 2022 (0.529177210544), the default
  of wannier90 v4, instead of CODATA 2006 (0.52917720859, wannier90 3.1). This
  changes `unit_cell_cart` and `atoms_cart` given in bohr (`symwannier nnkp`
  used CODATA 2022 already); lengths change by 3.7e-9 relatively (the band
  path of GaAs by 1e-8 in its last decimals) (#62).

### Added

- `symwannier nnkp prefix` writes prefix.nnkp from prefix.win, the same file as
  `wannier90.x -pp prefix` of wannier90 4.x apart from the date (b-vector
  shells, including `shell_list`, `kmesh_tol` and `search_shells`; the
  projections syntax; `auto_projections`; `exclude_bands`). Random projections,
  `select_projections`, `gamma_only`, `kmesh_shell_from_file` and
  `higher_order_n` stop with an error (#60).
- `symwannier wannierize -S --write-hr-irr` writes `prefix_hr_irr.h5` (HDF5,
  `pip install symWannier[hdf5]`) with only the symmetry-irreducible blocks of
  H(R) (2.6 to 37 times fewer values for the test inputs; format in
  `docs/hr_irr_format.md`). `symwannier expand-hr` converts it to
  `prefix_hr.dat`, and `symwannier show-hr` prints it. If H(R) is not
  symmetric to 1e-6 eV, the file is not written and the run ends with an error
  (#47).
- The log lists each win keyword used with its value (`(default)` if not
  given) and the keywords that are ignored; prefix.json has both (#45).
- MPI parallelization of `symwannier wannierize` over k-points
  (`pip install symWannier[mpi]`, `mpirun -n N symwannier wannierize ...`) (#20).
- Projectability disentanglement (`dis_froz_proj = .true.`, `dis_proj_min`,
  `dis_proj_max`, as in wannier90 4.0) and the `atom_proj` interface of the
  bundled QE 7.4.1 / 7.6 pw2wannier90 patches (#13, #50). Projectability
  disentanglement stops when the projectability exceeds 1, i.e. when the
  projections are not orthonormal (#18).
- `symwannier expand --dmn` writes wannier90's `.dmn` file, and `--spn` expands
  `prefix.ispn` to `prefix.spn` (#16, #17).
- `write_u_matrices = .true.` writes `prefix_u.mat` and `prefix_u_dis.mat` (#23).
- `prefix.chk`, wannier90's checkpoint file, for postw90.x, `wannier90.x`
  (`restart = plot` or `wannierise`) and WannierBerri (#37).
- `bands_plot = .true.` with `kpoint_path` writes the interpolated bands in
  wannier90's gnuplot format (#38), with `use_ws_distance` (on by default, as
  in wannier90) and `prefix_wsvec.dat` (#40). `prefix_band.gnu` has the special
  points and the ranges as variables and commented-out commands for png, eps
  and pdf (#58).
- `write_xyz = .true.` writes `prefix_centres.xyz` (#30).
- `prefix.log` with the version, the command line and the console output (#30),
  and `prefix.json` with the parameters, the convergence history and the
  results (#33).
- The console output is divided into sections, with a table of parameters and
  one row per iteration; a run that reaches `num_iter` or `dis_num_iter`
  without converging gives a warning (#33, #48). As in QE, every line is
  indented by four blanks, and lines longer than 80 characters are wrapped; the
  spread is on the lines `!   Initial:` and `!   Final:`. The output begins with
  the version, the git commit (when run from a git checkout, also in
  `prefix.json`), the start time, the command line and the directory (#57).
  The timing at the end lists the steps of the run (input, disentanglement,
  spread minimization, output) with the share of the total time;
  `prefix.log` also has the parts of each step, indented below it (#61).
- Warnings when the representation matrices are not unitary because
  `num_bands` cuts a degenerate multiplet, and when such bands are inside the
  outer window (#15, #16, #34).

### Fixed

- Malformed `begin`/`end` lines in the win file are an error. Before, a keyword
  appended to `end kpoints` without a newline was silently ignored. Unlike
  wannier90, `BEGIN` and `END` cannot be used as labels in `kpoint_path` and
  `explicit_kpath_labels` (#51).
- Console output redirected to a file was out of order (#48).
- `.mmn` files whose neighbor blocks are ordered differently at the zone
  boundary are read correctly (#12).
- The SVD is retried with LAPACK's `gesvd` when `gesdd` does not converge (#25).
- The example scripts use the current commands (#27).
- Frozen window as in wannier90: none without `dis_froz_max` (energy-window
  disentanglement stopped with a shape mismatch), `dis_froz_min` defaults to
  `dis_win_min`, and frozen bands are taken from the outer window only (#35).
- The energy windows include their bounds; inverted windows, an outer window
  with fewer states than `num_wann` and a frozen window with more are errors
  that name the k-point (#36).
- A `.nnkp` file that cannot be parsed and a k-point missing from the mesh are
  errors. `requests` is no longer a dependency; `requires-python = ">=3.10"`
  (#41).
- `num_bands` in the win file must match the number of bands in the files.
  Before, a wrong value was ignored, and without `num_bands` no
  disentanglement was done (#43).
- The lattice shifts of the projection centers under the symmetry operations
  are rounded to lattice vectors. The 5 decimals of `prefix.nnkp` broke the
  symmetry slightly (graphene with `-S`: H(R) changes by 2e-5 eV and is now
  symmetric to 5e-10 eV) (#46).
- `symwannier expand` gives a warning when `prefix.win` cannot be read (#53).

### Performance

- Batched contractions through BLAS and vectorized k-point lookups: the test
  suite runs 5.6 times faster with unchanged results (#14).
