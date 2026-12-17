# Changelog

## 2.0.0 (unreleased)

2.0.0 changes where `symwannier wannierize` writes its output, and several
defaults that can change the results. Check the first two sections before
updating scripts or comparing with results of 1.1.0.

### Changed: where the output goes (#26)

- `symwannier wannierize` writes wannier90's file names into a directory of its
  own, next to the input files: `symwan/` (`symwan_sa/` with `-S`).

  | 1.1.0 (next to the inputs) | 2.0.0 |
  |---|---|
  | `prefix_py_hr.dat` | `symwan/prefix_hr.dat` |
  | `prefix_py_tb.dat` | `symwan/prefix_tb.dat` |
  | `prefix_py_u.mat`, `prefix_py_u_dis.mat` | `symwan/prefix_u.mat`, `symwan/prefix_u_dis.mat` |

- `--output-dir DIR` (`-o DIR`) writes to DIR instead. `-o .` writes to the
  current directory, as wannier90.x does, and then overwrites wannier90.x's files
  of the same name.
- The files keep wannier90's format down to the first line, which TRIQS reads
  word by word; the version and the options of a run are recorded in
  `symwan/prefix.log` (#30).
- `Wannierize(...)` takes its options by keyword only: `Wannierize("Fe", True)`
  must become `Wannierize("Fe", lsym=True)` (#29).

### Changed: defaults and behaviour that can change the results

- The spread is minimized by conjugate gradients with wannier90's line search
  (`--minimizer cg`, the default; `sd` and `lbfgs` are also available).
  1.1.0 used steepest descent with the step capped at 1, which could stop before
  convergence; runs that had converged give the same spread to 1e-8 (#21).
- With `-S`, every step of the minimization respects the crystal symmetry (#21).
- After the little-group average, `U(k)` is projected onto the nearest unitary
  matrix; the average left it non-unitary by up to 4e-5, which went into hr.dat
  and tb.dat (#22).
- The branch of `Im ln M_nn` is taken closest to the projection centres
  (wannier90's `guiding_centres`, on by default here; `guiding_centres = .false.`
  in the win file restores the principal branch) (#19).
- The k-points of the `.nnkp` are snapped to the exact rationals of the
  Monkhorst-Pack grid (`--snap-kp false` keeps them as written). This changes
  nothing on grids whose k-points are exact in 8 decimals, such as 4x4x4 or
  8x8x8 (#10).
- Amn is checked for little-group symmetry when it is read, with a warning,
  instead of being symmetrized (#15).
- win keywords are matched as in wannier90: in any case, followed by `=`, `:`
  or a blank. 1.1.0 missed `num_iter 50` and `NUM_ITER = 50` and used the
  default. A keyword given twice, or given without a value, is now an error
  (#28).
- The R-vectors of `hr.dat` and `tb.dat` are chosen as wannier90 chooses them
  (`hamiltonian_wigner_seitz`): a point is on the boundary of the Wigner-Seitz
  supercell when its squared distance is within `ws_distance_tol`^2 (1e-10
  Angstrom^2) of the smallest one. Earlier versions took 1e-5 Angstrom^2, which
  counted nearby points as on the boundary as well: Sb had 91 R-vectors
  instead of wannier90's 77 and graphene 43 instead of 39, and the interpolated
  bands differed from wannier90's by up to 0.18 eV (Sb) and 0.017 eV
  (graphene). H(k) on the k-points of the mesh does not change. `ws_search_size`
  and `ws_distance_tol` are read from the win file, and the lattice is taken from
  `unit_cell_cart` rather than from the 7 decimals of `prefix.nnkp` (#39).
- The disentanglement stops as wannier90's does: when delta has been below
  `dis_conv_tol` (1e-10) for `dis_conv_window` (3) iterations in a row. Earlier
  versions stopped at the first delta below 1e-10, two iterations sooner as a
  rule; Omega changes by less than 1e-8 Angstrom^2 in the test inputs.
  `dis_conv_tol`, `dis_conv_window`, `conv_tol` and `conv_window` are read from
  the win file; `conv_window` > 1 stops the minimization when the change of
  Omega has been at most `conv_tol` for that many iterations, as in wannier90
  (off by default, as there) (#44).
- With `dis_froz_proj = .true.` and neither `dis_proj_min` nor `dis_proj_max` in
  the win file, the thresholds are determined as wannier90's develop (after
  4.0.1) determines them (`dis_proj_auto`, on by default): the projectabilities
  of all bands and k-points in 64 bins over [0, 1] are split into
  `dis_proj_auto_num_classes` (5) classes by multi-Otsu thresholding, and
  `dis_proj_min` and `dis_proj_max` are the lowest and highest thresholds.
  Earlier versions had a rule of their own, which, for an index that missed a
  factor of the number of k-points, nearly always set `dis_proj_min` to its cap
  of 0.25: Ni_atom_proj had 9.5 bands per k-point in the outer window for
  `num_wann` = 9, and Omega_I = 5.382 Angstrom^2; now dis_proj_min = 0.0547,
  dis_proj_max = 0.8828, 11.4 bands and Omega_I = 4.904 Angstrom^2, as
  wannier90.x of develop gives (Fe_atom_proj without its thresholds: the same
  thresholds as wannier90.x, 0.0547 and 0.8672, and the same Omega to 1e-6). As
  in wannier90, the win file gives both thresholds or neither,
  `dis_proj_auto = .false.` needs both, and `dis_proj_auto = .true.` with them,
  or `dis_proj_auto_num_classes` without the automatic thresholds, is an error
  (#49).

### Added

- `symwannier wannierize -S --write-hr-irr` also writes
  `prefix_hr_irr.h5` (HDF5, with h5py: `pip install symWannier[hdf5]`), H(R)
  by one block of each orbit of the site symmetry and of hermiticity (2.6 to 37
  times fewer values for the test inputs; format in `docs/hr_irr_format.md`);
  `symwannier expand-hr` writes `prefix_hr.dat` from it on the same R-vectors,
  and `symwannier show-hr` prints it as text. When H(R) is not symmetric to
  1e-6 eV, the file is not written and the run ends with an error that names
  the dis_win_max to use.
- Under Parameters, the log lists every keyword symWannier reads from the win
  file with the value it used, as given or marked `(default)`, and then the
  keywords of the win file it did not read (but those that go into
  `prefix.nnkp`), such as typos or wannier90.x features it does not have;
  prefix.json has both (`parameters.win`, `parameters.win_not_read`) (#45).
- Distribution of `symwannier wannierize` over k-points with MPI
  (`pip install symWannier[mpi]`, `mpirun -n N symwannier wannierize ...`) (#20).
- Projectability disentanglement, with `dis_proj_min` / `dis_proj_max`, and the
  `atom_proj` interface of the bundled QE 7.4.1 / 7.6 pw2wannier90 patches
  (#13). It refuses to run when the projections are not orthonormal (#18). As in
  wannier90 (4.0 and later), `dis_froz_proj = .true.` in the win file turns it
  on; there is no command-line option for it (the `-P` of the development
  versions is gone, and so is `Wannierize(projectability_disentangle=...)`), so
  that the win file decides the windows for symWannier and wannier90.x alike. A
  win file with `dis_froz_proj = .true.`, which 1.1.0 did not read and ran with
  the energy windows, now gets the projectability windows (#50).
- `symwannier expand --dmn` writes wannier90's `.dmn` file, and `--spn` expands
  `prefix.ispn` to `prefix.spn` (#16, #17).
- `write_u_matrices = .true.` writes `prefix_u.mat` and `prefix_u_dis.mat` in
  wannier90's format (#23).
- `prefix.chk`, wannier90's checkpoint file, is written to the output
  directory, for postw90.x, `wannier90.x` with `restart = plot` or
  `restart = wannierise`, WannierBerri and the like (#37).
- `bands_plot = .true.` with `kpoint_path` writes the interpolated bands as
  wannier90 does: `prefix_band.dat`, `prefix_band.kpt`,
  `prefix_band.labelinfo.dat` and `prefix_band.gnu` (gnuplot format,
  `bands_plot_mode = s-k`, the R-vectors of `hr.dat`) (#38).
- `use_ws_distance`, on by default as in wannier90 3.x and 4.x: the interpolated
  bands put each `H_ij(R)` at the `R + T` (`T` a supercell vector) nearest to the
  distance between the centres of `i` and `j`, and `prefix_wsvec.dat` is written
  next to `hr.dat` with the shifts `T`, in wannier90's format.
  `use_ws_distance = .false.` gives the bands of #38 (#40).
- `write_xyz = .true.` writes `prefix_centres.xyz` as wannier90 does: atoms
  from `atoms_frac` or `atoms_cart` (in Angstrom or Bohr), labelled by their
  element symbol, and centres moved into the home cell with
  `translate_home_cell = .true.` (#30).
- Each run of `symwannier wannierize` is logged to `prefix.log` in the output
  directory, with the version, the command and everything printed (#30).
- What `symwannier wannierize` prints is arranged in sections (`== Title ==`),
  starting with a table of the run's parameters, with one table row per
  iteration. Centres are printed at the start and the end, or every
  `num_print_cycles` iterations; warnings start with `WARNING:`, and a run that
  stops at `num_iter` or `dis_num_iter` without converging says so. The
  `! Initial:` and `! Final:` lines are kept; the `n-th` lines and the per-step
  `OmegaI` lines are not (#33).
- `prefix.json` in the output directory: the parameters, the convergence history
  and the final centres, spreads and Omega of the run, for scripts (#33).
- Warnings when the representation matrices are not unitary (a degenerate
  multiplet cut by `num_bands`) and when the outer window reaches above the
  bands the expansion reproduces (#15, #16). These are one warning, given only
  when such bands are inside the outer window (a line of information otherwise);
  without `dis_win_max` the window reaches the highest eigenvalue, as in
  wannier90. The bands of a cut multiplet are left out of the Amn G_k check,
  which reported them as an asymmetry of Amn (#34).

### Fixed

- A win file whose blocks are not each `begin name` ... `end name`, with nothing
  else on these lines, is refused, also for the blocks symWannier does not read:
  a keyword appended to a file that ended with `end kpoints` and no newline
  (`end kpointsdis_froz_proj = .true.`) was lost without a word, the keyword not
  read and the block left open (wannier90 4.0.1 also drops it; its develop
  stops). Any other line that starts with `begin` or `end`, and a block given
  twice, are refused too; this also refuses the labels `BEGIN` and `END` in
  `kpoint_path` and `explicit_kpath_labels`, which wannier90 allows (#51).
- With its output sent to a file (`> out 2>&1`), `symwannier wannierize` wrote
  the report and its messages out of order: the messages went to stderr and the
  report, buffered, to stdout, so the section headings of the report stood
  empty at the end. The messages now go to stdout with the report, in the order
  of `prefix.log`; warnings and errors still go to stderr (#48).
- The values the symmetrization measures are listed as `name = value` under a
  heading that says which U they are about (`symmetrization of the initial
  U_dis`, `... initial U`, `... final U`); the change of U by the average over
  G_k and the expansion to the full BZ together is given relative to U, as the
  others, instead of as the sum of |dU| per k-point (#48).
- The bands of multiplets cut by `num_bands` are reported in one warning, with
  a table of one row per irreducible k-point (its bands as ranges and the least
  norm they keep under G_k), instead of one `WARNING:` line per band: CeB6
  (182 bands, 12x12x12) had 146 of them, at 13 k-points; the G_k check of Amn
  gives the number of those bands it leaves out instead of naming each (#48).
- The check that the symmetry expansion of Mmn holds for every band, without
  disentanglement, is reported at the end of the input, as `Mmn: M(k+b,-b) =
  M(k,b)^dagger after the symmetry expansion, for all N bands`, instead of after
  the table of parameters as `Mmn: the expansion reproduces all N bands` (#48).
- The message on the bands along `kpoint_path` said that they were interpolated
  as by wannier90 with `use_ws_distance = .false.`, also when `use_ws_distance`
  was on (the default since #40); it now says which of the two was used (#48).
- Messages reworded for users: the guiding centres, the thresholds and band
  counts of the projectability windows (as `name = value`),
  `deviation from unitarity` for `max |sigma - 1|`, Bloch states instead of
  "bands" where band-k-point pairs are counted, `min weight` in the table of cut
  multiplets, the energies of the windows in the table of parameters with
  `dis_froz_proj` given as bounds the projectability works within, and the
  keywords of the win file that symWannier does not read. The lattice shifts of
  the projection centres and the statistics of the projectability are logged at
  debug level (#48).
- Full-BZ `.mmn` files whose neighbour blocks are ordered differently at the zone
  boundary are read correctly (#12).
- The SVD is retried with LAPACK's `gesvd` when `gesdd` does not converge (#25).
- The example scripts use the current commands (#27).
- The frozen window follows wannier90 (#35): there is none without
  `dis_froz_max` (energy-window disentanglement used to stop with a shape
  mismatch), `dis_froz_min` defaults to `dis_win_min`, and frozen bands are
  taken from the outer window only. `dis_froz_min` without `dis_froz_max` is an
  error, as in wannier90.
- The energy windows include their bounds, and windows upside down
  (`dis_win_max < dis_win_min`, `dis_froz_max < dis_froz_min`) are an error, as
  in wannier90. An outer window with fewer states than `num_wann`, or a frozen
  window with more, is reported at the k-point where it happens instead of
  stopping on a shape or LAPACK error (#36).
- A `.nnkp` file that cannot be parsed stops with an error naming the file,
  instead of a printed message and a run that fails later elsewhere. A k-point
  missing from the full mesh is an error instead of index -1. The debugging
  prints of the symmetry code are gone, or are log messages. `requests`, which
  was not used, is no longer a dependency, and `requires-python = ">=3.10"`
  states the versions CI tests (#41).

- `num_bands` in the win file (`num_wann` when it is not given, as in
  wannier90) must be the number of bands in the files, which with
  `exclude_bands` is the number left; otherwise it is an error, as in
  wannier90. Before, a wrong value was ignored, and a win file without
  `num_bands` for files with more bands than `num_wann` silently ran no
  disentanglement iterations (#43).

- Projection centres from `prefix.nnkp`, which gives them with five decimals:
  the lattice shifts of the centres under the symmetry operations are now
  rounded to lattice vectors. They were off by 1e-5, which broke the symmetry
  slightly where a centre is not a short decimal, in the expansion of Amn to
  the full BZ (`symwannier expand`, `-s`, `-S`) and in the `-S`
  symmetrization. Graphene: with `-S`, H(R) changes by 2e-5 eV and is now
  symmetric to 5e-10 eV (Omega changes by 4e-9 Angstrom^2); with `-s`, H(R)
  changes by 3e-6 eV; the expanded Amn by 2e-5. The other test inputs are
  unchanged (#46).

### Performance

- Batched contractions through BLAS and vectorized k-point lookups: the test
  suite ran 5.6 times faster, with unchanged results (#14).
