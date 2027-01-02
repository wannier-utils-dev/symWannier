# Changelog

## 2.1.0 (unreleased)

### Added

- Experimental: `symwannier wannierize -V` (`--variational`) minimizes the
  total spread directly over the disentangled subspace and the gauge together
  (A. Damle, A. Levitt and L. Lin, Multiscale Model. Simul. 17, 167 (2019)),
  by L-BFGS-B with the analytic gradient, instead of disentanglement followed by
  the spread minimization. With `-S` only the matrices at the irreducible
  k-points are optimized, keeping the site symmetry, following J. Qiao,
  G. Cistaro and N. Marzari, arXiv:2612.38492 (2026). One MPI rank only; the
  default minimization is unchanged (#70).
- `-S -V` evaluates the spread and its gradient from the irreducible k-points,
  rebuilding the overlaps of the other k-points in the space of the Wannier
  functions (Qiao, Cistaro and Marzari, arXiv:2612.38492, Eq. (S72)). It uses
  the full k-mesh when the starting gauge is not symmetry adapted, and at points
  where a diagonal overlap lies on the branch cut of its logarithm.
  prefix.json records `"variational_ibz"` (#71).
- `-S -V` also disentangles from the irreducible k-points and no longer keeps
  the overlaps of the full k-mesh in memory; what needs them builds them a block
  of k-points at a time. It disentangles on the full k-mesh when Omega_I from the
  irreducible k-points differs from that on the full mesh by more than
  1e-8 Ang^2. prefix.json records `"disentanglement_ibz"` (#72).
- `-V --variational-method stiefel` minimizes by a Riemannian L-BFGS on the
  unitary group and the Stiefel manifold of the subspace instead of L-BFGS-B on
  Cayley parameters: fewer variables (X and the span of the subspace are not
  counted twice), the same spread; Fe with SOC (10x10x10, `-S`) in half the
  time (51 s against 99 s), and down the long valley of the spread in a third of
  the iterations. With `-S` the steps are averaged over the little group. The
  default stays `cayley`; prefix.json records `"variational_method"` (#76).
- Experimental: Wannier functions without prefix.iamn / prefix.amn, from Mmn
  alone. `symwannier wannierize --auto atoms` starts from the most localized
  functions on the atoms, `--auto free` from any centers for a small spread
  (with `-S`, from targets found by the symmetry of the bands), and
  `--target win|FILE[:NAME]` from the centers and representations of the
  projections of the win file, which may differ from those of the DFT run, or
  of a file of targets. `--export-amn` writes the projections. The default
  is unchanged; `--amn` states it (#81).
- Experimental: `symwannier find-targets` finds the centers and representations
  that match the bands at the k-points of the mesh (`--atoms-only`; `--refine N`
  minimizes the best ones), and `symwannier compare-targets` lists the results
  for the targets of a file (#81).

- `symwannier nnkp --no-projections` writes prefix.nnkp without projections, for a
  DFT run without Amn (`write_amn = .false.`); `num_wann` is then not needed.
  The prefix.isym of such a run can be read (#83).
- `num_wann` can be left out of the win file with `--auto`: all bands without
  energy windows, else, with `--auto atoms`, the valence shells of the atoms, and
  others if the representations of the frozen bands need them (#84).

### Changed

- `symwannier nnkp` writes real numbers with 12 decimals instead of wannier90's 5 to 8,
  so that the centers of the projections keep the symmetry: for MgB2 (B at 1/3, 2/3) the
  symmetry error of Amn is 5e-9 instead of 2e-5. Results can change by about as much (#85).
- `wannierize -S` keeps the symmetry in the disentanglement: at each step the
  states are chosen for each representation of the projections. **Results change
  where the disentanglement broke the symmetry**; elsewhere they are the same
  (#81).
- `wannierize -s` and `-S` with disentanglement leave out of the outer window the
  highest bands at the k-points where `num_bands` cuts their degenerate multiplet
  (or where they are not closed under the little group for another reason), and
  list them in the log: they cannot be symmetrized and broke the symmetry of the
  disentangled subspace. **Results change where there are such bands**: Omega of
  the test inputs with `-S` by +4e-5 (Sb) and +0.009 Ang^2 (Ni), and with `-S -V`,
  which can now optimize the subspace there, by -0.22 (Sb) and -0.018 Ang^2 (Ni);
  the final U of Ni is symmetric to 2e-10 instead of 4e-3. They are kept, with a
  warning, where one is frozen or fewer than `num_wann` bands would be left.
  `--keep-cut-bands` gives the previous behaviour. prefix.json records
  `"num_bands_left_out"` (#80).
- `symwannier nnkp`, `expand` and `expand-hr` report as `wannierize` does:
  the version, the command line, sections, the files written, and for
  `expand` the time of each step (#67).

- The report of `wannierize` has blank lines between its parts, and long values are
  wrapped in their own column. `-V` lists what it optimizes in one table; the sums over the
  stars of k-points are printed with `--log-level DEBUG` only (#82).

### Fixed

- `--auto` and `--target` stopped with "the average over the little groups is not a
  projection" when prefix.isym has no operation with time reversal (#87).

- `-V` stops when Omega has decreased by less than 1e-8 Ang^2 over the last 10
  iterations (or when it changes by rounding only, L-BFGS-B takes no further step
  and the gradient is below 1e-8), instead
  of when one L-BFGS-B run changed it by less than 1e-8 Ang^2: a run ended by one
  iteration that lowered Omega little could stop the minimization where Omega
  was still decreasing (Fe with SOC, 10x10x10: 2.4e-6 Ang^2 above, now 9e-8;
  178 -> 254 iterations). Results of `-V` change accordingly (#75).

### Performance

- `-S -V` forms the products with the symmetry matrices (the rotations of the
  projections, block monomial, and the representation matrices of the bands)
  from their nonzero entries: Fe with SOC, 10x10x10, minimization 102 s -> 71 s,
  peak memory 0.95 GB -> 0.77 GB; the spread and its gradient change by
  rounding only (#73).
- `-S -V` keeps one copy of the overlaps of the irreducible k-points (the data
  read, shared by the disentanglement and the minimization, instead of three),
  frees M0 U_opt after the disentanglement, builds the full-mesh overlaps in
  blocks of at most 256 MB, and forms M0^dagger U without a copy of M0^dagger:
  Fe with SOC, 10x10x10, peak memory 0.76 GB -> 0.66 GB. The overlaps of the
  irreducible k-points no longer pass through the representation matrix of the
  identity (the unit matrix to ~1e-15), so results change by rounding (#74).
- `-S -V` keeps the little-group matrices (rotations of the projections and
  representation matrices of the free bands) by their nonzero entries only,
  built one irreducible k-point at a time: memory linear instead of quadratic
  in the number of orbitals while each row and column has a few nonzero
  entries (degenerate multiplets, orbital shells; estimated 5 GB -> 0.3 GB for
  300 orbitals, 36 irreducible k-points, 48 operations). Results unchanged (#77).
- The representation matrices of the bands read from prefix.isym
  (`Sym.repmat`) are kept by their nonzero entries (`sym.BlockMatrices`),
  instead of a dense nks x nsym x nbnd^2 array (Fe with SOC, 10x10x10: 55 MB,
  0.4% nonzero; about 10 GB for 600 bands, 36 irreducible k-points and 48
  operations). Indexing `repmat[ik, isym]` still gives the dense matrix.
  Results unchanged (#78).
- `-S -V` keeps the matrices that expand the gauge and the overlaps from the
  irreducible k-points (T and W) by their nonzero entries from the start,
  instead of forming them densely first. Setup for a 10x10x10 mesh with 12
  b-vectors and 126 orbitals (the projections of Fe repeated): 52 s -> 4 s,
  peak memory 5.6 GB -> 0.26 GB; 306 orbitals: 8 s, 0.5 GB. Results change by
  rounding only (#79).

## 2.0.0 (2026-12-20)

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
- The output directory of a previous run is renamed (`symwan.1/`, `.2`, ...)
  before a run, unless it holds the input files or the current directory
  (#59).
- The first lines of the files are the same as in wannier90 (TRIQS parses
  them); the version and options of a run are recorded in `symwan/prefix.log`
  (#30).
- `Wannierize(...)` takes its options by keyword only: `Wannierize("Fe", True)`
  must become `Wannierize("Fe", lsym=True)` (#29).

### Changed: defaults and behavior that can change the results

- The spread is minimized by conjugate gradients with wannier90's line search
  (`--minimizer cg`, the default; also `sd` and `lbfgs`). 1.1.0's steepest
  descent could stop early; converged runs give the same spread to 1e-8 (#21).
- With `-S`, every step of the minimization keeps the crystal symmetry (#21).
- After the little-group average, `U(k)` is made unitary again; it was off by
  up to 4e-5 (#22).
- The branch of `Im ln M_nn` is chosen closest to the projection centers
  (wannier90's `guiding_centres`, on by default here; `guiding_centres = .false.`
  gives the principal branch) (#19).
- The k-points of the `.nnkp` file are snapped to the exact Monkhorst-Pack
  grid (`--snap-kp false` keeps them); no change for grids such as 4x4x4 (#10).
- Amn is checked for little-group symmetry when it is read, with a warning,
  instead of being symmetrized (#15).
- win keywords are read as in wannier90 (any case; `=`, `:` or a blank). A
  keyword given twice or without a value is an error (#28).
- The R-vectors of `hr.dat` and `tb.dat` are chosen as in wannier90, with the
  lattice of `unit_cell_cart`. 1.1.0 found extra R-vectors, which changed the
  interpolated bands by up to 0.18 eV (Sb); H(k) on the k-mesh is unchanged
  (#39).
- The disentanglement stops as in wannier90 (`dis_conv_tol`,
  `dis_conv_window`; also `conv_tol`, `conv_window` are read); Omega changes by
  less than 1e-8 Angstrom^2 for the test inputs (#44).
- `dis_froz_proj = .true.` in the win file, which 1.1.0 ignored, turns on
  projectability disentanglement, as in wannier90 4.0 (#50).
- Without `dis_proj_min` and `dis_proj_max`, the projectability thresholds
  are chosen as in wannier90's development version (`dis_proj_auto`) (#49).
- Bohr is CODATA 2022 (0.529177210544), as in wannier90 4.x, instead of
  CODATA 2006; lengths given in bohr change by 3.7e-9 (#62).

### Added

- `symwannier nnkp prefix` writes prefix.nnkp as `wannier90.x -pp` of
  wannier90 4.x does; random projections, `select_projections`, `gamma_only`,
  `kmesh_shell_from_file` and `higher_order_n` > 1 are not supported (#60).
- `symwannier wannierize -S --write-hr-irr` writes `prefix_hr_irr.h5` with
  only the symmetry-irreducible blocks of H(R) (`pip install
  symWannier[hdf5]`; the run stops if H(R) is not symmetric to 1e-6 eV);
  `symwannier expand-hr` and `show-hr` read it (#47).
- The log lists each win keyword used with its value (`(default)` if not
  given) and the keywords that are ignored; prefix.json has both (#45).
- MPI parallelization of `symwannier wannierize` over k-points
  (`pip install symWannier[mpi]`, `mpirun -n N symwannier wannierize ...`) (#20).
- Projectability disentanglement (`dis_froz_proj`, `dis_proj_min`,
  `dis_proj_max`, as in wannier90 4.0) and the `atom_proj` interface of the
  bundled QE 7.4.1 / 7.6 pw2wannier90 patches (#13, #50); the projections
  must be orthonormal (projectability at most 1) (#18).
- `symwannier expand --dmn` writes wannier90's `.dmn` file, and `--spn` expands
  `prefix.ispn` to `prefix.spn` (#16, #17).
- `write_u_matrices = .true.` writes `prefix_u.mat` and `prefix_u_dis.mat` (#23).
- `prefix.chk`, wannier90's checkpoint file, for postw90.x, `wannier90.x`
  (`restart = plot` or `wannierise`) and WannierBerri (#37).
- `bands_plot = .true.` with `kpoint_path` writes the interpolated bands as
  wannier90 does, with `use_ws_distance` and `prefix_wsvec.dat` (#38, #40,
  #58).
- `write_xyz = .true.` writes `prefix_centres.xyz` (#30).
- `prefix.log` (the console output, with the version and the command line)
  and `prefix.json` (parameters, convergence and results) (#30, #33).
- A clearer console output: sections, one row per iteration, a warning when
  the iterations do not converge, and the time of each step (#33, #48, #57,
  #61).
- A warning when `num_bands` cuts a degenerate multiplet (#15, #16, #34).

### Fixed

- Malformed `begin`/`end` lines in the win file are an error (#51).
- Console output redirected to a file was out of order (#48).
- `.mmn` files whose neighbor blocks are ordered differently at the zone
  boundary are read correctly (#12).
- The SVD is retried with LAPACK's `gesvd` when `gesdd` does not converge (#25).
- The example scripts use the current commands (#27).
- The frozen and outer windows work as in wannier90, and impossible windows
  are errors that name the k-point (#35, #36).
- A `.nnkp` file that cannot be parsed and a k-point missing from the mesh are
  errors; Python 3.10 or later is required (#41).
- `num_bands` in the win file must match the files; before, without it no
  disentanglement was done (#43).
- Projection centers that `prefix.nnkp` rounds to 5 decimals (graphene) broke
  the symmetry of H(R) with `-S` by 4e-5 eV; now 5e-10 eV (#46).
- `symwannier expand` gives a warning when `prefix.win` cannot be read (#53).

### Performance

- The test suite runs 5.6 times faster, with unchanged results (#14).
