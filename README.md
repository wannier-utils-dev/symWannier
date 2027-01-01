# symWannier

A collection of codes to construct Wannier functions using crystal symmetry.
By using this package, users only need to calculate the wave functions, overlap matrices (Mmn), and projection matrices (Amn) in the irreducible Brillouin zone (IBZ).
Mmn and Amn files for the full Brillouin zone, required by the [wannier90](http://www.wannier.org/) package, can be generated using the symmetry information.
Users can also use the Python scripts included in this package to construct maximally-localized Wannier functions.
There is an option to calculate symmetry-adapted Wannier functions.

## Installation

You can install this package using pip:

```
pip install symWannier
```

## IBZ calculation using wannier90

Run SCF and NSCF calculations to obtain wave functions in the irreducible Brillouin zone (IBZ).
```
pw.x < scf.in
pw.x < nscf.in
```

In the NSCF calculation, k-points should be generated automatically as
```
K_POINTS {automatic}
8 8 8 0 0 0
```

Prepare prefix.win and generate prefix.nnkp. You can use the same prefix.win that is used in the original wannier90 calculation.
```
wannier90.x -pp prefix
```

```symwannier nnkp prefix``` writes prefix.nnkp without wannier90.x:
the lattice, k-points, b-vectors, projections and exclude_bands of wannier90
4.x, in its layout, but with 12 decimals. wannier90.x writes the centers of the
projections with 5 (1/3 as 0.33333), which breaks the symmetry of Amn by about
1e-5; give such positions in prefix.win with all digits too. It does not
support random projections, ```select_projections```, ```gamma_only```,
```kmesh_shell_from_file``` or ```higher_order_n```; use wannier90.x -pp for
those. Where wannier90 chooses a random x-axis (pz, dz2, fz3 or s with a z-axis
not orthogonal to the default x), it writes a fixed one, which these orbitals do
not depend on. A length in bohr is converted with wannier90 4.x's value (CODATA
2022).

```symwannier nnkp --no-projections prefix``` writes prefix.nnkp without projections, for
Wannier functions made without Amn (see [docs/wannierize.md](docs/wannierize.md)).

Run pw2wannier90.x with ```irr_bz = .true.``` to compute prefix.immn, prefix.iamn (not with ```write_amn = .false.```), prefix.ieig. Symmetry information is stored in prefix.isym.

Note: Quantum ESPRESSO version 7.3 or later is required for this step.
```
pw2wannier90.x < pw2wan.in
```

Calculate Mmn, Amn and Eig in the full BZ using ```symwannier expand``` (needs prefix.iamn;
without Amn, use ```symwannier wannierize``` instead).
```
symwannier expand prefix
```

```symwannier expand --dmn prefix``` also writes prefix.dmn for wannier90's
```site_symmetry = .true.```. For some systems with time-reversal symmetry the
dmn format cannot express the symmetry, and the command stops with an error.

```symwannier expand --spn prefix``` also writes prefix.spn for postw90 from
prefix.ispn, which pw2wannier90.x writes with ```write_spn = .true.``` and
```spn_formatted = .true.``` (only the bundled qe7.6 version supports this with
```irr_bz```).

Run wannier90 as usual.
```
wannier90.x prefix
```

There are sample input and script files in `examples/Cu`, `examples/Fe`,
`examples/Fe_atom_proj`, `examples/Ni_atom_proj`, and
`examples/Ni_atom_proj_ext`.


## Symmetry adapted Wannier functions

Once prefix.immn, prefix.iamn, prefix.ieig, and prefix.isym are obtained, you can construct Wannier functions as follows.
```
symwannier wannierize -s prefix
```
To construct symmetry-adapted Wannier functions, use the "-S" option instead of "-s".
```
symwannier wannierize -S prefix
```

With ```-S```, every minimization step keeps the crystal symmetry. With ```-s```,
the minimization is unconstrained, as in wannier90, and may end in
symmetry-broken Wannier functions with a lower spread (e.g. the s, p, d orbitals
of bcc Fe).

The win file is read in the same way as wannier90: the energy windows,
```dis_froz_proj``` (projectability windows; the thresholds are determined
automatically unless ```dis_proj_min``` and ```dis_proj_max``` are given),
```conv_tol```, ```write_u_matrices```, ```bands_plot```, ```write_xyz``` and
others. The log lists the keywords used, with their values, and the keywords
that are ignored.

The output goes to ```symwan/``` (```symwan_sa/``` with ```-S```) next to prefix,
or to ```-o DIR```, with wannier90's file names and formats (the log and json files
are symWannier's own):

- prefix_hr.dat, prefix_tb.dat (```-H``` for more digits) and prefix_wsvec.dat
- prefix.chk, wannier90's checkpoint file, for postw90.x, WannierBerri and others
- prefix_u.mat and, with disentanglement, prefix_u_dis.mat with ```write_u_matrices = .true.```
- the band files with ```bands_plot = .true.```, prefix_centres.xyz with ```write_xyz = .true.```
- prefix.log (what the run printed) and prefix.json (its parameters and results, for scripts)

```symwannier wannierize``` does not overwrite the output of a previous run: its
directory is renamed to ```symwan.1/``` (```symwan_sa.1/``` with ```-S```,
```DIR.1/``` with ```-o DIR```; ```.2```, ```.3```, ... if taken). With ```-o .```,
or a directory that holds the input files, the files are overwritten.

With ```-S```, ```--write-hr-irr``` also writes prefix_hr_irr.h5, which stores
only the symmetry-irreducible blocks of H(R) (needs h5py:
```pip install symWannier[hdf5]```; format: [docs/hr_irr_format.md](https://github.com/wannier-utils-dev/symWannier/blob/main/docs/hr_irr_format.md)).
```symwannier expand-hr -o FILE prefix_hr_irr.h5``` converts it to hr.dat, and
```symwannier show-hr prefix_hr_irr.h5``` prints it.

With ```-V``` (experimental), the subspace and the gauge are optimized together,
minimizing the total spread directly (A. Damle, A. Levitt and L. Lin, Multiscale
Model. Simul. 17, 167 (2019)) instead of disentanglement followed by the spread
minimization. With ```-S -V``` only the matrices at the irreducible k-points are
optimized, under the site symmetry, following J. Qiao, G. Cistaro and N. Marzari,
arXiv:2612.38492 (2026). See [docs/wannierize.md](https://github.com/wannier-utils-dev/symWannier/blob/main/docs/wannierize.md).
```
symwannier wannierize -S -V prefix
```

Without projections of the DFT run (experimental; prefix.iamn is not read), the start is made from
the overlaps: ```--auto atoms``` for functions on the atoms, ```--auto free``` for any centers and a
small spread, or ```--target``` for given ones, which ```symwannier find-targets``` lists:
```
symwannier wannierize -S --auto atoms prefix
```

With MPI (```pip install symWannier[mpi]```), the k-points are distributed over
the ranks. Use one rank per core with ```OMP_NUM_THREADS=1```:
```
mpirun -n 8 symwannier wannierize -s prefix
```

The details are in [docs/wannierize.md](https://github.com/wannier-utils-dev/symWannier/blob/main/docs/wannierize.md).


## Bundled pw2wannier90 interfaces

Patched `pw2wannier90.f90` sources are provided under
[`src/pw2wannier90`](https://github.com/wannier-utils-dev/symWannier/tree/main/src/pw2wannier90) of the GitHub
repository (they are not part of the pip package).
The `qe7.6` version also supports `atom_proj` (with projector exclusion, UPF
projectors and external projectors) together with `irr_bz`. Examples are in
[`examples/`](https://github.com/wannier-utils-dev/symWannier/tree/main/examples): `Fe_atom_proj`, `Ni_atom_proj`
and `Ni_atom_proj_ext`.

## Paper

For more information, please see
[T. Koretsune, Comp. Phys. Comm. 285 108645 (2023).](https://doi.org/10.1016/j.cpc.2022.108645)

We hope that you cite this reference when you publish the results using this code.

