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

Run pw2wannier90.x with ```irr_bz = .true.``` to compute prefix.immn, prefix.iamn, prefix.ieig. Symmetry information is stored in prefix.isym.

Note: Quantum ESPRESSO version 7.3 or later is required for this step.
```
pw2wannier90.x < pw2wan.in
```

Calculate Mmn, Amn and Eig in the full BZ using ```symwannier expand```.
```
symwannier expand prefix
```

Two further files can be produced from the same IBZ data, neither of which
pw2wannier90.x writes together with ```irr_bz```.

```
symwannier expand --dmn prefix
```
also writes prefix.dmn, the symmetry file wannier90 reads with
```site_symmetry = .true.```. The file cannot represent an antiunitary
operation, so it is not written for every system; where that happens the command
says so rather than writing something wrong.

```
symwannier expand --spn prefix
```
also expands prefix.ispn to prefix.spn, the spin matrix elements postw90 uses.
Run pw2wannier90.x with ```write_spn = .true.``` and ```spn_formatted = .true.```
to obtain prefix.ispn (the qe7.6 interface bundled here writes it with
```irr_bz```; the qe7.4.1 one refuses ```write_spn``` with ```irr_bz```).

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

With ```-S``` every minimization step keeps the crystal symmetry. With ```-s```, as
in wannier90, the minimization is unconstrained and can leave symmetric Wannier
functions for symmetry-broken ones of lower spread (the s, p, d orbitals of bcc Fe
are an example).

The win file is read as wannier90 reads it: the energy windows, ```dis_froz_proj```
(projectability windows, with the thresholds determined automatically unless
```dis_proj_min``` and ```dis_proj_max``` are given), ```conv_tol```,
```write_u_matrices```, ```bands_plot```, ```write_xyz``` and others. The output
lists every keyword read, with its value, and those it did not read (but
those that go into prefix.nnkp).

The output goes to ```symwan/``` (```symwan_sa/``` with ```-S```) next to prefix,
or to ```-o DIR```, with wannier90's file names and formats (the log and json files
are symWannier's own):

- prefix_hr.dat, prefix_tb.dat (```-H``` for more digits) and prefix_wsvec.dat
- prefix.chk, wannier90's checkpoint file, for postw90.x, WannierBerri and others
  (WannierBerri cannot read an outer window with a gap, which ```dis_froz_proj``` can
  give: see the details)
- prefix_u.mat and, with disentanglement, prefix_u_dis.mat with ```write_u_matrices = .true.```
- the band files with ```bands_plot = .true.```, prefix_centres.xyz with ```write_xyz = .true.```
- prefix.log (what the run printed) and prefix.json (its parameters and results, for scripts)

With ```-S```, ```--write-hr-irr``` also writes prefix_hr_irr.h5, H(R) by its
irreducible blocks (needs h5py: ```pip install symWannier[hdf5]```;
the format: docs/hr_irr_format.md). ```symwannier expand-hr -o FILE prefix_hr_irr.h5```
writes an hr.dat from it again and ```symwannier show-hr prefix_hr_irr.h5``` prints it.

On several MPI ranks (```pip install symWannier[mpi]```), the k-points are
distributed over the ranks; start one rank per core with ```OMP_NUM_THREADS=1```:
```
mpirun -n 8 symwannier wannierize -s prefix
```

The details are in [docs/wannierize.md](docs/wannierize.md).


## Bundled pw2wannier90 interfaces

Patched `pw2wannier90.f90` sources are provided under `src/pw2wannier90`.
The `qe7.6` version supports the `atom_proj` workflow, including projector
exclusion, UPF projectors, external projectors, and IBZ expansion for
SymWannier. The 4 x 4 x 4 regression inputs are in `examples/Fe_atom_proj`,
`examples/Ni_atom_proj`, and `examples/Ni_atom_proj_ext`.

## Paper

For more information, please see
[T. Koretsune, Comp. Phys. Comm. 285 108645 (2023).](https://doi.org/10.1016/j.cpc.2022.108645)

We hope that you cite this reference when you publish the results using this code.

