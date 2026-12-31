# symwannier wannierize in detail

This page describes how ```symwannier wannierize``` reads the win file, what it
writes, and how to run it with MPI.

## Minimization

The Wannier center contains ```Im ln M_nn```, which is multivalued. The branch
is chosen closest to the projection center, so that a projection placed in a
periodic image far from the origin still gives a localized function. This is
wannier90's ```guiding_centres```. It is on by default here (off in wannier90);
```guiding_centres = .false.``` in the win file gives the principal branch. It
has no effect when the projections have no centers.

The spread is minimized by conjugate gradients with wannier90's parabolic line
search. ```--minimizer lbfgs``` uses L-BFGS, which usually needs fewer
iterations, and ```--minimizer sd``` uses steepest descent, which converges
slowly when the spread is badly conditioned. With ```-S```, every step keeps
the crystal symmetry. With ```-s``` (and in wannier90) the minimization is
unconstrained. When the symmetric Wannier functions are a saddle point of the
spread, as for the atom-centered s, p, d orbitals of bcc Fe, it can end in
symmetry-broken functions with a lower spread; use ```-S``` to keep the
symmetry.

The minimization stops when the gradient of the spread is below 1e-4 Ang^2, or,
with ```conv_window``` > 1, when the spread has changed by at most ```conv_tol```
(1e-10 Ang^2 by default) for ```conv_window``` consecutive iterations. The
disentanglement stops when delta has been below ```dis_conv_tol``` (1e-10) for
```dis_conv_window``` (3) consecutive iterations. The criteria with
```conv_window``` and ```dis_conv_window``` are those of wannier90; the gradient
criterion is specific to symWannier.

## Variational minimization (experimental)

By default the spread is minimized in two steps, as in wannier90: the
disentanglement chooses the subspace that minimizes Omega_I, and the gauge within
it then minimizes Omega_D + Omega_OD. With ```-V``` (```--variational```) the total
spread is minimized directly over the subspace and the gauge together, U(k) =
V(k) X(k) with the frozen bands kept in V(k), following A. Damle, A. Levitt and
L. Lin, Multiscale Model. Simul. 17, 167 (2019). The analytic gradient is used
with L-BFGS-B (scipy) on a Cayley parametrization of the unitary matrices. The
starting point is the result of the disentanglement and the projections, as in
the two-step minimization.
```
symwannier wannierize -s -V prefix
symwannier wannierize -S -V prefix
```
With ```-S```, the independent variables are the matrices at the irreducible
k-points only; the other k-points follow by symmetry, and the generators are
projected onto the commutant of the little group, so that the steps do not break
the symmetry. A small asymmetry of the starting point (e.g. from a cut multiplet,
see below) is not removed by the steps; the final symmetrization, the same as
in the two-step ```-S```, reduces it but need not remove it, and can change the
spread slightly. The restriction
to the irreducible k-points and the symmetry constraint follow J. Qiao,
G. Cistaro and N. Marzari, arXiv:2612.38492 (2026). So does the evaluation of
the spread and its gradient: the products with the bands are formed only on the
links (k, b) of the irreducible k-points, and the overlaps of the other k-points
are rebuilt from them in the space of the Wannier functions (their Eq. (S72)),
which is exact for a symmetry-adapted gauge. A point at which a diagonal overlap
lies on the branch cut of its logarithm (symmetry can put it there, and the
rebuilt and the full-mesh values may then take different branches) is evaluated
on the full k-mesh. If the starting gauge is not
symmetry adapted (e.g. from a cut multiplet), so that this gives a spread
different from that on the full k-mesh by more than 1e-8 Ang^2, the spread is
evaluated on the full k-mesh instead (with a warning). The log says which one
is used, and also shows the spread as a sum over the stars of the irreducible
k-points, before and after the minimization.

With ```-S -V``` the disentanglement that gives the starting subspace also works
from the irreducible k-points: the Z matrix of a k-point is that of its
irreducible k-point, and Omega_I is a sum over the stars. The overlaps of the
full k-mesh, num_bands x num_bands for every link, are then not kept in memory;
what still needs them on the full mesh (the checks against the full mesh, the
spreads printed, the final U) builds them from the irreducible k-points a block
of k-points at a time. If Omega_I from the irreducible k-points differs from
that on the full k-mesh by more than 1e-8 Ang^2 (e.g. a degenerate multiplet cut
by ```num_bands``` in the outer window), the disentanglement is repeated on the
full k-mesh (with a warning), and so is anything that needs the overlaps there.

With ```--variational-method stiefel``` the same spread is minimized by a
Riemannian L-BFGS instead: X(k) moves on the unitary group and the part of V(k)
outside the frozen bands on the complex Stiefel manifold (orthonormal
rectangular matrices), as in the paper of Damle, Levitt and Lin. A step moves
the gauge only along the tangent space, in which X and the span of V are not
counted twice: num_wann^2 + 2m(num_free - m) real numbers per k-point (m =
num_wann - num_froz) instead of the num_wann^2 + num_free^2 Cayley parameters.
The retraction is the polar factor; with ```-S``` the tangent vectors are
averaged over the little group, and the polar factor keeps the gauge symmetry
adapted. The step is found by backtracking (Armijo condition). It reaches the
same spread; for Fe with SOC (10x10x10, ```-S```) in about half the time, and
it gets down the long, badly conditioned valley of the spread there in a third
of the iterations. The default stays ```cayley```.
```
symwannier wannierize -S -V --variational-method stiefel prefix
```

The minimization stops when the spread has changed by less than 1e-8 Ang^2 over
the last 10 iterations (or, earlier, when it changes by rounding only, L-BFGS-B
takes no further step and the gradient is below 1e-8; with ```stiefel```, when
no step along the gradient lowers it), or after ```num_iter```
iterations; ```--minimizer```, ```conv_tol``` and
```conv_window``` do not apply. With ```-S```, if the outer window still holds bands
whose degenerate multiplet is cut by ```num_bands``` (```--keep-cut-bands```, or bands
that could not be left out), only the gauge is optimized (with a warning); lower ```dis_win_max``` or increase ```num_bands``` to optimize
the subspace as well. ```-V``` runs on one MPI rank only. prefix.json records
```"variational": true``` and ```"variational_method"```, and with ```-S``` ```"variational_ibz"``` says
whether the spread was evaluated from the irreducible k-points, and
```"disentanglement_ibz"``` whether the disentanglement was.
```--log-level DEBUG``` also prints the spread as a sum over the stars of the irreducible k-points.

## Wannier functions without Amn (experimental)

No projections of the DFT run (prefix.iamn, prefix.amn) are needed: the start can be made from
the overlaps Mmn alone.
```
symwannier wannierize -S --auto atoms prefix        # functions on the atoms
symwannier wannierize -S --auto free prefix         # any centers, for a small spread
symwannier wannierize -S --target win prefix        # centers and orbitals of prefix.win
symwannier wannierize -S --target FILE:NAME prefix  # of a file, see "Finding the targets"
```
Without any of these (or with ```--amn```) the projections are read from prefix.iamn as before.
prefix.win, .nnkp, .isym, .immn and .ieig are read as usual, with the windows and ```num_wann```
of prefix.win.

```num_wann``` can be left out of prefix.win with ```--auto``` (and with a target of a file, which
has its number):

- Without energy windows all bands of prefix.immn are taken as an isolated group.
- With ```dis_froz_max``` and ```--auto atoms```, the atoms get their usual valence shells (s for H and He,
  s;p;d for transition metals, s;p;d;f for lanthanides and actinides, else s;p), and as few other
  whole shells as needed to have the representations of the frozen bands at every k-point. The
  bands of the outer window must be able to form them; if not, other whole shells and then parts of
  shells are tried, with a warning. The log lists the next larger sets. Semicore states and
  bands of only some shells (d bands alone) need ```num_wann``` or a target.
- With ```dis_froz_max``` and ```-S --auto free```, the frozen window must end in a gap, and its
  bands are counted. Otherwise ```num_wann``` must be given.

The DFT run then needs no projections either:
```
symwannier nnkp --no-projections prefix     # those of prefix.win and num_wann are not used
pw2wannier90.x < pw2wan.in                  # irr_bz = .true., write_amn = .false.
```
prefix.win needs only the cell, ```mp_grid```, the k-points, ```exclude_bands``` (if any) and, for
noncollinear spin, ```spinors = .true.``` for this. The atoms, ```num_wann```, the windows and
```num_bands``` (the number of bands in prefix.immn) are added afterwards; all of these but
```num_bands``` can be changed without another DFT run.

| | with ```-S``` | with ```-s``` |
|---|---|---|
| ```--auto atoms``` | the possible representations on the atoms with the smallest spread about the atoms (<(r-c)^2> of the orthonormal functions) | the same start, then without constraint |
| ```--auto free``` | also at other positions; of the 3 (```--refine N```) best starts and the best on the atoms, the one with the smallest Omega after the minimization | localized functions picked without symmetry |

- ```--auto atoms``` stops if the bands have no such functions with the centers on the atoms, e.g.
  the 4 valence bands of diamond. It does not take bonds instead.
- With ```-S``` the functions keep the representations of the target, and centers that the symmetry
  fixes. With ```-s```, and on lines, planes or general positions also with ```-S```, the centers can
  move; the log gives the distance. ```num_iter = 0``` keeps the start.
- The log lists the combinations tried, prefix.targets in the output directory holds them for
  ```--target prefix.targets:NAME```, which gives the same run without the search (number 1 is the
  one taken). The search is not exhaustive: the one taken is the best of those listed, the 10 combinations with
  the smallest <(r-c)^2> (the mean of a periodic |r-c|^2 about the center c of a function).
- Only the centers and the representations are chosen, not the orbitals: Mmn does not tell a 3s from
  a 4s function, or a p from an f function with the same representation of the site group (T1u of
  Oh), or j = 5/2 from j = 7/2 in Gamma8. For given orbitals start from Amn.
- A smaller Omega does not mean better interpolated bands. Against the DFT bands on 8x8x8 k-points
  (rms, ```-S```; below the frozen maximum for Ni): Ni from 6x6x6, Amn and ```atoms``` 16 meV,
  ```free``` 47 meV; FeSi from 4x4x4, ```atoms``` 37 and ```free``` 30 meV, from Amn (stalled) 177 meV.
  For entangled bands ```atoms``` is recommended if it gives a result.
- The projectability windows (```dis_froz_proj```) need Amn and are refused.
- With MPI the search and the functions are calculated on rank 0, which then holds the overlaps.

Final Omega in Ang^2 (```--minimizer lbfgs```; 4x4x4 k-points, graphene 6x6x1, MgO 8x8x8):

| | Amn ```-S``` | ```atoms -S``` | ```free -S``` | ```free -s``` |
|---|---|---|---|---|
| diamond | 2.3318 | none | 2.3318 | 2.3318 |
| GaAs | 7.1606 | 10.1305 | 7.1606 | 7.1606 |
| graphene | 3.6561 | none | 3.6561 | 3.6561 |
| Sn with SOC | 17.98 | 17.98 | 17.98 | 15.03 |
| Sb | 13.156 | 13.156 | 13.156 | 13.156 |
| MgO | 3.256 | 3.256 | 3.256 | 2.778 |
| Ni | 6.030 | 6.030 | 4.279 | 3.675 |
| Fe with SOC | 14.256 | 14.255 | 8.77 | 8.54 |
| FeGe with SOC, 104 functions, 3x3x3, 300 iterations | 118.20 | 117.99 | - | 106.57 |
| FeSi | 76.68 | 50.97 | 50.65 | 50.65 |

The projections of Amn are those that ```atoms``` finds, also for FeGe (Fe s;p;d and Ge s;p), except for
GaAs and diamond (bonds), graphene and FeSi. For FeSi (24 valence bands, Amn: Fe s;d) the runs from Amn stall. "none": no functions on the atoms.

### Projections of the win file

```--target win``` takes the centers and the symmetry of the functions from the ```projections```
of the win file. For each irreducible representation of the projections, the functions are the
lowest eigenvectors of P V P, with P the projector on the bands and
V(r) = sum_b w_b |1 - exp(-i b.(r-t))|^2, a periodic form of |r-t|^2 about the center t.
Localization by the eigenvalues of a weight function follows W. E, T. Li and J. Lu, PNAS 107, 1273
(2010). ```--export-amn``` writes the projections to the output directory, never over a file there:
prefix.iamn with a prefix.isym that holds their rotation matrices and centers (use the two
together), or prefix.amn (if the projections are not those of prefix.nnkp, write them in prefix.win
and make prefix.nnkp again with ```symwannier nnkp```).

- The ```projections``` and ```num_wann``` of the win file may differ from those of the DFT
  run: their rotation matrices are calculated here, and those of prefix.isym and the
  projections of prefix.nnkp are not used. So several targets can be tried with the
  files of one run, also at bond centers or empty sites (give ```num_bands``` explicitly if
  ```num_wann``` changes). The centers must be whole
  orbits under the symmetry, and the orbitals closed under the site symmetry. Everything
  of wannier90's syntax is taken (s to f, hybrids, axes, spin), except random and
  select_projections; without a projections block (```auto_projections```) those of
  prefix.isym are used.
- With disentanglement the functions are made of the bands of the outer window; the frozen
  window and the choice of the subspace are then treated as with Amn.
- With ```-s``` or ```-S```, the eigenvalue problem is solved on the irreducible k-points,
  with time reversal and spin-orbit coupling. Without them the symmetry of the projections
  is not known, and only the number of functions on each center counts.
- The functions are not atomic orbitals. They have the representation of the projections,
  not their radial or angular form, and with spin-orbit coupling a function
  need not have the spin of the projection of the same number.
- These functions are found for each representation without the others, and those of atoms next to
  each other can be similar. So the sum of <(r-c)^2> is then minimized for all of them together, with
  orthonormal functions.
- The log and prefix.json (```initial_projections```) give the eigenvalues <(r-c)^2>, the
  residuals and the smallest singular value and largest condition number of A(k), whose
  columns have the norm 1 on average.
- The run stops if at an irreducible k-point the bands (of the outer window) do not contain
  the representations of the projections, or the projections not those of the frozen
  bands, or if the functions are linearly dependent at a
  k-point (singular value below 0.001), also with the next eigenvectors. The second need
  not mean an obstruction. k-points that are not in the mesh are not checked.

The minimization that follows is the usual one. The start has the full symmetry of the crystal. If
that is a saddle point of the spread, the minimization can stop there, or leave it only by rounding
errors; compare with ```-V``` (Sb with s and p: 13.42 or 13.16 Ang^2 with ```-S```, 12.93 with
```-S -V```, as from Amn).

### Finding the targets

```
symwannier find-targets -o FILE prefix
```
lists the centers and representations that the bands allow, by the spread of the start (with
```--atoms-only``` by that about the atoms, <(r-c)^2> of the orthonormal functions), and writes them to FILE for ```--target FILE:NAME```. It takes the atoms, the
isolated special positions of the space group, and the centers c about which the bands have the
most localized functions (marked ```*```: the local minima of the lowest <(r-c)^2> as a function of c from 60
random starts, e.g. bond centers; only those that give other band representations). It induces the
band representations of all representations of their site groups found in s, p, d and f shells, and
combines them so that at every irreducible k-point m(frozen) <= sum n_i m_i <= m(window) for each
representation (equality for isolated bands).

- ```--atoms-only```: the atoms only. ```--position X,Y,Z``` adds a position. ```-n N``` sets the number
  of functions.
- ```--refine N``` also disentangles and minimizes the N best (and the best on the atoms) as
  ```-S``` does, and lists those by Omega. This takes most of the time (FeSi, 8x8x8: about 1.5 minutes
  without, 16 with all 10).
- The k-points of the mesh are compared, not others: use a mesh that contains the maximal
  k-points of the space group.
- Equal representations do not mean the same Wannier functions. In a model with the space group
  F222, s functions on 4a and on 4b have the same representations at every k-point; <(r-c)^2> and
  the singular values of A(k) tell them apart.
- The representations are named after the lowest shells that have them: ```Fe: s + p``` can be
  functions of d form. ```p:rep=2 (4 of 6)``` is a part of a shell, here p3/2.
- Representations that need l > 3 (e.g. A2 of Td or A2g of Oh) are not found.
- FeSi (24 valence bands, 4x4x4): 50.97 Ang^2 from functions on the atoms, 50.65 with those on the
  12 Fe-Fe and the 12 shorter Fe-Si bonds of the cell, which are found without giving them.

FILE is a text that can also be written by hand: a name in brackets and the lines of a projections
block for each target. ```rep=N``` after a shell takes only its N-th representation of the site
group (as numbered by find-targets), on all the positions equivalent to the one given:
```
[bonds]
f=0.125,0.125,0.125:s
f=0.125,0.125,0.625:s
f=0.125,0.625,0.125:s
f=0.625,0.125,0.125:s
[As s + p]
As:s;p
[As p3/2]
As:p:rep=2
```
```symwannier compare-targets prefix FILE``` does the calculation for all of them. It says whether each is
possible (with the reason if not), and gives the
localization <(r-c)^2>, the smallest singular value of A(k), Omega of the most localized functions
and the distance of the Wannier centers from the target; ```--minimize``` adds Omega after the
disentanglement and the minimization of ```-S```, and ```-o FILE``` writes the results as JSON.
The windows are those of the win file. Not with MPI. For GaAs (4 valence bands, 4x4x4):

| projections | Omega (Ang^2) |
|---|---|
| As:sp3, Ga:sp3, or s on the four bond centers | 7.1606 |
| As:s;p | 10.1305 |
| s and p at the empty site (1/2,1/2,1/2) | 22.4402 |
| Ga:s and As:p, or As:s and Ga:p | refused: other representations than the bands |

- "possible" is a statement about the k-points of the mesh. A small singular value of A(k)
  can mean an obstruction or only a poor start.
- Omega of candidates with different numbers of functions, or <(r-c)^2> of different orbitals, do
  not compare.
- A minimized Omega marked as asymmetric has no meaning (see "Disentanglement with -S").

### Functions picked without symmetry

```-s --auto free``` uses neither a target nor the symmetry (it also works without ```-s```, from
prefix.mmn). About every point of a grid
in the cell (at most 1.3 Ang apart, at least 4x4x4) it calculates the 12 most localized functions
that the bands of the outer window can make, and picks ```num_wann``` of them that are localized and
linearly independent, by pivoting as in SCDM (A. Damle, L. Lin and L. Ying, JCTC 11, 1463
(2015)), but from the overlaps instead of the wave functions. The weight of the localization is
tried at five values and that with the smallest initial spread is taken.

- The final Wannier functions can be hybrids that break the symmetry, with a smaller Omega than the
  atomic orbitals.
- The minimization takes more iterations than from good projections;
  ```--minimizer lbfgs``` is recommended.
- Time and memory grow with the volume of the cell, vacuum included; the log gives the memory.

## Output

The output files have wannier90's names and formats and are written to
```symwan/``` (```symwan_sa/``` with ```-S```) in the directory of prefix, so
that they are kept apart from the output of wannier90.x.
```--output-dir DIR``` (```-o DIR```) writes to DIR instead; ```-o .``` writes
to the current directory, as wannier90.x does. If the output directory already
holds files of a previous run, symwannier wannierize renames it to
```symwan.1/``` (```symwan_sa.1/```, ```DIR.1/```; ```.2```, ```.3```, ... if
taken) before the run; with ```-o .```, or any directory that holds the input
files or the current directory, the files are overwritten instead. The
Wannierize class does not move anything. Versions before 2.0 wrote
prefix_py_hr.dat, prefix_py_tb.dat, prefix_py_u.mat and prefix_py_u_dis.mat
next to the input files.

The Hamiltonian is written to prefix_hr.dat and prefix_tb.dat on the R-vectors
of wannier90's Wigner-Seitz supercell (```ws_search_size``` and
```ws_distance_tol``` are read from the win file). With
```write_u_matrices = .true.```, the U matrices are written to prefix_u.mat and,
with disentanglement, prefix_u_dis.mat. As in wannier90, the rows of U_dis(k)
are the bands in the outer window at k, lowest first, padded with zeros, and
U_dis(k) contains the eigenvectors of the Hamiltonian in the disentangled
subspace (with ```-S```, as in wannier90's site-symmetry mode, the disentangled
subspace without this rotation).

prefix.chk is wannier90's checkpoint file (wannier90 3.x format, as written by
gfortran). It can be read by postw90.x, by ```wannier90.x``` with
```restart = plot``` or ```restart = wannierise```, by WannierBerri and by
other programs. Copy it next to prefix.win and prefix.eig (from
```symwannier expand```). wannier90.x 3.x stops at keywords it does not know,
such as ```dis_proj_min```; remove them from the win file. prefix.chk is not
written, with a warning, if a record would exceed 2 GiB. With
```dis_froz_proj```, the outer window can have a gap in the middle; wannier90.x
and postw90.x handle this, but WannierBerri does not.

## Projectability windows

With ```dis_froz_proj = .true.``` (as in wannier90 4.0 and later), the windows
are chosen from the projectability p_mk = sum_n |A_mn(k)|^2. Within the outer
energy window, states in the frozen energy window and states with p >=
```dis_proj_max``` are frozen, and states with p < ```dis_proj_min``` are
excluded. Give both thresholds or neither. If neither is given, they are
determined as in the development version of wannier90 (```dis_proj_auto```, on
by default): the projectabilities of all bands and k-points are divided into
```dis_proj_auto_num_classes``` (5) classes by multi-Otsu thresholding, and the
lowest and highest thresholds are used.

## Disentanglement with -S

With ```-S``` the subspace of each step keeps the symmetry: at an irreducible k-point the
states of largest eigenvalue are taken for each representation of the little group, as many
as the projections have and the frozen bands do not give, and the other k-points of the star
follow by symmetry. The condition is that of R. Sakuma, Phys. Rev. B 87, 235109 (2013). An
unconstrained disentanglement (as before, and with ```-s```) can lower Omega_I by leaving the
representations of the projections, above all without a frozen window; the final average over
the symmetry then destroys the functions (three As p functions from the four valence bands
of GaAs: Omega 22 instead of 8.5 Ang^2). Where the unconstrained subspace is symmetric the
result is the same.

If the windows do not allow it (a cut multiplet kept by ```--keep-cut-bands```, frozen bands with
representations that the projections do not have), a warning says so and the disentanglement
is unconstrained.

## Degenerate multiplets cut by num_bands

```num_bands``` can cut a degenerate multiplet of the highest bands at some
k-points. The symmetry operations then do not map the bands there among
themselves, and neither the disentangled subspace nor H(R) would be symmetric. With
```-s``` or ```-S``` and disentanglement, these bands are left out of the outer
window at those k-points only, and the log lists them. They are the bands, from the
highest one down, whose squared norm under the little group (from the matrices of
prefix.isym) is below 1 by more than 1e-6, and those mixed with them. This also
finds a single highest band that is not converged.

They are kept, with a warning, where one of them is frozen or where fewer than
```num_wann``` bands would be left; increase ```num_bands``` in that case. Without
disentanglement, or with ```--keep-cut-bands```, all bands are used, as in version
2.0; with ```-S -V``` the subspace is then optimized also where the highest band is
single but incomplete, and is not exactly symmetric there.
```symwannier expand``` writes all bands too: for wannier90.x, set ```dis_win_max``` as
its warning says.

## Bands, centers, log

```bands_plot = .true.``` with a ```kpoint_path``` block writes the bands along
the path, as wannier90 does: prefix_band.dat, prefix_band.kpt,
prefix_band.labelinfo.dat and prefix_band.gnu, with ```bands_num_points```
divisions on the first segment. Only the gnuplot format and
```bands_plot_mode = s-k``` are supported; ```bands_plot_project``` is not.
Labels are converted to upper case and cut to 20 characters as in wannier90.

prefix_band.gnu (```gnuplot -persist prefix_band.gnu```) has the positions of
the special points (```x0```, ```x1```, ...) and the ranges (```xmin```,
```xmax```, ```ymin```, ```ymax```) as variables at the top, which the tick
labels and the vertical lines use, and commented-out commands to write png, eps
or pdf. Its ranges and special points are those of wannier90's file.

H(k) is interpolated from prefix_hr.dat with wannier90's ```use_ws_distance```
(on by default, as in wannier90 3.x and 4.x): each H_ij(R) is placed at the
R + T, with T a lattice vector of the k-mesh supercell, closest to the distance
between the centers of i and j. This can change the bands between the k-points
of the mesh by a few tenths of an eV. ```use_ws_distance = .false.``` uses the
R-vectors of prefix_hr.dat as they are. prefix_wsvec.dat contains the shifts T
for each R and pair i, j in wannier90's format, so that other programs can
interpolate in the same way.

```write_xyz = .true.``` writes prefix_centres.xyz with the Wannier centers
(moved into the home cell with ```translate_home_cell = .true.```) and the atoms
of the win file, in wannier90's format.

The console output, also written to prefix.log, begins with a heading with the
version, followed by the git commit (when symWannier runs from a git checkout),
the start time, the command line and the directory, and ends with the time it
finished. Every line is
indented by four blanks, lines longer than 80 characters are wrapped at blanks,
and the output is divided into sections with headings
such as ```==== Input ====```:

- Input
- Parameters: the settings of the run, each win keyword used with its value
  (```(default)``` if not given), and the win keywords that are ignored (except
  those only used for prefix.nnkp), which may be meant for wannier90.x or
  postw90.x, or be typos
- Disentanglement (if any)
- Spread minimization: one row per iteration with Omega, its change, the
  gradient and the time
- Wannier functions: the final centers and spreads, and Omega_I, Omega_D,
  Omega_OD and Omega
- Output
- Timing [s]: the time of each step and its share of the total time.
  prefix.log also has the parts of each step,
  indented below it (e.g. the Z matrix and its diagonalization in the
  disentanglement iterations, or each output file), with the number of calls
  when more than one

The centers are printed at the start and at the end, and every n iterations
with ```num_print_cycles = n```. Warnings start with ```WARNING:```, including
when the minimization or the disentanglement reaches num_iter or dis_num_iter
without converging. The lines that start with ```!```, ```!   Initial:``` and
```!   Final:```, give the spread before and after the minimization.

prefix.json contains the same results for scripts: the version and git commit,
the parameters, the history
of the disentanglement and of the minimization (with Omega_I, Omega_D and
Omega_OD at each iteration), the final centers and spreads, and the files
written. Units are Angstrom, Angstrom^2 and eV.

## Irreducible blocks of H(R)

The symmetry-adapted Wannier functions of ```-S``` transform into each other
under the space-group operations, with the matrices of prefix.isym. H(R) is
therefore determined by one block H_ab(R) (a and b the sites of the functions)
in each orbit of the operations and of H_ba(-R) = H_ab(R)^dagger.
```symwannier wannierize -S --write-hr-irr prefix``` also writes
symwan_sa/prefix_hr_irr.h5, an HDF5 file with these blocks, the operations and
their matrices, and the R-vectors of prefix_hr.dat (format:
[hr_irr_format.md](hr_irr_format.md)). It needs h5py
(```pip install symWannier[hdf5]```). For the 4x4x4 test inputs it contains 2.6
to 37 times fewer values than prefix_hr.dat; for finer meshes the ratio
approaches the number of operations.

The file is written only if its blocks reproduce H(R) to 1e-6 eV. Otherwise
H(R) is not symmetric, typically because the outer window cuts a degenerate
multiplet, or num_bands does and the bands are kept (```--keep-cut-bands```, or
the warning of [the cut multiplets](#degenerate-multiplets-cut-by-num_bands)),
and the run ends with an error after writing the other
files. When possible, the error gives the energy below which all bands are
reproduced: set dis_win_max below it (86.12 eV for Ni_atom_proj of the tests),
or compute more bands.

```symwannier expand-hr -o FILE symwan_sa/prefix_hr_irr.h5``` writes the
Hamiltonian in hr.dat format to FILE, on the same R-vectors (```-H``` for 15
decimals). Without ```-o``` it writes prefix_hr.dat next to the h5 file, but does
not overwrite an existing file. ```symwannier show-hr symwan_sa/prefix_hr_irr.h5```
checks the file and prints the header, the sites, the operations and the stored
blocks; ```--block a b R1 R2 R3``` prints one block H_ab(R). Each dataset has a
checksum, so a damaged file is detected when it is read. The position matrix of
prefix_tb.dat is not included, because wannier90's finite-difference formula
preserves neither the symmetry nor r_ij(R) = conj(r_ji(-R)).

## MPI

```symwannier wannierize``` distributes the k-points of the full mesh over the
MPI ranks:
```
pip install symWannier[mpi]        # mpi4py, built with the MPI of your mpirun
mpirun -n 8 symwannier wannierize -s prefix
```
With a scheduler's launcher, specify the MPI plugin of the MPI that mpi4py is
built with, e.g. ```srun --mpi=pmix```. Without it, each process runs
independently, computes everything and writes the same files.

Each rank stores the overlap matrices of its own k-points only, which takes most
of the memory, so a run can also be spread over nodes to reduce the memory per
node. The results agree with a serial run to about 1e-12 (the order of the sums
over k differs). Only rank 0 prints and writes files. ```symwannier expand``` is
not parallelized and refuses to run on more than one rank.

Use one rank per core with ```OMP_NUM_THREADS=1``` rather than threads: the
overlap matrices are many small matrices, for which BLAS threads give little
speed-up. For a run with 1000 k-points, 8 threads were 4% faster than 1, and 8
ranks 4.5 times faster.
