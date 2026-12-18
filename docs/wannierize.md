# symwannier wannierize in detail

The README gives the commands; this page gives the details: how the win file is
read, what is written, and how to run on several MPI ranks.

## Minimization

The Wannier center involves ```Im ln M_nn```, which is multivalued. The branch is
taken closest to the projection centers, so that a projection written at a periodic
image far from the origin still localizes. wannier90 calls the same idea
```guiding_centres``` and has it off by default; here it is on unless the win file
says ```guiding_centres = .false.```, which restores the principal branch, or the
projections give no centres.

The spread is minimized by conjugate gradients with wannier90's parabolic line
search, as wannier90 does. ```--minimizer lbfgs``` uses L-BFGS instead, which
needs the fewest iterations, and ```--minimizer sd``` steepest descent, which is
slow where the spread is badly conditioned. With ```-S``` every step is kept to
rotations that respect the crystal symmetry. With ```-s```, as on full-BZ files and
in wannier90, the minimization is unconstrained, and where the symmetric Wannier
functions are a saddle point of the spread - the atom-centred s, p, d orbitals of
bcc Fe are one - it can leave them for symmetry-broken orbitals of lower spread.
Use ```-S``` to keep them.

The minimization stops when the gradient of the spread falls below 1e-4 Ang^2,
or, with ```conv_window``` > 1 in the win file, when the change of the spread has
been at most ```conv_tol``` (1e-10 Ang^2 by default) for conv_window iterations in
a row, as in wannier90. The disentanglement stops when its delta has been below
```dis_conv_tol``` (1e-10) for ```dis_conv_window``` (3) iterations in a row, as in
wannier90.

## Output

The output has the file names of wannier90 and is written to a directory of its
own, so that it is not mistaken for, or overwritten by, the output of wannier90.x:
```symwan/``` (```symwan_sa/``` with ```-S```) in the directory of prefix. The
files wannier90 also writes are in its format down to the first line, which some
readers parse word by word, so it is the directory that tells which program
wrote them.
```--output-dir DIR``` (```-o DIR```) writes to DIR instead; ```-o .``` writes to
the current directory, as wannier90.x does. Earlier versions wrote
prefix_py_hr.dat, prefix_py_tb.dat, prefix_py_u.mat and prefix_py_u_dis.mat next
to the input files.

The Hamiltonian is written to symwan/prefix_hr.dat and symwan/prefix_tb.dat, on the
R-vectors of the Wigner-Seitz supercell that wannier90 takes (```ws_search_size``` and
```ws_distance_tol``` are read from the win file). With
```write_u_matrices = .true.``` in the win file, the U matrices are also written,
in wannier90's format, to symwan/prefix_u.mat and, with disentanglement,
symwan/prefix_u_dis.mat. As in wannier90, the rows of U_dis(k) are the bands inside the
outer window at k, lowest first, followed by zeros, and U_dis(k) holds the
eigenvectors of the Hamiltonian in the disentangled subspace (with ```-S```, as in
wannier90's symmetry-adapted mode, the disentangled subspace without that rotation).
U_dis(k) U(k), with its rows put back on the bands of the outer window at k, is the
rotation the Hamiltonian is built from.

symwan/prefix.chk is wannier90's checkpoint file (the format of wannier90 3.x, as
gfortran writes it), so that postw90.x, ```wannier90.x``` with ```restart = plot```
or ```restart = wannierise```,
WannierBerri and other programs that read it can go on from the result. It holds
U_dis(k) in the gauge of the eigenvectors also with ```-S```, which wannier90.x
assumes unless it runs with ```site_symmetry = .true.```. Copy it next to the
prefix.win and prefix.eig (from ```symwannier expand```) that the program reads;
keywords it does not know, such as ```dis_proj_min```, have to be taken out of the
win file for wannier90.x 3.x. If a record of the file would exceed the 2 GiB a
Fortran record holds without subrecords, prefix.chk is left out with a warning. With ```dis_froz_proj``` the outer window can leave
bands out of its middle; wannier90.x and postw90.x follow it, but WannierBerri reads
only windows that are one block of bands.

## Projectability windows

With ```dis_froz_proj = .true.``` in the win file, as in wannier90 (4.0 and later),
the windows come from the projectability p_mk = sum_n |A_mn(k)|^2: inside the outer
energy window, the states of the frozen energy window and those with p at or above
```dis_proj_max``` are frozen, and the others with p below ```dis_proj_min``` are left
out. The win file gives both thresholds or neither; with neither, they are determined
as wannier90's develop (after 4.0.1) determines them (```dis_proj_auto```, on by
default): the projectabilities of all bands and k-points are split into
```dis_proj_auto_num_classes``` (5) classes by multi-Otsu thresholding, and the lowest
and highest thresholds are taken.

## Bands, centres, log

```bands_plot = .true.``` with a ```kpoint_path``` block writes the bands
interpolated along the path, as wannier90's bands_plot does: symwan/prefix_band.dat,
prefix_band.kpt, prefix_band.labelinfo.dat and prefix_band.gnu (```gnuplot
prefix_band.gnu``` plots them), with ```bands_num_points``` divisions on the first
segment. H(k) is the Fourier sum of prefix_hr.dat with wannier90's
```use_ws_distance```, on by default as in wannier90 3.x and 4.x: each H_ij(R) is put at
the R + T, T a vector of the supercell of the k-mesh, nearest to the distance between
the centres of i and j, which can change the bands between the k-points of the mesh by
tenths of an eV. ```use_ws_distance = .false.``` in the win file sums over the R-vectors
of prefix_hr.dat as they are. symwan/prefix_wsvec.dat holds the shifts T for every R
and pair i, j, as wannier90 writes it with hr.dat, so that other programs can
interpolate prefix_hr.dat in the same way. Only the
gnuplot format and ```bands_plot_mode = s-k``` are written; ```bands_plot_project```
is not supported. As in wannier90, labels are put in upper case and cut to 20
characters; unlike it, prefix_band.gnu has all the tick labels on one line also
when there are more than 20 (wannier90 breaks the line there, which gnuplot does
not read).

```write_xyz = .true.``` writes symwan/prefix_centres.xyz, the Wannier centres
(moved into the home cell with ```translate_home_cell = .true.```) and the atoms of
the win file in wannier90's format. ```symwannier wannierize``` also
keeps what it prints in symwan/prefix.log, with the version and the command (and
so the options) that produced the files next to it, and the error if the run
fails; its format is not that of wannier90's prefix.wout, hence the other name.

What a run prints comes in sections, each under a line ```== Title ==```: Input,
Parameters (the settings of the run, then every keyword symWannier reads from the win
file with the value used, as given or marked ```(default)```, and the keywords of
the win file it did not read, but those that go into prefix.nnkp: they may matter to
wannier90.x or postw90.x, or be typos), Disentanglement (when there is one), Spread minimization (one row
per iteration: Omega, its change, the gradient at the start of the step and the
time), Wannier functions (the final centres and spreads and Omega_I, Omega_D,
Omega_OD and Omega), Output and Timing [s]. The centres are printed at the start and at
the end; ```num_print_cycles = n``` in the win file prints them every n iterations
as well. Warnings start with ```WARNING:```, including one when the minimization or
the disentanglement stops at num_iter / dis_num_iter without converging. The lines
```! Initial:``` and ```! Final:``` give the spread before and after the
minimization.

The same run is also written to symwan/prefix.json, for scripts: the parameters,
the history of the disentanglement and of the minimization (with Omega_I, Omega_D
and Omega_OD at every iteration), the final centres and spreads and the files
written, in Angstrom, Angstrom^2 and eV.

## The Hamiltonian by its irreducible blocks

The symmetry-adapted Wannier functions of ```-S``` go into each other under the
operations of the space group, with the matrices of prefix.isym, so H(R) is fixed by
one block H_ab(R) (a and b the centres of the functions) of each orbit of the
operations and of H_ba(-R) = H_ab(R)^dagger. ```symwannier wannierize -S --write-hr-irr prefix```
also writes symwan_sa/prefix_hr_irr.h5, an HDF5 file with those blocks, the operations
and their matrices, and the R vectors of prefix_hr.dat (the format:
[hr_irr_format.md](hr_irr_format.md)). It needs h5py: ```pip install symWannier[hdf5]```.
For the test inputs (4x4x4 meshes) it holds 2.6 to 37 times fewer values than
prefix_hr.dat, nearer the number of operations for a finer mesh. It is written
only if its blocks give H(R) back to 1e-6 eV (1e-9 eV or better for the test
inputs): if they do not, H(R) is not symmetric, for example because the outer
window or num_bands cuts a degenerate multiplet, and the run ends with an error
after writing its other files. Where it can, the error names the energy below
which every band is reproduced: set dis_win_max below it (for Ni_atom_proj of the tests, below
86.12 eV), or compute more bands.
```symwannier expand-hr -o FILE symwan_sa/prefix_hr_irr.h5``` writes an hr.dat to FILE
from it again, on the same R-vectors (```-H``` for 15 decimals). Without ```-o``` it
writes prefix_hr.dat next to the h5 file, but not over an existing one, so next to
the output of wannierize ```-o``` is needed. ```symwannier show-hr symwan_sa/prefix_hr_irr.h5``` checks the file and
prints it as text (the header, the sites, the operations and the stored blocks), and
```--block a b R1 R2 R3``` prints one block H_ab(R), stored or not. Each dataset
carries a checksum, so a file damaged in a copy is refused when it is read. The position matrix of prefix_tb.dat is not covered: the finite-difference
formula of wannier90 keeps neither the symmetry nor r_ij(R) = conj(r_ji(-R)).

## Running on several MPI ranks

```symwannier wannierize``` distributes the k-points of the full mesh over MPI
ranks when started under a launcher:
```
pip install symWannier[mpi]        # mpi4py, built against the MPI of your mpirun
mpirun -n 8 symwannier wannierize -s prefix
```
Under a scheduler's launcher, give it the MPI plugin of the MPI that mpi4py is
built against, for example ```srun --mpi=pmix```. Started without one, the
processes know nothing of each other, symwannier cannot tell them from separate
serial runs, and each of them computes everything and writes the same files.

Each rank holds the overlap matrices of its own block of k-points only, which is
where the memory goes, so the run can be spread over nodes for memory as well as
for time. The results are those of a serial run up to the order in which the sums
over k are taken, which moves them by about 1e-12. Only rank 0 prints and writes
files. ```symwannier expand``` is not distributed and refuses to start on more
than one rank.

Prefer ranks to threads: start one rank per core with ```OMP_NUM_THREADS=1```.
The overlap matrices are small matrices in large batches, which BLAS threads
speed up little - for a 1000 k-point calculation, 8 threads made the run 4%
faster, while 8 ranks made it 4.5 times faster.
