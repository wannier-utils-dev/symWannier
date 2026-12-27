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

## A change of basis within shells (--basis)

```symwannier wannierize --basis FILE``` (and ```symwannier expand --basis FILE```)
replaces the projections of whole orbital shells by another orthonormal set of the
same shell. The win file keeps ordinary projections of the whole shell (e.g. "Ce: f"
with spinors, 14 projections), so that wannier90.x -pp and an unmodified
pw2wannier90.x serve; with C the unitary change of basis, symWannier takes
A(k) C for Amn and C^dagger D(g) C for the rotation matrices of the projections in
prefix.isym (C^dagger D(g) C^* for an operation with time reversal), so that
```-S```, ```--dmn``` and ```--write-hr-irr``` work in the new basis.

FILE has one line per shell, ```site : shell : transform```:

```
Ce : f : j                       # |j, m_j>: j = 5/2, then 7/2
Ce : f : j-cubic                 # their cubic combinations (Gamma6, Gamma7, Gamma8)
Ru : d : z=0,0,1 : x=1,1,0       # local axes, as in wannier90's projections
Ce : f : z=1,1,1 : x=1,-1,0 : j  # |j, m_j> quantized along the local z
Ni : d : matrix=ni_d.dat         # any unitary: lines "row col re im", 1-based
legacy-sort-ud                   # all up (m_j > 0) first, then all down
```

The site is an atom label of the win file (every atom with that label), f=x,y,z
(crystal) or c=x,y,z (Cartesian, Angstrom); the shell is s, p, d, f or l=0..3, and
it must be whole in prefix.nnkp: each mr (and spin) once, with one r, zona and set
of axes, and for spinors the quantization axis z. j and j-cubic need spinors.
Local axes alone turn the orbitals and keep the spin along z, as wannier90's
projections do; with j or j-cubic the spin turns with them. Shells not named keep
their projections. The run prints the initial projection of each Wannier function
(e.g. ```j=5/2 Gamma7 +```), and prefix.json lists them under ```basis```.
Projections of atom_proj (auto_projections) cannot be changed, and
```symwannier expand``` does not take legacy-sort-ud, which can reorder the
projections across sites while wannier90.x keeps the order of the win file.

The states and their phases are those of the |j, m_j> projections of a modified
pw2wannier90.x (l = -99 .. -87): within each j, m_j = j, -j, j-1, -(j-1), ..., the
order in which wannier90 lists spinor projections, and legacy-sort-ud reproduces its
sort_ud. For fcc Ce with spin-orbit coupling, Amn and the rotation matrices that
program computes for these projections agree with those of --basis to 2e-12, and
a -S run gives the same H(R) to 1e-10 eV.

As Amn changes by C, so does the start of the minimization. With num_iter = 0 the
result is that of the ordinary projections in the new basis, H'(R) = C^dagger H(R) C,
and Omega_I and the disentangled subspace do not change; Omega_D, Omega_OD and the
centres and spreads of single functions do. With num_iter > 0 the minimization can
mix the new functions again.

### Functions at other centres (site lines, experimental)

A line

```
centre [: shell] : site : num=N [: cutoff=A] [: window=lo,hi]
```

asks for N trial functions at centre and at every centre of its orbit, made of the
projections of the run that lie within A Angstrom of it, also of other cells,
w(r) = sum_(n,R) c_(n,R) g_n(r - R). The centre need not hold an atom: bond centres
or empty Wyckoff positions take functions made of the orbitals of the atoms around
them, from the IBZ files of an ordinary run with atomic projections (no further
pw2wannier90.x run).

```
f=0.125,0.125,0.125 : site : num=1         # GaAs bond centres, from sp3 on As
As : site : num=4                          # the As orbitals by symmetry: A1 + T2
Ce : f : j-cubic                           # first the cubic j states,
Ce : f : site : num=6 : window=17.5,18.0   # then 6 f functions for these bands
```

- cutoff: by default the nearest shell of projection centres (the atom's own
  shells, at an atom). For a larger cutoff the choice for each smaller shell is
  made first and taken as a starting point, so that the result does not get worse
  as the cluster grows; it takes longer (diamond bond centres, 80 projections:
  half a minute).
- shell (s, p, d, f, l=0..3): only the projections of that l enter.
- window: the target, the Bloch states with energies in [lo, hi] eV; all bands of
  the file by default.

The site group of the centre acts on the cluster through the rotation matrices of
prefix.isym (antiunitarily for operations with time reversal, so that with
spin-orbit coupling the double-group representations come out). The cluster is
split numerically into its irreducible parts, and the functions are chosen a part
at a time: the representation that adds most to the nuclear norm of the
projections of the whole set (all centres of the orbit) on the target bands, each
function normalized in all the bands of the file when the file has bands besides
the target; copies of one representation (e.g. s and p along a bond) are combined
for the smallest spread of the trial functions, computed from Mmn, which the band
weights cannot decide. Every set of representations with N functions (up to 50
sets) is built so, and the set of smallest spread is kept: at the tetrahedral
interstitial of diamond, N = 4 gives s and p (A1 + T2), where the gain alone would
take A1 + E + A1. N must be a sum of dimensions of the representations
chosen, and num_wann of the win file the number of all new functions. Each chosen
part is turned into the basis of a block of projections on the centre with the
same matrices, if there is one, and labelled after it (```like j=5/2 Gamma8 +```:
the same matrices, not necessarily the same state). The run lists the
representations, the choice and the labels; Amn and the rotation matrices of the
new functions follow, so that ```-S``` and ```--write-hr-irr``` work with them.

Changes within shells of the same file apply first, and the site lines use the
new projections. Site lines need ```symwannier wannierize -s``` or ```-S```;
```symwannier expand``` refuses them (wannier90.x takes the centres of the win
file), as does legacy-sort-ud.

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
H(R) is not symmetric, typically because the outer window or num_bands cuts a
degenerate multiplet, and the run ends with an error after writing the other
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
