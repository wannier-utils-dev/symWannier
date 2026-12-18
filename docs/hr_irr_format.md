# prefix_hr_irr.h5: H(R) by its irreducible blocks (format version 1)

`symwannier wannierize -S --write-hr-irr` writes it; `symwannier expand-hr`
reads it and writes `prefix_hr.dat` next to it, but not over an existing one, or
FILE with `-o FILE`; `symwannier show-hr` prints it as text. It
holds the tight-binding Hamiltonian of symmetry-adapted Wannier functions by
one block of each orbit of the symmetry relations, with everything needed to
rebuild H(R) on every R vector of `prefix_hr.dat` without other files. It is an
HDF5 file (h5py: `pip install symWannier[hdf5]`). The implementation is
`src/symwannier/hr_irr.py`. A change that a version 1 reader would misread
raises `version` (see Layout); storing fewer numbers per block would be a
separate format (see Not in version 1).

## Conventions

- Lengths in Angstrom, energies in eV.
- Positions and lattice vectors are row vectors in crystal coordinates (in units
  of the lattice vectors of `unit_cell_cart`), unless said otherwise.
- `w_{j,R}(r) = w_j(r - R)`, and `H_ij(R) = <w_{i,0}|H|w_{j,R}>`, as in
  wannier90's `prefix_hr.dat`.
- The k-mesh is the unshifted Monkhorst-Pack mesh `mp_grid` (Gamma included), as
  wannier90 needs. H(R) is a sum over it, so it is periodic in R modulo
  `mp_grid`: "the block at R" means the block at R modulo `mp_grid`.
- A symmetry operation `g = (s, f, t)` takes the point `x` to `x s - f` (`s` a 3x3
  integer matrix, `f` the fractional translation, as in `prefix.isym` and
  Quantum ESPRESSO), with time reversal when `t = 1`. A lattice vector R goes to
  `R s`.
- Sites: the Wannier functions are grouped by the centre of their projection
  (the positions of the projections in the win file, which fix how the
  functions transform), not by the Wannier centres after minimization
  (`wannier_centres`), which may differ. `g` takes site `a`
  to site `A = image(g, a)`, up to the lattice vector `T(g, a)`:
  `x_a s - f = x_A + T(g, a)`.
- `D(g)`, a unitary `num_wann x num_wann` matrix, is defined by the action of
  `g` on the functions: for `j` on site `b`,

      g w_{j,R} = sum_m w_{m, R s + T(g, b)} D_mj(g)

  when `t = 0`; when `t = 1`, `g` is antiunitary and acts on the coefficients
  of a function by complex conjugation, with the same formula for the functions
  themselves. `D_mj(g)` is nonzero only for `m` on site `image(g, b)`.
  (prefix.isym gives D(g) as the rotation matrix of the projections; in
  symWannier, `Amn.projection_sym_mat`.)
- Then, for every operation, R and pair of sites, in blocks
  (`D_Aa(g)` the rows of site `A` and the columns of site `a` of `D(g)`):

      H_AB(R s + T(g, b) - T(g, a)) = D_Aa(g) Y D_Bb(g)^dagger,
      Y = H_ab(R) when t = 0, conj(H_ab(R)) when t = 1,       (1)

  and hermiticity gives

      H_ba(-R) = H_ab(R)^dagger.                               (2)

  Element by element, (1) is
  `H_ij(R) = sum_lm conj(D_li) D_mj H_lm(R s + T(g, b) - T(g, a))`, conjugated
  when `t = 1`; the tests check it for each operation of the test inputs alone.
- The relations (1) and (2) and their products are the routes from one block to
  another. The orbit of a block is the set of blocks its routes reach. A route
  may lead from a block to itself (an operation that keeps the sites and R, or
  `R = -R` modulo `mp_grid` with `a = b`); the block must then be invariant
  under it.

## Layout

An HDF5 file. Attributes of the root group:

| attribute | type | |
|---|---|---|
| `format` | string | `symwannier_hr_irr` (required) |
| `version` | integer | `1` (required) |
| `num_wann` | integer | (required) |
| `mp_grid` | integer [3] | (required) |
| `program` | string | the program and its version (optional) |
| `created` | string | ISO 8601 date and time (optional) |
| `use_ws_distance` | integer 0 or 1 | how H(k) is interpolated (required; see Interpolation) |
| `ws_search_size` | integer [3] | positive (optional; required with `use_ws_distance` 1) |
| `ws_distance_tol` | float | > 0 (optional; required with `use_ws_distance` 1) |

Strings are scalar variable-length UTF-8 attributes (as h5py writes a Python
string); integers are scalar or 1-dimensional integer attributes, `ws_distance_tol`
a scalar float. That is what the writer writes; a reader also takes byte strings
and an integer `ws_distance_tol`, but refuses an attribute of another kind or shape.

Datasets (`*` is a length given by the data). Integer datasets must have an
integer type and float datasets a real (integer or float, not complex, not string) type. Complex numbers are stored as a
float array with a last axis of length 2, (Re, Im). Site and function indices
are 1-based, as in `prefix_hr.dat`; lattice vectors are crystal integers.

| dataset | type, shape | |
|---|---|---|
| `unit_cell_cart` | float [3, 3] | lattice vectors, rows, Angstrom (optional; required with `use_ws_distance` 1) |
| `wannier_centres` | float [num_wann, 3] | Cartesian, Angstrom (optional; required with `use_ws_distance` 1) |
| `rvectors/R` | integer [nrpts, 3] | the R vectors of `prefix_hr.dat`, in its order |
| `rvectors/ndegen` | integer [nrpts] | their degeneracies |
| `sites/centres` | float [nsite, 3] | centres of the sites (of the projections), crystal |
| `sites/offsets` | integer [nsite + 1] | site `a` holds `sites/orbitals[offsets[a]:offsets[a+1]]` (0-based slice) |
| `sites/orbitals` | integer [num_wann] | the functions of each site in turn |
| `symmetry/s` | integer [nsym, 3, 3] | `x -> x s - f` |
| `symmetry/ft` | float [nsym, 3] | `f` |
| `symmetry/t_rev` | integer [nsym] | `t`, 0 or 1 |
| `symmetry/image` | integer [nsym, nsite] | `image(g, a)` |
| `symmetry/shift` | integer [nsym, nsite, 3] | `T(g, a)` |
| `symmetry/D` | float [nsym, num_wann, num_wann, 2] | `D(g)` |
| `hamiltonian/blocks` | integer [nblock, 5] | `a, b, R1, R2, R3` of each stored block |
| `hamiltonian/offsets` | integer [nblock + 1] | block `k` is `values[offsets[k]:offsets[k+1]]` (0-based slice) |
| `hamiltonian/values` | float [*, 2] | each block `H_ab(R)` row by row: `H_ij(R)` with `i` of site `a` slowest, in the order of `sites/orbitals` (eV) |

A reader ignores attributes, datasets and groups it does not know, so that a
later version can add optional ones; a change that a version 1 reader would
misread raises `version`, and a reader refuses a version it does not know.

The writer uses the file format of HDF5 1.10 and nothing newer
(`libver=("v110", "v110")`; HDF5 1.10 or later reads it, and it saves the 3 kB
of a version 1.8 chunk index per dataset)
and only the filters every HDF5 has: each nonempty dataset is compressed with gzip (with
shuffle) and carries a fletcher32 checksum, so that a file damaged in a copy is
refused when it is read. Integers are 64-bit (`t_rev` 8-bit), floats 64-bit.

`symwannier show-hr FILE` checks a file as a reader does and prints a summary as
text (the attributes, the sites, the operations without `D`, the stored blocks);
`--block a b R1 R2 R3` prints one block of H(R), stored or not.

## Writing

The writer takes H(R) of the run on the mesh, picks one block of each orbit (at
the R vector of `rvectors/R` where the orbit is first met), and replaces it by the
mean of the values the routes from it to itself give, so that the stored blocks
satisfy (1) and (2) exactly (to rounding). It then rebuilds H(R) from them as a
reader does and compares with H(R) of the run. If they differ by more than
1e-6 eV, H(R) is not symmetric (for example, the outer window or num_bands cuts
a degenerate multiplet): the file is not written and the run ends with an error,
after its other output files are written.

## Reading

A reader

1. checks `format` and `version`, and that each dataset it uses has the
   shape and type above (a dataset whose checksum fails is an error);
2. checks that every number is finite; that `unit_cell_cart` (if given) is
   three independent vectors, `wannier_centres` (if given) has `num_wann`
   rows, `ws_search_size` is three positive integers and `ws_distance_tol` is
   > 0 (the searches compare distances with `< tol`, as wannier90 does), that
   `use_ws_distance` is 0 or 1, and that all four are given when it is 1; that the sites hold each function once;
   that the operations form a group (the identity is among them, and so is `h`
   then `g`, `x -> x s_h s_g - (f_h s_g + f_g)` with `t_g xor t_h`, `f` modulo
   lattice vectors to 1e-4); that `t` is 0 or 1 and `s` has determinant +-1 and
   maps the mesh of R onto itself; that each operation permutes the sites (onto
   sites of the same size) with `x_a s - f = x_A + T(g, a)` to 1e-3; and that
   `D(g)` is unitary (to 1e-8) and nonzero only from a site to its image;
3. checks that `rvectors/R` covers each point of the mesh, with
   `sum 1/ndegen = n1 n2 n3`;
4. checks that no two stored blocks are the same block modulo `mp_grid`, and
   that each has `n_a n_b` values;
5. follows every route from every stored block, and refuses the file if a block
   is not reached or two routes to one block differ by more than 1e-6 eV; H(R)
   is the mean of the routes to each block.

A reader must not resolve a disagreement by the order in which it meets the
routes. `prefix_hr.dat` is then H(R) at each vector of `rvectors/R`, with its
`ndegen`.

## Interpolation

H(k) at a k-point `k` (crystal coordinates of the reciprocal lattice) is
interpolated from H(R) on `rvectors/R` as wannier90 does it.

- `use_ws_distance` 0:

      H_ij(k) = sum_R exp(2 pi i k.R) H_ij(R) / ndegen(R)

- `use_ws_distance` 1: each term is spread over the shifts `T` in the set
  `S_ij(R)` of wannier90's `ws_translate_dist` (the vectors of
  `prefix_wsvec.dat`):

      H_ij(k) = sum_R sum_{T in S_ij(R)} exp(2 pi i k.(R + T)) H_ij(R) / (ndegen(R) |S_ij(R)|)

  `S_ij(R)` is found from `unit_cell_cart` (A), `wannier_centres` (tau,
  Cartesian, as stored), `mp_grid`, `ws_search_size` and `ws_distance_tol`.
  Let `r = R A + tau_j - tau_i` (Angstrom) and let the supercell vectors be
  `T = (n_1 N_1, n_2 N_2, n_3 N_3)`, `N = mp_grid`, `|n_d| <= ws_search_size_d + 1`.
  Take the `T_0` that makes `|r + T_0 A|` smallest: start from `T_0 = 0` and
  go through the supercell vectors with `n_1`, `n_2`, `n_3` from the lowest,
  `n_3` fastest, replacing `T_0` only by a strictly shorter one. If that
  length is below `ws_distance_tol`, `S_ij(R) = {T_0}`; otherwise `S_ij(R)` is
  every `T_0 + T'` (`T'` a supercell vector as above) with
  `| |r + (T_0 + T') A| - |r + T_0 A| | < ws_distance_tol`.

## Not in version 1

- The position matrix r(R) of `prefix_tb.dat`: wannier90's finite-difference
  formula keeps neither the symmetry nor `r_ij(R) = conj(r_ji(-R))`, so it
  cannot be rebuilt from blocks. It needs a format of its own.
- Fewer numbers in a block that a route keeps in place (e.g. real blocks with
  time reversal and no spin-orbit coupling): the block is stored whole.
  Storing only the independent numbers changes what the file holds, so it
  would be a separate format with its own file name, not a later version of
  this one.
- `prefix_wsvec.dat`: `expand-hr` writes `prefix_hr.dat` only. With
  `use_ws_distance` 1, the file has what finding the shifts of
  use_ws_distance again needs (`unit_cell_cart`, `wannier_centres`,
  `ws_search_size`, `ws_distance_tol`).
- Spinors, orbital labels, atoms and the Fermi level: optional attributes or
  datasets of a later version, if needed.
