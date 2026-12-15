"""H(R) of symmetry-adapted Wannier functions stored by its irreducible blocks.
The format is docs/hr_irr_format.md.

An operation g = (s, f, t) of the space group takes the point x to x s - f (with
time reversal when t = 1), and the functions of -S as

    g w_{j,R} = sum_m w_{m, R s + T(g, b)} D_mj(g)     (j on the site b),

with the complex conjugate of the coefficients on the left when t = 1, D(g) the
matrix of prefix.isym and T(g, b) the lattice vector with x_b s - f = x_B + T(g, b)
(Amn.projection_sym_mat). H_ij(R) = <w_{i,0}|H|w_{j,R}> then obeys, in blocks of
the sites a, b and their images A, B,

    H_AB(R s + T(g, b) - T(g, a)) = D_Aa(g) Y D_Bb(g)^dagger,  Y = H_ab(R), or conj(H_ab(R)) when t = 1,

and H_ba(-R) = H_ab(R)^dagger, with R taken modulo mp_grid (H(R) is a sum over
the k-mesh). One block of each orbit of these relations fixes H(R):
prefix_hr_irr.h5 (HDF5) keeps those, with D, the images of the sites and their
shifts; ``symwannier expand-hr`` writes prefix_hr.dat from it and
``symwannier show-hr`` prints it as text.
"""
import argparse
import datetime
import os

import numpy as np

FORMAT = "symwannier_hr_irr"
VERSION = 1
# The largest difference (eV) between H(R) and the H(R) of the blocks that the
# writer accepts, and the largest disagreement of the routes to one block that a
# reader accepts
TOL = 1e-6


class NotSymmetricError(ValueError):
    """H(R) does not have the symmetry of the operations, so its blocks do not give
    it back."""


class SiteSymmetry:
    """The action of the symmetry operations on the sites of the Wannier functions.

    s[g] (3x3 integers, R -> R s), ft[g] (x -> x s - ft), t_rev[g], D[g]
    (num_wann x num_wann), the orbitals of each site (0-based) and their centres
    (crystal), and for each operation and site the image site and the lattice
    vector T of the shift.
    """
    def __init__(self, s, ft, t_rev, D, orbitals, centres, image, shift):
        self.s = np.asarray(s, dtype=int)
        self.ft = np.asarray(ft, dtype=float)
        self.t_rev = np.asarray(t_rev, dtype=int)
        self.D = np.asarray(D, dtype=complex)
        self.orbitals = [np.asarray(o, dtype=int) for o in orbitals]
        self.centres = np.asarray(centres, dtype=float)
        self.image = np.asarray(image, dtype=int)
        self.shift = np.asarray(shift, dtype=int)
        self.nsym = len(self.s)
        self.nsite = len(self.orbitals)
        self.num_wann = self.D.shape[1]

    @classmethod
    def from_projections(cls, sym, Rmat, Rshift, pos):
        """From prefix.isym (s, ft, t_rev) and Amn.projection_sym_mat (Rmat, Rshift, pos)."""
        num_wann = len(pos)
        key = [tuple(np.round(p, 4)) for p in pos]
        sites = list(dict.fromkeys(key))
        orbitals = [[j for j in range(num_wann) if key[j] == c] for c in sites]
        centres = [pos[orb[0]] for orb in orbitals]
        site_of = np.array([sites.index(k) for k in key])
        image = np.zeros((sym.nsym, len(sites)), dtype=int)
        shift = np.zeros((sym.nsym, len(sites), 3), dtype=int)
        for g in range(sym.nsym):
            for a, orb in enumerate(orbitals):
                rows = np.nonzero(np.any(Rmat[g][:, orb] != 0, axis=1))[0]
                images = set(site_of[rows])
                if len(images) != 1:
                    raise ValueError("symmetry operation {} takes the projections of one "
                                     "centre to several".format(g + 1))
                image[g, a] = images.pop()
                shift[g, a] = np.round(Rshift[g, orb[0]])
        symm = cls(sym.s, sym.ft, sym.t_rev, Rmat, orbitals, centres, image, shift)
        symm.validate()
        return symm

    def validate(self, mp_grid=None):
        """Raise ValueError unless the numbers are finite, the sites split the
        functions, the operations form a group that permutes the sites with
        x_a s - f = x_A + T(g, a), D(g) is unitary with nonzero entries only from a
        site to its image, and (given mp_grid) s maps the mesh of R onto itself."""
        for name, x in (("ft", self.ft), ("D", self.D), ("centres", self.centres)):
            if not np.all(np.isfinite(x)):
                raise ValueError("{} has values that are not finite".format(name))
        if not np.all(np.isin(self.t_rev, (0, 1))):
            raise ValueError("t of an operation is not 0 or 1")
        seen = np.concatenate(self.orbitals) if self.nsite else np.zeros(0, dtype=int)
        if sorted(seen.tolist()) != list(range(self.num_wann)):
            raise ValueError("the sites do not hold each of the {} functions once".format(self.num_wann))
        if self.D.shape != (self.nsym, self.num_wann, self.num_wann):
            raise ValueError("D has the shape {}".format(self.D.shape))
        site_of = np.zeros(self.num_wann, dtype=int)
        for a, orb in enumerate(self.orbitals):
            site_of[orb] = a
        for g in range(self.nsym):
            if sorted(self.image[g].tolist()) != list(range(self.nsite)):
                raise ValueError("operation {} does not permute the sites".format(g + 1))
            if abs(abs(round(np.linalg.det(self.s[g]))) - 1) > 0:
                raise ValueError("operation {}: s is not invertible over the integers".format(g + 1))
            for a in range(self.nsite):
                if len(self.orbitals[self.image[g, a]]) != len(self.orbitals[a]):
                    raise ValueError("operation {} takes a site of {} functions to one of {}".format(
                        g + 1, len(self.orbitals[a]), len(self.orbitals[self.image[g, a]])))
            m, n = np.nonzero(self.D[g])
            if np.any(site_of[m] != self.image[g, site_of[n]]):
                raise ValueError("D of operation {} takes a function off the image of its site".format(g + 1))
            if np.abs(self.D[g] @ self.D[g].conj().T - np.eye(self.num_wann)).max() > 1e-8:
                raise ValueError("D of operation {} is not unitary".format(g + 1))
            for a in range(self.nsite):
                d = self.centres[a] @ self.s[g] - self.ft[g] - self.centres[self.image[g, a]] - self.shift[g, a]
                if np.abs(d).max() > 1e-3:
                    raise ValueError("operation {} does not take site {} to site {} + T".format(
                        g + 1, a + 1, self.image[g, a] + 1))
            if mp_grid is not None and np.any(np.mod(np.asarray(mp_grid)[:, None] * self.s[g], np.asarray(mp_grid)[None, :])):
                raise ValueError("s of operation {} does not map the mesh {} onto itself".format(g + 1, tuple(mp_grid)))
        # a group: the identity, and h then g, x -> x s_h s_g - (f_h s_g + f_g), in the set
        ops = {}
        for g in range(self.nsym):
            ops.setdefault((self.s[g].tobytes(), int(self.t_rev[g])), []).append(self.ft[g])

        def member(s, t, f):
            return any(np.abs(np.mod(f - f0 + 0.5, 1) - 0.5).max() < 1e-4
                       for f0 in ops.get((np.asarray(s, dtype=int).tobytes(), t), []))
        if not member(np.eye(3, dtype=int), 0, np.zeros(3)):
            raise ValueError("the operations do not include the identity")
        for g in range(self.nsym):
            for h in range(self.nsym):
                if not member(self.s[h] @ self.s[g], int(self.t_rev[g] ^ self.t_rev[h]),
                              self.ft[h] @ self.s[g] + self.ft[g]):
                    raise ValueError("the operations are not a group: operation {} after {} is "
                                     "not among them".format(g + 1, h + 1))

    def _routes(self, a, b, R, X, mp_grid):
        """The blocks the relations give from H_ab(R) = X: (A, B, R' mod mp_grid) and
        its value, for each operation and its Hermitian conjugate."""
        for g in range(self.nsym):
            A, B = self.image[g, a], self.image[g, b]
            Rp = np.asarray(R) @ self.s[g] + self.shift[g, b] - self.shift[g, a]
            DA = self.D[g][np.ix_(self.orbitals[A], self.orbitals[a])]
            DB = self.D[g][np.ix_(self.orbitals[B], self.orbitals[b])]
            Y = DA @ (np.conj(X) if self.t_rev[g] else X) @ DB.conj().T
            yield (A, B, _key(Rp, mp_grid)), Y
            yield (B, A, _key(-Rp, mp_grid)), Y.conj().T

    def _size(self, a, b):
        return (len(self.orbitals[a]), len(self.orbitals[b]))

    def orbits(self, irvec, mp_grid):
        """One block (a, b, R) of each orbit, R from irvec (in its order) where it
        first meets the orbit."""
        seen = set()
        reps = []
        for R in irvec:
            for a in range(self.nsite):
                for b in range(self.nsite):
                    if (a, b, _key(R, mp_grid)) in seen:
                        continue
                    reps.append((a, b, tuple(int(x) for x in R)))
                    for target, _ in self._routes(a, b, R, np.zeros(self._size(a, b)), mp_grid):
                        seen.add(target)
        return reps

    def project(self, a, b, R, X, mp_grid):
        """X made invariant under the relations that take the block (a, b, R) to
        itself (the mean of their values)."""
        here = (a, b, _key(R, mp_grid))
        Ys = [Y for target, Y in self._routes(a, b, R, X, mp_grid) if target == here]
        return np.mean(Ys, axis=0)

    def expand(self, blocks, mp_grid, tol=TOL):
        """H(R) on the mesh, [n1, n2, n3, num_wann, num_wann], from the blocks
        {(a, b, R): H_ab(R)}, and the largest disagreement of two routes to the same
        block. Every route is followed: ValueError if a block is not reached or two
        routes disagree by more than tol (eV)."""
        mp_grid = tuple(int(n) for n in mp_grid)
        if not all(np.all(np.isfinite(X)) for X in blocks.values()):
            raise ValueError("H(R) has values that are not finite")
        nw = self.num_wann
        total = np.zeros(mp_grid + (nw, nw), dtype=complex)
        count = np.zeros(mp_grid + (nw, nw), dtype=int)
        for (a, b, R), X in blocks.items():
            for (A, B, Rp), Y in self._routes(a, b, R, X, mp_grid):
                idx = np.ix_(self.orbitals[A], self.orbitals[B])
                total[Rp][idx] += Y
                count[Rp][idx] += 1
        if np.any(count == 0):
            raise ValueError("the blocks do not cover H(R): the file is incomplete")
        ham = total / count
        spread = 0.0
        for (a, b, R), X in blocks.items():
            for (A, B, Rp), Y in self._routes(a, b, R, X, mp_grid):
                idx = np.ix_(self.orbitals[A], self.orbitals[B])
                spread = max(spread, np.abs(ham[Rp][idx] - Y).max())
        if spread > tol:
            raise ValueError("the blocks contradict each other by {:.1e} eV: H(R) "
                             "is not symmetric".format(spread))
        return ham, spread


def _key(R, mp_grid):
    return tuple(int(x) for x in np.mod(R, mp_grid))


def on_mesh(ham_r, irvec, mp_grid, tol=1e-8):
    """H(R) of the Wigner-Seitz vectors (ham_r[i, j, iR]) on the mesh R mod mp_grid;
    ValueError if two vectors on the same point have different H."""
    if not np.all(np.isfinite(ham_r)):
        raise ValueError("H(R) has values that are not finite")
    num_wann = ham_r.shape[0]
    ham = np.full(tuple(mp_grid) + (num_wann, num_wann), np.nan, dtype=complex)
    for iR, R in enumerate(irvec):
        k = _key(R, mp_grid)
        if not np.isnan(ham[k][0, 0]) and np.abs(ham[k] - ham_r[:, :, iR]).max() > tol:
            raise ValueError("H(R) is not periodic in R modulo mp_grid")
        ham[k] = ham_r[:, :, iR]
    if np.isnan(ham).any():
        raise ValueError("the R vectors do not cover the mesh")
    return ham


def _check_geometry(num_wann, unit_cell_cart, wannier_centres, use_ws_distance,
                    ws_search_size, ws_distance_tol):
    """ValueError unless the lattice (3x3, finite, nonsingular), the centres
    (num_wann x 3, finite), ws_search_size (three positive integers) and
    ws_distance_tol (finite, > 0: the Wigner-Seitz searches compare
    with < tol) are usable when given, use_ws_distance is given, and all four
    are given with use_ws_distance true."""
    if use_ws_distance is None:
        raise ValueError("use_ws_distance is not given: how H(k) is interpolated from H(R) "
                         "must be in the file")
    if use_ws_distance and any(x is None for x in (unit_cell_cart, wannier_centres, ws_search_size, ws_distance_tol)):
        raise ValueError("use_ws_distance true needs unit_cell_cart, wannier_centres, "
                         "ws_search_size and ws_distance_tol")
    if unit_cell_cart is not None:
        a = np.asarray(unit_cell_cart, dtype=float)
        if a.shape != (3, 3) or not np.all(np.isfinite(a)) or abs(np.linalg.det(a)) < 1e-8:
            raise ValueError("unit_cell_cart is not three finite, independent lattice vectors")
    if wannier_centres is not None:
        c = np.asarray(wannier_centres, dtype=float)
        if c.shape != (num_wann, 3) or not np.all(np.isfinite(c)):
            raise ValueError("wannier_centres does not give num_wann = {} finite positions".format(num_wann))
    if ws_search_size is not None:
        size = np.asarray(ws_search_size)
        if size.shape != (3,) or np.any(size < 1):
            raise ValueError("ws_search_size is not three positive integers")
    if ws_distance_tol is not None:
        if not (np.isfinite(ws_distance_tol) and ws_distance_tol > 0):
            raise ValueError("ws_distance_tol {} is not a finite number > 0".format(ws_distance_tol))


def _h5py():
    try:
        import h5py
    except ImportError:
        raise ImportError("prefix_hr_irr.h5 needs h5py: pip install symWannier[hdf5]") from None
    return h5py


def _cplx(x):
    """Complex values as a float array with a last axis (Re, Im)."""
    x = np.asarray(x, dtype=complex)
    return np.stack([x.real, x.imag], axis=-1)


def _data(group, name, x):
    """A dataset compressed with gzip and checked by fletcher32 when it is not empty."""
    x = np.asarray(x)
    if x.size == 0:
        return group.create_dataset(name, data=x)
    return group.create_dataset(name, data=x, compression="gzip", compression_opts=4,
                                shuffle=True, fletcher32=True)


def write(file_name, symm, ham, irvec, ndegen, mp_grid, program,
          unit_cell_cart=None, wannier_centres=None, use_ws_distance=None,
          ws_search_size=None, ws_distance_tol=None, tol=TOL):
    """Write prefix_hr_irr.h5: the operations and one block of each orbit of H(R)
    (ham on the mesh, from on_mesh). The block written is made invariant under
    the relations that keep it in place. Raises NotSymmetricError, without writing
    the file, when H(R) of the blocks differs from ham by more than tol (eV).
    Returns the blocks (a, b, R) and that difference. use_ws_distance (True or
    False) is needed; with True, so are unit_cell_cart, wannier_centres,
    ws_search_size and ws_distance_tol."""
    h5py = _h5py()
    if not np.all(np.isfinite(ham)):
        raise ValueError("H(R) has values that are not finite")
    _check_geometry(symm.num_wann, unit_cell_cart, wannier_centres, use_ws_distance,
                    ws_search_size, ws_distance_tol)
    _check_rvectors(irvec, ndegen, mp_grid)
    symm.validate(mp_grid)
    reps = symm.orbits(irvec, mp_grid)
    blocks = {}
    for a, b, R in reps:
        X = ham[_key(R, mp_grid)][np.ix_(symm.orbitals[a], symm.orbitals[b])]
        blocks[(a, b, R)] = symm.project(a, b, R, X, mp_grid)
    rebuilt, _ = symm.expand(blocks, mp_grid)
    dev = np.abs(rebuilt - ham).max()
    if dev > tol:
        raise NotSymmetricError(
            "H(R) is not symmetric: the H(R) of its irreducible blocks differs from it by "
            "{:.1e} eV (more than {:.0e} eV), so {} is not written. This happens when the "
            "outer window or num_bands cuts a degenerate multiplet: move them so that "
            "each multiplet is inside or outside.".format(dev, tol, os.path.basename(file_name)))

    sizes = [len(o) for o in symm.orbitals]
    # the file format of HDF5 1.10, at most (an upper bound "latest" would let a new
    # library use structures that 1.10 cannot read); with the chunk index of 1.8
    # ("earliest") a file of a few blocks is four times as large (60 kB for
    # diamond instead of 16 kB)
    with h5py.File(file_name, "w", libver=("v110", "v110")) as f:
        f.attrs["format"] = FORMAT
        f.attrs["version"] = VERSION
        f.attrs["program"] = program
        f.attrs["created"] = datetime.datetime.now().isoformat(timespec="seconds")
        f.attrs["num_wann"] = symm.num_wann
        f.attrs["mp_grid"] = np.asarray(mp_grid, dtype=np.int64)
        f.attrs["use_ws_distance"] = np.int8(bool(use_ws_distance))
        if ws_search_size is not None:
            f.attrs["ws_search_size"] = np.asarray(ws_search_size, dtype=np.int64)
        if ws_distance_tol is not None:
            f.attrs["ws_distance_tol"] = float(ws_distance_tol)
        if unit_cell_cart is not None:
            _data(f, "unit_cell_cart", np.asarray(unit_cell_cart, dtype=float))
        if wannier_centres is not None:
            _data(f, "wannier_centres", np.asarray(wannier_centres, dtype=float))
        g = f.create_group("rvectors")
        _data(g, "R", np.asarray(irvec, dtype=np.int64))
        _data(g, "ndegen", np.asarray(ndegen, dtype=np.int64))
        g = f.create_group("sites")
        _data(g, "centres", symm.centres)
        _data(g, "offsets", np.concatenate([[0], np.cumsum(sizes)]).astype(np.int64))
        _data(g, "orbitals", np.concatenate(symm.orbitals).astype(np.int64) + 1)
        g = f.create_group("symmetry")
        _data(g, "s", symm.s.astype(np.int64))
        _data(g, "ft", symm.ft)
        _data(g, "t_rev", symm.t_rev.astype(np.int8))
        _data(g, "image", symm.image.astype(np.int64) + 1)
        _data(g, "shift", symm.shift.astype(np.int64))
        _data(g, "D", _cplx(symm.D))
        g = f.create_group("hamiltonian")
        keys = np.array([(a + 1, b + 1) + R for a, b, R in blocks], dtype=np.int64).reshape(-1, 5)
        n = [X.size for X in blocks.values()]
        _data(g, "blocks", keys)
        _data(g, "offsets", np.concatenate([[0], np.cumsum(n)]).astype(np.int64))
        _data(g, "values", _cplx(np.concatenate([X.ravel() for X in blocks.values()])))
    return reps, dev


def _read_array(f, path, dtype, shape, file_name):
    """The dataset at path as dtype, ValueError unless it is there with this shape
    (None for any length on that axis)."""
    if path not in f or not hasattr(f[path], "shape"):
        raise ValueError("{}: no dataset {}".format(file_name, path))
    try:
        x = np.asarray(f[path][()])
    except OSError as err:
        # a checksum (fletcher32) or the decompression fails: the file is damaged
        raise ValueError("{}: {} cannot be read ({}): the file is damaged".format(file_name, path, err)) from None
    if x.ndim != len(shape) or any(n is not None and m != n for m, n in zip(x.shape, shape)):
        raise ValueError("{}: {} has the shape {}, not {}".format(
            file_name, path, x.shape, tuple("*" if n is None else n for n in shape)))
    if np.issubdtype(np.dtype(dtype), np.integer):
        if x.dtype.kind not in "iu":
            raise ValueError("{}: {} is not of integers".format(file_name, path))
    elif x.dtype.kind not in "fiu":
        raise ValueError("{}: {} is not of real numbers".format(file_name, path))
    elif not np.all(np.isfinite(x)):
        raise ValueError("{}: {} has values that are not finite".format(file_name, path))
    return x.astype(dtype)


def _attr(f, name, file_name, kind, shape=(), required=True):
    """The root attribute name, ValueError unless it is a string (kind "str"), or
    integers (kind "int") or real numbers (kind "float") of this shape; None when
    it is not there and not required."""
    if name not in f.attrs:
        if required:
            raise ValueError("{}: no attribute {}".format(file_name, name))
        return None
    x = f.attrs[name]
    if kind == "str":
        if isinstance(x, bytes):
            x = x.decode("utf-8", errors="replace")
        if not isinstance(x, str):
            raise ValueError("{}: attribute {} is not a string".format(file_name, name))
        return x
    x = np.asarray(x)
    ok = x.dtype.kind in ("iu" if kind == "int" else "fiu")
    if not ok or x.shape != tuple(shape):
        raise ValueError("{}: attribute {} is {!r}, not {} of the shape {}".format(
            file_name, name, x.tolist() if x.dtype.kind != "O" else x, "integers" if kind == "int" else
            "real numbers", tuple(shape)))
    return x.astype(int if kind == "int" else float)


def _check_rvectors(irvec, ndegen, mp_grid):
    """ValueError unless the R vectors and their degeneracies cover the mesh once."""
    irvec, ndegen = np.asarray(irvec), np.asarray(ndegen)
    if irvec.ndim != 2 or irvec.shape[1] != 3 or ndegen.shape != (len(irvec),) or np.any(ndegen < 1) \
            or abs(np.sum(1 / ndegen) - np.prod(mp_grid)) > 1e-8 \
            or len({_key(R, mp_grid) for R in irvec}) != np.prod(mp_grid):
        raise ValueError("the R vectors and their degeneracies do not cover the mesh once")


def read(file_name):
    """prefix_hr_irr.h5, checked: a dict with num_wann, mp_grid, irvec, ndegen, symm
    (SiteSymmetry), blocks {(a, b, R): H_ab(R)} (0-based sites), ham (H(R) on the
    mesh, from SiteSymmetry.expand, which raises if the blocks miss a part of it or
    contradict each other), use_ws_distance (bool), program, created, and
    unit_cell_cart, wannier_centres, ws_search_size and ws_distance_tol when
    given (else None)."""
    h5py = _h5py()
    try:
        f = h5py.File(file_name, "r")
    except OSError as err:
        raise ValueError("{} is not an HDF5 file ({})".format(file_name, err)) from None
    with f:
        try:
            is_hr_irr = _attr(f, "format", file_name, "str", required=False) == FORMAT
        except ValueError:
            is_hr_irr = False
        if not is_hr_irr:
            raise ValueError("{} is not a {} file".format(file_name, FORMAT))
        version = int(_attr(f, "version", file_name, "int"))
        if version != VERSION:
            raise ValueError("{}: format version {}, this reader knows {}".format(file_name, version, VERSION))
        num_wann = int(_attr(f, "num_wann", file_name, "int"))
        mp_grid = _attr(f, "mp_grid", file_name, "int", (3,))
        if np.any(mp_grid < 1) or num_wann < 1:
            raise ValueError("{}: num_wann {}, mp_grid {}".format(file_name, num_wann, mp_grid))

        irvec = _read_array(f, "rvectors/R", int, (None, 3), file_name)
        ndegen = _read_array(f, "rvectors/ndegen", int, (len(irvec),), file_name)
        try:
            _check_rvectors(irvec, ndegen, mp_grid)
        except ValueError as err:
            raise ValueError("{}: {}".format(file_name, err)) from None

        centres = _read_array(f, "sites/centres", float, (None, 3), file_name)
        nsite = len(centres)
        offsets = _read_array(f, "sites/offsets", int, (nsite + 1,), file_name)
        orbitals = _read_array(f, "sites/orbitals", int, (num_wann,), file_name) - 1
        if offsets[0] != 0 or offsets[-1] != num_wann or np.any(np.diff(offsets) < 1):
            raise ValueError("{}: sites/offsets {}".format(file_name, offsets))
        orbitals = [orbitals[offsets[a]:offsets[a + 1]] for a in range(nsite)]

        s = _read_array(f, "symmetry/s", int, (None, 3, 3), file_name)
        nsym = len(s)
        if nsym == 0:
            raise ValueError("{}: no operations".format(file_name))
        ft = _read_array(f, "symmetry/ft", float, (nsym, 3), file_name)
        t_rev = _read_array(f, "symmetry/t_rev", int, (nsym,), file_name)
        image = _read_array(f, "symmetry/image", int, (nsym, nsite), file_name) - 1
        shift = _read_array(f, "symmetry/shift", int, (nsym, nsite, 3), file_name)
        D = _read_array(f, "symmetry/D", float, (nsym, num_wann, num_wann, 2), file_name)
        if np.any(image < 0) or np.any(image >= nsite):
            raise ValueError("{}: symmetry/image is not a site".format(file_name))
        symm = SiteSymmetry(s, ft, t_rev, D[..., 0] + 1j * D[..., 1], orbitals, centres, image, shift)
        try:
            symm.validate(mp_grid)
        except ValueError as err:
            raise ValueError("{}: {}".format(file_name, err)) from None

        keys = _read_array(f, "hamiltonian/blocks", int, (None, 5), file_name)
        offsets = _read_array(f, "hamiltonian/offsets", int, (len(keys) + 1,), file_name)
        values = _read_array(f, "hamiltonian/values", float, (None, 2), file_name)
        if offsets[0] != 0 or offsets[-1] != len(values):
            raise ValueError("{}: hamiltonian/offsets do not span hamiltonian/values".format(file_name))
        values = values[:, 0] + 1j * values[:, 1]
        ham_blocks = {}
        seen = set()
        for k, (a, b, *R) in enumerate(keys):
            a, b, R = int(a) - 1, int(b) - 1, tuple(int(x) for x in R)
            if not (0 <= a < nsite and 0 <= b < nsite):
                raise ValueError("{}: a block of the sites {} {}".format(file_name, a + 1, b + 1))
            if (a, b, _key(R, mp_grid)) in seen:
                raise ValueError("{}: the block {} {} {} is given twice".format(file_name, a + 1, b + 1, R))
            n = symm._size(a, b)
            if offsets[k + 1] - offsets[k] != n[0] * n[1]:
                raise ValueError("{}: the block {} {} {} has {} values, not {}".format(
                    file_name, a + 1, b + 1, R, offsets[k + 1] - offsets[k], n[0] * n[1]))
            seen.add((a, b, _key(R, mp_grid)))
            ham_blocks[(a, b, R)] = values[offsets[k]:offsets[k + 1]].reshape(n)
        try:
            ham, _ = symm.expand(ham_blocks, mp_grid)
        except ValueError as err:
            raise ValueError("{}: {}".format(file_name, err)) from None

        use_ws = _attr(f, "use_ws_distance", file_name, "int")
        if int(use_ws) not in (0, 1):
            raise ValueError("{}: use_ws_distance {}, not 0 or 1".format(file_name, use_ws))
        use_ws = bool(int(use_ws) == 1)
        size = _attr(f, "ws_search_size", file_name, "int", (3,), required=False)
        tol = _attr(f, "ws_distance_tol", file_name, "float", required=False)
        data = dict(num_wann=num_wann, mp_grid=mp_grid, irvec=irvec, ndegen=ndegen, symm=symm,
                    blocks=ham_blocks, ham=ham,
                    program=_attr(f, "program", file_name, "str", required=False),
                    created=_attr(f, "created", file_name, "str", required=False),
                    unit_cell_cart=_read_array(f, "unit_cell_cart", float, (3, 3), file_name)
                    if "unit_cell_cart" in f else None,
                    wannier_centres=_read_array(f, "wannier_centres", float, (None, 3), file_name)
                    if "wannier_centres" in f else None,
                    use_ws_distance=use_ws,
                    ws_search_size=size,
                    ws_distance_tol=None if tol is None else float(tol))
    try:
        _check_geometry(num_wann, data["unit_cell_cart"], data["wannier_centres"], use_ws,
                        data["ws_search_size"], data["ws_distance_tol"])
    except ValueError as err:
        raise ValueError("{}: {}".format(file_name, err)) from None
    return data


def _fmt(x):
    return "{:24.16e}".format(x)


def show(data, file_name, block=None, fp=None):
    """Print a file read by read(): the header, the sites, the operations and the
    blocks, as text; with block = (a, b, R1, R2, R3) (1-based sites), that block
    of H(R) only, from any block of its orbit."""
    out = []
    p = out.append
    if block is not None:
        a, b, R = block[0] - 1, block[1] - 1, tuple(block[2:5])
        symm = data["symm"]
        if not (0 <= a < symm.nsite and 0 <= b < symm.nsite):
            raise ValueError("there are {} sites".format(symm.nsite))
        X = data["ham"][_key(R, data["mp_grid"])][np.ix_(symm.orbitals[a], symm.orbitals[b])]
        p("# H_ij(R), R = {} {} {}, i on site {} (functions {}), j on site {} (functions {})".format(
            *R, a + 1, " ".join(str(j + 1) for j in symm.orbitals[a]),
            b + 1, " ".join(str(j + 1) for j in symm.orbitals[b])))
        for i, row in zip(symm.orbitals[a], X):
            for j, x in zip(symm.orbitals[b], row):
                p("{:5d} {:5d} {} {}".format(i + 1, j + 1, _fmt(x.real), _fmt(x.imag)))
    else:
        symm = data["symm"]
        p("file             {}".format(file_name))
        p("format           {} version {}".format(FORMAT, VERSION))
        for k in ("program", "created", "num_wann"):
            if data[k] is not None:
                p("{:<16s} {}".format(k, data[k]))
        p("mp_grid          {} {} {}".format(*data["mp_grid"]))
        p("use_ws_distance  {}".format("true" if data["use_ws_distance"] else "false"))
        if data["ws_search_size"] is not None:
            p("ws_search_size   {} {} {}".format(*data["ws_search_size"]))
        if data["ws_distance_tol"] is not None:
            p("ws_distance_tol  {!r}".format(data["ws_distance_tol"]))
        nval = sum(X.size for X in data["blocks"].values())
        p("rvectors         {}".format(len(data["irvec"])))
        p("blocks           {} ({} of the {} H_ij(R mod mp_grid))".format(
            len(data["blocks"]), nval, int(np.prod(data["mp_grid"])) * symm.num_wann**2))
        if data["unit_cell_cart"] is not None:
            p("\nunit_cell_cart (Angstrom)")
            for row in data["unit_cell_cart"]:
                p("  {} {} {}".format(*map(_fmt, row)))
        p("\nsites: centre (crystal), functions")
        for a, (x, orb) in enumerate(zip(symm.centres, symm.orbitals)):
            p("  {:3d}  {:9.5f} {:9.5f} {:9.5f}   {}".format(a + 1, *x, " ".join(str(j + 1) for j in orb)))
        p("\nsymmetry: {} operations (g t s f; for each site: image and T)".format(symm.nsym))
        for g in range(symm.nsym):
            p("  {:3d} {:d}  {}  {:9.5f} {:9.5f} {:9.5f}   {}".format(
                g + 1, symm.t_rev[g], " ".join("{:2d}".format(x) for x in symm.s[g].ravel()), *symm.ft[g],
                "  ".join("{}:{}({} {} {})".format(a + 1, symm.image[g, a] + 1, *symm.shift[g, a])
                          for a in range(symm.nsite))))
        p("\nhamiltonian: a b R1 R2 R3, then H_ij(R) for i in a, j in b (eV)")
        for (a, b, R), X in data["blocks"].items():
            p("  {:3d} {:3d} {:4d} {:4d} {:4d}".format(a + 1, b + 1, *R))
            for i, row in zip(symm.orbitals[a], X):
                for j, x in zip(symm.orbitals[b], row):
                    p("    {:5d} {:5d} {} {}".format(i + 1, j + 1, _fmt(x.real), _fmt(x.imag)))
    text = "\n".join(out) + "\n"
    (fp.write if fp is not None else print)(text if fp is not None else text[:-1])


def main(argv=None, for_cli=False):
    from symwannier.wannierize import write_hr_file
    progname = "symwannier expand-hr" if for_cli else "python hr_irr.py"
    parser = argparse.ArgumentParser(
        prog=progname,
        description="Write prefix_hr.dat from prefix_hr_irr.h5, the "
                    "irreducible blocks of H(R) that symwannier wannierize -S "
                    "--write-hr-irr writes.")
    parser.add_argument("file", help="prefix_hr_irr.h5")
    parser.add_argument("-o", "--output", help="the hr.dat to write (default: prefix_hr.dat "
                        "next to the input; an existing file is not overwritten)")
    parser.add_argument("-H", "--high-precision", action="store_true",
                        help="the values with 15 decimals, as wannierize -H")
    args = parser.parse_args(argv)
    output = args.output
    if output is None:
        if not args.file.endswith("_hr_irr.h5"):
            parser.error("give the output file with -o")
        output = args.file[:-len("_hr_irr.h5")] + "_hr.dat"
        if os.path.exists(output):
            parser.error("{} exists; give the output file with -o".format(output))
    data = read(args.file)
    ham = data["ham"]
    irvec = data["irvec"]
    ham_r = np.stack([ham[_key(R, data["mp_grid"])] for R in irvec], axis=-1)
    header = " written {}\n".format(datetime.datetime.now().strftime('on %d%b%Y at %H:%M:%S'))
    with open(output, "w") as fp:
        write_hr_file(fp, header, ham_r, irvec, data["ndegen"], args.high_precision)
    print("{}: {} blocks -> {} ({} R vectors)".format(args.file, len(data["blocks"]), output, len(irvec)))


def main_show(argv=None, for_cli=False):
    progname = "symwannier show-hr" if for_cli else "python -m symwannier.hr_irr show"
    parser = argparse.ArgumentParser(
        prog=progname,
        description="Check prefix_hr_irr.h5 and print a summary as text: "
                    "the header, the sites, the symmetry operations (without D) and the "
                    "stored blocks (not the R vectors of hr.dat), or with --block one "
                    "block of H(R).")
    parser.add_argument("file", help="prefix_hr_irr.h5")
    parser.add_argument("--block", nargs=5, type=int, metavar=("A", "B", "R1", "R2", "R3"),
                        help="print H_ab(R) for the sites a, b (1-based) and the lattice vector R, "
                             "rebuilt from the stored blocks")
    args = parser.parse_args(argv)
    data = read(args.file)
    try:
        show(data, args.file, block=args.block)
    except ValueError as err:
        parser.error(str(err))


if __name__ == "__main__":
    import sys
    if sys.argv[1:2] == ["show"]:
        main_show(sys.argv[2:])
    else:
        main()
