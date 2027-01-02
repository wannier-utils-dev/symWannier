"""symwannier nnkp: prefix.nnkp from prefix.win, compared with wannier90.x -pp."""
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

from symwannier import cli
from symwannier.make_nnkp import NnkpError, make_nnkp, main
from symwannier.nnkp import Nnkp

INPUTS = Path(__file__).parent / "inputs"
FCC = """begin unit_cell_cart
bohr
-5.367 0.000 5.367
 0.000 5.367 5.367
-5.367 5.367 0.000
end unit_cell_cart
mp_grid : 2 2 2
begin atoms_frac
Ga 0.0 0.0 0.0
As 0.25 0.25 0.25
end atoms_frac
"""


def _body(path):
    """The file without its first line, the date."""
    return Path(path).read_text().split("\n", 1)[1]


def _same_as_wannier90(path, ref):
    """The words of each line are those of wannier90's; a number of wannier90's with N
    decimals is that of the file rounded to N decimals."""
    lines, ref_lines = [[x.split() for x in _body(f).split("\n") if x.strip()] for f in (path, ref)]
    assert [len(x) for x in lines] == [len(x) for x in ref_lines]
    for w, r in zip(sum(lines, []), sum(ref_lines, [])):
        if re.fullmatch(r"-?\d+\.\d+", r):
            assert abs(float(w) - float(r)) <= 0.5 * 10.0**-len(r.split(".")[1]) + 1e-12, (w, r)
        else:
            assert w == r


@pytest.mark.parametrize("name", ["proj", "spinor", "triclinic", "shell_list"])
def test_nnkp_is_the_same_as_wannier90(tmp_path, name):
    """inputs/nnkp/NAME.nnkp were written by wannier90.x 4.0.1 -pp (develop writes
    the same); only the date line and the number of decimals differ."""
    shutil.copy(INPUTS / "nnkp" / f"{name}.win", tmp_path)
    make_nnkp(str(tmp_path / name))
    _same_as_wannier90(tmp_path / f"{name}.nnkp", INPUTS / "nnkp" / f"{name}.nnkp")
    first = (tmp_path / f"{name}.nnkp").read_text().split("\n", 1)[0]
    assert re.fullmatch(r"# File written on [ \d]\d[A-Z][a-z]{2}\d{4} at \d\d:\d\d:\d\d ", first)


@pytest.mark.parametrize("name", ["diamond", "GaAs", "graphene", "H", "Sb", "Sn",
                                  "Fe_atom_proj", "Ni_atom_proj"])
def test_nnkp_of_the_test_inputs(tmp_path, name):
    """The nnkp files of the test inputs were written by wannier90.x 3.1, whose
    format differs in blanks and in the sign of zeros; the numbers are the same to its
    decimals. graphene.nnkp was written by symwannier nnkp; wannier90.x's is in inputs/nnkp."""
    shutil.copy(INPUTS / f"{name}.win", tmp_path)
    make_nnkp(str(tmp_path / name))
    file_ref = INPUTS / ("nnkp/graphene.nnkp" if name == "graphene" else f"{name}.nnkp")
    _same_as_wannier90(tmp_path / f"{name}.nnkp", file_ref)
    if name == "graphene":
        assert _body(tmp_path / "graphene.nnkp") == _body(INPUTS / "graphene.nnkp")
    nnkp = Nnkp(file_nnkp=str(tmp_path / f"{name}.nnkp"))
    ref = Nnkp(file_nnkp=str(file_ref))
    assert np.array_equal(nnkp.nnkpts, ref.nnkpts)


def _write(tmp_path, text, name="x"):
    (tmp_path / f"{name}.win").write_text(text)
    return str(tmp_path / name)


@pytest.mark.parametrize("text, message", [
    ("num_wann = 4\nbegin projections\nrandom\nend projections\n", "random"),
    ("num_wann = 8\nbegin projections\nrandom\nGa: sp3\nend projections\n", "random"),
    ("num_wann = 5\nbegin projections\nGa: sp3\nend projections\n", "too few"),
    ("num_wann = 1\nbegin projections\nGe: s\nend projections\n", "not recognised"),
    ("num_wann = 1\nbegin projections\nGa: g\nend projections\n", "l state"),
    ("num_wann = 1\nbegin projections\nGa: l=2,mr=6\nend projections\n", "out of range"),
    ("num_wann = 1\nbegin projections\nGa: s(u)\nend projections\n", "spinors"),
    ("num_wann = 3\nbegin projections\nGa: p: z=1,1,0: x=1,0,0\nend projections\n", "not orthogonal"),
    ("num_wann = 1\ngamma_only = .true.\n", "gamma_only"),
    ("num_wann = 1\nhigher_order_n = 2\n", "higher_order_n"),
    ("num_wann = 1\nkmesh_shell_from_file = .true.\n", "kmesh_shell_from_file"),
    ("num_wann = 1\nexclude_bands = 1-3, 2\n", "duplicate"),
    ("num_wann = 1\nexclude_bands = 0\n", "positive"),
    ("num_wann = 1\nshell_list = 0\n", "positive"),
    ("num_wann = 1\nshell_list = 1\nnum_shells = 2\n", "num_shells"),
    ("num_wann = 0\n", "num_wann"),
    ("", "num_wann"),
    ("num_wann = 4\nnum_bands = 2\n", "num_bands"),
    ("num_wann = 1\nsearch_supcell_size = 0\n", "search_supcell_size"),
    ("num_wann = 1\nauto_projections = .true.\nbegin projections\nGa: s\nend projections\n", "both"),
])
def test_nnkp_refuses(tmp_path, text, message):
    with pytest.raises(NnkpError, match=message):
        make_nnkp(_write(tmp_path, FCC + text))


def test_nnkp_of_a_circular_orbital_with_a_tilted_z_axis(tmp_path):
    """wannier90.x writes a random x-axis for pz, dz2, fz3 and s when x is not
    orthogonal to z; here it is a fixed one, orthogonal to z."""
    prefix = _write(tmp_path, FCC + "num_wann = 2\nbegin projections\n"
                    "As: pz: z=1,1,1\nGa: dz2: z=0,1,1\nend projections\n")
    make_nnkp(prefix)
    make_nnkp(prefix, prefix + "_2.nnkp")
    assert _body(prefix + ".nnkp") == _body(prefix + "_2.nnkp")
    lines = (tmp_path / "x.nnkp").read_text().split("begin projections\n")[1].split("\n")
    for axes in (lines[2], lines[4]):
        v = np.array(axes.split()[:6], dtype=float)
        z, x = v[:3], v[3:]
        assert abs(np.dot(z, x)) < 1e-6
        assert abs(np.linalg.norm(x) - 1) < 1e-6


def test_nnkp_refuses_a_zero_mesh(tmp_path):
    with pytest.raises(NnkpError, match="mp_grid"):
        make_nnkp(_write(tmp_path, FCC.replace("mp_grid : 2 2 2", "mp_grid : 2 0 2") + "num_wann = 1\n"))


def test_units_line_of_atoms_cart_with_more_words(tmp_path):
    """wannier90 takes a first line of atoms_cart that is not a label and three
    numbers as the units."""
    text = FCC.replace(
        "begin atoms_frac\nGa 0.0 0.0 0.0\nAs 0.25 0.25 0.25\nend atoms_frac",
        "begin atoms_cart\nbohr units\nGa 0.0 0.0 0.0\nAs -2.6835 2.6835 2.6835\nend atoms_cart")
    make_nnkp(_write(tmp_path, text + "num_wann = 1\nbegin projections\nAs: s\nend projections\n"))
    make_nnkp(_write(tmp_path, FCC + "num_wann = 1\nbegin projections\nAs: s\nend projections\n", "y"))
    assert _body(tmp_path / "x.nnkp") == _body(tmp_path / "y.nnkp")


def test_exclude_bands_with_blanks_in_ranges(tmp_path):
    make_nnkp(_write(tmp_path, FCC + "num_wann = 1\nexclude_bands = 4 - 6, 1\n"))
    block = (tmp_path / "x.nnkp").read_text().split("begin exclude_bands\n")[1].split()
    assert block[:5] == ["4", "4", "5", "6", "1"]


def test_symwannier_nnkp_command(tmp_path, monkeypatch, capsys):
    shutil.copy(INPUTS / "nnkp" / "triclinic.win", tmp_path)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", ["symwannier", "nnkp", "-o", "out.nnkp", "triclinic"])
    cli.main()
    _same_as_wannier90(tmp_path / "out.nnkp", INPUTS / "nnkp" / "triclinic.nnkp")
    assert not (tmp_path / "triclinic.nnkp").exists()


def test_symwannier_nnkp_stops_with_a_message(tmp_path, monkeypatch, caplog):
    monkeypatch.chdir(tmp_path)
    _write(tmp_path, FCC + "num_wann = 1\ngamma_only = .true.\n")
    with pytest.raises(SystemExit) as e:
        main(["x"])
    assert e.value.code == 1
    assert "gamma_only" in caplog.text
    assert not (tmp_path / "x.nnkp").exists()


@pytest.mark.parametrize("mp_grid, shuffle", [((3, 4, 2), False), ((3, 4, 2), True), ((4, 4, 4), True)])
def test_mesh_neighbours_are_those_of_the_search(mp_grid, shuffle):
    """On a regular mesh the neighbours are taken as k + b without the search
    of kmesh_get; the lists must be the same as the search gives."""
    from symwannier.make_nnkp import nnkpts
    lattice = np.array([[3.1, 0.2, 0.1], [0.4, 2.9, -0.3], [0.2, -0.5, 4.2]])
    kpts = np.array([[i / mp_grid[0], j / mp_grid[1], k / mp_grid[2]] for i in range(mp_grid[0])
                     for j in range(mp_grid[1]) for k in range(mp_grid[2])])
    if shuffle:
        kpts = np.random.default_rng(1).permutation(kpts)
        kpts[kpts > 0.5] -= 1
    fast = nnkpts(lattice, kpts, mp_grid=mp_grid)
    search = nnkpts(lattice, kpts)
    assert np.array_equal(fast[0], search[0])
    assert np.array_equal(fast[1], search[1])


def test_mesh_neighbours_off_the_mesh():
    """k-points off the mesh by more than a fraction of kmesh_tol are searched,
    as kmesh_get does: a small shift still gives the mesh's lists, a large one
    leaves a k-point with too few neighbours."""
    from symwannier.make_nnkp import nnkpts, _mesh_neighbours, recip_lattice, _supercell
    lattice = np.eye(3) * 3.0
    kpts = np.array([[i / 2, j / 2, k / 2] for i in range(2) for j in range(2) for k in range(2)])
    ref = nnkpts(lattice, kpts, mp_grid=(2, 2, 2))
    small, big = kpts.copy(), kpts.copy()
    small[3, 0] += 1e-8
    big[3, 0] += 2e-6
    recip = recip_lattice(lattice)
    assert _mesh_neighbours(big, (2, 2, 2), _supercell(recip, 5), [], recip, 1e-6) is None
    out = nnkpts(lattice, small, mp_grid=(2, 2, 2))
    assert np.array_equal(out[0], ref[0]) and np.array_equal(out[1], ref[1])
    with pytest.raises(NnkpError, match="regular mesh"):
        nnkpts(lattice, big, mp_grid=(2, 2, 2))


def test_shells_keep_every_distance_at_the_limit():
    """The longest distance may round below a computed one; every point must
    still be counted (here the eighth shell has four points)."""
    from symwannier.make_nnkp import _shells, _distances, _frac_to_cart, _supercell, recip_lattice
    lattice = np.diag([1.25] * 3)
    lattice[0, 1] = 0.21370362926258352
    kpt = np.array([[1.6233573202449318, 5.5938759003405805, 3.627155257968999]])
    recip = recip_lattice(lattice)
    kc = _frac_to_cart(kpt, recip)
    gvec = _frac_to_cart(_supercell(recip, 1).astype(float), recip)
    dnn, multi = _shells(kc, gvec, 8, 1e-6)
    d = _distances(kc[0], kc, gvec).ravel()
    assert multi[7] == np.sum(abs(d - dnn[7]) < 1e-6) == 4


def test_mesh_neighbours_next_to_another_shell():
    """A point of another shell just outside the window of kmesh_get at k-point 1
    can enter it at a k-point off the mesh; then the search decides."""
    from symwannier.make_nnkp import nnkpts
    lattice = np.diag([3, 3.000003, 3.000003])
    kpts = np.array([[i / 2, j / 2, k / 2] for i in range(2) for j in range(2) for k in range(2)])
    kpts[1, 0] += 5e-8
    fast = nnkpts(lattice, kpts, search_supcell_size=1, mp_grid=(2, 2, 2))
    search = nnkpts(lattice, kpts, search_supcell_size=1)
    assert np.array_equal(fast[0], search[0]) and np.array_equal(fast[1], search[1])


@pytest.mark.parametrize("spin", ["", "spinors = .true.\n"])
@pytest.mark.parametrize("text", [
    "", "num_wann = 8\nbegin projections\nrandom\nend projections\n",
    "num_wann = 8\nauto_projections = .true.\n", "num_wann = 8\nselect_projections = 1-8\n"])
def test_no_projections(tmp_path, monkeypatch, text, spin):
    """--no-projections: an empty block, all else as with the projections; num_wann not needed."""
    monkeypatch.chdir(tmp_path)
    _write(tmp_path, FCC + spin + "exclude_bands = 1-5\n" + text)
    main(["--no-projections", "x"])
    _write(tmp_path, FCC + spin + "exclude_bands = 1-5\nnum_wann = 8\nbegin projections\nGa: sp3\nAs: sp3\n"
           "end projections\n", "ref")
    make_nnkp("ref")
    block = re.compile(r"(begin (?:spinor_)?projections\n).*?(end (?:spinor_)?projections)", re.S)
    assert _body("x.nnkp") == block.sub(r"\1     0\n\2", _body("ref.nnkp"))
    assert Nnkp("x.nnkp").num_wann == 0


@pytest.mark.parametrize("spin", ["", "spinors = .true.\n"])
def test_centers_keep_the_symmetry(tmp_path, spin):
    """Centers at 1/3 and axes along [111] have 12 decimals, and the reader groups the
    functions by center and l, also if the centers differ only in the last coordinate."""
    prefix = _write(tmp_path, """num_wann = 12
mp_grid : 3 3 2
begin unit_cell_cart
3.083 0.0 0.0
-1.5415 2.669956320 0.0
0.0 0.0 3.521
end unit_cell_cart
begin atoms_frac
B 0.333333333333333 0.666666666666667 0.5
B 0.666666666666667 0.333333333333333 0.5
C 0.333333333333333 0.666666666666667 0.25
end atoms_frac
begin projections
B: s;p
C: pz: z=1,1,1: x=1,-1,0
C: s
B: pz
end projections
""".replace("= 12", "= 24" if spin else "= 12") + spin)
    make_nnkp(prefix)
    nnkp = Nnkp(prefix + ".nnkp")
    n = 2 if spin else 1
    third = np.array([[1, 2, 1.5], [2, 1, 1.5], [1, 2, 0.75]]) / 3
    assert np.allclose(nnkp.atom_pos_r, third, rtol=0, atol=1e-12)
    assert np.allclose(nnkp.nw2r, third[nnkp.nw2n], rtol=0, atol=1e-12)
    assert list(nnkp.nw2n) == [i for i in [0]*4 + [1]*4 + [2]*2 + [0, 1] for _ in range(n)]
    functions = [[nnkp.atom_orb[i] for i in orbs] for orbs in nnkp.atom_pos]
    assert [[len(x) for x in orbs] for orbs in functions] == [[n, 4*n], [n, 4*n], [n, n]]
    assert sorted(j for orbs in functions for x in orbs for j in x) == list(range(12 * n))
    axes = Path(prefix + ".nnkp").read_text().split("projections\n")[1].split("\n")[1:]
    z, x = np.array(axes[8 * n * (3 if spin else 2) + 1].split()[:6], dtype=float).reshape(2, 3)
    assert np.allclose(z, 1 / np.sqrt(3), rtol=0, atol=1e-12)
    assert abs(z @ x) < 1e-11
