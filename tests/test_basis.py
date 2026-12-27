"""--basis: a change of basis within whole shells of the projections (basis.py).

The Ce_soc inputs are fcc Ce with spin-orbit coupling (QE 7.4.1, fully relativistic
ultrasoft pseudopotential, 4x4x4 mesh, 40 bands), all from one nscf run, written by
the pw2wannier90.x of a modified QE 7.4.1 that knows the |j, m_j> projections
(l = -99 .. -87, jylm_wannier) and the sort_ud ordering of a modified wannier90:

    Ce_soc.iamn                 "Ce: f; Ce: d" (ordinary spinor projections)
    Ce_soc_j.iamn               "Ce:l=-98; Ce:l=-99; Ce:l=-96; Ce:l=-97"
    Ce_soc_jcubic_sortud.iamn   "Ce:l=-88; Ce:l=-89; Ce:l=-96; Ce:l=-87", sort_ud
    Ce_soc_drot.iamn            "Ce: f; Ce: d:z=1,1,1:x=1,-1,0" (stock wannier90 -pp)
    Ce_soc_rotmat.txt.gz        the rotation matrices of the four .isym files

Every one of them must come out of Ce_soc.iamn and its rotation matrices by --basis.
"""

import gzip
import logging
import os
import shutil
from types import SimpleNamespace

import numpy as np
import pytest
import scipy.linalg

from symwannier import basis as B
from symwannier.amn import Amn
from symwannier.nnkp import Nnkp
from symwannier.sym import Sym
from symwannier.wannierize import Wannierize
from symwannier.win import Win

INPUTS = os.path.join(os.path.dirname(__file__), "inputs")


def _angular_momentum(l):
    """Lx, Ly, Lz on the real harmonics of wannier90."""
    vecs, ms = [], []
    for m in range(-l, l + 1):
        vecs.append(B._ylm(l, m) if m >= 0 else (-1) ** m * np.conj(B._ylm(l, -m)))
        ms.append(m)
    v = np.array(vecs).T
    vi = np.linalg.inv(v)
    lp = np.zeros((2 * l + 1, 2 * l + 1))
    for i, m in enumerate(ms[:-1]):
        lp[i + 1, i] = np.sqrt(l * (l + 1) - m * (m + 1))
    lp, lm = v @ lp @ vi, v @ lp.T @ vi
    return (lp + lm) / 2, (lp - lm) / 2j, v @ np.diag(ms) @ vi


def _total_j(l):
    """Jx, Jy, Jz on (spin, mr), the layout of shell_states."""
    s = [np.array([[0, 1], [1, 0]]) / 2, np.array([[0, -1j], [1j, 0]]) / 2, np.diag([0.5, -0.5])]
    return [np.kron(np.eye(2), lc) + np.kron(sc, np.eye(2 * l + 1))
            for lc, sc in zip(_angular_momentum(l), s)]


@pytest.mark.parametrize("kind", ["j", "j-cubic"])
@pytest.mark.parametrize("l", [0, 1, 2, 3])
def test_j_states_are_orthonormal_with_the_j_of_their_labels(kind, l):
    states = B.shell_states(kind, l)
    c = np.array([s.reshape(-1) for s, _, _ in states]).T
    assert c.shape == (2 * (2 * l + 1),) * 2
    assert np.allclose(np.conj(c.T) @ c, np.eye(c.shape[0]), atol=1e-14)
    jx, jy, jz = (np.conj(c.T) @ m @ c for m in _total_j(l))
    j2 = jx @ jx + jy @ jy + jz @ jz
    assert np.allclose(j2, np.diag(np.diag(j2)), atol=1e-13)
    for k, (_, spin, label) in enumerate(states):
        j = float(eval(label.split()[0][2:]))
        assert np.isclose(j2[k, k].real, j * (j + 1))
        if "m_j=" in label:
            assert np.isclose(jz[k, k].real, float(eval(label.split("m_j=")[1])))
            assert spin == (1 if "m_j=+" in label else -1)


@pytest.mark.parametrize("l", [0, 1, 2, 3])
def test_cubic_states_carry_their_double_group_representation(l):
    """Each Gamma block is closed under the cubic rotations, with the character of
    C4z that names it: Gamma6 sqrt2, Gamma7 -sqrt2, Gamma8 0."""
    states = B.shell_states("j-cubic", l)
    c = np.array([s.reshape(-1) for s, _, _ in states]).T
    jvec = _total_j(l)

    def rot(n, angle):
        n = np.asarray(n, float) / np.linalg.norm(n)
        return np.conj(c.T) @ scipy.linalg.expm(-1j * angle * sum(a * m for a, m in zip(n, jvec))) @ c

    ops = [rot([0, 0, 1], np.pi / 2), rot([1, 1, 1], 2 * np.pi / 3), rot([1, 1, 0], np.pi)]
    blocks = {}
    for k, (_, _, label) in enumerate(states):
        blocks.setdefault(" ".join(label.split()[:2]), []).append(k)
    chi = {"Gamma6": np.sqrt(2), "Gamma7": -np.sqrt(2), "Gamma8": 0.0}
    for name, idx in blocks.items():
        other = [k for k in range(len(states)) if k not in idx]
        for r in ops:
            assert np.abs(r[np.ix_(other, idx)]).max(initial=0) < 1e-12
        assert np.isclose(np.trace(ops[0][np.ix_(idx, idx)]).real, chi[name.split()[1]], atol=1e-12)


def _shell(l, spinors, zaxis=(0, 0, 1), xaxis=(1, 0, 0)):
    """The nnkp records of one whole shell at the origin, as wannier90 orders them."""
    recs = []
    for mr in range(1, 2 * l + 2):
        for spin in ((1, -1) if spinors else (None,)):
            recs.append({"center": np.zeros(3), "l": l, "mr": mr, "r": 1, "zaxis": np.array(zaxis, float),
                         "xaxis": np.array(xaxis, float), "zona": 1.0, "spin": spin,
                         "qaxis": None if spin is None else np.array([0.0, 0.0, 1.0])})
    return SimpleNamespace(proj=recs, spinors=spinors, a=np.eye(3))


def _basis(tmp_path, text, nnkp):
    path = tmp_path / "x.basis"
    path.write_text(text)
    return B.read_basis(str(path), nnkp)


def test_axes_turn_the_orbitals(tmp_path):
    """Local x along (1,1,0): x'^2 - y'^2 = 2xy, so the new dx2-y2 is the old dxy."""
    c = _basis(tmp_path, "f=0,0,0 : d : z=0,0,1 : x=1,1,0\n", _shell(2, False)).matrix
    assert np.allclose(np.conj(c.T) @ c, np.eye(5), atol=1e-12)
    assert np.allclose(c[:, 3], [0, 0, 0, 0, 1], atol=1e-12)     # dx2-y2 -> dxy
    assert np.allclose(c[:, 0], [1, 0, 0, 0, 0], atol=1e-12)     # dz2 stays
    # unchanged axes: the identity
    c = _basis(tmp_path, "f=0,0,0 : f : z=0,0,1 : x=1,0,0\n", _shell(3, True)).matrix
    assert np.allclose(c, np.eye(14), atol=1e-12)


def test_j_in_local_axes_is_quantized_along_the_local_z(tmp_path):
    """With axes, the j states are built in the local axes, spin included: m_j is
    then the eigenvalue of J along the local z."""
    z = np.array([1.0, 1.0, 1.0]) / np.sqrt(3)
    b = _basis(tmp_path, "f=0,0,0 : d : z=1,1,1 : x=1,-1,0 : j\n", _shell(2, True))
    jvec = _total_j(2)
    # the nnkp order is (mr, spin) interleaved; shell_states uses (spin, mr)
    perm = [s * 5 + (mr - 1) for mr in range(1, 6) for s in (0, 1)]
    jn = sum(a * m for a, m in zip(z, jvec))[np.ix_(perm, perm)]
    jn = np.conj(b.matrix.T) @ jn @ b.matrix
    for k, label in enumerate(b.labels):
        assert np.isclose(jn[k, k].real, float(eval(label.split("m_j=")[1])), atol=1e-10)


def test_the_file_is_checked(tmp_path):
    shell = _shell(2, True)
    for text, message in [("f=0,0,0 : d : j-cubic : j\n", "more than one"),
                          ("f=0,0,0 : d : rotate\n", "unknown transform"),
                          ("f=0,0,0 : d\n", "site : shell : transform"),
                          ("f=0,0,0 : f : j\n", "no f projection"),
                          ("f=0.5,0,0 : d : j\n", "no d projection"),
                          ("f=0,0,0 : d : z=1,0,0 : x=1,1,0\n", "not orthogonal"),
                          ("f=0,0,0 : d : j\nf=0,0,0 : d : j-cubic\n", "more than once"),
                          ("Ce : d : j\n", "needs prefix.win")]:
        with pytest.raises(ValueError, match=message):
            _basis(tmp_path, text, shell)
    with pytest.raises(ValueError, match="needs spinors"):
        _basis(tmp_path, "f=0,0,0 : d : j\n", _shell(2, False))
    half = _shell(2, True)
    half.proj = half.proj[:-1]
    with pytest.raises(ValueError, match="not one whole shell"):
        _basis(tmp_path, "f=0,0,0 : d : j\n", half)
    # a matrix that is not unitary, also only just (allclose's relative tolerance
    # would let 1 + 5e-6 pass)
    for value in ("2.0", "1.000005", "nan"):
        (tmp_path / "m.dat").write_text("1 1 {} 0.0\n".format(value))
        with pytest.raises(ValueError, match="not unitary"):
            _basis(tmp_path, "f=0,0,0 : s : matrix=m.dat\n", _shell(0, False))
    # matrix= has no up or down to sort by
    (tmp_path / "m.dat").write_text("1 1 1.0 0.0\n2 2 1.0 0.0\n")
    with pytest.raises(ValueError, match="legacy-sort-ud needs up or down"):
        _basis(tmp_path, "f=0,0,0 : s : matrix=m.dat\nlegacy-sort-ud\n", _shell(0, True))
    # atom_proj: no projections in prefix.nnkp
    with pytest.raises(ValueError, match="no projections"):
        _basis(tmp_path, "f=0,0,0 : d : j\n", Nnkp(os.path.join(INPUTS, "Fe_atom_proj.nnkp")))


def test_shell_split_over_columns_and_sites(tmp_path):
    """The columns of a shell need not be contiguous: here the p shell at the origin
    is interleaved with an s projection at another site, whose column must stay as it
    is, and every new function keeps the centre of its shell."""
    p = _shell(1, False).proj
    s = dict(_shell(0, False).proj[0], center=np.array([0.5, 0.5, 0.5]))
    nnkp = SimpleNamespace(proj=[p[0], s, p[1], p[2]], spinors=False, a=np.eye(3))
    b = _basis(tmp_path, "f=0,0,0 : p : z=0,0,1 : x=1,1,0\n", nnkp)
    cols = [0, 2, 3]
    assert np.allclose(b.matrix[:, 1], [0, 1, 0, 0]) and np.allclose(b.matrix[1, :], [0, 1, 0, 0])
    assert np.allclose(np.conj(b.matrix.T) @ b.matrix, np.eye(4), atol=1e-12)
    c = b.matrix[np.ix_(cols, cols)]
    # px, py turned by 45 degrees, pz kept
    assert np.allclose(np.abs(c), [[1, 0, 0], [0, 1 / np.sqrt(2), 1 / np.sqrt(2)],
                                   [0, 1 / np.sqrt(2), 1 / np.sqrt(2)]], atol=1e-12)
    centers = np.array([r["center"] for r in nnkp.proj])
    assert np.allclose(b.apply_centers(centers), centers)
    # each old function is built from its own axes: a shell given in other axes
    # turned back to the default ones is the identity in disguise
    turned = _shell(1, False, zaxis=(0, 0, 1), xaxis=(0, 1, 0))
    b = _basis(tmp_path, "f=0,0,0 : p : z=0,0,1 : x=0,1,0\n", turned)
    assert np.allclose(b.matrix, np.eye(3), atol=1e-12)
    # axes that differ within a shell, even slightly, are refused
    turned.proj[1]["xaxis"] = turned.proj[1]["xaxis"] + [3e-6, 0, 0]
    with pytest.raises(ValueError, match="differ in r, zona or axes"):
        _basis(tmp_path, "f=0,0,0 : p : z=0,0,1 : x=0,1,0\n", turned)


def test_matrix_file_gives_that_matrix(tmp_path):
    c = B.shell_states("j", 1)
    c = np.array([s.reshape(-1) for s, _, _ in c]).T                 # rows (spin, mr)
    perm = [s * 3 + (mr - 1) for mr in range(1, 4) for s in (0, 1)]   # rows as in nnkp
    c = c[perm]
    lines = ["{} {} {:.17e} {:.17e}".format(i + 1, j + 1, c[i, j].real, c[i, j].imag)
             for i in range(6) for j in range(6) if c[i, j] != 0]
    (tmp_path / "c.dat").write_text("\n".join(lines) + "\n")
    b = _basis(tmp_path, "f=0,0,0 : p : matrix=c.dat\n", _shell(1, True))
    assert np.allclose(b.matrix, c, atol=1e-15)
    assert np.allclose(b.matrix, _basis(tmp_path, "f=0,0,0 : p : j\n", _shell(1, True)).matrix, atol=1e-12)


def _ce_rotmat():
    with gzip.open(os.path.join(INPUTS, "Ce_soc_rotmat.txt.gz"), "rt") as fp:
        lines = [line for line in fp if not line.startswith("#")]
    t_rev = np.array([int(x) for x in lines[0].split()])
    out = {}
    for line in lines[1:]:
        w = line.split()
        m = out.setdefault(w[0], np.zeros((len(t_rev), 24, 24), dtype=complex))
        m[int(w[1]) - 1, int(w[2]) - 1, int(w[3]) - 1] = float(w[4]) + 1j * float(w[5])
    return t_rev, out


@pytest.mark.parametrize("name, text", [
    ("j", "Ce : f : j\nCe : d : j\n"),
    ("jcubic_sortud", "Ce : f : j-cubic\nCe : d : j-cubic\nlegacy-sort-ud\n"),
    ("drot", "Ce : d : z=1,1,1 : x=1,-1,0\n"),
])
def test_ce_agrees_with_the_modified_pw2wannier90(tmp_path, name, text):
    """Amn and the rotation matrices of the j / cubic / rotated projections, which the
    modified pw2wannier90.x (and for drot stock wannier90 axes) computed, from those
    of the ordinary projections."""
    log = logging.getLogger("test_basis")
    nnkp = Nnkp(os.path.join(INPUTS, "Ce_soc.nnkp"), log=log)
    for ext in ("win", "nnkp"):
        shutil.copy(os.path.join(INPUTS, "Ce_soc." + ext), tmp_path)
    (tmp_path / "ce.basis").write_text(text)
    b = B.read_basis(str(tmp_path / "ce.basis"), nnkp, Win(str(tmp_path / "Ce_soc"), log=log), log=log)
    amn = Amn(os.path.join(INPUTS, "Ce_soc.iamn"), nnkp, log=log, basis=b).amn
    ref = Amn(os.path.join(INPUTS, "Ce_soc_{}.iamn".format(name)), nnkp, log=log).amn
    assert np.abs(amn - ref).max() < 1e-10 * np.abs(ref).max()
    t_rev, rotmat = _ce_rotmat()
    assert np.sum(t_rev) > 0           # the time-reversal rule C^dagger D C^* is tested
    ref_name = {"j": "l1", "jcubic_sortud": "l2", "drot": "rot"}[name]
    assert np.abs(b.apply_rotmat(rotmat["std"], t_rev) - rotmat[ref_name]).max() < 1e-12


def _copy_sn(dest):
    for ext in ("win", "nnkp", "isym", "ieig", "iamn", "immn"):
        shutil.copy(os.path.join(INPUTS, "Sn." + ext), dest)


def _hr(path):
    lines = open(path).read().split("\n")
    nw, nr = int(lines[1]), int(lines[2])
    start = 3 + (nr + 14) // 15
    d = np.array([line.split() for line in lines[start:start + nr * nw * nw]], dtype=float)
    return (d[:, 5] + 1j * d[:, 6]).reshape(nr, nw, nw).transpose(0, 2, 1)


@pytest.mark.parametrize("lsite_sym", [False, True])
def test_sn_hamiltonian_is_the_ordinary_one_in_the_new_basis(tmp_path, lsite_sym):
    """num_iter = 0: H'(R) = C^dagger H(R) C, with -s and with -S (whose operations
    include time reversal), also reordered by legacy-sort-ud; Omega_I is unchanged."""
    _copy_sn(tmp_path)
    (tmp_path / "j.basis").write_text("Sn : p : j-cubic\nSn : s : j\nlegacy-sort-ud\n")
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        runs = {}
        for tag, basis in (("std", None), ("j", "j.basis")):
            w = Wannierize("Sn", lsym=True, lsite_sym=lsite_sym, prec=True, output_dir=tag, basis=basis)
            w.run()
            runs[tag] = w
        c = runs["j"].amn.basis.matrix
    finally:
        os.chdir(cwd)
    h_std, h_j = _hr(tmp_path / "std" / "Sn_hr.dat"), _hr(tmp_path / "j" / "Sn_hr.dat")
    assert np.abs(np.einsum("ma,rmn,nb->rab", np.conj(c), h_std, c) - h_j).max() < 1e-12
    assert np.isclose(runs["j"].omega_parts[0], runs["std"].omega_parts[0], rtol=1e-12)
    assert runs["j"].amn.basis.spins == [1] * 4 + [-1] * 4
    import json
    with open(tmp_path / "j" / "Sn.json") as fp:
        record = json.load(fp)["parameters"]["basis"]
    assert record["file"] == "j.basis" and record["projections"] == runs["j"].amn.basis.labels


def test_expand_refuses_legacy_sort_ud(tmp_path):
    from symwannier import expand_wannier_inputs
    _copy_sn(tmp_path)
    (tmp_path / "j.basis").write_text("Sn : p : j\nlegacy-sort-ud\n")
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        with pytest.raises(ValueError, match="does not take it"):
            expand_wannier_inputs.main(["--basis", "j.basis", "Sn"])
    finally:
        os.chdir(cwd)


def test_time_reversal_needs_the_conjugate(tmp_path, caplog):
    """With D' = C^dagger D C^* for the operations with time reversal, Amn in the j
    basis is as symmetric under G_k as before; with C there it would not be."""
    log = logging.getLogger("test_basis")
    nnkp = Nnkp(os.path.join(INPUTS, "Sn.nnkp"), log=log)
    sym = Sym(os.path.join(INPUTS, "Sn.isym"), nnkp, log=log)
    assert np.sum(sym.t_rev) > 0
    _copy_sn(tmp_path)
    (tmp_path / "j.basis").write_text("Sn : p : j\n")
    b = B.read_basis(str(tmp_path / "j.basis"), nnkp, Win(str(tmp_path / "Sn"), log=log), log=log)
    plain = Amn(os.path.join(INPUTS, "Sn.iamn"), nnkp, sym=sym, log=log)
    amn = Amn(os.path.join(INPUTS, "Sn.iamn"), nnkp, sym=sym, log=log, basis=b)
    # Amn of the irreducible k-points as read (sym=None), before any symmetrization
    raw_plain = Amn(os.path.join(INPUTS, "Sn.iamn"), nnkp, log=log).amn
    raw_j = Amn(os.path.join(INPUTS, "Sn.iamn"), nnkp, log=log, basis=b).amn
    dev = plain.check_symmetry_Gk(raw_plain)
    assert dev < 1e-6
    assert np.isclose(amn.check_symmetry_Gk(raw_j), dev, rtol=1e-6)
    amn._rotmat = np.einsum("ma,smn,nb->sab", np.conj(b.matrix), sym.rotmat, b.matrix)
    assert amn.check_symmetry_Gk(raw_j) > 1e-2


@pytest.mark.parametrize("shift", [(0, 0, 0), (1, -1, 2)])
def test_general_path_agrees_with_the_change_within_shells(tmp_path, shift):
    """A BasisChange whose functions are given as parts {R: C} with their centres
    takes its rotation matrices from those of the projections in real space (as
    for functions on other centres). For the j basis of Sn (spinors, operations
    with time reversal) moved by a lattice vector R this must give C^dagger D C
    (C^* with time reversal) again, Amn as symmetric under G_k, and the same
    minimization, with the centres moved by R."""
    log = logging.getLogger("test_basis")
    nnkp = Nnkp(os.path.join(INPUTS, "Sn.nnkp"), log=log)
    sym = Sym(os.path.join(INPUTS, "Sn.isym"), nnkp, log=log)
    _copy_sn(tmp_path)
    (tmp_path / "j.basis").write_text("Sn : p : j\n")
    b = B.read_basis(str(tmp_path / "j.basis"), nnkp, Win(str(tmp_path / "Sn"), log=log), log=log)
    plain = Amn(os.path.join(INPUTS, "Sn.iamn"), nnkp, sym=sym, log=log)
    local = Amn(os.path.join(INPUTS, "Sn.iamn"), nnkp, sym=sym, log=log, basis=b)
    general = B.BasisChange(None, b.labels, b.spins, [], parts={shift: b.matrix},
                            centers=plain.projection_centers + np.array(shift))
    assert not general.local
    amn = Amn(os.path.join(INPUTS, "Sn.iamn"), nnkp, sym=sym, log=log, basis=general)
    assert np.abs(amn.rotmat() - local.rotmat()).max() < 1e-12
    assert np.allclose(amn.projection_centers, plain.projection_centers + np.array(shift))
    raw = Amn(os.path.join(INPUTS, "Sn.iamn"), nnkp, log=log).amn
    raw_general = general.apply_amn(raw, sym.irr_kpoints)
    raw_local = b.apply_amn(raw)
    assert np.isclose(amn.check_symmetry_Gk(raw_general), local.check_symmetry_Gk(raw_local), rtol=1e-6)

    results = []
    for basis in (b, general):
        cwd = os.getcwd()
        try:
            os.chdir(tmp_path)
            w = Wannierize("Sn", lsite_sym=True, basis=basis, output_dir="out_{}".format(len(results)))
            w.run()
        finally:
            os.chdir(cwd)
        results.append((w.omega_parts, np.asarray(w.r.real, dtype=float)))
    assert np.allclose(results[0][0], results[1][0], atol=1e-9)
    A = np.asarray(nnkp.a, dtype=float)
    assert np.allclose(results[1][1], results[0][1] + np.array(shift) @ A, atol=1e-6)
