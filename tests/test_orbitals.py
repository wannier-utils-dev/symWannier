"""Rotation matrices of the projections of the win file (orbitals.py) and targets that
differ from the projections of the DFT run."""
import logging
import re
import shutil

import numpy as np
import pytest

from symwannier.make_nnkp import Projection, read_projections
from symwannier.nnkp import Nnkp
from symwannier.orbitals import rotation_matrices, spinor
from symwannier.spectral import SpectralError
from symwannier.sym import Sym
from symwannier.wannierize import Wannierize

LOG = logging.getLogger("test_orbitals")


def load(path, material):
    nnkp = Nnkp(str(path / f"{material}.nnkp"), log=LOG)
    return nnkp, Sym(str(path / f"{material}.isym"), nnkp, log=LOG)


@pytest.mark.parametrize("material", ["GaAs", "GaAs_soc", "diamond", "graphene", "Sb", "Sn"])
def test_matrices_of_pw2wannier90(material, test_data_dir):
    """The matrices that pw2wannier90.x wrote to prefix.isym for the same projections:
    s, p, sp3, with spin-orbit coupling and time reversal."""
    nnkp, sym = load(test_data_dir, material)
    text = (test_data_dir / f"{material}.win").read_text()
    block = re.search(r"(?is)begin projections\s*\n(.*?)end projections", text).group(1).split("\n")
    atoms = {"GaAs_soc": (["as"], [[.25, .25, .25]]), "Sb": None, "Sn": None}.get(material, None)
    if atoms is None:      # the sites as in prefix.nnkp
        sites = np.unique(np.round(nnkp.nw2r, 8), axis=0)
        order = [int(np.argmin(np.linalg.norm(nnkp.nw2r - s, axis=1))) for s in sites]
        sites = sites[np.argsort(order)]
        name = {"Sb": "sb", "Sn": "sn", "graphene": "c"}.get(material, "x")
        sites = sites[:2] if material == "graphene" else sites
        atoms = ([name] * len(sites), sites)
    projs = read_projections([x for x in block if x.strip()], atoms[0], np.array(atoms[1]) @ nnkp.a,
                             np.linalg.inv(nnkp.a).T, sym.rotmat.shape[1], sym.spinors, LOG)
    rotmat, centers = rotation_matrices(projs, sym, nnkp.a)
    assert np.allclose(centers, nnkp.nw2r, atol=1e-5)
    assert np.max(np.abs(rotmat - sym.rotmat)) < 1e-9


@pytest.mark.parametrize("spinors", [False, True])
@pytest.mark.parametrize("l, axes", [(3, ((0, 0, 1), (1, 0, 0))), (2, ((1, 1, 1), (1, -1, 0))),
                                     (-3, ((0, 0, 1), (1, 0, 0))), (-5, ((0, 0, 1), (1, 0, 0)))])
def test_group_multiplication(l, axes, spinors, test_data_dir):
    """D(g1) D(g2) = +- D(g1 g2), with conjugation after an operation with time reversal;
    f, d in local axes, sp3 and sp3d2 at the inversion center of fcc (sp3 at As)."""
    material = "GaAs_soc" if l == -3 else "Sn"
    nnkp, sym = load(test_data_dir, material)
    site = [.25, .25, .25] if l == -3 else [0, 0, 0]
    if l != -3:        # one center: the operations that keep the origin
        keep = [g for g in range(sym.nsym) if np.allclose(sym.ft[g] - np.round(sym.ft[g]), 0)]
    else:
        keep = list(range(sym.nsym))
    num = 2*l + 1 if l >= 0 else {-3: 4, -5: 6}[l]
    spins = [1, -1] if spinors else [None]
    qaxis = np.array([1.0, 1.0, 0.0]) if spinors else None
    projs = [Projection(np.array(site, dtype=float), l, m, np.array(axes[0], dtype=float),
                        np.array(axes[1], dtype=float), 1, 1.0, s, qaxis)
             for m in range(1, num + 1) for s in spins]
    if l == -5:        # not closed in Td; in Oh it is
        keep = [g for g in keep if sym.nsym == 96] or keep
    sub = type("S", (), {})()
    sub.s, sub.ft, sub.t_rev, sub.u_spin = (getattr(sym, x)[keep] for x in ("s", "ft", "t_rev", "u_spin"))
    sub.nsym, sub.uspin_T = len(keep), sym.uspin_T
    sub.apply_r = lambda g, r: np.asarray(r) @ sub.s[g] - sub.ft[g]
    d, _ = rotation_matrices(projs, sub, nnkp.a)
    for i in range(0, len(keep), 5):
        for j in range(0, len(keep), 7):
            # r -> r s_j -> r s_j s_i is g_i after g_j
            s = sub.s[j] @ sub.s[i]
            trev = (sub.t_rev[i] + sub.t_rev[j]) % 2
            k = [g for g in range(len(keep)) if np.array_equal(sub.s[g], s) and sub.t_rev[g] == trev][0]
            product = d[i] @ (np.conj(d[j]) if sub.t_rev[i] == 1 else d[j])
            dev = min(np.max(np.abs(product - d[k])), np.max(np.abs(product + d[k])))
            assert dev < 1e-6


@pytest.fixture
def target(copy_inputs, tmp_path):
    def _target(material, projections, num_wann, extra="", **kwargs):
        copy_inputs(material, tmp_path)
        win = tmp_path / f"{material}.win"
        text = re.sub(r"(?im)^ *num_wann *=.*$", f"num_wann = {num_wann}", win.read_text())
        text = re.sub(r"(?is)begin projections.*?end projections",
                      "begin projections\n" + projections + "\nend projections", text)
        win.write_text(text + "\n" + extra + "\n")
        return Wannierize(str(tmp_path / material), lsite_sym=True, target="win", **kwargs)
    return _target


BONDS = "\n".join("f={}:s".format(x) for x in ("0.125,0.125,0.125", "0.125,0.125,0.625",
                                               "0.125,0.625,0.125", "0.625,0.125,0.125"))


@pytest.mark.parametrize("projections, omega", [("As:sp3", 7.160577), ("Ga:sp3", 7.160577),
                                                (BONDS, 7.160577), ("As:s;p", 10.130521)])
def test_other_targets_of_one_dft_run(projections, omega, target):
    """GaAs, whose files are of As:sp3: the bond functions from the bond centers and from
    either atom, and separate s and p functions."""
    wann = target("GaAs", projections, 4)
    wann.win.num_iter = 200
    wann.run()
    assert np.isclose(sum(wann.omega_parts), omega, atol=1e-5)


def test_other_number_of_functions(target):
    """Graphene: two p_z functions from files made with five projections."""
    wann = target("graphene", "C:pz", 2)
    wann.win.dis_froz_min = wann.win.dis_froz_max = None
    wann.win.has_dis_froz_window = False
    wann.run()
    assert wann.Umat.shape[2] == 2
    assert np.isclose(sum(wann.omega_parts), 1.831557, atol=1e-4)
    assert np.allclose(np.sort(wann.r[:, 2].real), 0, atol=1e-6)


@pytest.mark.parametrize("projections, error, match", [
    ("As:s\nGa:p", SpectralError, "do not contain the representations"),
    ("f=0.125,0.125,0.125:s;p", ValueError, "not closed under the symmetry.*needs also its image"),
    ("As:l=2,mr=1,2,3,4", ValueError, "add the other orbitals"),
    ("As:s;p\nGa:s", ValueError, "5 projections, but num_wann = 4"),
])
def test_impossible_targets(projections, error, match, target):
    with pytest.raises(error, match=match):
        target("GaAs", projections, 4)


def test_spinors_must_agree(target):
    with pytest.raises(ValueError, match="spinors = .true."):
        target("GaAs", "As:s;p", 4, extra="spinors = .true.")


def test_without_projections_block_the_file_is_used(copy_inputs, tmp_path):
    copy_inputs("Ni_atom_proj", tmp_path)
    wann = Wannierize(str(tmp_path / "Ni_atom_proj"), lsym=True, target="win")
    again = Sym(str(tmp_path / "Ni_atom_proj.isym"), wann.nnkp, log=LOG)
    assert np.array_equal(wann.sym.rotmat, again.rotmat)


def test_export_of_another_target(target, tmp_path):
    """The exported prefix.iamn and prefix.isym belong together: s and p instead of the
    sp3 of the run, with the same centers and number of functions."""
    wann = target("GaAs", "As:s;p", 4, export_amn=True)
    wann.run()
    again = tmp_path / "again"
    again.mkdir()
    for ext in ("win", "nnkp", "immn", "ieig"):
        shutil.copy(tmp_path / f"GaAs.{ext}", again)
    for ext in ("iamn", "isym"):
        shutil.copy(tmp_path / "symwan_sa" / f"GaAs.{ext}", again)
    read = Wannierize(str(again / "GaAs"), lsite_sym=True)
    assert np.allclose(read.sym.rotmat, wann.sym.rotmat, atol=1e-12)
    assert np.allclose(read.sym.centers, wann.sym.centers)
    assert np.allclose(read.sym.repmat[0, 1], wann.sym.repmat[0, 1])
    assert np.allclose(read.amn.amn, wann.amn.amn, atol=1e-6)
    read.run()
    assert np.isclose(sum(read.omega_parts), sum(wann.omega_parts), atol=1e-8)


def test_select_projections_is_refused(target):
    with pytest.raises(ValueError, match="select_projections"):
        target("GaAs", "As:s;p", 4, extra="select_projections = 1-4")


def test_lattice_of_another_run(target, monkeypatch):
    from symwannier import make_nnkp
    monkeypatch.setattr(make_nnkp, "read_lattice", lambda win: 5.0 * np.eye(3))
    with pytest.raises(ValueError, match="not the lattice"):
        target("GaAs", "As:s;p", 4)


def test_zero_spin_axis():
    with pytest.raises(ValueError, match="length zero"):
        spinor([0, 0, 0], 1)


def test_input_is_checked_without_projections_block(copy_inputs, tmp_path, monkeypatch):
    from symwannier import make_nnkp
    copy_inputs("Ni_atom_proj", tmp_path)
    monkeypatch.setattr(make_nnkp, "read_lattice", lambda win: 5.0 * np.eye(3))
    with pytest.raises(ValueError, match="not the lattice"):
        Wannierize(str(tmp_path / "Ni_atom_proj"), lsym=True, target="win")
