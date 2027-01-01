"""Initial projections from Mmn alone (spectral.py)."""
import itertools
import json
import logging
import os
import re
import shutil
from types import SimpleNamespace

import numpy as np
import pytest

from symwannier.amn import Amn
from symwannier.make_nnkp import make_nnkp
from symwannier.nnkp import Nnkp
from symwannier.spectral import (BlockLocalization, LocalizationOperator, SpectralError, SymmetryAction, _polar,
                                 check_representations, irreducible_parts,
                                 combine_parts, joint_functions, link_weights, spectral_amn)
from symwannier.sym import Sym
from symwannier.wannierize import Wannierize, main

LOG = logging.getLogger("test_spectral")


def mesh(n, dims=(0, 1, 2)):
    """A cubic cell of 2 Ang with n k-points along dims: nnkp (as far as needed), kb2k."""
    a = 2.0 * np.eye(3)
    b = np.pi * np.eye(3)
    size = np.array([n if d in dims else 1 for d in range(3)])
    ks = np.array(list(itertools.product(*(range(m) for m in size))))
    step = np.array([s * np.eye(3, dtype=int)[d] for d in dims for s in (1, -1)])
    strides = np.array([size[1] * size[2], size[2], 1])
    kb2k = ((ks[:, None] + step[None]) % size) @ strides
    bvec = step / size @ b
    wb = np.full(len(step), 1 / (2 * (np.pi / n)**2))
    nnkp = SimpleNamespace(a=a, b=b, nk=len(ks), kpoints=ks / size, bvec=bvec, wb=wb,
                           nb=len(step))
    return nnkp, kb2k


def blank(nnkp, num_bands, centers):
    nnkp.nw2r = np.array(centers, dtype=float)
    return Amn.blank(nnkp, num_bands, len(centers), log=LOG)


def rotate(mmn, kb2k):
    return lambda u: np.conj(u).swapaxes(1, 2)[:, None] @ mmn @ u[kb2k]


def dense(op, nk, num_bands):
    """L as a matrix; op on the full mesh, for one function."""
    size = nk * num_bands
    return np.array([op(e.reshape(nk, num_bands, 1)).ravel()
                     for e in np.eye(size, dtype=complex)]).T


def random_unitary(rng, nk, n):
    return np.linalg.qr(rng.normal(size=(nk, n, n)) + 1j*rng.normal(size=(nk, n, n)))[0]


@pytest.mark.parametrize("n", [1, 2, 4])
def test_atomic_limit(n):
    """Functions at points t_n: the eigenvalues are V(t_n + R - t) of every cell, also on
    a mesh where k+b = k-b or k+b = k."""
    nnkp, kb2k = mesh(n)
    t = np.array([[0.1, 0.2, -0.3], [0.45, 0.6, 0.25]])
    mmn = np.zeros((nnkp.nk, nnkp.nb, 2, 2), dtype=complex)
    mmn[:, :, [0, 1], [0, 1]] = np.exp(-1j * nnkp.bvec @ (t @ nnkp.a).T)
    w, isotropic = link_weights(nnkp)
    assert isotropic
    op = LocalizationOperator(mmn, np.arange(nnkp.nk), kb2k, w, nnkp.bvec, t[:1] @ nnkp.a, np.eye(1))
    h = dense(op, nnkp.nk, 2)
    assert np.allclose(h, np.conj(h.T), atol=1e-12)
    e = np.linalg.eigvalsh(h)
    cells = np.array(list(itertools.product(range(n), repeat=3)))
    d = (t[:, None] + cells[None] - t[0]).reshape(-1, 3) @ nnkp.a
    expected = np.sum(w * np.abs(1 - np.exp(-1j * d @ nnkp.bvec.T))**2, axis=1)
    assert np.allclose(e, np.sort(expected), atol=1e-10)
    assert abs(e[0]) < 1e-10 and e[-1] <= op.bound + 1e-10

    if n > 1:
        amn = blank(nnkp, 2, t)
        info = spectral_amn(amn, mmn, np.arange(nnkp.nk), kb2k, rotate(mmn, kb2k), log=LOG)
        assert np.allclose([f["value"] for f in info["functions"]], 0, atol=1e-8)
        assert np.allclose(np.abs(amn.amn), np.eye(2), atol=1e-6)


def test_gauge_covariance():
    """M' = G^dagger M G(k+b) gives the same eigenvalues, and A' = G^dagger A up to the
    phase of a function."""
    rng = np.random.default_rng(3)
    nnkp, kb2k = mesh(4)
    t = np.array([[0.1, 0.0, 0.0], [0.5, 0.5, 0.45]])
    # projections on orbitals of another two bands make M not unitary, as in real bands
    phase = np.exp(-1j * nnkp.bvec @ (np.array([[0, 0, 0], [.5, .5, .5], [.2, .3, 0]]) @ nnkp.a).T)
    k = 2*np.pi * nnkp.kpoints
    mix = np.zeros((nnkp.nk, 3, 3), dtype=complex)
    mix[:, 0, 2] = 0.3 * (1 + np.exp(1j * k[:, 0]))
    mix[:, 1, 2] = 0.2 * np.exp(1j * k[:, 1])
    mix = mix + np.conj(mix).swapaxes(1, 2) + np.diag([0, 0.5, 3.0])
    v = np.linalg.eigh(mix)[1][:, :, :2]
    mmn = np.einsum("kam,ba,kban->kbmn", np.conj(v), phase, v[kb2k])
    g = random_unitary(rng, nnkp.nk, 2)
    mmn2 = np.conj(g).swapaxes(1, 2)[:, None] @ mmn @ g[kb2k]
    out = []
    for m in (mmn, mmn2):
        amn = blank(nnkp, 2, t)
        info = spectral_amn(amn, m, np.arange(nnkp.nk), kb2k, rotate(m, kb2k), log=LOG)
        out.append((np.array([f["value"] for f in info["functions"]]), amn.amn))
    assert np.allclose(out[0][0], out[1][0], atol=1e-9)
    assert np.min(out[0][0]) > 1e-3
    a, b = out[0][1], g @ out[1][1]
    overlap = np.einsum("kmn,kmn->n", np.conj(a), b) / nnkp.nk
    assert np.allclose(np.abs(overlap), 1, atol=1e-9)
    assert np.allclose(a * overlap, b, atol=1e-6)


def ssh(t1, t2, n=8):
    """The lower band of the SSH chain along x, atoms at x = 0 and 1/2."""
    nnkp, kb2k = mesh(n, dims=(0,))
    k = 2*np.pi * nnkp.kpoints[:, 0]
    h = -(t1 + t2 * np.exp(-1j * k))
    v = np.array([np.ones(n), np.conj(h) / np.abs(h) * -1]).T / np.sqrt(2)
    phase = np.exp(-1j * nnkp.bvec @ (np.array([[0, 0, 0], [0.5, 0, 0]]) @ nnkp.a).T)
    mmn = np.einsum("ka,ba,kba->kb", np.conj(v), phase, v[kb2k])[:, :, None, None]
    return nnkp, kb2k, mmn


def test_ssh_center_of_the_strong_bond():
    """One function on the strong bond; about the weak bond the best function is the sum
    of its two neighbors, which vanishes at a k-point: an error, not a result."""
    values = {}
    for t1, t2, strong in ((1.0, 0.3, 0.25), (0.3, 1.0, 0.75)):
        nnkp, kb2k, mmn = ssh(t1, t2)
        amn = blank(nnkp, 1, [[strong, 0, 0]])
        info = spectral_amn(amn, mmn, np.arange(nnkp.nk), kb2k, rotate(mmn, kb2k), log=LOG)
        assert info["min_singular_value"] > 0.8
        assert not info["isotropic_weights"]
        values[strong] = info["functions"][0]["value"]
        amn = blank(nnkp, 1, [[1 - strong, 0, 0]])
        with pytest.raises(SpectralError, match="linearly dependent"):
            spectral_amn(amn, mmn, np.arange(nnkp.nk), kb2k, rotate(mmn, kb2k), log=LOG)
    assert np.isclose(values[0.25], values[0.75])


def test_negative_weights_are_replaced():
    nnkp, _ = mesh(4)
    nnkp.wb = nnkp.wb.copy()
    nnkp.wb[:2] *= -1
    w, isotropic = link_weights(nnkp)
    assert np.all(w > 0) and np.isclose(np.sum(w * np.sum(nnkp.bvec**2, axis=1)), 3)
    nnkp.bvec = nnkp.bvec[1:]
    with pytest.raises(SpectralError, match="-b"):
        link_weights(nnkp)


def test_unusable_operators_are_refused():
    """Weights that differ between b and -b, overlaps that are not Hermitian."""
    nnkp, kb2k, mmn = ssh(1.0, 0.3)
    nnkp.wb = np.array([1.0, 2.0])
    with pytest.raises(SpectralError, match="same weight"):
        link_weights(nnkp)
    nnkp, kb2k, mmn = ssh(1.0, 0.3)
    mmn[3, 0] = 0       # a single link
    with pytest.raises(SpectralError, match="M\\(k\\+b,-b\\)"):
        spectral_amn(blank(nnkp, 1, [[0.25, 0, 0]]), mmn, np.arange(nnkp.nk), kb2k,
                     rotate(mmn, kb2k), log=LOG)


def test_different_time_reversal_is_refused(make):
    """Bands with T^2 = -1 and projections made to have T^2 = +1: the characters of the
    unitary operations cannot tell, but the average over the group is no projection."""
    wann = make("GaAs_soc")
    amn = Amn.blank(wann.nnkp, 8, 8, sym=wann.sym, log=LOG)
    unitary = wann.sym.t_rev == 0
    wann.sym.rotmat[:] = np.eye(8)
    # keep only the identity and the pure time reversal
    ident = [g for g in range(wann.sym.nsym) if np.array_equal(wann.sym.s[g], np.eye(3))]
    assert len(ident) == 2 and np.sum(unitary[ident]) == 1
    wann.sym.little_group = lambda iks: (np.array(ident) if np.allclose(wann.sym.irr_kpoints[iks], 0)
                                         else np.array(ident[:1]))
    with pytest.raises(SpectralError, match="not a projection"):
        spectral_amn(amn, wann.mmn0_irr(), wann.sym.iks2ik, wann.kb2k, wann.rotate_mmn0, log=LOG)


def test_default_output_is_unchanged(run_wannier):
    _, path = run_wannier("H")
    data = json.loads((path / "symwan" / "H.json").read_text())
    assert "initial_projections" not in data and "initial_projections" not in data["parameters"]


@pytest.fixture
def make(copy_inputs, tmp_path):
    """Wannierize without prefix.iamn."""
    def _make(material, edit=None, **kwargs):
        copy_inputs(material, tmp_path)
        for ext in ("iamn", "iamn.gz"):
            if (tmp_path / f"{material}.{ext}").exists():
                os.remove(tmp_path / f"{material}.{ext}")
        if edit is not None:
            edit(tmp_path)
        kwargs = {"lsym": True, "target": "win", **kwargs}
        return Wannierize(str(tmp_path / material), **kwargs)
    return _make


# the spread from prefix.iamn, the symmetry-adapted minimum
OMEGA = {"diamond": 2.33178045, "GaAs": 7.16057671, "GaAs_soc": 14.33979719}


@pytest.mark.parametrize("material", ["diamond", "GaAs", "GaAs_soc"])
def test_same_wannier_functions_as_from_amn(material, make, run_wannier):
    wann = make(material, lsite_sym=True)
    assert wann.spectral_info["min_singular_value"] > 0.5
    assert max(f["residual"] for f in wann.spectral_info["functions"]) < 1e-5
    # symmetry of A(k) of the irreducible k-points
    assert wann.amn.check_symmetry_Gk(wann.amn.amn[wann.sym.iks2ik]) < 1e-6
    wann.run()
    assert np.isclose(sum(wann.omega_parts), OMEGA[material], atol=1e-6)
    ref, _ = run_wannier(material, lsite_sym=True)
    assert np.isclose(sum(ref.omega_parts), sum(wann.omega_parts), atol=1e-6)
    # a better start than the trial orbitals of these inputs
    assert wann._history[0][1] < ref._history[0][1]


def test_irreducible_k_points_give_the_lowest_states_of_the_full_mesh(make):
    """The eigenvalues found on the irreducible k-points with the symmetry are those of
    the dense matrix of the full mesh, which knows no symmetry: 1 + 3 lowest for sp3."""
    wann = make("GaAs")
    info = wann.spectral_info["functions"]
    assert [f["dimension"] for f in info] == [1, 3] or [f["dimension"] for f in info] == [3, 1]
    w, _ = link_weights(wann.nnkp)
    center = wann.amn.projection_centers[:1] @ wann.nnkp.a
    op = LocalizationOperator(wann.mmn0, np.arange(wann.nk), wann.kb2k, w, wann.bvec, center, np.eye(1))
    h = dense(op, wann.nk, wann.num_bands)
    assert np.allclose(h, np.conj(h.T), atol=1e-5)     # accuracy of the files
    e = np.linalg.eigvalsh(h)
    assert e[0] > 0
    expected = np.sort(np.concatenate([[f["value"]] * f["dimension"] for f in info]))
    assert np.allclose(e[:4], expected, atol=1e-6)


def write_full(wann, source, dest):
    """The files of the full mesh, without prefix.amn."""
    name = os.path.basename(wann.prefix)
    dest.mkdir()
    for ext in ("win", "nnkp"):
        shutil.copy(source / f"{name}.{ext}", dest)
    wann._mmn_reader.write_mmn(str(dest / f"{name}.mmn"))
    with open(dest / f"{name}.eig", "w") as fp:
        for ik, n in itertools.product(range(wann.nk), range(wann.num_bands)):
            fp.write("{} {} {:.12f}\n".format(n + 1, ik + 1, wann.eig.eig[ik, n]))


def test_without_symmetry(make, tmp_path, caplog):
    """From prefix.mmn of the full mesh, one center: the same minimum, from either atom."""
    dest = tmp_path / "full"
    write_full(make("GaAs"), tmp_path, dest)
    set_projections(dest, "GaAs", "f=0,0,0:sp3")        # the cation; prefix.nnkp has the anion
    wann = Wannierize(str(dest / "GaAs"), target="win", export_amn=True)
    assert np.allclose(wann.amn.projection_centers, 0)
    with caplog.at_level(logging.INFO):
        wann.run()
    assert "symwannier nnkp" in caplog.text and (dest / "symwan" / "GaAs.amn").exists()
    assert np.isclose(sum(wann.omega_parts), OMEGA["GaAs"], atol=1e-6)


def test_spin_orbit_parts_are_combined(make):
    """sp3 with spin-orbit coupling has parts j = 1/2 (s), 1/2 and 3/2 (p). Their relative
    signs are not fixed by the eigenvectors; with a wrong one Omega starts at 20.4 and,
    symmetric, stays there (14.34 is the minimum)."""
    wann = make("GaAs_soc", lsite_sym=True)
    assert sorted(f["dimension"] for f in wann.spectral_info["functions"]) == [2, 2, 4]
    wann.init_Umat_and_Mmn()
    assert wann.calc_omega(wann.mmn) < 14.6
    # already the best: W = 1 is kept
    w, _ = link_weights(wann.nnkp)
    u = _polar(wann.amn.amn)
    assert np.allclose(combine_parts(wann.amn, wann.rotate_mmn0(u), w), np.eye(8), atol=1e-6)


def set_projections(path, material, text):
    win = path / f"{material}.win"
    win.write_text(re.sub(r"(?is)begin projections.*?end projections",
                          "begin projections\n" + text + "\nend projections", win.read_text()))


def test_center_on_the_other_atom(make):
    """sp3 on the cation: the same band representation as on the anion, the centers
    being connected through (x,x,x), so the same Wannier functions are reached."""
    wann = make("GaAs", edit=lambda path: set_projections(path, "GaAs", "f=0,0,0:sp3"), lsite_sym=True)
    assert np.allclose(wann.amn.projection_centers, 0)
    wann.win.num_iter = 200
    wann.run()
    assert np.isclose(sum(wann.omega_parts), OMEGA["GaAs"], atol=1e-5)


def test_center_the_bands_do_not_support(make):
    """s functions of diamond on the inversion centers away from the bonds (16d instead
    of 16c): other representations at L."""
    text = "\n".join("f={}:s".format(x) for x in ("0.5,0.5,0.5", "0.5,0.5,0", "0.5,0,0.5", "0,0.5,0.5"))
    with pytest.raises(SpectralError, match=r"do not contain the representations.*points 3 \(0.0000 0.0000 -0.5000\)"):
        make("diamond", edit=lambda path: set_projections(path, "diamond", text))


# Omega from prefix.iamn with -S; Sn has spin-orbit coupling and inversion on the atoms, where
# the sign between p1/2 and p3/2 (18.11 with the wrong one) does not show in the dipoles
@pytest.mark.parametrize("material, omega", [("graphene", 3.656055), ("Sn", 17.981060),
                                             ("Ni_atom_proj", 6.030187)])
def test_disentanglement(material, omega, make):
    wann = make(material, lsite_sym=True, keep_cut_bands=(material == "Sn"))
    wann.win.num_iter = 200
    wann.run()
    assert np.isclose(sum(wann.omega_parts), omega, atol=1e-5)
    # the frozen bands are kept: U^dagger E U has their energies
    u, e = wann.Umat, wann.eig.eig
    for ik in range(wann.nk):
        froz = e[ik][wann.index_froz[ik]]
        ek = np.linalg.eigvalsh(np.conj(u[ik].T) @ (e[ik][:, None] * u[ik]))
        assert np.all(np.min(np.abs(ek[:, None] - froz[None]), axis=0) < 1e-6)


def test_functions_stay_in_the_outer_window(make):
    wann = make("graphene")
    wann.run()
    assert np.max(np.abs(wann.amn.amn[~wann.index_win])) < 1e-12


def test_disentanglement_without_symmetry(make, tmp_path):
    """From prefix.mmn: s and p on both atoms of Sb are the four lowest functions there."""
    dest = tmp_path / "full"
    write_full(make("Sb"), tmp_path, dest)
    with open(dest / "Sb.win", "a") as fp:      # below the bands cut by num_bands
        fp.write("\ndis_win_max = 20\n")
    wann = Wannierize(str(dest / "Sb"), target="win")
    wann.win.num_iter = 0
    wann.run()
    assert sum(wann.omega_parts) < 15       # 16.1 from the atomic orbitals of prefix.iamn


def test_graphene_without_symmetry(make, tmp_path):
    """p_z on the atoms is found without prefix.isym too: Omega as from prefix.iamn."""
    dest = tmp_path / "full"
    write_full(make("graphene"), tmp_path, dest)
    wann = Wannierize(str(dest / "graphene"), target="win")
    wann.win.num_iter = 200
    wann.run()
    assert np.isclose(sum(wann.omega_parts), 3.656055, atol=1e-5)


def test_frozen_bands_the_projections_do_not_have(make):
    """Graphene with a frozen window that holds more pi* states than one p_z per atom gives."""
    wann = make("graphene")
    wann.win.dis_froz_max, wann.win.dis_win_max = 11.0, 60.0
    with pytest.raises(SpectralError, match="frozen bands have representations"):
        wann.run()


@pytest.mark.parametrize("name", ["index_win", "index_froz"])
def test_windows_that_break_the_symmetry(name, make):
    """A window that differs within a star, or that cuts a degenerate multiplet."""
    wann = make("Ni_atom_proj")
    wann.dis_window()
    wann.drop_incomplete_bands()
    good = getattr(wann, name).copy()
    star = np.flatnonzero(np.bincount(wann.sym.equiv) > 1)[0]
    bad = good.copy()
    ik = np.flatnonzero(wann.sym.equiv == star)[-1]
    bad[ik, 0] = not bad[ik, 0]
    setattr(wann, name, bad)
    with pytest.raises(SpectralError, match="differs within a star"):
        wann._init_spectral()

    iks, _, m, n, v = wann.sym.repmat.entries()
    pair = np.flatnonzero((np.abs(v) > 0.1) & (m != n) & good[wann.sym.iks2ik][iks, m])[0]
    bad = good.copy()
    bad[wann.sym.equiv == iks[pair], m[pair]] = False
    setattr(wann, name, bad)
    with pytest.raises(SpectralError, match="cuts a degenerate multiplet"):
        wann._init_spectral()


def test_random_numbers_do_not_decide(test_data_dir):
    """The checks draw random matrices. For no seed may a number that is small by chance look
    like a missing representation (diamond, 6x6x6, did for 2 seeds of 100, 1234 among
    them), or two nearly equal ones like one representation."""
    path = test_data_dir.parents[1] / "examples" / "diamond_mp6" / "diamond_mp6"
    nnkp = Nnkp(str(path) + ".nnkp", log=LOG)
    amn = Amn.blank(nnkp, 4, 4, sym=Sym(str(path) + ".isym", nnkp, log=LOG), log=LOG)
    action = SymmetryAction(amn, np.eye(4))
    for seed in range(1230, 1240):
        bands, _ = check_representations(action, 4, seed=seed)
        assert len(bands) == 0
    # 60 inequivalent representations of dimension 1: matrices that commute are diagonal; for
    # these seeds the first draw has two entries that agree to 1e-6
    for seed in [645, 666, 688]:
        channels = irreducible_parts(lambda h: np.diag(np.diag(h)), 60, np.random.default_rng(seed))
        assert len(channels) == 60


def test_representation_that_is_absent():
    """No function at all with the symmetry: found by the check of the representations."""
    action = SimpleNamespace(star=np.ones(1), num_bands=1, project=lambda a: 0 * a)
    bands, _ = check_representations(action, 1)
    assert list(bands) == [0]


def test_projectability_windows_need_amn(make):
    def edit(path):
        with open(path / "Ni_atom_proj.win", "a") as fp:
            fp.write("\ndis_froz_proj = .true.\n")
    with pytest.raises(ValueError, match="dis_froz_proj"):
        make("Ni_atom_proj", edit=edit)


def test_exported_amn(make, tmp_path):
    """The exported file as prefix.iamn gives the same run; the inputs are not overwritten."""
    wann = make("GaAs", lsite_sym=True, export_amn=True)
    wann.run()
    exported = tmp_path / "symwan_sa" / "GaAs.iamn"
    assert not (tmp_path / "GaAs.iamn").exists()
    data = json.loads((tmp_path / "symwan_sa" / "GaAs.json").read_text())
    assert data["parameters"]["initial_projections"] == "--target win"
    assert data["initial_projections"]["min_singular_value"] > 0.5
    assert "GaAs.iamn" in data["files"]
    shutil.copy(exported, tmp_path / "GaAs.iamn")
    again = Wannierize(str(tmp_path / "GaAs"), lsite_sym=True, output_dir=str(tmp_path / "again"))
    assert np.allclose(again.amn.amn, wann.amn.amn, atol=1e-6)
    again.run()
    assert np.isclose(sum(again.omega_parts), sum(wann.omega_parts), atol=1e-8)
    with pytest.raises(FileExistsError):
        Wannierize(str(tmp_path / "GaAs"), lsym=True, target="win",
                   export_amn=True, output_dir=str(tmp_path))


@pytest.mark.parametrize("start", [{"target": "win"}, {"auto": "atoms"}])
def test_run_without_projections(start, copy_inputs, remove_projections, tmp_path):
    """prefix.nnkp and prefix.isym without projections: the same result, and the exported
    prefix.iamn and prefix.isym give it again."""
    prefix = str(tmp_path / "GaAs")
    copy_inputs("GaAs", tmp_path)
    make_nnkp(prefix)               # with the digits of the file without projections
    ref = Wannierize(prefix, lsite_sym=True, output_dir=str(tmp_path / "ref"), **start)
    ref.run()
    remove_projections(prefix)
    wann = Wannierize(prefix, lsite_sym=True, export_amn=True, output_dir=str(tmp_path / "out"), **start)
    assert np.allclose(wann.amn.amn, ref.amn.amn)
    wann.run()
    assert np.isclose(sum(wann.omega_parts), sum(ref.omega_parts), atol=1e-8)
    for ext in [".iamn", ".isym"]:
        shutil.copy(tmp_path / "out" / ("GaAs" + ext), prefix + ext)
    again = Wannierize(prefix, lsite_sym=True, output_dir=str(tmp_path / "again"))
    again.run()
    assert np.isclose(sum(again.omega_parts), sum(ref.omega_parts), atol=1e-8)


def test_command_line(make, tmp_path):
    make("diamond")
    main(["-S", "--target", "win", str(tmp_path / "diamond")])
    data = json.loads((tmp_path / "symwan_sa" / "diamond.json").read_text())
    assert np.isclose(data["spread"]["omega"], OMEGA["diamond"], atol=1e-6)
    with pytest.raises(SystemExit):
        main(["--export-amn", str(tmp_path / "diamond")])


@pytest.mark.parametrize("single", [True, False])
def test_functions_about_many_centers(single, copy_inputs, tmp_path):
    """BlockLocalization against the full diagonalization, also from given functions and
    when more accuracy is asked for than M(k,b) has."""
    copy_inputs("Ni_atom_proj", tmp_path)
    wann = Wannierize(str(tmp_path / "Ni_atom_proj"), lsym=True)
    w, _ = link_weights(wann.nnkp)
    centers = np.array([[0, 0, 0], [0, 1e-4, 0], [0.1, 0.02, 0.03], [0.29, 0.71, 0.71]]) @ wann.nnkp.a
    solver = BlockLocalization(wann.mmn0, wann.kb2k, w, wann.nnkp.bvec, single=single)
    exact = np.array([solver._dense(t, 5)[0] for t in centers])
    e, c = solver.lowest(centers, 5, tol=0.01)
    assert np.allclose(e, exact, atol=1e-3)
    x = c.reshape(-1, len(centers), 5).transpose(1, 0, 2)
    assert np.allclose(np.conj(x).swapaxes(1, 2) @ x, np.eye(5), atol=1e-5)
    again, _ = solver.lowest(centers, 5, tol=0 if not single else 0.01, x0=c)
    assert np.allclose(again, exact, atol=1e-3)


@pytest.mark.parametrize("material", ["graphene", "Ni_atom_proj", "GaAs_soc", "Fe_atom_proj"])
def test_joint_functions(material, copy_inputs, tmp_path):
    """Orthonormal, with the symmetry, in the window and with a smaller sum of <V>."""
    copy_inputs(material, tmp_path)
    w = Wannierize(str(tmp_path / material), lsite_sym=True)
    if w.num_bands > w.num_wann:
        w.dis_window()
        w.drop_incomplete_bands()
    window = w.index_win if w.num_bands > w.num_wann else np.ones((w.nk, w.num_bands), dtype=bool)
    rows = w.sym.iks2ik
    a = w.amn.symmetrize_Gk(w.amn.amn[rows]) * window[rows][:, :, None]
    args = w.mmn0[rows], rows, w.kb2k[rows], link_weights(w.nnkp)[0], window[rows]
    u, before, after = joint_functions(w.amn, a, *args)
    assert after < before
    assert np.allclose(np.conj(u).swapaxes(1, 2) @ u, np.eye(w.num_wann), atol=1e-6)
    assert np.allclose(w.amn.symmetrize_Gk(u), u, atol=1e-6)
    assert not np.any(np.abs(u[~window[rows]]) > 1e-10)


def diagonal_links(phases, single):
    """Bands with M(k,+-b) = exp(-+i phase) on a chain: functions with their centers at
    phase/|b|, orthogonal bands."""
    nnkp, kb2k = mesh(31, dims=(0,))
    sign = np.sign(nnkp.bvec[:, 0])
    mmn = np.exp(-1j * sign[:, None] * phases)[None, :, :, None] * np.eye(len(phases))
    mmn = np.repeat(mmn, nnkp.nk, axis=0)
    w, _ = link_weights(nnkp)
    return BlockLocalization(mmn, kb2k, w, nnkp.bvec, single=single), np.abs(nnkp.bvec[0, 0])


@pytest.mark.parametrize("single", [True, False])
def test_another_function_becomes_the_lowest(single):
    """Those of the last center are an invariant subspace without the one sought."""
    phases = np.array([0, 0.01, 0.02, 0.03, 0.04, 0.05, 3.0])
    solver, b = diagonal_links(phases, single)
    _, c = solver.lowest([[0, 0, 0]], 4, tol=0.01)
    e, _ = solver.lowest([[3.0 / b, 0, 0]], 4, tol=0.01, x0=c, extra=1, needed=1)
    assert np.isclose(e[0, 0], solver._dense(np.array([3.0 / b, 0, 0]), 1)[0][0], atol=1e-3)


def test_narrow_window():
    """Fewer functions in the window than asked for elsewhere, and only those in the matrix."""
    nnkp, kb2k = mesh(4, dims=(0,))
    mmn = np.tile(np.eye(3, dtype=complex), (nnkp.nk, nnkp.nb, 1, 1))
    window = np.zeros((nnkp.nk, 3), dtype=bool)
    window[:, 1] = True
    w, _ = link_weights(nnkp)
    solver = BlockLocalization(mmn, kb2k, w, nnkp.bvec, window)
    e, c = solver.lowest([[0, 0, 0]], solver.size)
    assert solver.size == nnkp.nk and np.isclose(e[0, 0], 0, atol=1e-6)
    assert not np.any(c[:, [0, 2]])
    from symwannier.auto_init import auto_amn
    a, _, _ = auto_amn(nnkp, mmn, kb2k, 1, window, log=LOG)
    assert np.allclose(np.abs(a[:, 1, 0]), 1, atol=1e-3) and not np.any(a[:, [0, 2]])
