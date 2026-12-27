"""Trial functions at any centre from the projections of a run (site_functions.py,
"site" lines of --basis).

diamond_sp: diamond (C.pz-vbc.UPF, ecutwfc 30 Ry, fcc cell of CELL_PARAMETERS in
the win file), nscf on a 6x6x6 mesh with 8 bands, "C: s;p" projections (QE pw.x 7.6, pw2wannier90.x with
irr_bz = .true.); the atoms sit at +-(1/8, 1/8, 1/8), so that the bond centres
are at the origin and the tetrahedral interstitials at +-(3/8, 3/8, 3/8).
"""

import logging
import os
import shutil

import numpy as np
import pytest

from symwannier import basis as B
from symwannier import expand_wannier_inputs
from symwannier.amn import Amn
from symwannier.nnkp import Nnkp
from symwannier.site_functions import SiteSpace
from symwannier.sym import Sym
from symwannier.wannierize import Wannierize
from symwannier.win import Win

INPUTS = os.path.join(os.path.dirname(__file__), "inputs")
LOG = logging.getLogger("test_site_functions")


def _read(prefix):
    nnkp = Nnkp(os.path.join(INPUTS, prefix + ".nnkp"), log=LOG)
    sym = Sym(os.path.join(INPUTS, prefix + ".isym"), nnkp, log=LOG)
    return nnkp, sym, Amn(os.path.join(INPUTS, prefix + ".iamn"), nnkp, sym=sym, log=LOG)


def _copy(prefix, dest):
    for ext in ("win", "nnkp", "isym", "ieig", "iamn", "immn"):
        shutil.copy(os.path.join(INPUTS, prefix + "." + ext), dest)


def _run(tmp_path, prefix, basis, out, **flags):
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        w = Wannierize(prefix, basis=basis, output_dir=out, **flags)
        w.run()
    finally:
        os.chdir(cwd)
    return w


def test_double_group_parts_of_a_p_shell_are_the_j_states(tmp_path):
    """Sn (fcc, spinors, operations with time reversal): the p shell of the atom
    splits into j = 1/2 and j = 3/2, the states of --basis j."""
    nnkp, sym, amn = _read("Sn")
    cols = [i for i, p in enumerate(nnkp.proj) if p["l"] == 1]
    space = SiteSpace(amn, amn.projection_centers[cols[0]], None, cols)
    assert space.cutoff == 0 and len(space.keys) == len(cols)
    _copy("Sn", tmp_path)
    (tmp_path / "j.basis").write_text("Sn : p : j\n")
    b = B.read_basis(str(tmp_path / "j.basis"), nnkp, Win(str(tmp_path / "Sn"), log=LOG), log=LOG)
    j = b.matrix[np.ix_(cols, cols)]
    labels = [b.labels[c] for c in cols]
    found = []
    for q in space.parts():
        weight = np.linalg.norm(q.conj().T @ j, axis=0) ** 2
        assert np.allclose(weight, np.round(weight), atol=1e-10)
        found.append((q.shape[1], sorted(l.split()[0] for l, w in zip(labels, weight) if w > 0.5)))
    assert sorted(found) == [(2, ["j=1/2"] * 2), (4, ["j=3/2"] * 4)]


@pytest.mark.parametrize("flag", ["lsym", "lsite_sym"])
def test_bond_functions_of_gaas_from_the_as_projections(tmp_path, flag):
    """GaAs with sp3 projections on As only: one function at the bond centre
    (1/8, 1/8, 1/8), made of the As orbitals, is the hybrid pointing to the bond
    (the copies of A1, s and p along the bond, combined for the smallest spread),
    and gives the four bond centres and the minimum of the sp3 projections."""
    _copy("GaAs", tmp_path)
    (tmp_path / "bond.basis").write_text("f=0.125,0.125,0.125 : site : num=1\n")
    ref = _run(tmp_path, "GaAs", None, "ref", **{flag: True})
    w = _run(tmp_path, "GaAs", "bond.basis", "bond", **{flag: True})
    centres = np.mod(np.round(w.amn.projection_centers, 6), 1)
    expected = {(0.125, 0.125, 0.125), (0.125, 0.125, 0.625), (0.125, 0.625, 0.125), (0.625, 0.125, 0.125)}
    assert {tuple(c) for c in centres} == expected
    assert abs(np.sum(w.spreads) - np.sum(ref.spreads)) < 1e-7
    # the hybrid, not its back lobe (whose minimum is a different one, near 9.79)
    assert np.sum(w.spreads) < 7.2


def test_atom_site_functions_split_the_shells_by_symmetry(tmp_path):
    """At the As atom, four functions of its sp3 projections: A1 (s) and T2 (p)."""
    _copy("GaAs", tmp_path)
    (tmp_path / "as.basis").write_text("As : site : num=4\n")
    w = _run(tmp_path, "GaAs", "as.basis", "as", lsym=True)
    assert np.allclose(w.amn.projection_centers, 0.25)
    nnkp, sym, amn = _read("GaAs")
    parts = SiteSpace(amn, [0.25, 0.25, 0.25]).parts()
    assert sorted(q.shape[1] for q in parts) == [1, 3]


def test_site_lines_are_checked(tmp_path):
    _copy("GaAs", tmp_path)
    nnkp = Nnkp(os.path.join(INPUTS, "GaAs.nnkp"), log=LOG)
    win = Win(str(tmp_path / "GaAs"), log=LOG)
    for text, match in (("f=0,0,0 : site\n", "num="),
                        ("f=0,0,0 : site : num=1 : radius=2\n", "unknown or bad site option"),
                        ("f=0,0,0 : site : num=1 : window=1\n", "unknown or bad site option"),
                        ("Xx : site : num=1\n", "no atom")):
        (tmp_path / "x.basis").write_text(text)
        with pytest.raises(ValueError, match=match):
            B.read_basis(str(tmp_path / "x.basis"), nnkp, win, log=LOG)
    # the order of legacy-sort-ud has no meaning for functions on other centres
    _copy("Sn", tmp_path)
    (tmp_path / "x.basis").write_text("Sn : site : num=2\nSn : p : j\nlegacy-sort-ud\n")
    with pytest.raises(ValueError, match="do not combine with legacy-sort-ud"):
        B.read_basis(str(tmp_path / "x.basis"), Nnkp(os.path.join(INPUTS, "Sn.nnkp"), log=LOG),
                     Win(str(tmp_path / "Sn"), log=LOG), log=LOG)
    (tmp_path / "x.basis").write_text("As : site : num=4 : window=-100,100 : cutoff=0\n")
    req = B.read_basis(str(tmp_path / "x.basis"), nnkp, win, log=LOG).sites[0]
    assert req["num"] == 4 and req["window"] == (-100.0, 100.0) and req["cutoff"] == 0.0
    assert np.allclose(req["positions"], [[0.25, 0.25, 0.25]])
    # functions that do not divide into whole representations
    (tmp_path / "x.basis").write_text("As : site : num=2\n")
    with pytest.raises(ValueError, match="cannot be made of whole parts"):
        _run(tmp_path, "GaAs", "x.basis", "x", lsym=True)
    # num_wann of the win file must be the number of the new functions
    (tmp_path / "x.basis").write_text("f=0.125,0.125,0.125 : site : num=2 : cutoff=1.3\n")
    with pytest.raises(ValueError):
        _run(tmp_path, "GaAs", "x.basis", "x", lsym=True)
    # wannier90.x would take the centres of the win file
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        (tmp_path / "x.basis").write_text("As : site : num=4\n")
        with pytest.raises(ValueError, match="wannier90.x does not know"):
            expand_wannier_inputs.main(["--basis", "x.basis", "GaAs"])
    finally:
        os.chdir(cwd)


def test_site_lines_after_a_change_within_shells(tmp_path):
    """Sn: "Sn : p : j" first, then site lines that take the whole s and p shells:
    the functions are the j states (labelled after them, up to a phase), they span
    the space of the projections (the same Omega_I), and H(R) is that of --basis j
    in this basis up to the phases."""
    _copy("Sn", tmp_path)
    (tmp_path / "j.basis").write_text("Sn : p : j\n")
    (tmp_path / "site.basis").write_text("Sn : p : j\nSn : p : site : num=6\nSn : s : site : num=2\n")
    ref = _run(tmp_path, "Sn", "j.basis", "j", lsite_sym=True)
    w = _run(tmp_path, "Sn", "site.basis", "site", lsite_sym=True)
    assert np.isclose(w.omega_parts[0], ref.omega_parts[0], rtol=1e-10)
    labels = [l.split(") ", 1)[1] for l in w.amn.basis.labels]
    p = [l for l in labels if l.startswith("like j=")]
    assert sorted(set(l.split()[1] for l in p)) == ["j=1/2", "j=3/2"] and len(p) == 6
    # each function is its j state times a phase
    c = w.amn.basis.parts[(0, 0, 0)]
    j = ref.amn.basis.matrix
    for a, label in enumerate(labels):
        if label.startswith("like "):
            col = ref.amn.basis.labels.index(label[len("like "):])
            assert np.isclose(abs(np.vdot(j[:, col], c[:, a])), 1, atol=1e-8)


def test_translations_reach_the_cutoff_in_a_skew_cell():
    """All lattice vectors within the radius, also far from the componentwise guess."""
    from symwannier.site_functions import _translations
    a = np.array([[1, 0, 0], [10, 0.001, 0], [0, 0, 1.0]])
    d = np.array([0.5, 0.5, 0])
    dist = {tuple(R): np.linalg.norm((R - d) @ a) for R in _translations(a, d, 2.5)}
    assert np.isclose(min(dist.values()), 0.5) and dist[(-5, 1, 0)] == min(dist.values())
    cubic = {tuple(R) for R in _translations(np.eye(3), np.zeros(3), 3.0)}
    assert (3, 0, 0) in cubic and (-3, 0, 0) in cubic


def test_functions_of_several_cells_keep_the_symmetry_of_amn():
    """GaAs bond functions from the As orbitals of many cells (cutoff 4 Angstrom), with
    operations with time reversal: the rotation matrices of the new functions keep
    Amn as symmetric under G_k as the projections are."""
    nnkp, sym, plain = _read("GaAs")
    assert np.sum(sym.t_rev) > 0
    from symwannier.site_functions import site_functions
    from symwannier.eig import Eig
    eig = Eig(os.path.join(INPUTS, "GaAs.ieig"), sym=sym, log=LOG).eig
    bc, _ = site_functions(plain, eig, [0.125] * 3, 1, cutoff=4.0)
    assert len(bc.parts) > 4
    amn = Amn(os.path.join(INPUTS, "GaAs.iamn"), nnkp, sym=sym, log=LOG, basis=bc)
    raw = Amn(os.path.join(INPUTS, "GaAs.iamn"), nnkp, log=LOG).amn
    dev0 = plain.check_symmetry_Gk(raw)
    dev = amn.check_symmetry_Gk(bc.apply_amn(raw, sym.irr_kpoints))
    assert dev0 < 1e-6 and dev < 1e-6


def test_translations_of_a_needle_cell():
    """A cell with one very short vector: the volume estimate is small, but there are
    2e7 lattice vectors within 1 Angstrom; the enumeration stops at 1e6."""
    from symwannier.site_functions import _translations
    with pytest.raises(ValueError, match="not reasonable"):
        _translations(np.diag([10, 1e-7, 10.0]), np.zeros(3), 1.0)


def test_translations_of_a_nearly_singular_cell():
    """A cell of volume 1e-8 A^3 (its Gram matrix is not positive definite in double
    precision) holds ~5e7 lattice vectors within 0.5 A: refused, not enumerated."""
    from symwannier.site_functions import _translations
    a = np.array([[1, 0, 0], [10, 1e-8, 0], [0, 0, 1.0]])
    with pytest.raises(ValueError, match="not reasonable"):
        _translations(a, np.zeros(3), 0.5)
    # QR instead of Cholesky of a a^T: a moderately skew cell still works
    a = np.array([[1, 0, 0], [10, 1e-3, 0], [0, 0, 1.0]])
    found = {tuple(R) for R in _translations(a, np.zeros(3), 0.05)}
    assert (0, 0, 0) in found and (-10, 1, 0) in found     # |(-10, 1, 0) a| = 0.001
    assert all(np.linalg.norm(np.array(R) @ a) <= 0.05 + 1e-12 for R in found)
    assert len(found) == 2 * int(0.05 / 0.001) + 1          # the multiples of (-10, 1, 0)


def _copy_diamond(dest, num_wann, extra=""):
    for ext in ("nnkp", "isym", "ieig", "iamn.gz", "immn.gz"):
        shutil.copy(os.path.join(INPUTS, "diamond_sp." + ext), dest / ("d." + ext))
    win = open(os.path.join(INPUTS, "diamond_sp.win")).read()
    win = win.replace("num_wann = 8", "num_wann = {}".format(num_wann))
    (dest / "d.win").write_text(win + extra)


def test_bond_functions_of_diamond_from_larger_clusters(tmp_path):
    """Bond functions for the valence bands (4 of the 8), from the C s, p projections
    within 0.7 (the two atoms of the bond) and 2.6 Angstrom (80 projections, 9
    copies of A1g): the larger cluster starts from the choice of the smaller ones
    and reaches the same minimum, Omega = 2.60672078 (that of s projections at the
    bond centres)."""
    _copy_diamond(tmp_path, 4, "dis_froz_max = 20.0\ndis_win_max = 20.0\n")
    omegas = []
    for cutoff in ("", " : cutoff=2.6"):
        (tmp_path / "b.basis").write_text("f=0,0,0 : site : num=1 : window=-100,20" + cutoff + "\n")
        w = _run(tmp_path, "d", "b.basis", "b", lsite_sym=True)
        omegas.append(np.sum(w.spreads))
    assert np.allclose(omegas, 2.60672078, atol=1e-7)


def test_functions_at_an_empty_tetrahedral_site(tmp_path):
    """All 8 bands from 4 functions at each tetrahedral interstitial (no atom, site
    group Td): s and p (A1 + T2), not A1 + E + A1, which a choice part by part
    by the gain alone would take."""
    _copy_diamond(tmp_path, 8)
    (tmp_path / "t.basis").write_text("f=0.375,0.375,0.375 : site : num=4\n")
    w = _run(tmp_path, "d", "t.basis", "t", lsite_sym=True)
    centres = {tuple(c) for c in np.round(np.mod(w.amn.projection_centers, 1), 6)}
    assert centres == {(0.375, 0.375, 0.375), (0.625, 0.625, 0.625)}
    # the representation of the site group on the 4 functions of one centre, from
    # their characters: A1 once and one other representation once (T2, 3 dimensions)
    rot, sym = w.amn.rotmat(), w.sym
    pos = w.amn.projection_centers
    home = [a for a in range(8) if np.allclose(pos[a], pos[0])]
    chars = []
    for g in range(sym.nsym):
        if sym.t_rev[g] == 1:
            continue    # antiunitary: its trace depends on the phases of the basis
        L = sym.apply_r(g, pos[0]) - pos[0]
        if np.allclose(L, np.round(L), atol=1e-6):
            chars.append(np.trace(rot[g][np.ix_(home, home)]).real)
    chars = np.array(chars)
    assert len(home) == 4 and len(chars) == 24                    # Td
    assert np.isclose(np.mean(chars), 1)                          # A1 once
    assert np.isclose(np.mean(chars ** 2), 2)                     # two irreps, once each
    assert np.sum(w.spreads) < 14


def test_complex_combinations_without_time_reversal(tmp_path):
    """Without an antiunitary operation in the site group the copies of a
    representation combine with complex coefficients. GaAs with the unitary
    operations only (a proxy of Amn): the bond function is the same hybrid as with
    the whole group, up to a phase."""
    import copy
    from types import SimpleNamespace
    from symwannier.eig import Eig
    from symwannier.site_functions import site_functions
    _copy("GaAs", tmp_path)
    w = _run(tmp_path, "GaAs", None, "ref", lsym=True)
    nnkp, sym, amn = _read("GaAs")
    eig = Eig(os.path.join(INPUTS, "GaAs.ieig"), sym=sym, log=LOG).eig
    whole, _ = site_functions(amn, eig, [0.125] * 3, 1, spread=w._trial_spread)
    keep = np.nonzero(np.asarray(sym.t_rev) == 0)[0]
    unitary = copy.copy(sym)
    unitary.s, unitary.ft = np.asarray(sym.s)[keep], np.asarray(sym.ft)[keep]
    unitary.t_rev, unitary.nsym = np.asarray(sym.t_rev)[keep], len(keep)
    rot = amn.rotmat()
    shifts = amn._lattice_shifts(rot, amn.projection_centers)
    proxy = SimpleNamespace(sym=unitary, nnkp=nnkp, amn=amn.amn, projection_centers=amn.projection_centers,
                            rotmat=lambda: rot[keep], _lattice_shifts=lambda r, pos: shifts[keep])
    assert not any(SiteSpace(proxy, [0.125] * 3).anti)
    part, _ = site_functions(proxy, eig, [0.125] * 3, 1, spread=w._trial_spread)
    for a in range(4):
        c1 = whole.parts[(0, 0, 0)][:, a]
        b = int(np.argmin(np.linalg.norm(part.new_centers - whole.new_centers[a], axis=1)))
        c2 = part.parts[(0, 0, 0)][:, b]
        assert np.isclose(abs(np.vdot(c1, c2)) / np.linalg.norm(c1) / np.linalg.norm(c2), 1, atol=1e-4)


def test_complex_combinations_on_an_orbit_with_time_reversal():
    """A magnetic group (the rotations of GaAs, and its other operations times time
    reversal) and a general position: no antiunitary operation fixes the centre, so
    that the copies combine with complex coefficients, but some reach other centres
    of the orbit, which then carry the conjugate coefficients. The score of the
    choice must be that of the functions built."""
    import copy
    from types import SimpleNamespace
    from symwannier.eig import Eig
    from symwannier.site_functions import site_functions
    nnkp, sym, amn = _read("GaAs")
    eig = Eig(os.path.join(INPUTS, "GaAs.ieig"), sym=sym, log=LOG).eig
    det = np.array([np.linalg.det(s) for s in sym.s])
    t_rev = np.asarray(sym.t_rev)
    keep = np.nonzero(((t_rev == 0) & (det > 0)) | ((t_rev == 1) & (det < 0)))[0]
    assert len(keep) == 24
    magnetic = copy.copy(sym)
    magnetic.s, magnetic.ft = np.asarray(sym.s)[keep], np.asarray(sym.ft)[keep]
    magnetic.t_rev, magnetic.nsym = t_rev[keep], len(keep)
    rot = amn.rotmat()
    shifts = amn._lattice_shifts(rot, amn.projection_centers)
    proxy = SimpleNamespace(sym=magnetic, nnkp=nnkp, amn=amn.amn, projection_centers=amn.projection_centers,
                            rotmat=lambda: rot[keep], _lattice_shifts=lambda r, pos: shifts[keep])
    centre = [0.31, 0.27, 0.22]
    space = SiteSpace(proxy, centre)
    assert not any(space.anti) and len(space.keys) > 1
    bc, report = site_functions(proxy, eig, centre, 1)
    assert bc.num_wann == 24 and np.sum(magnetic.t_rev) > 0
    a = bc.apply_amn(amn.amn, nnkp.kpoints)
    built = np.sum(np.linalg.svd(a, compute_uv=False)) / len(nnkp.kpoints)
    assert np.isclose(report["chosen"][0][1] * 24, built, rtol=1e-8)
    # the coefficients found are complex indeed (otherwise this would test nothing)
    c = np.concatenate([p.ravel() for p in bc.parts.values()])
    assert np.abs(c.imag).max() > 1e-3
