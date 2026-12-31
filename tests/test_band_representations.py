"""symwannier find-targets: band representations that match the bands of a run."""
import copy
import itertools
import json
import logging
import os
import re
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
import pytest

from symwannier import band_representations
from symwannier.band_representations import (TargetSearch, choose_target, connected, find_targets, main, orbit,
                                             shell_representations, site_operations,
                                             site_representations, special_positions, valence_shells)
from symwannier.make_nnkp import Projection, make_nnkp
from symwannier.nnkp import Nnkp
from symwannier.orbitals import operation_matrices, rotation_matrices
from symwannier.spectral import SpectralError
from symwannier.sym import Sym
from symwannier.wannierize import Wannierize
from symwannier.wannierize import main as wannierize_main

LOG = logging.getLogger("test_band_representations")


# ---- a model with the space group F222 and time reversal

A = np.array([[0, 1.2, 1.5], [1.0, 0, 1.5], [1.0, 1.2, 0]]) * 2
SITE_A, SITE_B = np.zeros(3), np.full(3, 0.5)       # 4a, and 4b at (1/2, 1/2, 1/2)


def f222(path, mass, n=4):
    """Files of the lower band of two s functions, on 4a and 4b, with energies -mass and
    +mass, coupled along the three axes. For mass > 0 the Wannier function sits on 4a,
    for mass < 0 on 4b; its representations are the same at every k-point."""
    rot = [np.diag(x) for x in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]
    s = [np.round(A @ o @ np.linalg.inv(A)).astype(int) for o in rot] * 2
    trev = [0] * 4 + [1] * 4
    ks = [np.array(k) / n for k in itertools.product(range(n), repeat=3)]
    irr = []
    for k in ks:
        images = [x @ np.array([k]).T for x in s]
        if not any(np.allclose(sg * x[:, 0] - q, np.round(sg * x[:, 0] - q))
                   for q in irr for x in images for sg in (1, -1)):
            irr.append(k)
    fmt = lambda x: "".join("{:20.12f}".format(v) for v in x)
    (path / "x.win").write_text(
        "num_wann = 1\nspinors = .false.\nmp_grid = {0} {0} {0}\nbegin unit_cell_cart\n{1}\nend unit_cell_cart\n"
        "begin projections\nf=0,0,0:s\nend projections\nbegin kpoints\n{2}\nend kpoints\n".format(
            n, "\n".join(fmt(x) for x in A), "\n".join(fmt(k) for k in ks)))
    make_nnkp(str(path / "x"), log=LOG)
    nnkp = Nnkp(str(path / "x.nnkp"), log=LOG)
    sites = np.array([SITE_A, SITE_B])
    steps = np.array([[a, 0, 0] for a in (1, -1)] + [[0, a, 0] for a in (1, -1)]
                     + [[0, 0, a] for a in (1, -1)]) * np.array([2.0, 2.4, 3.0])
    # 4a + step is a 4b site: step = SITE_B + R
    cells = steps @ np.linalg.inv(A) - SITE_B
    assert np.allclose(cells, np.round(cells))

    def lower(k):
        # periodic gauge: Bloch sums without the positions in the cell
        f = -0.3 * np.sum(np.array([1, 1, .9, .9, .8, .8]) * np.exp(2j*np.pi * cells @ k))
        return np.linalg.eigh(np.array([[-mass, f], [np.conj(f), mass]]))[1][:, :1]

    def rotation(g, k):
        """W of the two functions: a phase of the lattice shift."""
        shift = np.round(sites @ s[g] - sites)
        return np.diag(np.exp(-2j*np.pi * shift @ k))

    v = [lower(k) for k in irr]

    def full(k):
        for g in range(8):
            for i, q in enumerate(irr):
                x = s[g] @ q * (-1 if trev[g] else 1)
                if np.allclose(x - k, np.round(x - k)):
                    a = np.conj(v[i].T) @ rotation(g, q)
                    return np.conj((np.conj(a) if trev[g] else a).T)

    with open(path / "x.isym", "w") as fp:
        fp.write(" F222\n 8 0\n")
        for g in range(8):
            fp.write("op\n" + "\n".join(" ".join(map(str, r)) for r in s[g])
                     + "\n0.0 0.0 0.0\n{}\n{}\n".format(trev[g], g + 1))
        fp.write("\nK points\n{}\n".format(len(irr)) + "\n".join(fmt(k) for k in irr) + "\n")
        blocks = []
        for i, k in enumerate(irr):
            for g in range(8):
                w = rotation(g, k)
                right = np.conj(v[i]) if trev[g] else v[i]
                d = np.conj(v[i].T) @ (w.T if trev[g] else np.conj(w).T) @ right
                if abs(d[0, 0]) > 1e-6:
                    blocks.append("{} {} 1\n1 1 {:.15f} {:.15f}".format(i+1, g+1, d[0, 0].real, d[0, 0].imag))
        fp.write("\nRepresentation matrix\n1 {}\n".format(len(blocks)) + "\n".join(blocks) + "\n")
        fp.write("\nRotation matrix\n1\n" + "".join("{} 1\n1 1 1.0 0.0\n".format(g + 1) for g in range(8)))
    with open(path / "x.immn", "w") as fp:
        fp.write("F222\n1 {} {}\n".format(len(irr), nnkp.nb))
        for i, k in enumerate(irr):
            for b in nnkp.bvec:         # in the order of the first k-point
                kb = k + b @ np.linalg.inv(nnkp.b)
                j = int(np.argmin([np.linalg.norm(kb - q - np.round(kb - q)) for q in nnkp.kpoints]))
                m = np.conj(v[i].T) @ np.diag(np.exp(-1j * (sites @ A) @ b)) @ full(nnkp.kpoints[j])
                g = np.round(kb - nnkp.kpoints[j]).astype(int)
                fp.write("{} {} {} {} {}\n{:.12f} {:.12f}\n".format(i+1, j+1, *g, m[0, 0].real, m[0, 0].imag))
    with open(path / "x.ieig", "w") as fp:
        fp.write("".join("1 {} 0.0\n".format(i + 1) for i in range(len(irr))))
    return str(path / "x")


@pytest.mark.parametrize("mass", [1.0, -1.0])
def test_f222_centers_with_the_same_representations(mass, tmp_path):
    """The representations at the k-points allow both sites; the localization tells which
    one is the center of the Wannier function."""
    search, results = find_targets(f222(tmp_path, mass), refine=10, localized=False, log=LOG)
    assert len(search.positions) == 4
    where = {tuple(np.round(x, 3) % 1): len([r for r in search.representations if np.allclose(r.position, x)])
             for _, x in search.positions}
    assert where[(0, 0, 0)] == where[(0.5, 0.5, 0.5)] == 1
    assert where[(0.25, 0.25, 0.25)] == where[(0.75, 0.75, 0.75)] == 0
    assert len(results) == 2
    assert results[0]["name"].startswith("(0 0 0)" if mass > 0 else "(0.5 0.5 0.5)")
    first, second = results
    assert first["min_singular_value"] > 0.8 and first["localization"] < 0.5
    # the other site: far less localized, or no function at all
    assert not second["possible"] or (second["localization"] > 3 * first["localization"])


# ---- representations of the sites

@pytest.mark.parametrize("material", ["GaAs", "GaAs_soc", "diamond", "Sb"])
def test_operation_matrices_are_those_of_projections(material, test_data_dir):
    nnkp = Nnkp(str(test_data_dir / f"{material}.nnkp"), log=LOG)
    sym = Sym(str(test_data_dir / f"{material}.isym"), nnkp, log=LOG)
    ang, spin = operation_matrices(sym, nnkp.a)
    site = nnkp.nw2r[0]
    spins = [1, -1] if sym.spinors else [None]
    projs = [Projection(x, 1, m, np.array([0, 0, 1.]), np.array([1., 0, 0]), 1, 1.0, s, np.array([0, 0, 1.]))
             for x in orbit(sym, site)[0] for m in (1, 2, 3) for s in spins]
    rotmat, centers = rotation_matrices(projs, sym, nnkp.a)
    n = 3 * len(spins)
    for g in range(sym.nsym):
        d = ang[g][1:4, 1:4] if spin is None else np.kron(ang[g][1:4, 1:4], spin[g])
        i = [i for i in range(0, len(projs), n) if np.max(np.abs(rotmat[g, i:i+n, :n])) > 1e-6][0]
        assert np.allclose(rotmat[g, i:i+n, :n], d, atol=1e-6)


def test_special_positions_of_diamond(test_data_dir):
    """8a and 8b (the atoms and the empty tetrahedral sites), 16c and 16d."""
    nnkp = Nnkp(str(test_data_dir / "diamond.nnkp"), log=LOG)
    sym = Sym(str(test_data_dir / "diamond.isym"), nnkp, log=LOG)
    x = special_positions(sym)
    assert [len(orbit(sym, p)[0]) for p in x] == [2, 2, 4, 4]
    reps = site_representations(sym, x[0], operation_matrices(sym, nnkp.a), nnkp.a)
    # Td: A1, T2, E, T1 (f); A2 begins with l = 6 and is not found
    assert [r.dim for r in reps] == [1, 3, 2, 3]
    assert [r.label for r in reps][:3] == ["s", "p", "dz2,dx2-y2"]
    for r in reps:
        for g in range(sym.nsym):
            assert np.allclose(np.conj(r.rotmat[g].T) @ r.rotmat[g], np.eye(len(r.centers)), atol=1e-6)


# ---- the search

@pytest.mark.parametrize("material, best, omega", [
    ("diamond", "4 (0 0.5 0): s", 2.331809), ("GaAs", "As: s + p", 10.133047),
    ("graphene", "2 C: pz; 3 (0.6667 0.8333 0): s", None),
    ("Sn", "Sn: s + p", None)])
def test_known_materials(material, best, omega, copy_inputs, tmp_path):
    copy_inputs(material, tmp_path)
    search, results = find_targets(str(tmp_path / material), localized=False, log=LOG)
    names = [r["name"] for r in results]
    assert sorted(names[0]) == sorted(best)
    assert results[0]["possible"]
    if omega is not None:
        assert np.isclose(results[0]["omega_start"], omega, atol=1e-4)
    # by Omega, and each fulfils the condition at every k-point
    assert np.all(np.diff([r["omega_start"] for r in results if r["possible"]]) >= 0)
    for counts in search.combinations(10):
        m = sum(n * r.multiplicities for n, r in zip(counts, search.representations))
        assert np.all(m >= search.bands.lower) and np.all(m <= search.bands.upper)
        assert sum(n * len(r.centers) for n, r in zip(counts, search.representations)) == search.num_wann
    if material == "diamond":
        assert len(results) == 1        # not the atoms


def shifted(sym, origin):
    """The same group with another origin: r -> r + origin."""
    out = copy.copy(sym)
    out.ft = np.array([origin @ s - origin + f for s, f in zip(sym.s, sym.ft)])
    return out


@pytest.mark.parametrize("material", ["diamond", "GaAs", "Sn", "graphene", "f222"])
def test_special_positions_for_any_origin(material, test_data_dir, tmp_path):
    prefix = f222(tmp_path, 1.0) if material == "f222" else str(test_data_dir / material)
    nnkp = Nnkp(prefix + ".nnkp", log=LOG)
    sym = Sym(prefix + ".isym", nnkp, log=LOG)
    origin = np.array([0.2, 0.137, 0.41])
    moved = shifted(sym, origin)
    a, b = special_positions(sym), special_positions(moved)
    assert len(a) == len(b) > 0
    for x in b:
        assert len(site_operations(moved, x)) == len(site_operations(sym, x - origin)) > 1
        assert any(np.any(np.all(np.abs((y @ sym.s - sym.ft) - (x - origin)
                                        - np.round((y @ sym.s - sym.ft) - (x - origin))) < 1e-4, axis=1))
                   for y in a)


def test_what_ends_the_search(copy_inputs, tmp_path, monkeypatch, capsys):
    """An incomplete or a failed search is not reported as "none"."""
    copy_inputs("graphene", tmp_path)
    prefix = str(tmp_path / "graphene")
    with pytest.raises(ValueError, match="frozen window holds up to"):
        TargetSearch(prefix, num_wann=1)
    copy_inputs("GaAs", tmp_path)
    prefix = str(tmp_path / "GaAs")
    search = TargetSearch(prefix)
    assert not search.limited
    monkeypatch.setattr(TargetSearch, "max_copies", 0)
    assert TargetSearch(prefix).limited
    main([prefix])
    out = capsys.readouterr().out
    assert "not complete" in out and "not a sum" not in out
    monkeypatch.undo()
    monkeypatch.setattr(band_representations, "milp",
                        lambda *a, **k: SimpleNamespace(success=False, status=4, message="numerical"))
    with pytest.raises(RuntimeError, match="numerical"):
        search.combinations()


def test_labels_are_different(copy_inputs, tmp_path):
    copy_inputs("Sn", tmp_path)
    search = TargetSearch(str(tmp_path / "Sn"))
    names = [(tuple(r.position), r.label) for r in search.representations]
    assert len(set(names)) == len(names)


def test_more_positions_and_functions(copy_inputs, tmp_path):
    """The bond centers of GaAs are not isolated special positions, but can be given; one
    function: the lowest band."""
    copy_inputs("GaAs", tmp_path)
    prefix = str(tmp_path / "GaAs")
    _, results = find_targets(prefix, positions=[("", [.125, .125, .125])], log=LOG)
    assert results[0]["name"] == "4 (0.125 0.125 0.125): s"
    assert np.isclose(results[0]["omega_start"], 7.162649, atol=1e-4)
    search = TargetSearch(prefix, num_wann=1)
    assert search.num_wann == 1 and search.combinations(1)


def test_names_of_one_element_on_several_positions(copy_inputs, tmp_path):
    """The position is given where the element alone does not tell it."""
    copy_inputs("GaAs", tmp_path)
    prefix = str(tmp_path / "GaAs")
    _, results = find_targets(prefix, positions=[("As", [.125, .125, .125])], num=30, log=LOG)
    names = " | ".join(r["name"] for r in results)
    assert "4 As (0.125 0.125 0.125): s" in names and "As (0.25 0.25 0.25): s + p" in names
    assert "Ga: " in names and "As: " not in names


@pytest.mark.parametrize("level", ["INFO", "CRITICAL"])
def test_no_functions_is_a_message_not_a_traceback(copy_inputs, tmp_path, level):
    """In a process of its own: pytest's log handlers replace those of the command."""
    copy_inputs("diamond", tmp_path)
    r = subprocess.run([sys.executable, "-c", "from symwannier.cli import main; main()",
                        "wannierize", "-S", "--auto", "atoms", "--log-level", level, "diamond"], cwd=tmp_path,
                       env=dict(os.environ, PYTHONPATH=os.pathsep.join(sys.path)),
                       capture_output=True, text=True, timeout=120)
    assert r.returncode == 1
    log = (tmp_path / "symwan_sa" / "diamond.log").read_text()
    for text in (r.stderr, log) if level == "INFO" else (r.stderr,):
        assert "ERROR: the bands have no 4 Wannier functions" in text and "Traceback" not in text


def test_command(copy_inputs, tmp_path, capsys):
    """The file written is read by compare-targets."""
    from symwannier.targets import compare_targets, read_targets
    copy_inputs("GaAs", tmp_path)
    prefix = str(tmp_path / "GaAs")
    main(["--max", "2", "-o", str(tmp_path / "list"), "--json", str(tmp_path / "out.json"), prefix])
    out = capsys.readouterr().out
    assert "As: s + p" in out and "there may be more" in out
    results = json.loads((tmp_path / "out.json").read_text())
    again = compare_targets(prefix, read_targets(tmp_path / "list"))
    assert len(again) == len(results) == 2
    for a, b in zip(again, results):
        assert np.isclose(a["omega_start"], b["omega_start"], atol=1e-4)
        assert np.isclose(a["localization"], b["localization"], atol=1e-5)
    with pytest.raises(SystemExit):
        main(["--position", "1,2", prefix])


def test_all_copies_are_found(copy_inputs, tmp_path):
    """With antiunitary operations the eigenfunctions come in pairs C, iC, of which one counts:
    as many copies as asked for all the same."""
    copy_inputs("Fe_atom_proj", tmp_path)
    search = TargetSearch(str(tmp_path / "Fe_atom_proj"), atoms_only=True, log=LOG)
    assert not search.limited
    for r in search.representations:
        m = r.multiplicities > 0
        copies = min(np.min(search.bands.upper[m] // r.multiplicities[m]), search.num_wann // len(r.centers))
        assert len(r.values) == min(copies, search.max_copies)


# ---- targets as text, and wannierize --auto

@pytest.mark.parametrize("material", ["GaAs_soc", "Sb", "Ni_atom_proj", "Fe_atom_proj"])
def test_lines_are_the_same_target(material, copy_inputs, tmp_path):
    copy_inputs(material, tmp_path)
    search = TargetSearch(str(tmp_path / material), atoms_only=True, log=LOG)
    parts = 0
    for counts in search.combinations(2):
        text, lines = search.describe(counts)
        parts += any("rep=" in line for line in lines)
        a, b = search.compare(text, functions=search.functions(counts)), search.compare(text, lines)
        assert a["possible"] and b["num_wann"] == search.num_wann
        assert np.isclose(a["localization"], b["localization"], atol=1e-5)
        assert np.isclose(a["min_singular_value"], b["min_singular_value"], atol=1e-3)
    if material in ("GaAs_soc", "Fe_atom_proj"):        # p1/2 or p3/2 only
        assert parts


@pytest.mark.parametrize("material", ["GaAs_soc", "Fe_atom_proj", "graphene"])
def test_numbers_of_representations(material, test_data_dir):
    """rep=N does not depend on the order of the operations, nor on the signs of their spin
    parts or on random numbers."""
    nnkp = Nnkp(str(test_data_dir / (material + ".nnkp")), log=LOG)
    sym = Sym(str(test_data_dir / (material + ".isym")), nnkp, log=LOG)
    harmonics = operation_matrices(sym, nnkp.a)
    rng = np.random.default_rng(5)
    order = rng.permutation(sym.nsym)
    other = copy.copy(sym)
    other.s, other.ft, other.t_rev = sym.s[order], sym.ft[order], sym.t_rev[order]
    sign = np.where(rng.random(sym.nsym) < 0.5, -1, 1)
    ang, spin = harmonics
    mixed = ang[order], None if spin is None else (spin * sign[:, None, None])[order]
    x = np.array([1/3, 2/3, 0]) if material == "graphene" else np.zeros(3)
    for shell in range(4):
        a = shell_representations(sym, x, shell, harmonics, nnkp.a)
        b = shell_representations(other, x, shell, mixed, nnkp.a, seed=99)
        assert len(a) == len(b)
        for (_, c), (_, d) in zip(a, b):
            assert len(c) == len(d)
            p, q = np.hstack(c), np.hstack(d)
            assert np.allclose(p @ np.conj(p.T), q @ np.conj(q.T), atol=1e-6)


def test_auto_atoms(copy_inputs, tmp_path):
    """The functions of the projections on the atoms, without giving them; the file written
    gives the same run. No bonds if the atoms are not possible."""
    copy_inputs("Sn", tmp_path)
    prefix = str(tmp_path / "Sn")
    win = tmp_path / "Sn.win"
    win.write_text(re.sub(r"(\bnum_iter *=) *0", r"\1 100", win.read_text()))
    (tmp_path / "Sn.iamn").unlink()
    wannierize_main(["-S", "--auto", "atoms", prefix])
    data = json.loads((tmp_path / "symwan_sa" / "Sn.json").read_text())
    assert np.isclose(data["spread"]["omega"], 17.9811, atol=1e-3)
    assert data["parameters"]["initial_projections"] == "--auto atoms"
    assert data["initial_projections"]["search"][0]["name"] == "Sn: s + p"
    assert data["initial_projections"]["max_center_shift"] < 1e-3
    target = tmp_path / "list"
    target.write_text((tmp_path / "symwan_sa" / "Sn.targets").read_text())
    wannierize_main(["-S", "--target", "{}:1".format(target), prefix])
    again = json.loads((tmp_path / "symwan_sa" / "Sn.json").read_text())
    assert np.isclose(again["spread"]["omega"], data["spread"]["omega"], atol=1e-6)
    copy_inputs("diamond", tmp_path)
    with pytest.raises(SpectralError, match="no 4 Wannier functions with their centers on the atoms"):
        Wannierize(str(tmp_path / "diamond"), lsite_sym=True, auto="atoms")


def test_auto_free(copy_inputs, tmp_path):
    """The bond centers of GaAs, at no special position; without -S no target is needed."""
    copy_inputs("GaAs", tmp_path)
    prefix = str(tmp_path / "GaAs")
    w = Wannierize(prefix, lsite_sym=True, auto="free", refine=1)
    w.run()
    assert np.isclose(sum(w.omega_parts), 7.160577, atol=1e-5)
    results = w._target_results
    # the best on the atoms is minimized, too
    assert [r["refined"] for r in results[:3]] == [True, True, False]
    assert results[1]["name"] == "As: s + p"
    assert Wannierize(prefix, lsym=True, auto="free")._target_results is None
    # that on the atoms is the one --atoms-only and auto atoms take
    _, results = find_targets(prefix, num=5, refine=1, localized=False, log=LOG)
    atoms = find_targets(prefix, num=5, atoms_only=True, log=LOG)[1]
    assert atoms[0]["name"] in [r["name"] for r in results if r["refined"]]
    # more than the default number of combinations
    _, results = find_targets(prefix, num=1, refine=2, localized=False, log=LOG)
    assert sum(r["refined"] for r in results) == 2


def test_order_of_targets_on_the_atoms(copy_inputs, tmp_path):
    """By the spread about the atoms, not by Omega, which functions away from them can lower."""
    copy_inputs("Ni_atom_proj", tmp_path)
    prefix = str(tmp_path / "Ni_atom_proj")
    _, results = find_targets(prefix, atoms_only=True, log=LOG)
    values = [r["localization_orthonormal"] for r in results if r["possible"]]
    assert values == sorted(values) and not any(r["refined"] for r in results)
    assert results[0]["name"] == "Ni: s + p + d"
    assert all(r["localization_orthonormal"] > r["localization"] - 1e-6 for r in results if r["possible"])


def test_order_of_minimized_targets():
    def r(omega, v, status="converged"):
        return {"possible": True, "omega": omega, "localization": v, "status": status}
    a, b, c, d = r(3.0, 2.0), r(3.0002, 1.0), r(2.0, 3.0, "asymmetric subspace"), r(2.5, 4.0)
    no = {"possible": False}
    assert band_representations._by_omega([no, a, b, c, d]) == [d, b, a, c, no]


@pytest.mark.parametrize("args", [
    ["--refine", "2", "-S"], ["--refine", "2", "-s", "--auto", "free"], ["--amn", "--auto", "free"],
    ["--auto"], ["--export-amn"]])
def test_refused_command_lines(args):
    with pytest.raises(SystemExit):
        wannierize_main(args + ["prefix"])


# ---- positions of the most localized functions

@pytest.mark.parametrize("material", ["diamond", "GaAs"])
def test_localized_positions_are_bond_centers(material, copy_inputs, tmp_path):
    copy_inputs(material, tmp_path)
    search = TargetSearch(str(tmp_path / material), 4, localized=True, log=LOG)
    sym = search.sym
    found = band_representations.localized_positions(search.mmn0, search.kb2k, search.nnkp, sym, starts=5)
    assert len(found) == 1
    assert len(orbit(sym, found[0][1])[0]) == 4
    added = [x for name, x in search.positions if name == "*"]
    if material == "diamond":       # a special position, found without it
        assert not added
        assert any(connected(sym, found[0][1], x) for _, x in search.positions)
    else:                           # on the line between Ga and As
        assert len(added) == 1
        assert any(r.name == "*" for r in search.representations)


def test_connected_positions(test_data_dir):
    nnkp = Nnkp(str(test_data_dir / "GaAs.nnkp"), log=LOG)
    sym = Sym(str(test_data_dir / "GaAs.isym"), nnkp, log=LOG)
    line = np.array([1.0, 1, 1])
    assert connected(sym, 0.13 * line, 0.2 * line)
    assert not connected(sym, 0.13 * line, 0 * line)            # Ga
    assert connected(sym, np.array([0.11, 0.23, 0.37]), np.array([0.31, 0.12, 0.05]))   # general
    assert not connected(sym, np.array([0.11, 0.23, 0.37]), 0.13 * line)


def test_localized_positions_of_f222(tmp_path):
    """The two sites of F222 without giving them."""
    for mass, site in ((0.3, SITE_A), (-0.3, SITE_B)):
        search = TargetSearch(f222(tmp_path, mass), log=LOG)
        found = band_representations.localized_positions(search.mmn0, search.kb2k, search.nnkp,
                                                         search.sym, starts=5)
        assert len(found) == 1
        d = found[0][1] - site
        assert np.allclose(d, np.round(d), atol=1e-6)


@pytest.mark.parametrize("height, at, slope, expected", [
    (lambda t: (np.sum(t**2) - 0.04**2)**2 * 1e4, 0.04, 0, [0.02, 0, 0]),   # minima at |t| = 0.04 Ang
    (lambda t: np.sum(t**2), 1e-4, 0, [0, 0, 0]),       # at the inversion center: exactly there
    (lambda t: np.sum(t**2), 0.5, 1, None)])            # not a minimum: left out
def test_minima_next_to_a_symmetric_position(height, at, slope, expected, monkeypatch):
    sym = SimpleNamespace(nsym=2, s=np.array([np.eye(3), -np.eye(3)]), ft=np.zeros((2, 3)))
    sym.apply_r = lambda g, r: r @ sym.s[g] - sym.ft[g]
    nnkp = SimpleNamespace(a=np.eye(3) * 2.0, bvec=np.zeros((0, 3)))
    x = np.array([at, 0, 0])
    monkeypatch.setattr(band_representations, "link_weights", lambda n: (np.zeros(0), True))
    monkeypatch.setattr(band_representations, "lowest_functions",
                        lambda m, kb, w, b, t, *args, **kw: (np.array([height(t)]), np.zeros((1, 1, 1))))
    monkeypatch.setattr(band_representations, "BlockLocalization", lambda *args: None)
    monkeypatch.setattr(band_representations, "_descend",
                        lambda solver, sym, points, a: (points, np.zeros((1, 1, 1, 1))))
    monkeypatch.setattr(band_representations, "minimize", lambda f, x0, **kw: SimpleNamespace(
        x=x, fun=height(x), jac=np.full(3, float(slope))))
    found = band_representations.localized_positions(
        np.zeros((1, 0, 1, 1)), np.zeros((1, 0), dtype=int), nnkp, sym, starts=1)
    if expected is None:
        assert not found
    else:
        assert np.allclose(found[0][1], expected, atol=1e-12)


def _without_num_wann(copy_inputs, tmp_path, material, froz_max=None):
    copy_inputs(material, tmp_path)
    win = tmp_path / (material + ".win")
    text = re.sub(r"(?im)^ *(num_wann|dis_froz_proj)\b.*$", "", win.read_text())
    if froz_max is not None:
        text = re.sub(r"(?im)^ *dis_froz_max\b.*$", "dis_froz_max = {}".format(froz_max), text)
    win.write_text(text)
    return str(tmp_path / material)


@pytest.mark.parametrize("material, froz_max, num_wann, name", [
    ("Ni_atom_proj", None, 9, "Ni: s + p + d"),
    ("Ni_atom_proj", 12, 9, "Ni: s + p + d"),       # s + d have the representations, too
    ("Sb", None, 8, "2 Sb: s + p"),
    ("Sb", 3, 8, "2 Sb: s + p"),                    # 6 with a part of the p shell
    ("Sn", None, 8, "Sn: s + p"),
    ("Sn", 12, 12, "Sn: s + p + d:rep=2 (4 of 10)"),        # no whole shells
    ("GaAs", None, 4, "As: s + p")])
def test_number_of_functions(copy_inputs, tmp_path, material, froz_max, num_wann, name):
    prefix = _without_num_wann(copy_inputs, tmp_path, material, froz_max)
    results = choose_target(prefix, atoms_only=True)
    assert (results[0]["num_wann"], results[0]["name"]) == (num_wann, name)
    assert all(r["num_wann"] >= num_wann for r in results if r["possible"])


@pytest.mark.parametrize("label, shells", [
    ("H", "s"), ("O", "sp"), ("Fe1", "spd"), ("zn", "spd"), ("Ga", "sp"), ("Ce", "spdf"), ("Hf", "spd"),
    ("Tl", "sp"), ("U", "spdf"), ("X", ""), ("", "")])
def test_valence_shells(label, shells):
    assert "".join("spdf"[i] for i in valence_shells(label)) == shells


def test_empty_frozen_window(copy_inputs, tmp_path):
    """No band says how many functions are needed: not the smallest shell."""
    prefix = _without_num_wann(copy_inputs, tmp_path, "Sb", -50)
    with pytest.raises(SpectralError, match="no bands in the frozen window"):
        choose_target(prefix, atoms_only=True)


@pytest.mark.parametrize("line", ["dis_win_min = 0", "dis_win_max = 5"])
def test_outer_window_without_frozen(copy_inputs, tmp_path, line):
    """The bands are then not an isolated group."""
    prefix = _without_num_wann(copy_inputs, tmp_path, "GaAs")
    with open(prefix + ".win", "a") as fp:
        fp.write("\n" + line + "\n")
    with pytest.raises(SpectralError, match="outer window"):
        choose_target(prefix, atoms_only=True)
    with pytest.raises(SpectralError, match="needs num_wann"):
        Wannierize(prefix, lsym=True, auto="free")


@pytest.mark.parametrize("froz_max, num_wann, name", [
    (-2, 1, "As: s"),           # the lowest band, below a gap
    (2, 4, "As: s + p")])       # a part of the others: all bands
def test_all_bands_with_a_frozen_window(copy_inputs, tmp_path, caplog, froz_max, num_wann, name):
    prefix = _without_num_wann(copy_inputs, tmp_path, "GaAs")
    with open(prefix + ".win", "a") as fp:
        fp.write("\ndis_froz_max = {}\n".format(froz_max))
    r = choose_target(prefix, atoms_only=True)[0]
    assert (r["num_wann"], r["name"]) == (num_wann, name)
    assert "check the choice" in caplog.text        # no functions on Ga


@pytest.mark.parametrize("number", [0, -4])
def test_wrong_number(copy_inputs, tmp_path, number):
    prefix = _without_num_wann(copy_inputs, tmp_path, "GaAs")
    with open(prefix + ".win", "a") as fp:
        fp.write("\nnum_wann = {}\nnum_bands = 4\n".format(number))
    with pytest.raises(ValueError, match="num_wann = {}".format(number)):
        Wannierize(prefix, lsite_sym=True, auto="free")


def test_run_without_num_wann(copy_inputs, tmp_path):
    """The same result as with it, also from the file of targets that the run writes."""
    copy_inputs("Sb", tmp_path)
    ref = Wannierize(str(tmp_path / "Sb"), lsite_sym=True, auto="atoms", output_dir=str(tmp_path / "ref"))
    prefix = _without_num_wann(copy_inputs, tmp_path, "Sb")
    wann = Wannierize(prefix, lsite_sym=True, auto="atoms", output_dir=str(tmp_path / "out"))
    assert wann.num_wann == ref.num_wann == 8
    ref.run()
    wann.run()
    assert np.isclose(sum(wann.omega_parts), sum(ref.omega_parts), atol=1e-8)
    again = Wannierize(prefix, lsite_sym=True, target=str(tmp_path / "out" / "Sb.targets") + ":1")
    assert again.num_wann == 8


def test_number_in_a_gap(copy_inputs, tmp_path):
    """--auto free: all bands of an isolated group, else num_wann is needed."""
    prefix = _without_num_wann(copy_inputs, tmp_path, "diamond")
    assert choose_target(prefix, atoms_only=False, refine=1)[0]["num_wann"] == 4
    assert Wannierize(prefix, lsym=True, auto="free").num_wann == 4
    with pytest.raises(SpectralError, match="num_wann"):
        Wannierize(prefix, lsym=True, target="win")
    prefix = _without_num_wann(copy_inputs, tmp_path, "Sn")
    with pytest.raises(SpectralError, match="num_wann must be given"):
        choose_target(prefix, atoms_only=False)
    with pytest.raises(SpectralError, match="needs num_wann"):
        Wannierize(prefix, lsym=True, auto="free")
