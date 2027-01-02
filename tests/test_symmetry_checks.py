import numpy as np
import pytest

from symwannier.amn import Amn
from symwannier.nnkp import Nnkp
from symwannier.sym import Sym


def read_sym(test_data_dir, material):
    nnkp = Nnkp(file_nnkp=str(test_data_dir / f"{material}.nnkp"))
    return Sym(file_sym=str(test_data_dir / f"{material}.isym"), nnkp=nnkp)


def test_little_group_sizes(test_data_dir):
    """The little group of a high-symmetry k-point contains the expected operations."""
    sym = read_sym(test_data_dir, "graphene")

    gamma = np.flatnonzero(np.all(np.isclose(sym.irr_kpoints, 0.0), axis=1))[0]
    assert len(sym.little_group(gamma)) == sym.nsym          # G_Gamma is the full group

    kk = np.flatnonzero(np.all(np.isclose(sym.irr_kpoints, [1/3, 1/3, 0.0]), axis=1))[0]
    assert len(sym.little_group(kk)) == 24

    # every operation of G_k really leaves k invariant (up to a reciprocal lattice vector)
    for iks, k in enumerate(sym.irr_kpoints):
        for isym in sym.little_group(iks):
            sk = np.dot(sym.s[isym], k)
            if sym.t_rev[isym] == 1:
                sk = -sk
            assert np.allclose(k - sk, np.round(k - sk))


@pytest.mark.parametrize("material", ["diamond", "H", "Fe_atom_proj"])
def test_repmat_unitary(test_data_dir, material, caplog):
    """Complete multiplets: the representation matrices stay unitary."""
    with caplog.at_level("WARNING"):
        read_sym(test_data_dir, material)
    assert "not unitary" not in caplog.text


@pytest.mark.parametrize(
    "material, kpoint, bands",
    [
        ("graphene", (1/3, 1/3, 0.0), [16]),
        ("Sn", (0.0, 0.0, 0.0), [23, 24]),
        ("Ni_atom_proj", (0.0, 0.0, 0.25), [25]),
    ],
)
def test_repmat_not_unitary_is_reported(test_data_dir, material, kpoint, bands, caplog):
    """A multiplet cut by num_bands makes repmat non-unitary and must be recorded.

    The G_k average of Amn/Umat is then not a projector any more, so the affected
    bands are shrunk instead of symmetrized. Sym keeps them in cut_bands and logs
    them at DEBUG only: whether they matter depends on the outer window, and
    Mmn.check_bands, which knows it, is the one to warn.
    """
    with caplog.at_level("DEBUG"):
        sym = read_sym(test_data_dir, material)

    assert "not unitary" in caplog.text
    for n in bands:
        assert f"band {n} keeps only" in caplog.text
    assert not [r for r in caplog.records if r.levelname == "WARNING"]

    iks = np.flatnonzero(np.all(np.isclose(sym.irr_kpoints, kpoint), axis=1))[0]
    assert np.argwhere(sym.cut_bands).tolist() == [[iks, n - 1] for n in bands]

    # the reported bands are exactly the ones losing norm under the little group
    d =sym.repmat[iks, sym.little_group(iks), :, :]
    norm = np.real(np.einsum("hmn,hmn->hn", np.conj(d), d))
    assert np.flatnonzero(np.min(norm, axis=0) < 1 - 1e-6).tolist() == [n - 1 for n in bands]


def test_amn_is_checked_not_symmetrized_on_read(test_data_dir, caplog):
    """Reading Amn expands the IBZ data but leaves the values as computed.

    At the K point of graphene the multiplet of band 16 is cut by num_bands, where
    the G_k average would shrink it by 39%; it keeps the norm it has in the file.
    """
    from symwannier.amn import Amn

    nnkp = Nnkp(file_nnkp=str(test_data_dir / "graphene.nnkp"))
    sym = Sym(file_sym=str(test_data_dir / "graphene.isym"), nnkp=nnkp)
    with caplog.at_level("WARNING"):
        amn = Amn(file_amn=str(test_data_dir / "graphene.iamn"), nnkp=nnkp, sym=sym)

    iks = np.flatnonzero(np.all(np.isclose(sym.irr_kpoints, [1/3, 1/3, 0.0]), axis=1))[0]
    ik = sym.iks2ik[iks]

    # values from the file; the expansion only mixes the projections, so the norm
    # over the Wannier index is preserved
    assert np.isclose(np.linalg.norm(amn.amn[ik, 15, :]), 0.045659, atol=1e-6)

    # a band with a complete multiplet is unaffected either way
    assert np.isclose(np.linalg.norm(amn.amn[ik, 2, :]), 0.526530, atol=1e-6)

    # band 16 is left out of the G_k check (test_cut_multiplet.py), and the rest of
    # Amn is G_k symmetric
    assert "Amn is not symmetric under G_k" not in caplog.text


def test_search_ik_full_raises_off_the_mesh(test_data_dir):
    """A k-point that is not on the full mesh is an error, not index -1 (the last k-point)."""
    sym = read_sym(test_data_dir, "graphene")
    assert sym.search_ik_full(sym.full_kpoints[3] + [1, 0, -1]) == 3
    with pytest.raises(ValueError, match="not in the full k-mesh"):
        sym.search_ik_full(np.array([0.01, 0.0, 0.0]))


def test_unreadable_nnkp_raises(tmp_path, test_data_dir):
    """A .nnkp that cannot be parsed stops with an error naming the file, instead of a
    printed message and a half-filled Nnkp."""
    lines = (test_data_dir / "graphene.nnkp").read_text().splitlines(keepends=True)
    i = next(i for i, line in enumerate(lines) if "begin kpoints" in line)
    lines[i + 1] = "many\n"
    bad = tmp_path / "graphene.nnkp"
    bad.write_text("".join(lines))
    with pytest.raises(ValueError, match="failed to read .*graphene.nnkp"):
        Nnkp(file_nnkp=str(bad))


def test_projection_symmetry_composes_with_nnkp_centres(test_data_dir):
    """The action U -> U Rmat[g] diag(exp(-2 pi i k.Rshift[g])) of the little group
    of k must compose as the group does.

    wannier90.x writes the centres of graphene with five decimals (0.33333, 0.16667,
    inputs/nnkp/graphene.nnkp): Rshift was then off a lattice vector by 1e-5, and at
    k = (0, -1/2, 0) applying an operation twice missed the product by 1e-4, so the
    -S Hamiltonian broke the symmetry by 4e-5 eV.
    """
    nnkp = Nnkp(file_nnkp=str(test_data_dir / "nnkp" / "graphene.nnkp"))
    sym = Sym(file_sym=str(test_data_dir / "graphene.isym"), nnkp=nnkp)
    amn = Amn(file_amn=str(test_data_dir / "graphene.iamn"), nnkp=nnkp, sym=sym)
    assert np.allclose(amn.projection_centers[1], [0.33333, 0.66667, 0], rtol=0, atol=1e-12)
    Rmat, Rshift, _ = amn.projection_sym_mat()
    assert np.array_equal(Rshift, np.round(Rshift))

    iks = np.flatnonzero(np.all(np.isclose(sym.irr_kpoints, [0.0, -0.5, 0.0]), axis=1))[0]
    k = sym.irr_kpoints[iks]

    def act(g, x):
        y = x @ Rmat[g] * np.exp(-2j * np.pi * Rshift[g] @ k)[None, :]
        return y.conj() if sym.t_rev[g] else y

    rng = np.random.default_rng(0)
    x = rng.normal(size=(5, 5)) + 1j * rng.normal(size=(5, 5))
    little = sym.little_group(iks)
    for a in little:
        for b in little:
            assert min(np.abs(act(a, act(b, x)) - act(c, x)).max() for c in little) < 1e-12


def test_amn_of_graphene_is_symmetric(test_data_dir):
    """Its centers at 1/3 and 1/6 have all digits in prefix.nnkp: with 5 decimals the Amn of
    pw2wannier90 was symmetric to 1e-5 only. Only the 12 lowest bands, which hold those below
    dis_win_max = 12 eV: the DFT run converged the highest ones less."""
    prefix = str(test_data_dir / "graphene")
    nnkp = Nnkp(prefix + ".nnkp")
    sym = Sym(prefix + ".isym", nnkp=nnkp)
    amn = Amn(prefix + ".iamn", nnkp, sym=sym)
    x = np.loadtxt(prefix + ".iamn", skiprows=2)
    a = np.zeros([sym.nks, amn.num_bands, amn.num_wann], dtype=complex)
    band, wann, ik = x[:, :3].astype(int).T - 1
    a[ik, band, wann] = x[:, 3] + 1j * x[:, 4]
    assert np.abs(amn.symmetrize_Gk(a) - a)[:, :12].max() < 1e-8
