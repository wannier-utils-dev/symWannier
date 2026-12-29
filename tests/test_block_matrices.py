"""Sym.repmat kept by its nonzero entries (sym.BlockMatrices)."""
import numpy as np
import pytest

from symwannier.nnkp import Nnkp
from symwannier.sym import BlockMatrices, Sym


def test_block_matrices_index_like_a_dense_array():
    rng = np.random.default_rng(0)
    shape = (3, 4, 5, 5)
    dense = np.zeros(shape, dtype=complex)
    mask = rng.random(shape) < 0.2
    dense[mask] = rng.standard_normal(mask.sum()) + 1j*rng.standard_normal(mask.sum())
    i, j, m, n = np.nonzero(dense)
    # a repeated entry: the last one counts, as with assignment
    a = BlockMatrices(shape, np.r_[i[:1], i], np.r_[j[:1], j], np.r_[m[:1], m], np.r_[n[:1], n],
                      np.r_[dense[i[:1], j[:1], m[:1], n[:1]] + 1, dense[i, j, m, n]])
    assert a.shape == shape
    for ik in range(3):
        for isym in range(4):
            assert np.array_equal(a[ik, isym], dense[ik, isym])
            assert np.array_equal(a[ik, isym, :, :], dense[ik, isym, :, :])
            assert np.array_equal(a[ik, isym][np.ix_([0, 2], [1, 3])], dense[ik, isym][np.ix_([0, 2], [1, 3])])
        assert np.array_equal(a[ik, [0, 2], :, :], dense[ik, [0, 2], :, :])
        assert np.array_equal(a[ik, np.array([3, 1])], dense[ik, np.array([3, 1])])
    assert a[1, 2, 3, 4] == dense[1, 2, 3, 4]
    a[1, 2, 3, 4] = 7.0          # a new entry or an existing one
    a[i[0], j[0], m[0], n[0]] *= -1
    dense[1, 2, 3, 4] = 7.0
    dense[i[0], j[0], m[0], n[0]] *= -1
    assert all(np.array_equal(a[k, s], dense[k, s]) for k in range(3) for s in range(4))
    with pytest.raises(IndexError):
        a[0]
    # negative indices from the end of each axis, as numpy; out of range is an error
    assert np.array_equal(a[1, -1], dense[1, -1])
    assert np.array_equal(a[-1, np.int64(2), -1, :], dense[-1, 2, -1, :])
    assert np.array_equal(a[0, [-1, 0]], dense[0, [-1, 0]])
    a[1, -1, 0, 0] = 3.0
    dense[1, -1, 0, 0] = 3.0
    assert np.array_equal(a[1, 3], dense[1, 3]) and np.array_equal(a[0, 3], dense[0, 3])
    for key in [(0, 4), (3, 0), (-4, 0), (0, [4])]:
        with pytest.raises(IndexError):
            a[key]
    with pytest.raises(IndexError):
        a[0, 4, 0, 0] = 1.0
    # a boolean mask of the second axis selects as in numpy
    mask = np.array([False, True, False, True])
    assert np.array_equal(a[2, mask], dense[2, mask])
    with pytest.raises(IndexError):
        a[2, mask[:3]]


@pytest.mark.parametrize("material", ["graphene", "Sn", "Fe_atom_proj"])
def test_repmat_equals_the_file(test_data_dir, material):
    """Every block of the representation matrices equals the one read densely from
    the file (before the rescaling of the diagonal, which Sym applies)."""
    nnkp = Nnkp(str(test_data_dir / f"{material}.nnkp"))
    sym = Sym(file_sym=str(test_data_dir / f"{material}.isym"), nnkp=nnkp)
    dense = np.zeros(sym.repmat.shape, dtype=complex)
    with open(test_data_dir / f"{material}.isym") as fp:
        lines = fp.read().splitlines()
    start = next(i for i, l in enumerate(lines) if l.strip().lower().startswith("representation"))
    nbnd, nblocks = map(int, lines[start + 1].split())
    pos = start + 2
    for _ in range(nblocks):
        ik, isym, nlines = map(int, lines[pos].split())
        for d in lines[pos + 1:pos + 1 + nlines]:
            d = d.split()
            dense[ik-1, isym-1, int(d[0])-1, int(d[1])-1] = float(d[2]) + 1j*float(d[3])
        pos += 1 + nlines
    # the rescaling of Sym._repmat_rescale on the dense array (as before
    # BlockMatrices): a diagonal entry alone in its row to an integer modulus
    diag = np.einsum("ksnn->ksn", dense)
    vall = np.sum(np.abs(dense), axis=3)
    val = np.abs(diag)
    rescale = (np.abs(vall - val) < 1e-8) & (np.round(val) != 0)
    diag[rescale] *= np.round(val[rescale])/val[rescale]
    for ik in range(sym.nks):
        for isym in range(sym.nsym):
            assert np.array_equal(sym.repmat[ik, isym], dense[ik, isym])
    assert sym.repmat.nbytes < dense.nbytes / 5
