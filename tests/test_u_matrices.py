"""prefix_u.mat / prefix_u_dis.mat, written as wannier90's write_u_matrices = .true."""
import numpy as np
import pytest


def _read_mat(path):
    """Read a wannier90 u.mat / u_dis.mat file: returns kpts[nk, 3] and mat[nk, nrow, ncol]."""
    with open(path) as fp:
        lines = fp.read().split("\n")
    nk, ncol, nrow = (int(x) for x in lines[1].split())
    kpts = np.zeros([nk, 3])
    mat = np.zeros([nk, nrow, ncol], dtype=complex)
    pos = 2
    for ik in range(nk):
        assert lines[pos].strip() == ""
        kpts[ik] = [float(x) for x in lines[pos + 1].split()]
        values = np.array([[float(x) for x in line.split()] for line in lines[pos + 2:pos + 2 + nrow * ncol]])
        mat[ik] = (values[:, 0] + 1j * values[:, 1]).reshape(ncol, nrow).T   # row index runs fastest
        pos += 2 + nrow * ncol
    return kpts, mat


WRITE_U = "write_u_matrices = .true."


def test_no_u_matrices_by_default(run_wannier):
    wann, workdir = run_wannier("diamond", lsym=True)
    assert not wann.win.write_u_matrices
    assert not (workdir / wann.output_dir / "diamond_u.mat").exists()


def test_u_mat_without_disentanglement(run_wannier):
    wann, workdir = run_wannier("diamond", lsym=True, win_extra=WRITE_U)

    kpts, u = _read_mat(workdir / wann.output_dir / "diamond_u.mat")
    assert not (workdir / wann.output_dir / "diamond_u_dis.mat").exists()
    assert u.shape == (wann.nk, wann.num_wann, wann.num_wann)
    assert np.allclose(kpts, wann.kpts, atol=1e-10)
    assert np.allclose(u, wann.Umat, atol=1e-9)


@pytest.mark.parametrize("site_sym", [False, True])
@pytest.mark.parametrize("projectability", [False, True])
def test_u_mat_with_disentanglement(run_wannier, site_sym, projectability):
    """U_dis U, with the compact rows of U_dis put back on their bands, is the final U.

    Ni_atom_proj has 25 bands and 9 Wannier functions; dis_win_max = 86 eV leaves
    out different bands at different k-points. With projectability windows (-P) the
    bands in the window are not contiguous at about half of the k-points, which
    exercises the order of the compact rows. With -S the final U is
    symmetrized after the minimization, so the two factors are taken apart again.
    """
    kw = dict(lsym=not site_sym, lsite_sym=site_sym, projectability_disentangle=projectability)
    # 86 eV is below the cut multiplet (Mmn.check_bands) and leaves 20 to 25 bands
    # in the window depending on k
    wann, workdir = run_wannier("Ni_atom_proj", win_extra=WRITE_U + "\ndis_win_max = 86.0", **kw)

    kpts, u = _read_mat(workdir / wann.output_dir / "Ni_atom_proj_u.mat")
    kpts_dis, u_dis = _read_mat(workdir / wann.output_dir / "Ni_atom_proj_u_dis.mat")
    nk, nb, nw = wann.nk, wann.num_bands, wann.num_wann
    assert u.shape == (nk, nw, nw)
    assert u_dis.shape == (nk, nb, nw)
    assert np.allclose(kpts, wann.kpts, atol=1e-10)
    assert np.allclose(kpts_dis, wann.kpts, atol=1e-10)
    assert np.min(wann.ndimwin) < nb      # the compact layout is actually exercised
    if projectability:                    # and with gaps in the window
        assert any(np.any(np.diff(np.flatnonzero(wann.index_win[ik])) > 1) for ik in range(nk))

    eye = np.eye(nw)
    for ik in range(nk):
        nwin = wann.ndimwin[ik]
        assert np.allclose(u_dis[ik, nwin:, :], 0)
        assert np.allclose(u[ik].conj().T @ u[ik], eye, atol=1e-9)
        assert np.allclose(u_dis[ik].conj().T @ u_dis[ik], eye, atol=1e-9)

        v = np.zeros([nb, nw], dtype=complex)
        v[wann.index_win[ik], :] = u_dis[ik, :nwin, :] @ u[ik]
        assert np.allclose(v, wann.Umat[ik], atol=1e-9)

    u_opt = np.zeros_like(u_dis)
    for ik in range(nk):
        u_opt[ik, :wann.ndimwin[ik], :] = wann.Umat_opt[ik, wann.index_win[ik], :]
    if site_sym:
        # wannier90's symmetry-adapted mode keeps U_dis as the disentangled subspace.
        # Here it is U_opt up to what the final symmetrization moves: the
        # disentanglement is converged to its tolerance only, and the two differ by
        # 3.6e-7 (measured)
        assert np.allclose(u_dis, u_opt, atol=1e-5)
    else:
        # as wannier90 leaves it: the eigenvectors of H in the disentangled subspace,
        # lowest first, spanning the subspace of the disentanglement
        for ik in range(nk):
            nwin = wann.ndimwin[ik]
            eps = wann.eig.eig[ik, wann.index_win[ik]]
            h = u_dis[ik, :nwin].conj().T @ np.diag(eps) @ u_dis[ik, :nwin]
            assert np.allclose(h, np.diag(np.diag(h)), atol=1e-7)
            assert np.all(np.diff(np.diag(h).real) > -1e-7)
            p = u_opt[ik] @ u_opt[ik].conj().T
            assert np.allclose(p @ u_dis[ik], u_dis[ik], atol=1e-9)
