"""prefix.chk, wannier90's checkpoint file, as param_write_chkpt (wannier90 3.x) writes it.

Read back here record by record. Outside the test suite it was checked with the
programs themselves: wannier90.x restart = plot reads it and writes an hr.dat
whose H(k) on the mesh is the one of symWannier's hr.dat (diamond, Fe_atom_proj,
Sn, GaAs, graphene; -s, -S, -P); wannier90.x restart = wannierise starts from the
spread of symWannier; postw90.x geninterp and WannierBerri read it as well.
"""
import os

import numpy as np
import pytest

import symwannier.wannierize as wannierize_module
from symwannier.wannierize import Wannierize


def read_chk(path):
    """The records of a Fortran unformatted sequential file (4-byte markers)."""
    raw = open(path, "rb").read()
    out, p = [], 0
    while p < len(raw):
        n = int(np.frombuffer(raw[p:p+4], np.int32)[0])
        assert int(np.frombuffer(raw[p+4+n:p+8+n], np.int32)[0]) == n
        out.append(raw[p+4:p+4+n])
        p += n + 8
    return out


def parse(records):
    """The fields of param_write_chkpt, arrays in numpy's index order."""
    r = iter(records)
    i4 = lambda: np.frombuffer(next(r), np.int32)
    f8 = lambda: np.frombuffer(next(r), float)
    c16 = lambda: np.frombuffer(next(r), complex)
    chk = {"header": next(r).decode()}
    chk["num_bands"] = int(i4()[0])
    chk["num_exclude"] = int(i4()[0])
    chk["exclude_bands"] = i4().tolist()
    chk["real_lattice"] = f8().reshape(3, 3, order="F")
    chk["recip_lattice"] = f8().reshape(3, 3, order="F")
    nk = chk["num_kpts"] = int(i4()[0])
    chk["mp_grid"] = i4().tolist()
    chk["kpt_latt"] = f8().reshape(nk, 3)
    nnt = chk["nntot"] = int(i4()[0])
    nw = chk["num_wann"] = int(i4()[0])
    chk["checkpoint"] = next(r).decode().strip()
    chk["have_disentangled"] = bool(i4()[0])
    nb = chk["num_bands"]
    if chk["have_disentangled"]:
        chk["omega_invariant"] = float(f8()[0])
        chk["lwindow"] = i4().reshape(nk, nb).astype(bool)
        chk["ndimwin"] = i4()
        chk["u_matrix_opt"] = c16().reshape(nk, nw, nb).transpose(0, 2, 1)
    chk["u_matrix"] = c16().reshape(nk, nw, nw).transpose(0, 2, 1)
    chk["m_matrix"] = c16().reshape(nk, nnt, nw, nw).transpose(0, 1, 3, 2)
    chk["centres"] = f8().reshape(nw, 3)
    chk["spreads"] = f8()
    assert next(r, None) is None
    return chk


def run(material, tmp_path, copy_inputs, **kw):
    copy_inputs(material, tmp_path)
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        wann = Wannierize(prefix=material, log_level="WARNING", **kw)
        wann.run()
    finally:
        os.chdir(cwd)
    return wann, parse(read_chk(os.path.join(tmp_path, wann.output_dir, material + ".chk")))


def check_common(wann, chk):
    assert len(chk["header"]) == 33 and chk["header"].startswith("written on ")
    assert chk["checkpoint"] == "postwann"
    assert chk["num_bands"] == wann.num_bands and chk["num_wann"] == wann.num_wann
    assert chk["exclude_bands"] == wann.nnkp.exclude_bands
    assert chk["num_exclude"] == len(wann.nnkp.exclude_bands)
    assert np.array_equal(chk["real_lattice"], wann.nnkp.a)       # row i: vector i
    # reciprocal to the last bits, which WannierBerri's reader asserts (to 1e-14)
    assert np.allclose(chk["recip_lattice"], wann.nnkp.b, atol=1e-6)
    assert np.linalg.norm(chk["real_lattice"] @ chk["recip_lattice"].T / (2 * np.pi) - np.eye(3)) < 1e-14
    assert chk["num_kpts"] == wann.nk and chk["mp_grid"] == list(wann.win.mp_grid)
    assert np.array_equal(chk["kpt_latt"], wann.kpts)
    assert chk["nntot"] == wann.nnkp.nb
    assert np.allclose(chk["centres"], wann.r.real, atol=1e-14)
    assert np.allclose(chk["spreads"], wann.spreads.real, atol=1e-14)
    check_m_matrix(wann, chk)


def check_m_matrix(wann, chk):
    """M as wannier90 reads it for restart = wannierise: its b at each k in the order of
    the nnkp file, which differs from k-point to k-point. The centres and spreads
    wannier90 computes from it (Marzari-Vanderbilt) are the ones in the file."""
    nnkp = wann.nnkp
    d = nnkp.nnkpts
    bk = (nnkp.kpoints[d[:, :, 1] - 1] - nnkp.kpoints[d[:, :, 0] - 1] + d[:, :, 2:5]) @ nnkp.b
    # the weight of a b-vector is that of its shell
    norm = np.linalg.norm(bk, axis=2)
    shell = np.abs(norm[:, :, None] - np.linalg.norm(nnkp.bvec, axis=1)).argmin(axis=2)
    wb = nnkp.wb[shell]
    mnn = np.einsum("kbnn->kbn", chk["m_matrix"])
    phase = np.angle(mnn)
    r = -np.einsum("kb,kbx,kbn->nx", wb, bk, phase) / chk["num_kpts"]
    spreads = (np.einsum("kb,kbn->n", wb, 1 - np.abs(mnn)**2 + phase**2) / chk["num_kpts"]
               - np.sum(r**2, axis=1))
    assert np.allclose(r, chk["centres"], atol=1e-10)
    assert np.allclose(spreads, chk["spreads"], atol=1e-10)


def test_chk_without_disentanglement(tmp_path, copy_inputs):
    wann, chk = run("diamond", tmp_path, copy_inputs, lsym=True)
    check_common(wann, chk)
    assert not chk["have_disentangled"] and "u_matrix_opt" not in chk
    assert np.allclose(chk["u_matrix"], wann.Umat, atol=1e-14)


@pytest.mark.parametrize("kw", [dict(lsym=True), dict(lsite_sym=True)])
def test_chk_with_disentanglement(tmp_path, copy_inputs, kw):
    """Sn: 10 bands excluded by pw2wannier90, and disentanglement."""
    wann, chk = run("Sn", tmp_path, copy_inputs, **kw)
    check_common(wann, chk)
    assert chk["exclude_bands"] == list(range(1, 11))
    assert chk["have_disentangled"]
    assert chk["omega_invariant"] == pytest.approx(wann.omega_parts[0], abs=1e-12)
    assert np.array_equal(chk["lwindow"], wann.index_win)
    assert np.array_equal(chk["ndimwin"], wann.ndimwin)
    # with energy windows the window is one block of bands, as WannierBerri asks
    for lw in chk["lwindow"]:
        n = np.flatnonzero(lw)
        assert np.all(lw[n[0]:n[-1] + 1])

    # u_matrix_opt holds the bands of the window in its first ndimwin rows; with
    # them put back on their bands, u_matrix_opt u_matrix is the U of hr.dat
    eig = wann.eig.eig
    for ik in range(wann.nk):
        n = wann.ndimwin[ik]
        u_opt = chk["u_matrix_opt"][ik]
        assert np.all(u_opt[n:] == 0)
        v = u_opt[:n] @ chk["u_matrix"][ik]
        assert np.allclose(v, wann.Umat[ik, wann.index_win[ik]], atol=1e-10)
        # u_matrix_opt diagonalizes H in the disentangled space also with -S, as
        # wannier90.x assumes unless it runs with site_symmetry
        h = u_opt[:n].conj().T @ (eig[ik, wann.index_win[ik], None] * u_opt[:n])
        assert np.allclose(h, np.diag(np.diag(h).real), atol=1e-10)


def test_chk_too_large_is_left_out(tmp_path, copy_inputs, monkeypatch, caplog):
    monkeypatch.setattr(wannierize_module, "_MAX_RECORD", 1000)
    # nothing is gathered for a file that is not written
    monkeypatch.setattr(Wannierize, "_u_matrices", lambda self, **kw: pytest.fail("gathered"))
    copy_inputs("diamond", tmp_path)
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        wann = Wannierize(prefix="diamond", lsym=True, log_level="WARNING")
        with caplog.at_level("WARNING"):
            wann.run()
    finally:
        os.chdir(cwd)
    assert "diamond.chk is not written" in caplog.text
    assert not (tmp_path / wann.output_dir / "diamond.chk").exists()


def test_chk_window_with_gaps(tmp_path, copy_inputs, caplog):
    """-P leaves bands out of the middle of the window; lwindow says so, as wannier90
    and postw90 read it, and the log notes that WannierBerri will not."""
    copy_inputs("Fe_atom_proj", tmp_path)
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        wann = Wannierize(prefix="Fe_atom_proj", lsym=True, projectability_disentangle=True,
                          log_level="WARNING")
        with caplog.at_level("INFO"):
            wann.run()
    finally:
        os.chdir(cwd)
    chk = parse(read_chk(os.path.join(tmp_path, wann.output_dir, "Fe_atom_proj.chk")))
    assert np.array_equal(chk["lwindow"], wann.index_win)
    assert "WannierBerri does not read such a file" in caplog.text


def test_chk_b_order_mismatch_stops_before_writing(tmp_path, copy_inputs):
    """A k-point whose b-vectors are not those of the first one is an error, raised on
    every rank before the file is opened."""
    wann, _ = run("diamond", tmp_path, copy_inputs, lsym=True)
    path = tmp_path / wann.output_dir / "diamond.chk"
    path.unlink()
    wann.nnkp.nnkpts = wann.nnkp.nnkpts.copy()
    wann.nnkp.nnkpts[5, 0, 2] += 1
    cwd = os.getcwd()
    try:
        os.chdir(tmp_path)
        with pytest.raises(RuntimeError, match="at k-point 6"):
            wann.write_chk()
    finally:
        os.chdir(cwd)
    assert not path.exists()
