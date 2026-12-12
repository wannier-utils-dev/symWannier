"""amn.svd: gesdd first, gesvd when gesdd does not converge."""
import logging

import numpy as np
import pytest
import scipy.linalg

from symwannier import amn as amn_mod


def _unitary(nrow, ncol, seed=0):
    rng = np.random.default_rng(seed)
    m = rng.standard_normal((nrow, ncol)) + 1j * rng.standard_normal((nrow, ncol))
    q, _ = np.linalg.qr(m)
    return q[:, :ncol]


@pytest.fixture
def failing_gesdd(monkeypatch):
    """Make scipy's gesdd fail as MKL's did, and record the drivers asked for."""
    calls = []
    real_svd = scipy.linalg.svd

    def fake_svd(a, *args, lapack_driver="gesdd", **kwargs):
        calls.append(lapack_driver)
        if lapack_driver == "gesdd":
            raise np.linalg.LinAlgError("SVD did not converge")
        return real_svd(a, *args, lapack_driver=lapack_driver, **kwargs)

    monkeypatch.setattr(amn_mod.scipy.linalg, "svd", fake_svd)
    return calls


def test_svd_uses_gesdd_when_it_converges():
    m = _unitary(10, 4)
    u, s, v = amn_mod.svd(m, full_matrices=False)
    ref = scipy.linalg.svd(m, full_matrices=False)
    assert np.allclose(s, ref[1])
    assert np.allclose(u @ np.diag(s) @ v, m)


def test_svd_retries_with_gesvd(failing_gesdd, caplog):
    m = _unitary(10, 4)
    with caplog.at_level(logging.INFO):
        u, s, v = amn_mod.svd(m, full_matrices=False)
    assert failing_gesdd == ["gesdd", "gesvd"]
    assert np.allclose(u @ np.diag(s) @ v, m)
    assert np.allclose(s, 1)
    assert "retrying with gesvd" in caplog.text


def test_svd_full_matrices_on_retry(failing_gesdd):
    m = _unitary(10, 4)
    u, s, v = amn_mod.svd(m)
    assert u.shape == (10, 10) and v.shape == (4, 4)
    assert np.allclose(u[:, :4] @ np.diag(s) @ v, m)


def test_nearest_unitary_survives_gesdd_failure(failing_gesdd):
    """The case that stopped a CeB6 run: U(k) already unitary, gesdd fails."""
    obj = amn_mod.Amn.__new__(amn_mod.Amn)    # nearest_unitary needs only a logger
    obj.log = logging.getLogger("test")
    umat = np.stack([_unitary(12, 5, seed) for seed in range(3)])
    out = obj.nearest_unitary(umat.copy())
    eye = np.eye(5)
    for k in range(3):
        assert np.allclose(out[k].conj().T @ out[k], eye, atol=1e-12)
        assert np.allclose(out[k], umat[k], atol=1e-12)    # already unitary: unchanged
