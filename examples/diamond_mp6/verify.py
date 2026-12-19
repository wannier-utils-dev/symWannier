#!/usr/bin/env python
"""
Effect of --snap-kp on the diamond 6x6x6 example, from the IBZ inputs only.

H(R) = (1/Nk) sum_k exp(-2 pi i k.R) H(k) is built twice: with the k-points of
prefix.nnkp (8 decimals: 1/6 = 0.16666667) and with the exact i/6. Both are
evaluated back at the exact mesh k and compared with
(A) the DFT eigenvalues; its floor, without any Fourier transform, is set by
    the unitarity of U and is printed too;
(B) symWannier's own H(k), which measures the Fourier transform alone.
"""
import os
import sys
import itertools
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
from symwannier.wannierize import Wannierize

# snap_kp=False keeps the raw .nnkp k-points (U and the eigenvalues do not depend
# on it); the output goes to verify/, not to test.sh's symwan_sa/
w = Wannierize(prefix="diamond_mp6", lsym=True, lsite_sym=True, snap_kp=False, output_dir="verify")
w.run()

eps_dft = np.sort(w.eig.eig, axis=1)     # DFT band energies from QE (.ieig), in eV
nk, nbnd = eps_dft.shape
nw = w.Umat.shape[2]

# H(k) in the Wannier gauge: H(k) = U(k)^dagger diag(eps_DFT(k)) U(k).
H = np.einsum("kni,kn,knj->kij", np.conj(w.Umat), w.eig.eig, w.Umat)

k_nnkp = w.kpts                                  # raw .nnkp, 8 decimals (0.16666667 for 1/6)
mp = np.asarray(w.win.mp_grid, dtype=int)        # per-direction mesh, e.g. [6 6 6]
k_exact = np.round(k_nnkp * 2 * mp) / (2 * mp)   # snapped: exact i/mp_grid rational
R = np.array(list(itertools.product(*[range(-(n // 2), n - n // 2) for n in mp])))


def build_HR(k_build):
    """Forward transform H(k) -> H(R), as write_hr / write_tb do."""
    kr = np.einsum("ka,ra->kr", k_build, R)
    return np.einsum("kmn,kr->rmn", H, np.exp(-2j * np.pi * kr)) / nk


def interp_at_exact(ham_r):
    """Backward transform H(R) -> H(k) at the EXACT double-precision mesh k."""
    kr = np.einsum("ka,ra->kr", k_exact, R)
    return np.einsum("rmn,kr->kmn", ham_r, np.exp(2j * np.pi * kr))


HR_nnkp = build_HR(k_nnkp)     # --snap-kp false: H(R) built from 8-digit .nnkp k
HR_exact = build_HR(k_exact)   # --snap-kp true : H(R) built from exact i/mp_grid k
Hk_nnkp = interp_at_exact(HR_nnkp)
Hk_exact = interp_at_exact(HR_exact)

# Gauge floor of metric (A): how far eig H(k) already is from eps_DFT with no
# Fourier transform at all.  Meaningful as a band comparison only without
# disentanglement (num_wann == num_bands).
gauge_floor = np.max(np.abs(np.linalg.eigvalsh(H) - eps_dft)) if nw == nbnd else None
unitarity = np.max(np.abs(np.einsum("kni,knj->kij", np.conj(w.Umat), w.Umat) - np.eye(nw)))

print()
print("System: {} mesh = {} k-points, {} bands -> {} Wannier functions{}".format(
    "x".join(str(n) for n in mp), nk, nbnd, nw,
    " (no disentanglement)" if nw == nbnd else ""))
print()

if gauge_floor is not None:
    print("(A) DFT bands vs Wannier bands   max | eps_Wannier(k) - eps_DFT(k) |")
    print("    reference: QE eigenvalues from .ieig (external)")
    print("    max over {} mesh k-points and {} bands, in eV:".format(nk, nbnd))
    print("      --snap-kp false  (H(R) from 8-digit .nnkp k) : {:.2e} eV".format(
        np.max(np.abs(np.linalg.eigvalsh(Hk_nnkp) - eps_dft))))
    print("      --snap-kp true   (H(R) from exact i/mp_grid) : {:.2e} eV".format(
        np.max(np.abs(np.linalg.eigvalsh(Hk_exact) - eps_dft))))
    print("    floor of this metric, with NO Fourier transform at all:")
    print("      max| eig H(k) - eps_DFT | = {:.2e} eV   (MLWF gauge U, ||U^dag U - 1|| = {:.1e})"
          .format(gauge_floor, unitarity))
    print()

print("(B) Fourier self-consistency   max | H(R)->H(k) - H(k) |")
print("    reference: symWannier's own H(k)")
print("    max over {} mesh k-points and {}x{} matrix elements, in eV:".format(nk, nw, nw))
print("      --snap-kp false  (H(R) from 8-digit .nnkp k) : {:.2e} eV".format(
    np.max(np.abs(Hk_nnkp - H))))
print("      --snap-kp true   (H(R) from exact i/mp_grid) : {:.2e} eV".format(
    np.max(np.abs(Hk_exact - H))))
print()
print("The H(R) coefficients differ by")
print("  max| H(R)_false - H(R)_true | = {:.2e} eV  (over {} R-vectors, {}x{} elements)"
      .format(np.max(np.abs(HR_nnkp - HR_exact)), len(R), nw, nw))
print("and the k-points differ by  max| k_exact - k_nnkp | = {:.2e}"
      .format(np.max(np.abs(k_exact - k_nnkp))))
