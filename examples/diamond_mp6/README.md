# diamond_mp6: effect of --snap-kp (diamond, 6x6x6 mesh)

wannier90 writes the k-points of `prefix.nnkp` with 8 decimals. On a 6x6x6 mesh
1/6 becomes 0.16666667, about 3e-9 too large, and this error enters the phases
of `H(R) = (1/Nk) sum_k exp(-2 pi i k.R) H(k)` written to `hr.dat` and `tb.dat`.
`--snap-kp true` (the default) rounds the k-points to the exact i/mp_grid.

## Check with symWannier only

The IBZ inputs (`diamond_mp6.i*`, `.nnkp`, `.win`) are included:

```
python verify.py
```

It builds H(R) from the `.nnkp` k-points and from the exact ones, evaluates
both at the exact mesh k-points, and prints:

```
System: 6x6x6 mesh = 216 k-points, 4 bands -> 4 Wannier functions (no disentanglement)

(A) DFT bands vs Wannier bands   max | eps_Wannier(k) - eps_DFT(k) |
    reference: QE eigenvalues from .ieig (external)
    max over 216 mesh k-points and 4 bands, in eV:
      --snap-kp false  (H(R) from 8-digit .nnkp k) : 2.34e-06 eV
      --snap-kp true   (H(R) from exact i/mp_grid) : 3.91e-14 eV
    floor of this metric, with NO Fourier transform at all:
      max| eig H(k) - eps_DFT | = 2.84e-14 eV   (MLWF gauge U, ||U^dag U - 1|| = 1.6e-15)

(B) Fourier self-consistency   max | H(R)->H(k) - H(k) |
    reference: symWannier's own H(k)
    max over 216 mesh k-points and 4x4 matrix elements, in eV:
      --snap-kp false  (H(R) from 8-digit .nnkp k) : 1.76e-06 eV
      --snap-kp true   (H(R) from exact i/mp_grid) : 3.42e-14 eV

The H(R) coefficients differ by
  max| H(R)_false - H(R)_true | = 2.07e-07 eV  (over 216 R-vectors, 4x4 elements)
and the k-points differ by  max| k_exact - k_nnkp | = 3.33e-09
```

The last digits depend on the platform. (A) compares the interpolated bands
with the DFT eigenvalues; with snapping it reaches the floor set by the
unitarity of U. (B) compares with symWannier's own H(k) and measures the
Fourier transform alone.

The same comparison with the command line:

```
symwannier wannierize -S -H --snap-kp true  -o snap   diamond_mp6
symwannier wannierize -S -H --snap-kp false -o nosnap diamond_mp6
```

then compare `snap/diamond_mp6_hr.dat` with `nosnap/diamond_mp6_hr.dat`.

## Making the inputs (QE and wannier90 needed)

`test.sh` runs `pw.x`, `wannier90.x -pp` and `pw2wannier90.x` with
`irr_bz = .true.`. Set the program paths at its top, put `C.pz-vbc.UPF` in this
directory, and run

```
sh test.sh
```
