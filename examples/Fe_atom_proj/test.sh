#!/bin/sh

MPIRUN="mpirun -n 16"
QE_PWX="path/to/pw.x"
QE_PW2WANNIER="path/to/pw2wannier90.x"
WANNIER="path/to/wannier90.x"
# symwannier is the command installed by "pip install ." at the top of this
# repository (from here: pip install ../..)

$MPIRUN $QE_PWX < scf.in > scf.out
$MPIRUN $QE_PWX < nscf.in > nscf.out

$WANNIER -pp pwscf

# IBZ Mmn, Amn, Eig and the symmetry information (irr_bz = .true.)
$MPIRUN $QE_PW2WANNIER < pw2wan.in > pw2wan.out

# full-BZ pwscf.mmn, pwscf.amn, pwscf.eig for wannier90.x
symwannier expand pwscf

$MPIRUN $WANNIER pwscf

# symmetry-adapted Wannier functions directly from the IBZ files, written to
# symwan_sa/pwscf_hr.dat and symwan_sa/pwscf_tb.dat
symwannier wannierize -S pwscf
# projectability disentanglement, written to a directory of its own so that it
# does not overwrite the run above
symwannier wannierize -P -S -o symwan_sa_proj pwscf
