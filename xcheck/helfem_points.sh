#!/bin/bash
# Complete-basis-limit references with HelFEM (finite elements; atoms and diatomics, field along z).
#
#   HELFEM_BIN=/path/to/helfem/build/src  ./helfem_points.sh  > helfem.log
#
# One-electron systems: Hartree-Fock is exact (J - K cancels), run from the core guess (--iguess=0),
# which converges in one diagonalisation. Two-electron closed shells: restricted HF limit.
#
# Conventions checked in the HelFEM source (src/atomic/main.cpp, src/diatomic/main.cpp,
# TwoDBasis::Bz_field): Bz is in atomic units B0; the printed total energy contains the orbital
# Zeeman and diamagnetic terms AND the spin-Zeeman term  -Bz/2 * (nela - nelb).  HelFEM therefore
# lowers ALPHA, strongfield lowers BETA (+|B| M_s): HelFEM (nela, nelb) = (1, 0) is strongfield
# (n_alpha, n_beta) = (0, 1).
#
# Every case is run at two angular/radial sizes; both are printed so the finite-element
# convergence is visible in the log. The last line per tag is the larger calculation.
set -u
BIN=${HELFEM_BIN:?set HELFEM_BIN to the directory holding the atomic and diatomic executables}
export OPENBLAS_NUM_THREADS=1

run() {  # tag program-name label args...
  local tag=$1 prog=$2 label=$3
  shift 3
  local out
  out=$("$BIN/$prog" "$@" --method=HF --verbosity=1 2>&1 | grep -v "OpenBLAS Warning")
  local e
  e=$(printf '%s\n' "$out" | sed -n 's/^Converged to energy \(-\{0,1\}[0-9.]*\)!.*/\1/p' | tail -1)
  local res
  res=$(printf '%s\n' "$out" | grep "DIIS error" | tail -1 | sed 's/.*rms norm //')
  echo "HELFEM tag=$tag E=${e:-NaN} program=$prog size=$label diis_rms=${res:-NA}"
}

# --- H atom, exact -------------------------------------------------------------------------
run cbs.H.B0.00 atomic lmax2,nelem10 --Z=H --nela=1 --nelb=0 --lmax=2 --mmax=0 --nelem=10 --Rmax=40 --Bz=0.0 --iguess=0
for b in 0.50 1.00 2.25; do
  for l in 10 16; do
    run cbs.H.B$b atomic lmax$l,nelem10 --Z=H --nela=1 --nelb=0 --lmax=$l --mmax=0 --nelem=10 --Rmax=40 --Bz=$b --iguess=0
  done
done

# --- H2+ parallel, R = 1.752, exact ----------------------------------------------------------
for b in 0.00 1.00; do
  for sz in "8 5" "14 8"; do
    set -- $sz
    run cbs.H2+.B$b diatomic lmax$1,nelem$2 --Z1=H --Z2=H --Rbond=1.752 --nela=1 --nelb=0 --lmax=$1 --mmax=0 --nelem=$2 --Rmax=40 --Bz=$b --iguess=0
  done
done

# --- H2 parallel singlet, R = 1.40, restricted HF limit ----------------------------------------
for b in 0.00 1.00; do
  for sz in "8 5" "14 8"; do
    set -- $sz
    run cbs.H2.B$b diatomic lmax$1,nelem$2 --Z1=H --Z2=H --Rbond=1.40 --nela=1 --nelb=1 --lmax=$1 --mmax=0 --nelem=$2 --Rmax=40 --Bz=$b
  done
done

# --- He, restricted HF limit -------------------------------------------------------------------
for b in 0.00 1.00; do
  for l in 8 14; do
    run cbs.He.B$b atomic lmax$l,nelem10 --Z=He --nela=1 --nelb=1 --lmax=$l --mmax=0 --nelem=10 --Rmax=40 --Bz=$b
  done
done
