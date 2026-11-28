# Cross-check against independent open codes

Compares `strongfield` total energies with PySCF (same Gaussian basis, expected agreement
about 1e-8 Eh) and with HelFEM (finite elements, complete-basis limit). Results, raw logs and
the comparison table are in `results/xcheck/`.

## Files

| file | what |
|---|---|
| `src/bin/xcheck_points.rs` | strongfield side: one `XC tag=... basis=... E=...` line per case |
| `xcheck/pyscf_points.py` | PySCF side: one `PY tag=...` line per case |
| `xcheck/helfem_points.sh` | HelFEM side: one `HELFEM tag=...` line per case and grid size |
| `xcheck/compare.py` | joins the three logs by `(tag, basis)` and writes `comparison.md` |

## Case groups (tags)

- `z0.*` zero field, FCI: H, H2 (R = 1.40), collinear symmetric H3 (r = 1.700, 1.757, 1.800) in
  cc-pVDZ, aug-cc-pVDZ, cc-pVTZ and uncontracted aug-cc-pVTZ, spherical d/f.
- `par.*` field along z, all nuclei on z, gauge origin on the axis. London orbitals reduce to
  ordinary Gaussians, so PySCF can build the same Hamiltonian:
  `h = T + V + 1/2 B L_z + 1/8 B^2 (x^2 + y^2)`, with `L = -i * int1e_cg_irxp` and `int1e_rr`.
- `parshift.*` the same molecules displaced off the gauge origin in strongfield (London phases
  active), compared with the on-axis PySCF number.
- `perpcgo.*` field perpendicular or tilted to the molecule with a common gauge origin and NO
  London phases on both sides (`MagneticField::with_london(false)`): complex Hermitian
  Hamiltonian, same basis. `perplondon.*` are the corresponding London-orbital strongfield values
  (no same-basis reference; they differ from `perpcgo.*` by the gauge-origin basis-set error).
- `cbs.*` un-aug-cc-pVTZ points compared with HelFEM: H atom, H2+ (R = 1.752), H2 RHF (R = 1.40),
  He RHF, field along the axis.

## Conventions that were checked, not assumed

- Spin Zeeman: strongfield adds `0.25 * g_spin * |B| * (n_alpha - n_beta)` with `g_spin = 2.0`
  (the default of every `MagneticField` constructor), i.e. `+|B| M_s`, so beta is lowered.
  `pyscf_points.py` adds the same constant. HelFEM prints a total energy that includes
  `-Bz/2 * (nela - nelb)`, i.e. it lowers alpha: HelFEM `(nela, nelb) = (1, 0)` corresponds to
  strongfield `(n_alpha, n_beta) = (0, 1)`. HelFEM's `Bz` is in atomic units (B0).
- `pyscf_points.py selftest` verifies numerically that `-i * int1e_cg_irxp` is Hermitian, moves
  correctly with the common origin, and gives `L_z (p_x + i p_y) = +(p_x + i p_y)`; that
  `int1e_rr` uses the common origin; and that the generic complex determinant FCI reproduces
  PySCF `direct_spin1` at zero field.
- The PySCF side uses PySCF's integrals and several independent solvers, cross-validated in
  `selftest` and by appearing side by side in the table: `spin1` (PySCF `direct_spin1`, zero
  field), `nosym` (real Hamiltonian in L_z-adapted complex-spherical orbitals with PySCF's
  `direct_nosym`, random start vectors so no symmetry sector is excluded), `generic` (complex
  Hermitian determinant FCI written in the script, dense), `fq2` (dense first-quantised
  two-electron Hamiltonian) and `fq3` (first-quantised three-electron Davidson, cost n^5, used
  for the large H3 cases where PySCF's FCI needs minutes to an hour per point).

## Rerun

Strongfield (release build; a few minutes for everything except the six uncontracted
aug-cc-pVTZ H3 FCI points, which take several minutes each):

    cargo run --release --bin xcheck_points > results/xcheck/strongfield.log
    # or a subset:  cargo run --release --bin xcheck_points z0,par
    # groups: z0 par parshift perpcgo perplondon rootscan cbs

PySCF (Python 3.12; `pip install pyscf numpy scipy`):

    python xcheck/pyscf_points.py > results/xcheck/pyscf.log      # about 10 minutes on 6 threads

HelFEM (needs a C++ and Fortran compiler, CMake, HDF5, libxc, BLAS/LAPACK; Eigen and the other
dependencies are fetched by its CMake):

    git clone https://github.com/susilehtola/HelFEM && cd HelFEM
    cmake -S . -B build -DHELFEM_BUILD_TESTS=OFF -DHELFEM_OPENTRUSTREGION=OFF && cmake --build build -j6
    HELFEM_BIN=$PWD/build/src ../xcheck/helfem_points.sh > ../results/xcheck/helfem.log

Table:

    python3 xcheck/compare.py results/xcheck

## Versions used for the committed results

- PySCF 2.15.1, NumPy 2.5.5, SciPy 1.18.1, Python 3.12.13
- HelFEM git commit `c7a452d210b049e977cc1950a166709fcb143c2c` (2026-10-14), built with the
  conda-forge GCC toolchain, HDF5, libxc and OpenBLAS; Eigen, wignernj and OpenOrbitalOptimizer
  as fetched by HelFEM's CMake. Built without OpenTrustRegion, so no second-order SCF.
- strongfield: this branch; `LINDEP = 1e-12`, Schwarz threshold `1e-15`, spherical shells.
