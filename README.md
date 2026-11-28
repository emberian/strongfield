# strongfield

Non-perturbative quantum chemistry, Berry-screened reaction barriers, and Landau-regime heteronuclear chains in strong magnetic fields ($0 \le B \le 10^5\,B_0$, where $B_0 = 2.3505 \times 10^5\text{ T} = 2.3505 \times 10^9\text{ G}$).

On magnetic white dwarfs ($B \lesssim 0.43\,B_0$) and in neutron-star / magnetar envelopes ($B \sim 400\text{--}4\times 10^5\,B_0$), magnetic forces rival or dominate Coulomb forces. A 2012 *Science* paper (Lange, Tellgren, Hoffmann, & Helgaker) proved that perpendicular paramagnetic bonding—driven by orbital-Zeeman kinetic-energy lowering of antibonding orbitals in London gauge-including atomic orbitals—binds triplet $\text{H}_2$ and helium clusters with no zero-field counterpart. Robert Forward's *Dragon's Egg* asked whether magnetized matter could support a rich chemistry or life. `strongfield` builds the first-principles computational machinery for the step before that: **mapping what binds, what isomerizes, what activation barriers survive, and whether heteronuclear chains can carry stable sequence information as a function of field.**

---

## Three Regimes, Three Realities

Primary-literature synthesis (`sources/00-survey-2026-11-27.md` and `docs/checked-sources.md`) separates strong-field matter into three distinct physical regimes:

1. **Perturbative / White-Dwarf Molecular Regime ($B \lesssim 0.1\,B_0 \approx 235\text{ MG}$)**:
   - Covers nearly every observed magnetic white dwarf with molecular bands ($\text{CH}$, $\text{C}_2$ at $1.3\text{--}7.5\text{ MG}$). Chemistry is ordinary covalent bonding perturbed by Paschen–Back and quadratic Zeeman shifts; richness is limited by photospheric temperature ($4000\text{--}50000\text{ K}$), not magnetic bond reorganization.
2. **Intermediate Non-Perturbative Regime ($0.15\,B_0 \lesssim B \lesssim 10\,B_0$)**:
   - Spin-Zeeman stabilization ($\Delta E_{\text{SZ}} = B\,\Delta M_S$) breaks singlet covalent bonds above $\sim 0.18\,B_0$ and replaces them with planar/tilted high-spin clusters bound by **perpendicular paramagnetic bonding** ($D_e \sim 1\text{ kJ/mol}$ at $0.4\,B_0$, rising to $30\text{--}100\text{ kJ/mol}$ at $1\text{--}5\,B_0$). Prior literature contains static cluster energies and non-reactive BOMD, **no located bimolecular reaction transition states or field-dependent activation barriers**.
3. **Landau / Neutron-Star Regime ($B \gg B_0$, $400\text{--}4\times 10^5\,B_0$)**:
   - Transverse motion freezes into cyclotron orbitals of radius $\ell_B = B^{-1/2}\,a_0$; successive lowest-Landau-level $|m|$ channels eliminate valence saturation and form field-aligned Ruderman chains ($D_e \sim 20\text{--}1000\text{ eV}$). Prior literature treats only homonuclear aligned chains at infinite nuclear mass—leaving open **whether mixed sequences (`-H-C-H-He-`) are thermodynamically stable against phase segregation, kinetically protected against adjacent-nucleus swapping, or capable of lateral sequence recognition**.

---

## Architecture & Current Modules

- **[`src/boys.rs`](src/boys.rs)** — Complex Boys function $F_n(z) = \int_0^1 t^{2n} e^{-z t^2}\,dt$ across all quadrants of $\mathbb{C}$ (250-term Taylor, asymptotic + Miller backward/upward recurrence, right-half-plane Lentz continued fraction, and pole-free Gauss–Legendre complex-integrand quadrature across negative-real Stokes seams, $< 10^{-14}$ accuracy).
- **[`src/basis.rs`](src/basis.rs) & [`src/basis_data.rs`](src/basis_data.rs)** — Gauge-including London atomic orbitals $\chi_\mu(\mathbf{r};\mathbf{B}) = \exp\!\big(-\tfrac{i}{2}(\mathbf{B}\times\mathbf{R}_A)\cdot\mathbf{r}\big)\phi_\mu(\mathbf{r}-\mathbf{R}_A)$ in spherical (`5d`/`7f`) and Cartesian (`6d`/`10f`) bases (`STO-3G`, `6-31G`, `(un-)(aug-)cc-pVDZ`, `(un-)(aug-)cc-pVTZ` for $Z \in \{1,2,3,5,6,7,8,9\}$), plus anisotropic $z$-deformed Gaussians.
- **[`src/integrals.rs`](src/integrals.rs)** — Exact non-perturbative complex McMurchie–Davidson 1-electron ($\mathbf{S}$, $\hat{\mathbf{T}}(\mathbf{B})$ with arbitrary gauge origin $\mathbf{G}$, $\mathbf{V}_{ne}$) and 2-electron London ERI engine (`(ab|cd)` with complex shifted-center Hermite polynomials and Cauchy–Schwarz screening), plus exact 1D Laplace quadrature for anisotropic Gaussians.
- **[`src/scf.rs`](src/scf.rs)** — Complex Hermitian RHF, coupled-DIIS UHF, and two-component spinor GHF solvers for tilted fields.
- **[`src/fci.rs`](src/fci.rs)** — Exact determinant-string Complex Full Configuration Interaction (`run_fci`) with Block-Davidson diagonalization, combinadic Slater–Condon fast path for spin-polarized high-spin manifolds, and exact kinetic $\langle \hat{T}(\mathbf{B}) \rangle$ vs. electrostatic $\langle \hat{V}_{ee}+\hat{V}_{ne}\rangle + E_{nn}$ decomposition.
- **[`src/vibrations.rs`](src/vibrations.rs)** — Geometric electronic Berry curvature $\boldsymbol{\Omega}^{\text{elec}}$ via 4-point Culpitt overlap plaquettes, exact magnetic-translation acoustic sum-rule verification ($\sum_B \Omega^{\text{int}}_{I\alpha, J\beta} = 0$), and $6N$ state-space Quadratic Eigenvalue Problem (`solve_magnetic_qep`) normal-mode solver.
- **[`src/reactions.rs`](src/reactions.rs)** — BFGS minimum optimizer, P-RFO eigenvector-following saddle-point locator with Bofill Hessian updates, Climbing-Image NEB (`climbing_image_neb`), and symplectic no-recrossing Magnetic Transition State Theory (`compute_atom_diatom_magnetic_tst`, incorporating exact Berry-screened saddle instability $\lambda^\ddagger(\boldsymbol{\Omega}) \le \omega_b$).
- **[`src/landau.rs`](src/landau.rs)** — 1D multi-orbital Landau-regime Hartree–Fock and multichannel Medin–Lai Kohn–Sham solver (`solve_landau_multichannel_ks`) with exact off-axis Bessel-$J_\nu$ nuclear-electron couplings for sequence-isomer swap barriers and lateral interchain registry corrugation.
- **[`src/monopole.rs`](src/monopole.rs)** — Staggered radial Dirac solver on a logarithmic grid for Kazama–Yang–Goldhaber fermion–monopole / dyon bound states with finite UV core profiles, testing supercritical vacuum diving ($E < -mc^2$) vs. core radius $R_c$.
- **[`tests/literature_benchmarks.rs`](tests/literature_benchmarks.rs)** — Primary-source regression suite checking 9-decimal FCI energies (Lopez-Rodriguez et al. 2026), contracted `cc-pVTZ` FCI (Zalialiutdinov et al. 2025), perpendicular paramagnetic $\text{H}_2$ $^3\Sigma_u^+$ FCI/UHF + kinetic lowering (Lange et al. 2012; Furness et al. 2015), $\text{He}$ + quintet $\text{He}_2$ at $1.0\,B_0$ (Austad et al. 2020), and Berry-screened $\text{H}_2$ normal modes (Tellgren et al. 2022/2023).

## Audit, Provenance & Candid Limitations

- **[`DESIGN.md`](DESIGN.md)** — Mathematical conventions, data structures, scaling costs, and failure modes.
- **[`docs/checked-sources.md`](docs/checked-sources.md)** — Complete primary-source fact audit of `sources/` naming all 47 primary papers read in full and tightening overbroad claims.
- **[`HORSESHIT.md`](HORSESHIT.md)** — Unvarnished ledger of what is horseshit in popular strong-field lore, what basis/caption errors we caught in published benchmarks, and what is *still* an approximation or scaling bottleneck inside `strongfield` itself.

---

## Directions & Roadmap

1. **Analytical London Nuclear Gradients & Correlated Berry Curvature**: Replace finite-difference nuclear forces and single-determinant plaquettes with analytical McMurchie–Davidson London gradients (Tellgren, Reine, & Helgaker 2012) and correlated FCI/CASCI Slater–Condon Berry curvature.
2. **Frozen-Core Complex CASCI & Unitary/Variational Coupled Cluster**: Bridge the correlation gap between London-UHF and all-electron FCI so $12\text{--}24$-electron carbon/oxygen species ($\text{C}_2$, $\text{C}_3$, $\text{C}_2\text{H}$, $\text{CO}$, $\text{CH}_n$) include dynamical angular correlation around $\mathbf{B}$ without combinatorial determinant blowup.
3. **RI / Cholesky Density-Fitted London Integrals & `faer` + `rustfft` Acceleration**: Compress the $N_{\text{ao}}^4$ complex ERI tensor via gauge-invariant real auxiliary bases (`(ab|P)(P|Q)^{-1}(Q|cd)`), replace `nalgebra` dense complex eigensolvers/GEMMs with SIMD-vectorized `faer`, and accelerate 1D Landau Toeplitz direct/exchange convolutions from $\mathcal{O}(N_z^2)$ to $\mathcal{O}(N_z \log N_z)$ via `rustfft`.
4. **Periodic Bloch Copolymers & Inter-Chain Pauli Exchange in the Landau Regime**: Extend `src/landau.rs` from finite open oligomers to 1D Bloch periodic cells with Ewald multipole sums, full 4-index azimuthal Hartree polarization during off-axis swaps, $n_L \ge 1$ Landau-level mixing for carbon near $10^{12}\text{ G}$, and full two-chain antisymmetrized exchange for templated lateral replication tests.
5. **Unbiased Random-Structure & Spin-Manifold Exploration**: Pair analytical London gradients with randomized 3D cluster + field-angle $(\theta, \phi)$ basin-hopping across spin sectors so chiral/tilted high-field minima and transition states are discovered rather than hand-seeded.

---

## Sister Repositories in the Workshop

`strongfield` sits alongside several sister repositories mapped in **[`whatember`](https://github.com/emberian/whatember)** (from leads originally gathered in **[`nextember`](https://github.com/emberian/nextember)**):

- **[`dregg`](https://github.com/emberian/dregg)** (*Dragon's Egg*) & **[`minidregg`](https://github.com/emberian/minidregg)** — Capability-secured, proof-carrying operating environments named after Forward's *Dragon's Egg*. Where `dregg` and `minidregg` build the formal substrate for digital entities (*"determination is eager; witness is lazy"*, separating untrusted search from cheap, fail-closed kernel verification), `strongfield` investigates Forward's physical premise underneath the name: whether extreme magnetic fields actually support barrier-stabilized isomerism and sequence-bearing matter. Architecturally, electronic structure shares `minidregg`'s **verify/find seam**: heavy Block-Davidson FCI, coupled-cluster, and P-RFO saddle searches are untrusted `find` routines whose output states admit fast, independent Rayleigh–Ritz upper-bound, Kato–Temple residual lower-bound, and gauge-invariance checks, backed by permanent regression teeth (`tests/literature_benchmarks.rs`).
- **[`obend`](https://github.com/emberian/obend)** & **[`obebuilder`](https://github.com/emberian/obebuilder)** — *Objective Bend*, pairing patch-graph certified computational notebooks (`.obnb`) with Lean 4 continuous-math, interval, Taylor-model, SOS, exterior-calculus Peierls gauge (`CochainAndGauge`), and quantum-walk/equitable-quotient (`QuantumWalk`, `QuantumMatter`) certificate judges (`Obend.Judge.registry`), policed by `obebuilder`'s anti-vacuity lints. Three natural bridges connect `strongfield` to `obend`:
  1. **Certified complex Boys & Kummer enclosures (`interval-bound@1` / `taylor-model@1`)**: certifying complex $F_n(z)$ evaluation across negative-real Stokes seams over `CanonicalRat` intervals, turning floating-point special-function hazards into machine-checked enclosures.
  2. **Variational & residual eigenvalue certificates**: exporting converged FCI/CASCI trial vectors and residual bounds into `Obend.Judge` witnesses so binding-energy and barrier claims carry certified brackets rather than bare IEEE-754 numbers.
  3. **Dependency-pinned `.obnb` reaction notebooks**: storing basis sets, molecular geometries, field vectors, and PES cells in `Obend.Doc` patch graphs so any change to a basis exponent or integral threshold automatically marks downstream barriers and rate constants `PinStatus.stale`.
- **[`spice-smt-bench`](https://github.com/emberian/spice-smt-bench)** — Lowers multi-PDK semiconductor device physics and TCAD drift-diffusion equations into SMT-LIB2, `dReal`, and Lean 4 interval-paving certificates—a close methodological cousin for certifying 1D radial Dirac monopole core thresholds (`src/monopole.rs`) and Landau-regime self-consistent differential equations.
