# strongfield

Non-perturbative quantum chemistry, Berry-screened reaction barriers, and Landau-regime heteronuclear chains in strong magnetic fields ($0 \le B \le 10^5\,B_0$, where $B_0 = 2.3505 \times 10^5\text{ T} = 2.3505 \times 10^9\text{ G}$).

On magnetic white dwarfs ($B \lesssim 0.43\,B_0$) and in neutron-star / magnetar envelopes ($B \sim 400\text{--}4\times 10^5\,B_0$), magnetic forces rival or dominate Coulomb forces. A 2012 *Science* paper (Lange, Tellgren, Hoffmann, & Helgaker) proved that perpendicular paramagnetic bonding—driven by orbital-Zeeman kinetic-energy lowering of antibonding orbitals in London gauge-including atomic orbitals—binds triplet $\text{H}_2$ and helium clusters with no zero-field counterpart. Robert Forward's *Dragon's Egg* asked whether magnetized matter could support a rich chemistry or life. `strongfield` builds the first-principles computational machinery for the step before that: **mapping what binds, what isomerizes, what activation barriers survive, and whether heteronuclear chains can carry stable sequence information as a function of field.**

---

## Physical Regimes & Where They Actually Occur

Primary-literature synthesis ([`sources/00-survey-2026-11-27.md`](sources/00-survey-2026-11-27.md) and [`docs/checked-sources.md`](docs/checked-sources.md)) separates strong-field matter into four physical settings:

1. **Perturbative / White-Dwarf Molecular Regime ($B \lesssim 0.1\,B_0 \approx 235\text{ MG}$)**:
   - Covers observed magnetic white dwarfs with molecular bands ($\text{CH}$, $\text{C}_2$ at $1.3\text{--}7.5\text{ MG}$; Vornanen et al. 2010). Chemistry is covalent bonding perturbed by Paschen–Back and quadratic Zeeman shifts; survival is set by photospheric temperature ($4000\text{--}50000\text{ K}$) and dense-helium pressure shifts (`DQpec`), not perpendicular paramagnetic bonding.
2. **Intermediate Non-Perturbative Vacuum Regime ($0.15\,B_0 \lesssim B \lesssim 10\,B_0$)**:
   - Spin-Zeeman stabilization ($\Delta E_{\text{SZ}} = B\,\Delta M_S$) breaks singlet covalent bonds above $\sim 0.18\,B_0$ and favors high-spin species bound by **perpendicular paramagnetic bonding** ($D_e \sim 1\text{ kJ/mol}$ at $0.4\,B_0$, rising to $31\text{--}38\text{ kJ/mol}$ at $2.25\text{--}2.5\,B_0$; Lange et al. 2012). Whether real reactions follow these surfaces depends on both **field-dependent activation barriers** (uncomputed in the literature even for $\text{H} + \text{H}_2$) and **spin-relaxation couplings** across multiplicity-crossing seams.
3. **Laboratory Effective-Mass & Rydberg Regime ($1\text{--}45\text{ T}$, $B / B_0^* \sim 0.3\text{--}10$)**:
   - $B_0 = \hbar / (e a_0^2)$ is a vacuum-hydrogen scale, not a universal ceiling. Shrinking the Coulomb binding scale in shallow semiconductor donors ($a_0^* = \frac{\epsilon_r}{m^*/m_e}\,a_0$, $B_0^* = \frac{(m^*/m_e)^2}{\epsilon_r^2}\,B_0 \approx 6.35\text{ T}$ in `Si:GaAs`, $0.16\text{ T}$ in `InSb`, $B_0^{\text{Ry}} = 32.8\text{ T}$ in STM-placed `Si:P`; Murdin et al. 2013) or high-$n$ Rydberg pairs ($B_n \sim B_0 / n^3$) brings non-perturbative paramagnetic bonding into standard $1\text{--}45\text{ T}$ laboratory magnets at dilution-fridge or ultracold temperatures, with modified effective spin-Zeeman ratio $g_{\text{eff}}^* = g^*(m^*/m_e)$.
4. **Landau / Pulsar & Magnetar Regime ($B \gg B_0$, $400\text{--}4\times 10^5\,B_0$)**:
   - Transverse motion freezes into cyclotron orbitals of radius $\ell_B = B^{-1/2}\,a_0$ and forms field-aligned Ruderman chains ($D_e \sim 20\text{--}1000\text{ eV}$). While young X-ray pulsars ($10^6\text{ K}$) are hot and gravitationally stratified in fluid envelopes, **old isolated pulsars cool below $42{,}000\text{ K}$** (`PSR J2144-3933` at $B = 1.9 \times 10^{12}\text{ G}$ has $k_B T < 3.62\text{ eV}$ vs. $32\text{--}60\text{ eV}$ bonds; Guillot et al. 2019), and **accreted Coulomb crusts** ($\rho \sim 10^7\text{--}10^{11}\text{ g cm}^{-3}$; Horowitz & Caplan) remain multi-species solids below the fluid envelope.

---

## Architecture & Current Solvers

- **[`src/boys.rs`](src/boys.rs)** — Complex Boys function $F_n(z) = \int_0^1 t^{2n} e^{-z t^2}\,dt$ across all quadrants of $\mathbb{C}$ (Taylor + downward recurrence, right-half-plane Lentz continued fraction, and pole-free Gauss–Legendre complex quadrature across negative-real Stokes seams, $< 10^{-14}$ accuracy).
- **[`src/basis.rs`](src/basis.rs) & [`src/basis_data.rs`](src/basis_data.rs)** — Gauge-including London atomic orbitals $\chi_\mu(\mathbf{r};\mathbf{B}) = \exp\!\big(-\tfrac{i}{2}[\mathbf{B}\times(\mathbf{R}_A - \mathbf{G})]\cdot\mathbf{r}\big)\phi_\mu(\mathbf{r}-\mathbf{R}_A)$ in spherical (`5d`/`7f`) and Cartesian (`6d`/`10f`) bases (`STO-3G`, `6-31G`, `(un-)(aug-)cc-pVDZ`, `(un-)(aug-)cc-pVTZ` for $Z \in \{1,2,3,5,6,7,8,9\}$), plus anisotropic $z$-deformed Gaussians.
- **[`src/integrals.rs`](src/integrals.rs)** — Exact non-perturbative complex McMurchie–Davidson 1-electron ($\mathbf{S}$, $\hat{\mathbf{T}}(\mathbf{B})$ with arbitrary gauge origin $\mathbf{G}$, $\mathbf{V}_{ne}$) and 2-electron London ERI engine (`(ab|cd)` with complex shifted-center Hermite polynomials and $(ab|ba)$ Cauchy–Schwarz screening), plus 1D Laplace quadrature for anisotropic Gaussians.
- **[`src/scf.rs`](src/scf.rs)** — Complex Hermitian RHF, coupled-DIIS UHF, and two-component spinor GHF solvers for arbitrary field orientations.
- **[`src/fci.rs`](src/fci.rs)** — Exact determinant-string Complex Full Configuration Interaction (`run_fci`) with energy-weighted multi-sector Davidson–Olsen secant diagonalization, combinadic Slater–Condon fast path for spin-polarized manifolds, and kinetic $\langle \hat{T}(\mathbf{B}) \rangle$ vs. electrostatic decomposition.
- **[`src/vibrations.rs`](src/vibrations.rs)** — Geometric electronic Berry curvature $\boldsymbol{\Omega}^{\text{elec}}$ via 4-point Culpitt overlap plaquettes, magnetic-translation acoustic sum-rule verification ($\sum_B \Omega^{\text{int}}_{I\alpha, J\beta} = 0$), and $6N$ state-space Quadratic Eigenvalue Problem (`solve_magnetic_qep`) normal-mode solver.
- **[`src/reactions.rs`](src/reactions.rs)** — BFGS minimum optimizer, P-RFO eigenvector-following saddle-point locator with Bofill Hessian updates, Climbing-Image NEB (`climbing_image_neb`), and Magnetic Transition State Theory (`compute_atom_diatom_magnetic_tst`).
- **[`src/landau.rs`](src/landau.rs)** — 1D multi-orbital Landau-regime Hartree–Fock and multichannel Medin–Lai Kohn–Sham solver (`solve_landau_multichannel_ks`) with off-axis Bessel-$J_\nu$ nuclear-electron couplings.
- **[`src/monopole.rs`](src/monopole.rs)** — Staggered radial Dirac solver on a logarithmic grid for regulated fermion–monopole bound states, testing supercritical vacuum diving ($E < -mc^2$) across exact critical core radii $R_{\text{crit}}$ alongside non-Abelian soliton caveats.
- **[`tests/literature_benchmarks.rs`](tests/literature_benchmarks.rs)** — Primary-source regression suite checking 9-decimal FCI energies in `un-aug-cc-pvtz` Spherical plus off-axis tilted London-phase invariance (López-Rodríguez et al. 2026), contracted `cc-pVTZ` FCI (Zalialiutdinov et al. 2025), perpendicular paramagnetic $\text{H}_2$ $^3\Sigma_u^+$ FCI/UHF + kinetic lowering (Lange et al. 2012; Furness et al. 2015), $\text{He}$ + perpendicular quintet $\text{He}_2$ at $1.0\,B_0$ (Austad et al. 2020), and Berry-screened $\text{H}_2$ normal modes (Tellgren et al. 2023).

## Audit, Cross-Family Reviews & Candid Limitations

- **[`DESIGN.md`](DESIGN.md)** — Mathematical conventions, data structures, measured timings, and failure modes.
- **[`docs/checked-sources.md`](docs/checked-sources.md)** — Complete primary-source fact audit of `sources/` with explicit reader attribution across 52 primary sources.
- **[`HORSESHIT.md`](HORSESHIT.md)** — Unvarnished ledger of what fails in popular strong-field lore, what framing traps we caught, what basis/provenance discrepancies appear in published benchmarks, and what remains approximate inside `strongfield`.
- **[`reviews/`](reviews/)** — Independent cross-family audits:
  - [`reviews/astra-london-integral-and-fci-audit.md`](reviews/astra-london-integral-and-fci-audit.md) (`GPT-6.2 Astra`): algebraic and floating-point audit of `boys.rs`, `basis.rs`, `integrals.rs`, `scf.rs`, and `fci.rs`.
  - [`reviews/kimi-primary-literature-audit.md`](reviews/kimi-primary-literature-audit.md) (`Kimi`): independent 61-file primary-literature audit of `sources/00-survey-2026-11-27.md`.
  - [`reviews/claude-fable-lopez-rodriguez-basis-audit.md`](reviews/claude-fable-lopez-rodriguez-basis-audit.md) (`Claude Fable 5.2`): blind forensic review of the `arXiv:2609.15327` basis-label and atomic-limit discrepancy.

---

## Directions & Roadmap

1. **Analytical London Nuclear Gradients & Correlated Berry Curvature**: Replace finite-difference nuclear forces and single-determinant plaquettes with analytical McMurchie–Davidson London gradients (Tellgren, Reine, & Helgaker 2012) and correlated FCI/CASCI Slater–Condon Berry curvature.
2. **Frozen-Core Complex CASCI & Unitary/Variational Coupled Cluster**: Bridge the correlation gap between London-UHF and all-electron FCI so $12\text{--}24$-electron carbon/oxygen species ($\text{C}_2$, $\text{C}_3$, $\text{C}_2\text{H}$, $\text{CO}$, $\text{CH}_n$) include dynamical angular correlation around $\mathbf{B}$ without combinatorial determinant blowup.
3. **RI / Cholesky Density-Fitted London Integrals & `faer` + `rustfft` Acceleration**: Compress the $N_{\text{ao}}^4$ complex ERI tensor via gauge-invariant real auxiliary bases (`(ab|P)(P|Q)^{-1}(Q|cd)`), replace `nalgebra` dense complex eigensolvers/GEMMs with SIMD-vectorized `faer`, and accelerate 1D Landau Toeplitz direct/exchange convolutions from $\mathcal{O}(N_z^2)$ to $\mathcal{O}(N_z \log N_z)$ via `rustfft`.
4. **Periodic Bloch Copolymers & Inter-Chain Pauli Exchange in the Landau Regime**: Extend `src/landau.rs` from finite open oligomers to 1D Bloch periodic cells with Ewald multipole sums, full 4-index azimuthal Hartree polarization during off-axis swaps, $n_L \ge 1$ Landau-level mixing for carbon near $10^{12}\text{ G}$, and full two-chain antisymmetrized exchange for templated lateral replication tests.
5. **Unbiased Random-Structure & Spin-Manifold Exploration**: Pair analytical London gradients with randomized 3D cluster + field-angle $(\theta, \phi)$ basin-hopping across spin sectors so chiral/tilted high-field minima and transition states are discovered rather than hand-seeded.

---

## Sister Repositories in the Workshop

`strongfield` sits alongside sister repositories mapped in **[`whatember`](https://github.com/emberian/whatember)** (from leads originally gathered in **[`nextember`](https://github.com/emberian/nextember)**):

- **[`dregg`](https://github.com/emberian/dregg)** (*Dragon's Egg*) & **[`minidregg`](https://github.com/emberian/minidregg)** — Capability-secured, proof-carrying operating environments named after Forward's *Dragon's Egg*. Where `dregg` and `minidregg` build the formal substrate for digital entities (*"determination is eager; witness is lazy"*, separating untrusted search from cheap, fail-closed verification), `strongfield` tests Forward's physical premise underneath the name: whether strong magnetic fields actually support barrier-stabilized isomerism and sequence-bearing matter. Electronic structure shares `minidregg`'s **verify/find seam**: Block-Davidson FCI and P-RFO saddle searches are untrusted `find` routines whose output vectors admit independent Rayleigh–Ritz upper-bound, residual-norm, and gauge-invariance checks (`tests/literature_benchmarks.rs`).
- **[`obend`](https://github.com/emberian/obend)** & **[`obebuilder`](https://github.com/emberian/obebuilder)** — *Objective Bend* Lean 4 interval, Taylor-model, and eigenvalue enclosure certificates (`Obend.Judge.registry`). Two concrete bridges connect `strongfield` to `obend`:
  1. **Certified complex Boys & Kummer enclosures (`interval-bound@1` / `taylor-model@1`)**: certifying complex $F_n(z)$ evaluation across negative-real Stokes seams over rational intervals.
  2. **Basis-limit & residual eigenvalue brackets**: pairing Gaussian London-FCI upper bounds with complete-Landau-basis (`src/landau_full.rs`) or finite-element benchmarks and Kato–Temple residual bounds so binding and barrier claims bracket the physical basis limit rather than IEEE-754 rounding of a single finite basis.
- **[`spice-smt-bench`](https://github.com/emberian/spice-smt-bench)** — Lowers semiconductor TCAD equations into SMT-LIB2, `dReal`, and Lean 4 interval-paving certificates—a methodological cousin for certifying radial Dirac monopole critical radii (`src/monopole.rs`) and effective-mass semiconductor donor analogues (`src/lab_analogues.rs`).
