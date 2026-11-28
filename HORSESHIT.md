# HORSESHIT.md — What Is Horseshit in the Lore, the Literature, Our Framing, and Our Own Code

This file is an explicit ledger of four things:

1. **Lore horseshit**: claims in popular summaries, worldbuilding notes, and secondary commentary (`sources/`) that fall apart when checked against field scales, temperatures, and primary papers.
2. **Framing horseshit we nearly inherited**: places where taking the astrophysical survey frame at face value blinds you to laboratory condensed-matter/AMO realizations, cold pulsars, multi-species crusts, and non-Abelian soliton physics.
3. **Benchmark & literature provenance gaps**: places where published tables or companion repositories carry inconsistent basis labels, unspoken `5d` vs. `6d` conventions, or parallel-axis geometries that never touch London phases.
4. **Our own horseshit (`strongfield` right now)**: every finite-difference crutch, basis limitation, missing correlation or spin-relaxation layer, and Landau-chain approximation in `src/`, together with the active branch or calculation replacing it.

Nothing here is excused by naming it. Naming a shortcut only tells the next commit where the shovel goes.

---

## 1. Lore Horseshit (Checked Against Primary Numbers)

### 1.1 "Magnetic white dwarfs host perpendicular paramagnetic chemistry"
- **Why it fails on white dwarfs**: For *vacuum hydrogen/helium/carbon* ($B_0 = \hbar / (e a_0^2) = 2.3505 \times 10^9\text{ G} = 2.3505 \times 10^5\text{ T}$), perpendicular paramagnetic bonding (Lange et al., *Science* 337:327, 2012) needs $B \gtrsim 0.2\text{--}2.5\,B_0$ to overtake covalent singlets. At $B = 0.4\,B_0$ its well depth is $\sim 1\text{ kJ/mol}$ ($\approx 120\text{ K}$), reaching $31\text{--}38\text{ kJ/mol}$ ($\approx 3700\text{--}4600\text{ K}$) only at $2.25\text{--}2.5\,B_0$.
- **Astrophysical reality**: Observed magnetic white dwarfs cut off near $800\text{--}1000\text{ MG}$ ($0.35\text{--}0.43\,B_0$; Ferrario et al. 2015) with photospheric temperatures $T \ge 4000\text{--}50000\text{ K}$. Securely identified white-dwarf molecules ($\text{CH}$, $\text{C}_2$ in G 99-37 at $7.3\text{ MG}$ and GJ 841B at $1.3\text{ MG}$; Vornanen et al. 2010) sit at $B \le 0.003\,B_0$—perturbative Paschen–Back covalent chemistry.

### 1.2 "Peculiar carbon white-dwarf (`DQpec`) bands are exotic magnetic molecules"
- **Why it fails**: Blue-shifted Swan-like troughs in cool `DQpec` atmospheres move by $100\text{--}300\text{ \AA}$, whereas gauge-including neural VMC (Lü et al., `arXiv:2609.18826`, 2026) shows the $\text{C}_2$ Swan transition shifts by $< 1500\text{ cm}^{-1}$ up to $0.4\,B_0$ and to the **red**. Dense-helium pressure shifting ($\sim 0.15\text{ g/cm}^3$; Kowalski 2010; Blouin & Dufour 2019) drives the observed shift.

### 1.3 "Magmatter / monopolium is just Bohr or single-particle Dirac scaling at $\alpha_g \approx 34.26$"
- **Why both Bohr scaling and regulated single-particle Dirac fall short**:
  - Point-source radial Dirac at $\alpha_g = 1/(4\alpha_e) \approx 34.26$ fails essential self-adjointness in all 34 angular channels $|\kappa| \le 34$ ($\gamma = \sqrt{\kappa^2 - \alpha_g^2} \in i\mathbb{R}^+$), so any bound-state energy in Epele et al. (2008)'s model (`src/monopole.rs`) is an input of a hand-chosen UV core radius $R_c$ (requiring $R_c > 14.76\,\hbar/(mc)$ exponential or $24.82\,\hbar/(mc)$ uniform-sphere just to avoid diving below $-mc^2$, and $R_c \approx 162\,\hbar/(mc)$ to get a $20\%$ binding fraction).
  - Deeper still: at strong coupling $\alpha_g \approx 34.26$, treating two monopoles as a test Dirac particle in a regulated $1/r$ potential is **the wrong physical frame**. In $SU(2)$ Yang–Mills–Higgs gauge theory, the ’t Hooft–Polyakov soliton core $R_c \sim \hbar/(M_W c)$ is fixed by symmetry breaking, a static monopole–antimonopole ($Q = 0$) pair is an **unstable Taubes saddle point (sphaleron)** with $E / E_\infty = 1.697 / 2.000$ at $\lambda = 0$ (Taubes 1982; Kleihaus & Kunz 1999, `hep-th/9909037`) rather than a stable atom, and like-sign BPS monopoles feel zero static force and move along geodesics of the Atiyah–Hitchin manifold (Atiyah & Hitchin 1988).

---

## 2. Framing Horseshit We Caught on Ourselves

### 2.1 Treating $B_0 = 2.35 \times 10^5\text{ T}$ as a Universal Wall Instead of Scaling the Host Medium
- $B_0 = \hbar / (e a_0^2)$ is a **vacuum hydrogen** number, not a law of physics. Shrink the Coulomb binding scale in a dielectric crystal ($a_0^* = \frac{\epsilon_r}{m^*/m_e}\,a_0$, $B_0^* = \frac{(m^*/m_e)^2}{\epsilon_r^2}\,B_0$) or a Rydberg manifold ($B_n \sim B_0 / n^3$), and the non-perturbative perpendicular-paramagnetic regime lands squarely inside **existing $1\text{--}45\text{ T}$ laboratory magnets at dilution-fridge ($10\text{--}100\text{ mK}$) or ultracold-atom temperatures**:
  - **`Si:GaAs` donor pairs / double dots** ($m^* = 0.067\,m_e$, $\epsilon_r = 12.9$, $g^* = -0.44$): $a_0^* = 10.19\text{ nm}$, $E_h^* = 11.00\text{ meV}$, and **$B_0^* = 6.35\text{ T}$**—so $14.3\text{ T}$ is $2.25\,B_0^*$ and $45\text{ T}$ is $7.1\,B_0^*$, with a crucial twist: dimensionless spin-Zeeman in scaled units is $g_{\text{eff}}^* = g^*(m^*/m_e) = -0.0295$ ($68\times$ weaker than free hydrogen!).
  - **`InSb` donors** ($m^* = 0.0139\,m_e$, $\epsilon_r = 16.8$, $g^* = -51.3$): **$B_0^* = 0.161\text{ T}$** and $|g_{\text{eff}}^*| = 0.713$!
  - **STM-placed `Si:P` donor pairs** (Murdin et al., *Nat. Commun.* 4:1469, 2013): $B_0^{\text{Ry}} = 32.8\text{ T}$ and Hartree field unit $B_0^{\text{Ha}} = 65.6\text{ T}$ ($a_0^* = 3.17\text{ nm}$, anisotropic $m_t = 0.1905\,m_e, m_l = 0.9163\,m_e$, 6-valley central-cell physics).
  - Designing that laboratory measurement (`src/lab_analogues.rs` + blind cross-family check) beats repeating that white dwarfs are hot.

### 2.2 Treating All Neutron Stars as $10^6\text{ K}$ Furnaces and Conflating Envelope Chains with Crusts
- **Cold old pulsars exist**: Young X-ray pulsars sit at $10^5\text{--}3\times 10^6\text{ K}$, **not** old isolated pulsars! HST far-UV non-detection of the $333\text{ Myr}$ pulsar `PSR J2144-3933` ($B = 1.9 \times 10^{12}\text{ G} \approx 808\,B_0$; Guillot et al. 2019, `arXiv:1901.07998`) bounds its unredshifted surface temperature to **$T < 42{,}000\text{ K}$** ($k_B T < 3.62\text{ eV}$, with rotochemical models at $4{,}000\text{--}16{,}000\text{ K}$). Against a $32\text{--}60\text{ eV}$ $\text{H}_2$/chain bond at $1.9 \times 10^{12}\text{ G}$, $D_e / (k_B T) > 10$: that *is* condensed/molecular territory.
- **Envelope vs. crust**: Rapid gravitational settling ($\sim 1\text{ s}$) kills mixed H/He/C copolymers in a **fluid atmosphere/envelope**, NOT in an **accreted multi-species Coulomb-solid crust** ($\rho \sim 10^7\text{--}10^{11}\text{ g cm}^{-3}$; Horowitz, Caplan, et al.), which is a multi-element solid by construction. Testing heteronuclear Landau chains tests the *envelope polymer* hypothesis, not crustal solid-state chemistry; we keep the two distinct.

---

## 3. Literature & Benchmark Provenance Gaps Caught During Verification

1. **Parallel-axis benchmarks do NOT test London phases unless rotated off-axis**:
   - In López-Rodríguez et al. (`arXiv:2609.15327`, 2026) Tables I & II and Zalialiutdinov et al. (`arXiv:2503.17367`, 2025) Table II, both nuclei lie on the $z$-axis with $\mathbf{B} = (0,0,B_z)$ and $\mathbf{G} = \mathbf{0}$, so $\mathbf{k}_A = \frac{1}{2}\mathbf{B}\times(\mathbf{R}_A - \mathbf{G}) = \mathbf{0}$ identically! Reproducing those tables in axial coordinates checks 1-center/axial diamagnetic + Zeeman integrals and FCI, **not** multi-center London phases. We therefore supplement them with explicit off-axis tilted + translated + shifted-gauge-origin invariance checks (`\mathbf{k}_A \ne \mathbf{0}`), plus perpendicular $\text{H}_2$ ($^3\Sigma_u^+$), Tellgren $\text{H}_2$ displaced Hessians, and perpendicular quintet $\text{He}_2$ ($^5A_g$).
2. **Basis provenance in López-Rodríguez et al. (`arXiv:2609.15327`, 2026)** (audited blindly in [`reviews/claude-fable-lopez-rodriguez-basis-audit.md`](reviews/claude-fable-lopez-rodriguez-basis-audit.md)):
   - **Established**: All 9 CISD (= 2e FCI) rows in Tables I & II (and `PEC_CI_*.txt` in `DBOC_and_PEC.zip`) are reproduced to $\le 4.4 \times 10^{-10}\,E_h$ (the 9-decimal rounding floor) by London-FCI in **uncontracted `aug-cc-pVTZ` (`un-aug-cc-pvtz`, Spherical)**. Neither standard `un-cc-pvtz` (`-1.122013536 Eh` at $R=1, B=0$) nor the companion repo's `unc-cc-pvtz.gbs` (which is contracted `cc-pVTZ`, giving `-1.121440052 Eh` spherical and bounded below by `-1.122058625 Eh` uncontracted Cartesian) can variationally reach `-1.122127501 Eh`.
   - **Atomic limit on p. 5**: Isolated H in `un-aug-cc-pvtz` gives `-0.499821317 Eh`, whereas p. 5 quotes $E_H = -0.499826\text{ a.u.}$ explicitly *"taken as one half of the computed $\text{H}_2$ energy at $R = 10\text{ bohr}$"* (which includes residual dispersion + partner-center diffuse basis lowering).
   - **What we do not claim**: *Why* the paper text states `unc-cc-pVTZ` or why the repo ships contracted `cc-pVTZ` under `unc-cc-pvtz.gbs`; we state only that the published energies are independently reproduced in `un-aug-cc-pvtz` (Spherical) and are variationally incompatible with unaugmented `cc-pVTZ`.
3. **Unstated Cartesian `6d` vs. spherical `5d` in `LONDON` $\text{He}/\text{He}_2$ tables**:
   - Austad et al. (*PCCP* 22:23502, 2020) Table IV (`Lu-aug-cc-pVTZ` at $B = 1.0\,B_0$) uses Cartesian `6d` shells (`He 1^1S_0 = -2.726992 Eh`), which lie $1.07\text{ m}E_h$ below spherical `5d` (`-2.725921 Eh`) because the $r^2 e^{-\alpha r^2}$ trace component acts as an extra tight $s$ shell under magnetic compression. That $1.07\text{ m}E_h$ shift is itself a reminder that 9-decimal agreement inside one Gaussian basis is still $\sim 1\text{ m}E_h$ away from the complete-basis limit!

---

## 4. What Still Feels Like Horseshit Inside `strongfield` Right Now

### 4.1 Finite-Difference Nuclear Forces and Curvatures (`src/stationary.rs`, `src/fci_berry.rs`, `src/vibrations.rs`)
- Saddle searches, Hessians and Berry curvatures are central differences of FCI energies and FCI overlaps. The Berry curvature at the H$_3$ saddles is now from the FCI wavefunction, not a single determinant, but still by finite difference (two step sizes agree to $10^{-5}$). Analytic London gradients are not written; this is what holds the searches to a double-zeta basis.

### 4.2 The H + H$_2$ Barrier: What It Is Not (`results/h3/`)
- It is a double-zeta saddle with a triple-zeta single point, at 0.1 and 0.2 $B_0$ only, on one spin surface, checked by no other code in a perpendicular field. Above 0.2 $B_0$ there is no number. At 0.2 $B_0$ the reactants are already above three spin-down atoms.
- The branch this came from described its rate theory as proved and its spin–orbit operator as Breit–Pauli. The first was a docstring and the second was a shell-weight model; the transmission estimator failed its own test when first compiled. All three are replaced or reworded (`docs/magnetic-tst.md`, `src/spin_crossing.rs`, `src/reactions.rs`). The spin-flip probability quoted in the README is an order-of-magnitude estimate from the one-electron term.
- `src/bin/intermediate_study.rs` and `src/bin/landau_and_monopole_study.rs` have still never been run, and the reduced-coordinate optimizers and CI-NEB in `src/reactions.rs` are used by no result.

### 4.2b A Red Benchmark We Have Not Explained
- Quintet He$_2$ at 1 $B_0$: 0.248 m$E_h$ above Austad et al. Table IV, with rotation, gauge, solver convergence and bond length ruled out (`OPEN.md` item 6). Until it is explained, "reproduces the LONDON benchmarks" is true for two-electron systems and for the He atom, and not shown for four electrons with active London phases.

### 4.3 Gaussian Basis Collapse in the $1\text{--}1000\,B_0$ Gap (`src/landau.rs`, `src/landau_full.rs`)
- Standard isotropic Gaussians starve above $\sim 1\,B_0$ and suffer Hermite cancellation above $\sim 100\,B_0$, while `src/landau.rs` is restricted to $n_L = 0$ adiabatic channels with diagonal-$m$ Hartree during off-axis swaps. Bridging the $1\text{--}10^4\,B_0$ gap cleanly requires a **complete 2D Landau $(n_L, m)$ transverse basis $\otimes$ 1D longitudinal basis** with full azimuthal 4-index Coulomb integrals. `src/landau_full.rs` is that, with a sine basis along the field; it matches the H atom to $10^{-5}\,E_h$ but is still about 10 m$E_h$ from converged for H$_2^+$ at 1 $B_0$, and its two-electron and swap studies were never finished. The published tilted H$_2^+$ numbers it was compared with are loose upper bounds, not references.

### 4.4 Correlation Gap for $12\text{--}20$-Electron Carbon Species & Dense $N_{\text{ao}}^4$ ERIs
- Between 2–4 electron exact FCI and $>10$-electron bare London-UHF (which underbinds paramagnetic wells by $25\text{--}49\%$), we still need frozen-core **Complex CASCI** / **unitary `UCCSD`** plus **RI / Cholesky London integral compression** and SIMD complex linear algebra (`faer`).

### 4.5 Open-Chain End Effects & Frozen-Density Interchain Registry (`src/landau.rs`)
- Finite open Landau oligomers ($N \le 4$) carry $10\text{--}30\text{ eV}$ end effects compared with 1D Bloch Ewald periodic copolymers, and `interchain_registry_energy` omits inter-chain Pauli exchange repulsion (measuring sequence-corrugation sign at $d_\perp \gtrsim 3.5\,\ell_B$, not contact equilibrium distance).
