# HORSESHIT.md — What Is Horseshit in the Lore, the Literature, and Our Own Code

This file is an explicit ledger of three things:

1. **Lore horseshit**: claims in popular summaries, worldbuilding notes, and secondary commentary (`sources/`) that fall apart as soon as you check field scales, temperatures, and primary papers.
2. **Benchmark & literature horseshit**: places where published primary papers or surveys overstate absence claims, mislabel basis sets, or smuggle real-orbital / adiabatic approximations across regimes where they fail.
3. **Our own horseshit (`strongfield` `v0.1.0`)**: every finite-difference crutch, scaling cliff, basis compromise, missing correlation layer, and frozen-density shortcut currently sitting in `src/`, together with the concrete calculation or crate/module upgrade required to kill it.

Nothing here is excused by naming it. Naming a shortcut only tells the next commit where the shovel goes.

---

## 1. Lore Horseshit (Killed by Numbers, Still Worth Keeping on the Wall)

### 1.1 "Magnetic white dwarfs host perpendicular paramagnetic chemistry"
- **Why it is horseshit**: Perpendicular paramagnetic bonding (Lange et al., *Science* 337:327, 2012) needs $B \gtrsim 0.2\text{--}2.5\,B_0$ ($B_0 = 2.3505 \times 10^9\text{ G} = 2.3505 \times 10^5\text{ T}$) to overtake covalent singlet states, and even at $B = 0.4\,B_0$ its binding energy is $\sim 1\text{ kJ/mol}$ ($\approx 120\text{ K}$), reaching $31\text{--}38\text{ kJ/mol}$ ($\approx 3700\text{--}4600\text{ K}$) only around $2.25\text{--}2.5\,B_0$.
- **Astrophysical reality**: Observed magnetic white dwarfs top out near $800\text{--}1000\text{ MG}$ ($0.35\text{--}0.43\,B_0$; Ferrario et al. 2015), and their photospheres sit at $T \ge 4000\text{--}50000\text{ K}$. Every securely identified molecule on a magnetic white dwarf ($\text{CH}$, $\text{C}_2$ in G 99-37 at $\sim 7.5\text{ MG}$ and GJ 841B at $1.3\text{ MG}$) lives at $B \le 0.003\,B_0$—ordinary covalent Paschen–Back spectroscopy. No known star is simultaneously at $B \sim 1\text{--}3\,B_0$ and $T \lesssim 1500\text{ K}$.

### 1.2 "Peculiar carbon white-dwarf (`DQpec`) bands are exotic magnetic molecules"
- **Why it is horseshit**: Blue-shifted Swan-like troughs in cool `DQpec` atmospheres move by $100\text{--}300\text{ \AA}$, whereas non-perturbative neural-network VMC with London phases (Lü et al., arXiv:2609.18826, 2026) confirms the $\text{C}_2$ Swan transition shifts by $< 1500\text{ cm}^{-1}$ up to $0.4\,B_0$ and in the **wrong direction**. Dense-helium pressure shifting ($\sim 0.15\text{ g/cm}^3$; Kowalski 2010; Blouin & Dufour 2019) explains the bulk of `DQpec` shifts.

### 1.3 "Neutron-star Ruderman chains are ready-made *Dragon's Egg* polymers"
- **Why it is horseshit until proved otherwise**:
  1. **Thermal ratio $k_B T / D_e$ is no kinder than on a white dwarf**: At $B = 10^{12}\text{ G}$ ($425\,B_0$), $\text{H}_\infty$ chain cohesive energy per atom is $20\text{--}60\text{ eV}$, while neutron-star surface temperatures are $T = 10^5\text{--}3\times 10^6\text{ K}$ ($k_B T = 8.6\text{--}260\text{ eV}$). Only the coldest, highest-field surfaces ($B \gtrsim 10^{13}\text{--}10^{14}\text{ G}$, $T \lesssim T_{\text{crit}}$; Medin & Lai 2007) condense at all.
  2. **Gravitational stratification**: Neutron-star surface gravity ($g \sim 2 \times 10^{14}\text{ cm/s}^2$) separates $\text{C}/\text{O}/\text{He}/\text{H}$ on timescales of seconds unless accretion, spallation, or solid-crust pinning actively mixes them. A heteronuclear sequence copolymer (`-H-C-H-He-`) is dead on arrival if its constituent elements do not coexist in the same layer.
  3. **Motional Stark decentering**: Moving across $\mathbf{B}$ at thermal velocity $\mathbf{v}_\perp$ induces a rest-frame electric field $\mathbf{E}_{\text{mot}} = \mathbf{v}_\perp \times \mathbf{B}$ that pulls electrons into decentered cyclotron orbitals (Potekhin 1994/2014). Infinite-nuclear-mass clamped-chain calculations ignore both zero-point motion ($\sim 20\text{--}30\%$ of $D_e$ for H) and $\mathbf{v}\times\mathbf{B}$ decentering.

### 1.4 "Magmatter / monopolium is just Bohr scaling at $g = 137/2\,e$"
- **Why it is horseshit**: Plugging Dirac's quantization $g_D = \hbar c / (2e)$ into non-relativistic Bohr formulas gives $g_D^2 / (\hbar c) = 1/(4\alpha) \approx 34.26 \gg 1$. There is no perturbative $\alpha_g \ll 1$ expansion, and for a point monopole + fermion (or dyon pair) the radial Dirac equation hits supercritical $1/r$ / $1/r^2$ short-distance behavior controlled entirely by the unknown UV monopole core radius $R_c$. Without specifying the GUT/electroweak monopole core profile, "atomic radii" and "binding energies" are worldbuilding inputs, not predictions.

---

## 2. Literature & Benchmark Horseshit Caught During Verification

1. **Mislabeled 9-decimal FCI basis in Lopez-Rodriguez et al. (2026, arXiv:2609.15327)**:
   - Tables I and II and p. 5 state that $\text{H}_2$ and $\text{HeH}^+$ were computed in uncontracted `unc-cc-pVTZ`, quoting $E(\text{H}, B=0) = -0.499\,826\,E_h$ and $E(\text{H}_2, R=1.0\,a_0, B=0) = -1.122\,127\,501\,E_h$.
   - **Exact variational refutation**: Standard Dunning (1989) `5s` uncontracted `cc-pVTZ` for hydrogen (`[33.87, 5.095, 1.159, 0.3258, 0.1027]`) has exact 1-electron Rayleigh–Ritz minimum **$-0.499\,809\,811\,E_h$**, and exact 2-electron FCI $\text{H}_2(R=1.0, B=0) = -1.122\,013\,536\,E_h$. No wavefunction in `unc-cc-pVTZ` can variationally reach $-1.122\,127\,501\,E_h$.
   - Running `un-aug-cc-pvtz` (`Spherical`, adding Dunning's diffuse `0.02526` shell) yields **$-1.122\,127\,501\,E_h$ to all nine decimal places** across every geometry and field in Tables I & II. Meanwhile their companion repository ships a contracted segmented file named `unc-cc-pvtz.gbs`. Both the negative control (`un-cc-pvtz`) and the exact 9-decimal match (`un-aug-cc-pvtz`) are pinned in `tests/literature_benchmarks.rs`.
2. **Silent Cartesian `6d` vs. spherical `5d` ambiguity in `LONDON` benchmarks**:
   - Austad et al. (*PCCP* 22:23502, 2020) report `Lu-aug-cc-pVTZ` FCI benchmarks for $\text{He}$ and quintet $\text{He}_2$ at $B = 1.0\,B_0$ (`He 1^1S_0 = -2.726992 Eh`) without stating spherical vs. Cartesian $d$-shells in Table IV. Spherical `5d` gives `-2.725921 Eh` ($1.07\text{ m}E_h$ higher because the isotropic $r^2 e^{-\alpha r^2}$ contaminant of Cartesian `6d` supplies radial flexibility starved by magnetic compression!). Cartesian `6d` reproduces `-2.726991 Eh` directly.
3. **Overbroad "zero barriers / zero isomers / only fs dynamics" survey claims**:
   - As documented in `docs/checked-sources.md`, finite-field literature *does* contain excited-state/rotational barriers on $\text{H}_2$ curves (Detmer et al. 1998), 1e/2e mixed nuclear-sequence chain isomers $\text{H}_2\text{He}^{3+}$ (`H-H-He` vs. `H-He-H`, Turbiner et al. 2007), and 20–200 ps canonical BOMD ensembles at 1500 K (Culpitt et al. 2021–2023; Peters et al. 2021). What is genuinely missing in the literature is a **bimolecular chemical-reaction transition state, intrinsic reaction coordinate, and Berry-screened rate constant** in London orbitals, and **neutral many-electron heteronuclear sequence chains** with swap vs. scission barriers.

---

## 3. What Still Feels Like Horseshit Inside `strongfield` Right Now

### 3.1 Finite-Difference Nuclear Gradients, Hessians, and Berry Curvature (`src/vibrations.rs`, `src/reactions.rs`)
- **What we do right now**:
  - Geometry optimization (`bfgs_minimize`), P-RFO transition-state search (`prfo_saddle_optimize`), Climbing-Image NEB (`climbing_image_neb`), and $3N \times 3N$ Hessians (`numerical_hessian`) all differentiate the energy by central finite differences ($2 \times 3N$ or $6N^2$ full London-integral + SCF/FCI evaluations!).
  - Electronic Berry curvature $\Omega_{\mu\nu}^{\text{elec}}$ (`compute_scf_berry_curvature`) uses Culpitt et al. (2021)'s 4-point finite-difference plaquette determinant $\operatorname{Im}\ln\det\langle\Phi(\mathbf{R})\mid\Phi(\mathbf{R}+\boldsymbol{\delta})\rangle$, implemented **only for single-determinant RHF/UHF**, not correlated FCI wavefunctions!
- **Why this feels like horseshit**:
  - Central differences amplify SCF/Davidson convergence noise ($10^{-11}\,E_h / \delta^2 \sim 10^{-5}\,E_h/a_0^2$), force translational sum-rule projection (`project_out_translations`) to clean up $\sim 3\text{--}8\text{ cm}^{-1}$ FD drift, and make $>4$-atom saddle searches painfully expensive.
  - Near spin-state or avoided crossings—precisely where reaction barriers live—UHF Berry curvature can diverge from exact FCI Berry curvature.
- **How to kill it**:
  1. Implement **analytical London-GTO nuclear energy gradients** (Tellgren, Reine, Helgaker, *JCP* 137:124101, 2012): differentiate both the primitive shift and the explicit $\frac{i}{2}\mathbf{B}\times\mathbf{R}_A\cdot\mathbf{r}$ phase factor in McMurchie–Davidson (`L_max + 1` Hermite pass), contracted against relaxed SCF or FCI 1-RDM + 2-RDM (`1.5x` cost of a single energy evaluation instead of `6N x`!).
  2. Add **correlated FCI plaquette Berry curvature** $\langle \Psi_{\text{FCI}}(\mathbf{R}) \mid \Psi_{\text{FCI}}(\mathbf{R} + \boldsymbol{\delta}) \rangle$ (contracting the non-orthogonal AO overlap matrix between displaced London bases with determinant-string Slater–Condon overlaps via Löwdin cofactors) and analytical coupled-perturbed London-HF Berry curvature (Culpitt et al., *JCP* 156:044134, 2022).

### 3.2 Dense $N_{\text{ao}}^4$ Complex ERI Storage and $\mathcal{O}(N_{\text{ao}} N_{\text{mo}}^4)$ MO Transform (`src/integrals.rs`, `src/fci.rs`)
- **What we do right now**:
  - `MolecularIntegrals::eri` materializes a dense `Vec<Complex64>` of length $N_{\text{ao}}^4$ (`16 bytes * N_ao^4`). At $N_{\text{ao}} = 60$ that is $207\text{ MB}$; at $N_{\text{ao}} = 120$ it is $3.3\text{ GB}$; at $N_{\text{ao}} = 200$ (`25.6 GB`) it blows past workstation RAM.
  - Because London phases break real 8-fold $(ab|cd)$ permutation symmetry down to 2-fold particle+Hermitian symmetry $(ab|cd) = (cd|ab) = (ba|dc)^*$, we compute $N_{\text{pair}}(N_{\text{pair}}+1)/2$ shell-quartets where $N_{\text{pair}} = N_{\text{sh}}^2$.
- **How to kill it**:
  - Implement **Resolution-of-the-Identity (RI / density fitting) and Cholesky decomposition** for London integrals (Pausch & Klopper 2020; Blaschke & Stopkowicz, arXiv:2108.11370, 2021) using *field-free real auxiliary GTOs* $(P|Q)$—which preserves exact gauge-origin invariance of $(ab|P)(P|Q)^{-1}(Q|cd)$ while cutting storage from $N_{\text{ao}}^4$ to $N_{\text{aux}} N_{\text{ao}}^2$ ($>100\times$ smaller) and turning Fock builds + MO transforms into BLAS-3 `faer` complex GEMMs!

### 3.3 The Correlation Canyon Between London-UHF and All-Electron FCI (`src/scf.rs`, `src/fci.rs`, `src/bin/intermediate_study.rs`)
- **What we do right now**:
  - For 2–4 electron species ($\text{H}_2$, $\text{HeH}^+$, $\text{H}_3$, $\text{H}_4$, $\text{He}_2$), `run_fci` is **exact** within the AO basis.
  - For 12–19 electron carbon species ($\text{C}_2$, $\text{C}_3$, $\text{C}_2\text{H}$), all-electron FCI in `cc-pVDZ` ($\binom{28}{12} \approx 3 \times 10^7$ spin-polarized or $\sim 10^{13}$ mixed-spin determinants) is too big for brute-force FCI, so `intermediate_study` drops all the way down to **London-UHF**!
- **Why this feels like horseshit**:
  - We *know* from `test_lange_2012_and_furness_2015` that London-UHF underestimates perpendicular paramagnetic binding energies by **25–49%** (`2.340 mE_h` UHF vs. `4.554 mE_h` FCI for triplet $\text{H}_2$ at $1.0\,B_0$!) because dynamical angular correlation around the field axis contributes half the well depth. Making sharp thermochemical claims about $\text{C}_2 + \text{H} \rightleftharpoons \text{C}_2\text{H}$ or high-spin $\text{C}_3$ isomerism on bare UHF alone leaves a $20\text{--}50\text{ kJ/mol}$ correlation blind spot.
- **How to kill it**:
  1. Add **frozen-core Complex CASCI / Active-Space FCI** directly on top of `src/fci.rs` (folding doubly occupied $1s^2$ carbon cores into an effective core Fock operator $h^{\text{core-eff}}_{pq}$ and running exact `run_fci` in the 8–12 valence/high-$|m|$ orbital space!). That takes ~120 lines of exact math and immediately unlocks correlated $\text{C}_2$, $\text{CH}$, $\text{C}_2\text{H}$, and $\text{C}_3$!
  2. Add **Complex Coupled-Cluster (`CCSD` / `(T)`)** and **variational / unitary `UCCSD`**, keeping in mind Culpitt et al. (2023)'s warning that non-variational projective `CCSD` can yield tiny non-physical imaginary energy parts in tilted fields without anti-Hermitian symmetrization.

### 3.4 Field-Free Isotropic Gaussian Basis Starvation Above $B \approx 0.5\,B_0$ (`src/basis_data.rs`, `src/integrals.rs`)
- **What feels like horseshit**:
  - Dunning `cc-pVXZ` / `aug-cc-pVXZ` exponents were variationally fit to spherical atoms at $B = 0$. Above $B \sim 0.5\,B_0$, magnetic compression squeezes transverse radii to $\ell_B = B^{-1/2}\,a_0$ while ground-state carbon populates $2p_{-1}$ and $3d_{-2}$ ($M_L = -3$) shells (`Pemberton 2022`). At $B \gtrsim 5\,B_0$, isotropic GTOs fail catastrophically unless uncontracted and augmented with tight transverse / high-$L$ functions; and at $B \gtrsim 100\,B_0$, isotropic McMurchie–Davidson Hermite recurrences suffer catastrophic cancellation on high-$L$ shells (`f_yyy` loses digits at $B = 128\,B_0$).
  - Meanwhile our `BasisSet::build_anisotropic_z` computes exact anisotropic 2e integrals via 1D Laplace Gauss–Legendre quadrature (`10..=48` log-spaced panels) rather than analytical Obara–Saika anisotropic vertical/horizontal recurrences (Aldrich & Greene 1979; Schmelcher & Cederbaum 1988).

### 3.5 Landau-Regime Shortcuts (`src/landau.rs`)
- **What is genuine**: Exact lowest-Landau-level cylindrical wavefunctions, exact Bessel-$J_\nu$ off-axis nuclear-electron couplings $V^{\text{ne}}_{m_1 m_2}(z)$ for arbitrary 3D displacements $(R_\perp, \phi_R)$, exact Toeplitz Hartree/Fock kernels $U_{m_1 m_2}$ and $K_{m_1 m_2}$, and local Danz–Glasser + Skudlarski–Vignale magnetic exchange-correlation (`solve_landau_multichannel_ks`).
- **What still feels like horseshit**:
  1. **Diagonal-$m$ Hartree approximation during off-axis swaps**: When an atom steps off-axis during a `H-C-H -> C-H-H` bypass swap, $|m|$ ceases to be conserved, generating off-diagonal density blocks $P^{m_1 m_2}(z)$. `solve_landau_multichannel_ks` feeds the exact 3D non-axisymmetric density $\rho(r_\perp, \phi, z)$ into $V_{\text{xc}}$ and includes exact off-diagonal $V^{\text{ne}}_{m_1 m_2}$, **but approximates the direct Hartree integral using diagonal-$m$ $U_{m_1 m_2}$** rather than the full azimuthal multipole $\delta_{m_1 - m_1', m_2' - m_2} U_{m_1 m_1' m_2 m_2'}(z - z')$. That misses electron-cloud dipole polarization screening during the off-axis saddle!
  2. **Open finite chains ($N \le 4$) instead of periodic Bloch copolymers**: Open ends have $10\text{--}30\text{ eV}$ edge effects in the Landau regime; true sequence-stability claims need a 1D periodic Bloch solver with Ewald/multipole lattice sums (`-\Delta Q^2 \zeta(3) / (4 a^3)` alternating-charge stabilization!).
  3. **Frozen-density interchain registry (`interchain_registry_energy`)**: Our lateral chain-packing curve integrates electrostatic Madelung + multipole registry of converged chain densities without **inter-chain Pauli orthogonalization and exchange repulsion** ($\propto e^{-d_\perp^2 / (2 \ell_B^2)}$). Thus it accurately measures the *sign and corrugation* of heteronuclear sequence recognition at $d_\perp \gtrsim 3.5\,\ell_B$, **not** the equilibrium interchain contact spacing!
  4. **$\mathcal{O}(N_z^2)$ matrix-vector Toeplitz convolutions**: Every Hartree/exchange build in `src/landau.rs` currently multiplies dense $N_z \times N_z$ Toeplitz matrices instead of zero-padded $\mathcal{O}(N_z \log N_z)$ FFT convolutions (`rustfft`).
  5. **Validity ceiling/floor of LLL adiabaticity**: For carbon ($Z = 6$), $b \gg 2 Z^3 = 432$ requires $B \gg 10^{12}\text{ G}$. At $B = 10^{12}\text{ G}$ ($b = 425$), inner carbon shells still mix higher Landau levels $n_L \ge 1$! True quantitative C-chain chemistry at $10^{12}\text{ G}$ needs at least $n_L \in \{0, 1, 2\}$ Landau channels.

### 3.6 Hand-Picked Starting Geometries vs. Unbiased 3D Global Search
- Optimizing hand-seeded linear, $D_{3h}$ triangle, and $D_{4h}$/$D_{2h}$ planar geometries will **miss** spontaneously chiral, tilted, or pyramidalized minima (like Pemberton et al. 2022's tilted pyramidal $\text{CH}_4$ at $1.0\,B_0$ or Austad et al. 2020's secondary $\theta \approx 24^\circ$ minimum in quintet $\text{He}_2$). Real discovery requires random-structure generation (`AIRSS` / basin-hopping) with random field orientations $(\theta, \phi)$ and spin multiplicities.

### 3.7 Linear Algebra & Missing External Crates (`Cargo.toml`)
- `nalgebra 0.33`'s pure-Rust complex `symmetric_eigen()` and `DMatrix<Complex64>` GEMM are $5\text{--}20\times$ slower than SIMD-vectorized **`faer`** on $N \ge 50$ complex Hermitian matrices, and `src/landau.rs` lacks **`rustfft`** for $\mathcal{O}(N_z \log N_z)$ Coulomb/exchange convolutions. Pulling in `faer` and `rustfft` is pure leverage with zero semantic bloat.
