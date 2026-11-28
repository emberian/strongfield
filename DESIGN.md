# Engineering Design: Non-Perturbative Strong-Field Chemistry (`strongfield`)

## 1. Scientific Scope and Regimes

`strongfield` maps molecular binding, isomerism, and chemical reactivity as a function of magnetic field strength $B$ (measured in atomic units $B_0 = \hbar / (e a_0^2) = 2.35051756758 \times 10^5\text{ T} = 2.35051756758 \times 10^9\text{ G}$) across the two non-perturbative regimes where magnetism competes with or dominates Coulomb forces:

1. **Intermediate Regime ($0 \le B \le 5\,B_0$, magnetic white dwarfs up to $0.43\,B_0$ and laboratory donor analogues up to $\sim 2.5\,B_0$):**
   - Exact gauge-origin-invariant molecular integrals over **London atomic orbitals** (GIAOs), both **isotropic Cartesian Gaussians** (Tellgren, Soncini, and Helgaker, *J. Chem. Phys.* 129:154114, 2008) and **cylindrically anisotropic London Gaussians** aligned with $\mathbf{B}$ (Schmelcher and Cederbaum, *Phys. Rev. A* 37:672, 1988) for arbitrary 3D molecular geometries and orientations.
   - Complex Restricted, Unrestricted, and two-component Generalized Hartree–Fock (RHF, UHF, GHF) with Pulay DIIS, level shifting, and state-overlap tracking across spin-manifold crossings.
   - Exact determinant-string **Complex Full Configuration Interaction (FCI)** (and CISD for larger electron counts) with Hermitian Davidson diagonalization, matching the LONDON benchmarks of Lange et al. (*Science* 337:327, 2012), Stopkowicz et al. (*J. Chem. Phys.* 143:074110, 2015), Lehtola et al. (*Mol. Phys.* 118:e1597989, 2019), and Austad et al. (*PCCP* 22:23502, 2020).
   - **Reaction barriers, stationary points, and vibrational modes in finite fields:** Nudged-elastic-band (NEB) / eigenvector-following saddle search and finite-difference Hessian + electronic Berry-curvature Lorentz-screening analysis (Culpitt et al., *J. Chem. Phys.* 155:024104, 2021), applied first to the $\text{H} + \text{H}_2 \rightleftharpoons \text{H}_3^\ddagger \rightleftharpoons \text{H}_2 + \text{H}$ exchange reaction across doublet ($M_s = -1/2$) and quartet ($M_s = -3/2$) manifolds, and to $\text{H}_4$, $\text{He}_{3,4}$, $\text{HeH}^+ + \text{H}$, and high-spin $\text{C}_2 / \text{C}_3 / \text{C}_2\text{H}$ clusters.

2. **Landau Regime ($10^2\,B_0 \le B \le 10^6\,B_0$, neutron-star and magnetar surfaces $10^{11}\text{–}10^{15}\text{ G}$):**
   - Multi-orbital 1D adiabatic Landau-cylindrical Hartree–Fock and Kohn–Sham DFT solver (generalizing Lai, *Rev. Mod. Phys.* 73:629, 2001 and Medin and Lai, *Phys. Rev. A* 74:062507, 062508, 2006 from homonuclear systems to **arbitrary heteronuclear sequences** $(Z_1, Z_2, \dots, Z_K)$ in finite chains and periodic unit cells), cross-calibrated at $B = 10^2\text{–}10^3\,B_0$ against 3D anisotropic London-GTO HF/FCI on short chains.
   - Quantitative test of the *Dragon's Egg* sequence-polymer hypothesis: mixing enthalpies $\Delta E_{\text{mix}}$, sequence-isomer splittings $\Delta E_{\text{seq}}$, off-axis neighbour-swap barriers $\Delta E_{\text{swap}}^\ddagger$ versus scission $\Delta E_{\text{break}}$, and inter-chain lateral registry discrimination $\Delta E_{\text{reg}}$ at envelope temperatures $T \sim 10^5\text{–}10^6\text{ K}$.

3. **Supercritical Magnetic-Monopole Bound States (`monopole`):**
   - Radial Dirac and Klein–Gordon boundary-value solver for opposite magnetic charges $\alpha_g = g_D^2 / (\hbar c) = 1/(4\alpha) \approx 34.259$, demonstrating explicitly why the unregularized Dirac Hamiltonian fails self-adjointness for $|\kappa| \le 34$ ($\gamma = \sqrt{\kappa^2 - \alpha_g^2} \in i\mathbb{R}^+$) and quantifying supercritical Dirac-sea diving as a function of monopole core radius $R_c$.

---

## 2. Concrete Data Structures

### 2.1 Geometry, Field, and London Basis (`src/basis.rs`)
- `MagneticField`: `{ b_vec: [f64; 3], gauge_origin: [f64; 3], g_spin: f64 }`. Stores $\mathbf{B}$ in $B_0$ units, explicit gauge origin $\mathbf{O}$ (retained explicitly in kinetic integrals so gauge-origin invariance is an active algebraic check rather than dead code), and $g_s$ (default `2.0`).
- `Nucleus`: `{ atomic_number: u32, charge: f64, position: [f64; 3], mass_au: f64 }`.
- `PrimitiveLondonGto`:
  ```rust
  pub struct PrimitiveLondonGto {
      pub center: [f64; 3],       // A
      pub alpha_perp: f64,        // Gaussian exponent perpendicular to B (isotropic: alpha_perp == alpha_para)
      pub alpha_para: f64,        // Gaussian exponent parallel to B
      pub angular: [u8; 3],       // Cartesian powers (l, m, n)
      pub k_vec: [f64; 3],        // k_a = 0.5 * B x (A - O); zeroed only in CommonOrigin diagnostic mode
      pub norm: f64,              // Exact L2 normalization factor
  }
  ```
- `ContractedShell` and `BasisSet`:
  - `ContractedAo { center_idx: usize, angular: [u8; 3], primitives: Vec<(f64, PrimitiveLondonGto)> }`.
  - Built-in embedded basis tables (STO-3G, 6-31G, cc-pVDZ, aug-cc-pVDZ, cc-pVTZ, aug-cc-pVTZ in both contracted and `un-` uncontracted forms for H, He, Li, B, C, N, O, F) plus even-tempered / Schmelcher–Cederbaum field-adapted anisotropic generators.

### 2.2 Complex Boys Function and Integral Tensors (`src/boys.rs`, `src/integrals.rs`)
- `boys_complex_vec(n_max: usize, z: Complex64, out: &mut [Complex64])`:
  - Evaluates $F_n(z) = \int_0^1 t^{2n} e^{-z t^2}\,dt$ for $0 \le n \le n_{\max}$, $z \in \mathbb{C}$.
  - Regime split:
    1. $|z| \le 16.0$: Convergent Taylor series evaluated at $n_{\text{top}} = n_{\max}$ to $< 10^{-16}$ tolerance, followed by **downward recursion** $F_{n-1}(z) = \frac{2z F_n(z) + e^{-z}}{2n - 1}$, which is unconditionally stable throughout $\mathbb{C}$ (including $\operatorname{Re}(z) < 0$ where upward recursion loses all significant digits).
    2. $|z| > 16.0, \operatorname{Re}(z) \ge 0$: Asymptotic erf representation $F_0(z) = \frac{\sqrt{\pi}}{2\sqrt{z}} - \frac{e^{-z}}{2z} w_{\text{cf}}(\sqrt{z})$ using Lentz continued fraction for $\operatorname{erfc}(\sqrt{z})$ in the right half-plane $\operatorname{Re}(\sqrt{z}) > 0$, combined with upward recursion (stable for $|z| > 16 > n_{\max}$ when $\operatorname{Re}(z) \ge 0$) or Miller downward seed when $n_{\max} > |z|$.
    3. $|z| > 16.0, \operatorname{Re}(z) < 0$: Exact Kummer / asymptotic $\operatorname{erfi}$ decomposition $F_n(-w)$ ($w = -z$, $\operatorname{Re}(w) > 0$) via downward recursion from $n_{\text{top}} = n_{\max} + \lceil |z| \rceil + 25$ or 32-point Gauss–Legendre quadrature on $[0, 1]$ (for $|z| \le 80$, 32-point GL on $[0,1]$ split at $1/2$ achieves $10^{-15}$ in $< 150\text{ ns}$ with zero branch-cut discontinuities!).
- `EriStore`:
  - Dense Hermitian-packed or 4-index flat `Vec<Complex64>` of size $N_{\text{ao}}^4$ for $N_{\text{ao}} \le 140$ ($140^4 \times 16\text{ B} = 6.1\text{ GB}$), plus **direct / Cholesky-screened** mode using the exact complex Cauchy–Schwarz upper bound:
    $$|(ab|cd)| \le Q_{ab} Q_{cd}, \qquad Q_{ab} := \sqrt{\operatorname{Re}(ab|ba)} \ge 0$$
    Note the swapped bra-ket index in $(ab|ba) = \iint |\omega_a^*(1)\omega_b(1)| \dots$: because $\rho_{ab}(\mathbf{r}) = \omega_a^*(\mathbf{r})\omega_b(\mathbf{r})$ has conjugate $\rho_{ba}(\mathbf{r})$, the positive-definite Coulomb norm is $(ab|ba)$, *not* $(ab|ab)$ (which is complex and smaller in magnitude, so using $|(ab|ab)|$ as a screening bound silently drops non-negligible integrals at finite $B$).

### 2.3 Mean-Field and Exact Correlated Wavefunctions (`src/scf.rs`, `src/fci.rs`)
- `ScfState`:
  - `RHF`: `{ c_mo: DMatrix<Complex64>, eps: Vec<f64>, density: DMatrix<Complex64>, energy_total: f64 }`.
  - `UHF`: Separate $(\mathbf{C}^\alpha, \mathbf{C}^\beta)$ in fixed $(N_\alpha, N_\beta)$ spin projection $M_s = \frac{1}{2}(N_\alpha - N_\beta)$ with coupled $\alpha/\beta$ Pulay DIIS.
  - `GHF`: $2N_{\text{ao}} \times 2N_{\text{ao}}$ spinor Fock matrix $\mathbf{F}^{\text{2c}}$ including arbitrary spin-field coupling $\frac{g_s}{4}\mathbf{B}\cdot\boldsymbol{\sigma}$ for non-collinear spin phase transitions.
  - `DiisAccelerator`: Ring buffer of $m \le 10$ complex error matrices $\mathbf{e}_k = \mathbf{F}_k \mathbf{P}_k \mathbf{S} - \mathbf{S} \mathbf{P}_k \mathbf{F}_k$ in orthonormalized AO basis $\mathbf{X}^\dagger \mathbf{e}_k \mathbf{X}$, solving $\operatorname{Re}(\langle \mathbf{e}_i, \mathbf{e}_j \rangle_{\text{F}}) c_j = \lambda$ with $\sum_j c_j = 1$.
- `ComplexFciSolver`:
  - Determinant basis $\mathcal{D} = \mathcal{S}_\alpha(N_{\text{mo}}, N_\alpha) \times \mathcal{S}_\beta(N_{\text{mo}}, N_\beta)$, each spin string represented as a `u128` bitmask ($N_{\text{mo}} \le 128$) with precomputed single-excitation lookup tables `Vec<Vec<(usize, usize, i8)>>` (`(target_str_idx, pq_idx, fermi_sign)`).
  - Complex Hermitian Davidson solver keeping $k_{\text{sub}} \le 32$ subspace vectors `Vec<Vec<Complex64>>`, preconditioner $(H_{II} - E)^{-1}$ using exact diagonal determinant energies $H_{II} = \sum_{i\in I_\alpha \cup I_\beta} h_{ii} + \frac{1}{2}\sum_{i,j} ((ii|jj) - \delta_{\sigma_i\sigma_j}(ij|ji)) \in \mathbb{R}$.

### 2.4 Landau-Regime Heteronuclear Chain Solver (`src/landau.rs`)
- `LandauChainSystem`:
  - Sequence of nuclei $\{(Z_A, z_A, \mathbf{r}_{\perp A})\}$ along (or displaced off) $\hat{\mathbf{z}}$ in finite open boundaries $z \in [-L_z/2, L_z/2]$ or periodic supercell $z \in [0, L_{\text{cell}})$ with Bloch wavevector $k_z$.
  - Transverse Landau orbitals $W_m(\rho, \phi) = \frac{1}{\sqrt{2\pi m!}\,\rho_B} (\frac{\rho}{\sqrt{2}\rho_B})^m e^{-\rho^2/(4\rho_B^2)} e^{-i m \phi}$ ($\rho_B = b^{-1/2} a_0$, $b = B/B_0$, lowest Landau level $n_L = 0$, $m \ge 0$, all electrons spin-down $m_s = -1/2$).
  - Precomputed effective 1D Coulomb kernels $V_{m}(z)$ (electron–nucleus, including exact off-axis $(\rho_A > 0)$ Bessel/Gaussian convolution for neighbour-swap transition states!) and $U_{mm'}(|z - z'|)$ / $K_{mm'}(|z - z'|)$ (direct and exact Fock exchange 1D kernels, plus Medin–Lai local-exchange comparison mode).
  - Longitudinal discretization on uniform Fourier / sincere-DVR grid $N_z \in [128, 1024]$; FFT-accelerated convolution $\mathcal{O}(M^2 N_z \log N_z)$ per SCF step.

---

## 3. Computational Costs and Scaling

| Component | Time Complexity | Memory Footprint | Typical Wall Time (24 cores) |
|---|---|---|---|
| Isotropic London ERIs (`McMurchie-Davidson`) | $\mathcal{O}(N_{\text{prim}}^4 L^4)$ with $\frac{1}{4}$ symmetry + $(ab\|ba)$ screening | $16 N_{\text{ao}}^4$ bytes (dense) or $\mathcal{O}(N_{\text{sig}}^2)$ | $N_{\text{ao}}=92$ ($\text{H}_2$ un-aug-cc-pVTZ): $\sim 0.4\text{ s}$; $N_{\text{ao}}=138$ ($\text{H}_3$): $\sim 1.8\text{ s}$ |
| Anisotropic London ERIs (32-pt GL Laplace) | $\mathcal{O}(32 \cdot N_{\text{prim}}^4 L^2)$ | $16 N_{\text{ao}}^4$ bytes | $N_{\text{ao}}=60$: $\sim 0.3\text{ s}$ |
| Complex RHF / UHF / GHF SCF (30 iters) | $\mathcal{O}(N_{\text{iter}} N_{\text{ao}}^4)$ (or $N_{\text{sig}}^2$) + $\mathcal{O}(N_{\text{ao}}^3)$ diag | $\sim 20 N_{\text{ao}}^2 \times 16\text{ B}$ | $< 0.05\text{ s}$ ($N_{\text{ao}} \le 100$) |
| 4-index AO $\to$ MO transformation | $\mathcal{O}(4 N_{\text{ao}} N_{\text{mo}}^4)$ (quarter-step) | $32 N_{\text{mo}}^4$ bytes | $N_{\text{mo}}=92$: $\sim 0.15\text{ s}$ |
| Complex FCI Davidson ($\sigma$-build) | $\mathcal{O}(N_{\text{iter}} N_{\text{det}} N_{\text{mo}}^2 (N_\alpha + N_\beta))$ | $16 (k_{\text{sub}} + 2) N_{\text{det}}$ bytes | $\text{H}_3$ ($2\text{e}\alpha, 1\text{e}\beta$, $N_{\text{mo}}=69$, $N_{\text{det}}=161,\!985$): $\sim 0.8\text{ s}$/point; $\text{He}_2$ ($4\text{e}$, $N_{\text{mo}}=46$, $N_{\text{det}}=1.07\times 10^6$): $\sim 4\text{ s}$/point |
| Landau 1D Adiabatic HF/DFT | $\mathcal{O}(N_{\text{iter}} N_k M^2 N_z \log N_z)$ | $< 50\text{ MB}$ | $< 0.2\text{ s}$ per chain geometry |

---

## 4. Failure Modes and Mitigations

1. **Catastrophic cancellation in complex Boys $F_n(z)$ for $\operatorname{Re}(z) < 0$ or $|z| \sim n$:**
   - *Failure mode:* In strong fields ($B \gtrsim B_0$) and separated centers, $z = \alpha(\mathbf{P} - \mathbf{Q} - i\mathbf{K}_{12})^2$ acquires negative real part $\operatorname{Re}(z) = \alpha(|\mathbf{P}-\mathbf{Q}|^2 - |\mathbf{K}_{12}|^2) < 0$, making $e^{-z}$ exponentially large while $F_n(z)$ grows smoothly; upward recursion subtracts nearly equal huge complex numbers and destroys all precision within 5 steps.
   - *Mitigation:* Never use upward recursion for $\operatorname{Re}(z) < 0$ or $|z| \le \max(16, n_{\max})$. Use convergent Taylor + downward recursion for $|z| \le 16$, and adaptive Gauss–Legendre quadrature on $[0,1]$ (verified against 128-bit reference) for $\operatorname{Re}(z) < 0, |z| > 16$. Every regime boundary is unit-tested for continuity and derivative accuracy $< 10^{-14}$.
2. **Invalid Cauchy–Schwarz screening with $|(ab|ab)|$ instead of $(ab|ba)$:**
   - *Failure mode:* For complex orbitals, $(ab|ab)$ carries non-cancelling London wavevectors $\mathbf{k}_1 = \mathbf{k}_2 = \mathbf{k}_b - \mathbf{k}_a$ and exponentially decays as $e^{-k_1^2/(2p)}$, whereas $(ab|cd)$ with $\mathbf{k}_2 \approx -\mathbf{k}_1$ has $\mathcal{O}(1)$ magnitude! Screening on $|(ab|ab)|$ drops $\mathcal{O}(1)$ exchange integrals and breaks gauge invariance.
   - *Mitigation:* Screen exclusively on $Q_{ab} = \sqrt{\operatorname{Re}(ab|ba)}$, which is the exact Hilbert-space norm of $\omega_a^* \omega_b$ in the Coulomb metric, and assert $\operatorname{Im}(ab|ba) < 10^{-13}$ and $\operatorname{Re}(ab|ba) \ge -10^{-14}$ as a runtime invariant.
3. **Isotropic Gaussian basis collapse above $B \approx B_0$:**
   - *Failure mode:* Standard Dunning `aug-cc-pVXZ` sets lack tight transverse exponents $\alpha_\perp \sim B/4$ and high-$|m|$ angular functions ($d_{-2}, f_{-3}$) needed as cyclotron radius $\rho_B = B^{-1/2}$ shrinks below $a_0$ (Lehtola 2019; Åström & Lehtola 2023).
   - *Mitigation:* Quantify basis truncation error explicitly against `HelFEM` numerical HF limits, provide uncontracted `un-aug-cc-pVTZ` for $B \le 2.5\,B_0$ matching Lange (2012), and implement cylindrically anisotropic London Gaussians $(\alpha_\perp, \alpha_\parallel)$ for $B \ge B_0$.
4. **SCF convergence onto wrong orbital-angular-momentum / spin state across field-induced crossings:**
   - *Failure mode:* Between $0$ and $B_0$, atomic and molecular ground states switch $(M_s, M_L)$ repeatedly (e.g., $\text{C}$ atom switches to $3d_{-2}$ at $B_0$; $\text{H}_2$ crosses from $^1\Sigma_g^+$ to $^3\Sigma_u^+(\perp)$ at $0.18\,B_0$ and later to $^3\Pi_u(\parallel)$). Single core-Hamiltonian guesses land on excited saddle-point SCF solutions.
   - *Mitigation:* Seed SCF from multiple symmetry/phase-perturbed initial guesses plus continuation from adjacent $(B, \theta, \mathbf{R})$ points, check internal complex UHF/GHF stability, and use exact **Complex FCI** (which is strictly independent of orbital rotations within the span of the basis!) for all 2-to-4-electron reaction-barrier claims.
5. **Linear dependence (`S` near-singularity) in uncontracted augmented basis sets:**
   - *Failure mode:* `un-aug-cc-pVTZ` at short bond lengths ($R \approx 0.5\text{ Å}$ in strong fields) develops overlap eigenvalues $< 10^{-7}$.
   - *Mitigation:* Canonical Löwdin orthogonalization $\mathbf{X} = \mathbf{U}_S \mathbf{s}^{-1/2}$ discarding eigenvectors with $s_k < \tau_{\text{lindep}} = 10^{-8}$, logged explicitly in every calculation record.
6. **Born–Oppenheimer Lorentz-force unscreening in naive dynamics / TST:**
   - *Failure mode:* Bare nuclei in a magnetic field feel $+Z_K \dot{\mathbf{R}}_K \times \mathbf{B}$; without the electronic Berry curvature $\boldsymbol{\Omega}_{KL}^{\text{int}}$, neutral molecules artificially cyclotron-spiral instead of translating freely.
   - *Mitigation:* Static saddle heights $\Delta E^\ddagger(\theta, \phi; B)$ are invariant, while harmonic prefactors / normal modes near stationary points are solved using the generalized Quadratic Eigenvalue Problem $(\mathbf{H} - i\omega \boldsymbol{\Omega} - \omega^2 \mathbf{M})\hat{\boldsymbol{\eta}} = \mathbf{0}$ where $\boldsymbol{\Omega}_{KL} = Z_K \delta_{KL} [\mathbf{B}]_\times + \boldsymbol{\Omega}_{KL}^{\text{int}}$, yielding the gyroscopic no-recrossing transmission factor $\kappa_{\text{mag}}(\mathbf{B}) = \lambda^\ddagger(\boldsymbol{\Omega}) / \omega_b(\mathbf{0}) \le 1$.
