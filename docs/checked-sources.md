# Primary-Source Fact Audit of `sources/`

This document records the verification of outside factual claims across `sources/04-claude-sf-and-untouched.md`, `sources/47-claude-orions-arm.md`, and `sources/00-survey-2026-11-27.md` against primary literature, together with an explicit ledger of which primary sources were read in full and which could not be retrieved.

---

## 1. Reading Ledger: Who Read What, and How Closely

### 1.0 Provenance of This Audit
To avoid overstating coverage, each reading tier below names who inspected the text:
- **Direct full-text inspection by `Gemini 4 Carbon (High)` (primary coordinator)**: Tellgren, Soncini, & Helgaker (2008); Lange, Tellgren, Hoffmann, & Helgaker (2012); Austad, Borgoo, Tellgren, & Helgaker (2020); Culpitt, Peters, Tellgren, & Helgaker (2021); Tellgren, Culpitt, Peters, & Helgaker (2023); López-Rodríguez, Zalialiutdinov, Anikin, & Solovyev (2026, plus companion repository `Physfock/dboc-magnetic-field`); Lai (2001); López Vieyra & Turbiner (`arXiv:astro-ph/0212463`, 2002); Kleihaus & Kunz (`arXiv:hep-th/9909037`, 1999); Murdin et al. (*Nat. Commun.* **4**, 1469, 2013); Guillot et al. (`arXiv:1901.07998`, 2019); plus Hacker News item `34249489` and Campbell's Orion's Arm *"Magmatter"* page.
- **Full-text passes by `Gemini 4 Carbon` research subagents + independent 58-paper audit by `Kimi` ([`reviews/kimi-primary-literature-audit.md`](../reviews/kimi-primary-literature-audit.md))**: All remaining papers in §1.1 and §1.1b were read end-to-end across two dedicated read-only research passes (intermediate-regime quantum chemistry and Landau/astrophysics) and cross-checked independently by `Kimi` over the full 58-paper `sf-*` corpus.
- **Blind forensic review by `Claude Fable 5.2` ([`reviews/claude-fable-lopez-rodriguez-basis-audit.md`](../reviews/claude-fable-lopez-rodriguez-basis-audit.md))**: Given only the verbatim excerpts of `arXiv:2609.15327`, the companion repository files, and raw 1e/2e FCI numbers across eight basis configurations, independently audited the basis provenance and `R = 10 bohr` atomic-limit statement.

### 1.1 Primary Sources Read in Full (Complete PDF / Full-Text Extraction)

#### Intermediate-Regime Quantum Chemistry, Laboratory Analogues, and Molecular Dynamics
1. Tellgren, Soncini, and Helgaker, *J. Chem. Phys.* **129**, 154114 (2008) — non-perturbative London atomic orbitals and McMurchie–Davidson molecular integrals.
2. Lange, Tellgren, Hoffmann, and Helgaker, *Science* **337**, 327–331 (2012) — perpendicular paramagnetic bonding mechanism in $\text{H}_2$ and $\text{He}_2$.
3. Murdin et al., *Nat. Commun.* **4**, 1469 / `doi:10.1038/ncomms2466` (2013) — `Si:P` Lyman magnetospectroscopy up to $33\text{ T}$ ($B_0^{\text{Ry}} = 32.8\text{ T}$, Hartree field unit $2 B_0^{\text{Ry}} = 65.6\text{ T}$, $a_0^* = 3.17\text{ nm}$, anisotropic effective-mass Lanczos theory).
4. Tellgren, Teale, Furness, Lange, Ekström, and Helgaker, *J. Chem. Phys.* **140**, 034101 (2014) — non-perturbative Vignale–Rasolt current-DFT.
5. Thirumalai and Heyl, *Phys. Rev. A* **89**, 062508 / `arXiv:1409.3607` (2014) — carbon atom in intense magnetic fields.
6. Stopkowicz, Gauss, Lange, Tellgren, and Helgaker, *J. Chem. Phys.* **143**, 074110 / `arXiv:1505.08045` (2015) — finite-field coupled-cluster theory (`CCSD`, `CCSD(T)`).
7. Furness, Verbeke, Tellgren, Stopkowicz, Ekström, Helgaker, and Teale, *J. Chem. Theory Comput.* **11**, 4166–4177 / `arXiv:1505.07989` (2015) — meta-GGA current-DFT (`cTPSS`).
8. Detmer, Schmelcher, and Cederbaum, *Phys. Rev. A* **57**, 1767–1777 / `physics/9711003` (1998) — $\text{H}_2$ $\Pi$ manifold and global ground-state crossings across $0 \le B \le 100\,B_0$.
9. López Vieyra and Turbiner, `arXiv:astro-ph/0212463` / *Phys. Rev. A* **66** (2002) — $\text{H}_2^+$ ground state across $0 \le B \le 4.414 \times 10^{13}\text{ G}$ and arbitrary inclination $0^\circ \le \theta \le 90^\circ$.
10. Nader, López Vieyra, and Turbiner, *Phys. Rev. A* **100**, 012508 / `arXiv:1903.06533` (2019) — linear parallel $\text{H}_3$ quartet chain and $\text{H}_2^-$.
11. Lehtola, Dimitrova, and Sundholm, *Mol. Phys.* **118**, e1597989 / `arXiv:1812.06274` (2020) — fully numerical finite-element HF (`HelFEM`) for atoms and parallel diatomics up to $10\,B_0$.
12. Austad, Borgoo, Tellgren, and Helgaker, *Phys. Chem. Chem. Phys.* **22**, 23502–23521 / `arXiv:2005.04638` (2020) — singlet, triplet, and quintet $\text{He}_2$ bonding in strong magnetic fields.
13. Culpitt, Peters, Tellgren, and Helgaker, *J. Chem. Phys.* **155**, 024104 / `arXiv:2104.14861` (2021) — electronic Berry curvature and screened Lorentz forces in ab initio molecular dynamics.
14. Pemberton, Irons, Helgaker, and Teale, *J. Chem. Phys.* **156**, 204113 (2022) — unbiased structure searches on $\text{H}_n, \text{He}_n, \text{CH}_n$ ($n \le 5$) from $0$ to $1.0\,B_0$.
15. Monzel, Pausch, Peters, Tellgren, Helgaker, and Klopper, *J. Chem. Phys.* **157**, 054106 (2022) — Tajima propagator and MP2/GHF rovibrational dynamics of $\text{H}_2$ and $\text{LiH}$, including canonical ensembles at $1500\text{ K}$.
16. Tellgren, Culpitt, Peters, and Helgaker, *J. Chem. Phys.* **158**, 124124 / `arXiv:2212.10246` (2023) — molecular vibrations with velocity-dependent Berry–Lorentz forces (Quadratic Eigenvalue Problem).
17. Culpitt, Tellgren, Peters, Helgaker, and Li, `arXiv:2309.12240` (2023) — unitary coupled-cluster (`UCCSD`) vs. projective `CCSD` on $\text{H}_4$ and $\text{H}_2\text{O}$ in tilted magnetic fields.
18. Zalialiutdinov, Anikin, and Solovyev, `arXiv:2503.17367` (2025) — open-code coupled-cluster and FCI benchmarks on light diatomics up to $1.0\,B_0$.
19. Åström and Lehtola, `arXiv:2606.27160` (2026) — complex vs. real spherical-harmonic orbitals in atomic magnetic-field HF benchmarks.
20. López-Rodríguez, Zalialiutdinov, Anikin, and Solovyev, `arXiv:2609.15327` (2026) — diagonal Born–Oppenheimer correction (`DBOC`) and 9-decimal FCI tables for $\text{H}_2$, $\text{HeH}^+$, and $\text{LiH}$.

#### Landau-Regime Chains, Cold Pulsars, Crusts, White Dwarfs, and Soliton Monopoles
21. Ruderman, *Phys. Rev. Lett.* **27**, 1306–1308 (1971) — matter in superstrong magnetic fields on pulsar surfaces.
22. Lieb, Solovej, and Yngvason, *Phys. Rev. Lett.* **69**, 749–752 (1992) — heavy atoms in the strong magnetic field of a neutron star.
23. Lai and Salpeter, *Astrophys. J.* **491**, 270–285 / `astro-ph/9704130` (1997) — hydrogen phases on magnetized neutron stars.
24. Kleihaus and Kunz, *Phys. Rev. D* **61**, 025003 / `arXiv:hep-th/9909037` (1999) — static axially symmetric monopole–antimonopole ($Q = 0$) solution of the $SU(2)$ Yang–Mills–Higgs model (Taubes non-Bogomol'nyi saddle point).
25. Lai, *Rev. Mod. Phys.* **73**, 629–661 / `astro-ph/0009333` (2001) — matter in strong magnetic fields.
26. Jordan, Schmelcher, and Becken, *Astron. Astrophys.* **376**, 614–618 / `astro-ph/0106560` (2001) — stationary $\text{He I}$ components in magnetic DB white dwarfs.
27. Turbiner, `astro-ph/0506677` (2005) — helium/hydrogenic molecular ions in the atmosphere of `1E 1207.4-5209`.
28. Medin and Lai, *Phys. Rev. A* **74**, 062507 / `astro-ph/0607166` (2006) — density-functional theory of atoms and molecules in strong magnetic fields (`H`, `He`, `C`, `Fe`).
29. Medin and Lai, *Phys. Rev. A* **74**, 062508 / `astro-ph/0607277` (2006) — infinite chains and 3D condensed matter in strong magnetic fields.
30. Medin and Lai, *Mon. Not. R. Astron. Soc.* **382**, 1833–1852 / `arXiv:0708.3863` (2007) — condensed surfaces and vapor-phase equilibrium abundances on magnetic neutron stars.
31. Epele, Fanchiotti, García Canal, and Vento, *Eur. Phys. J. C* **56**, 87–95 (2008) — monopolium production and regulated Dirac/Schrödinger bound states.
32. Horowitz and Hughto, `arXiv:0812.2650` (2008) — shear moduli of Coulomb crystals in neutron-star crusts.
33. Horowitz and Kadau, *Phys. Rev. Lett.* **102**, 191102 (2009) — breaking strain of neutron-star crust.
34. Turbiner, López Vieyra, and Guevara, *Phys. Rev. A* **81**, 042503 / `arXiv:0909.1910` (2010) — charged hydrogen, helium, and mixed $\text{H–He}$ chains in strong magnetic fields.
35. Kowalski, *Astron. Astrophys.* **519**, L8 / `arXiv:1008.4542` (2010) — dense-helium pressure shifts of peculiar $\text{C}_2$ Swan bands in cool DQ white dwarfs.
36. Vornanen, Berdyugina, Berdyugin, and Piirola, *Astron. Astrophys.* **520**, L6 / `arXiv:1008.3903` (2010) — polarized $\text{CH}$ and $\text{C}_2$ Swan bands in `GJ 841B`.
37. Vornanen, Berdyugina, and Berdyugin, *Astron. Astrophys.* **557**, A38 / `arXiv:1308.4505` (2013) — spectropolarimetry of cool DQ white dwarfs.
38. Potekhin, *Phys.-Usp.* **57**, 735–770 / `arXiv:1403.0074` (2014) — atmospheres and radiating surfaces of neutron stars.
39. Ferrario, de Martino, and Gänsicke, *Space Sci. Rev.* **191**, 111–169 / `arXiv:1504.08072` (2015) — magnetic white dwarfs review.
40. Caplan, Cumming, Berry, Horowitz, and Mckinven, *Astrophys. J.* **860**, 148 (2018) — polycrystalline Coulomb crusts.
41. Guillot, Pavlov, Reyes, Reisenegger, Rodriguez, Rangelov, and Kargaltsev, *Astrophys. J.* **874**, 175 / `arXiv:1901.07998` (2019) — HST optical/FUV non-detection of `PSR J2144-3933` ($B = 1.9 \times 10^{12}\text{ G}$, unredshifted surface temperature $T < 42{,}000\text{ K}$, the coldest known neutron star).
42. Blouin and Dufour, *Mon. Not. R. Astron. Soc.* **490**, 4166–4176 / `arXiv:1910.06168` (2019) — carbon-polluted cool white dwarfs and the `DQpec` sequence.
43. Bagnulo and Landstreet, *Mon. Not. R. Astron. Soc.* **507**, 5902–5951 / `arXiv:2106.11109` (2021) — magnetism in the $20\text{ pc}$ volume-limited white-dwarf sample.
44. Hollands et al., *Mon. Not. R. Astron. Soc.* **520**, 3560–3575 / `arXiv:2301.04665` (2023) — `SDSS J1143+6615`, a DZ white dwarf with a $30\text{ MG}$ field identified via finite-field `EOM-CC`.
45. Hardy, Dufour, and Jordan, *Mon. Not. R. Astron. Soc.* **520**, 6135–6149 / `arXiv:2301.06605` (2023) — magnetic helium-rich (`DBH`) white dwarfs.
46. Berdyugin et al., *Astron. Astrophys.* **690**, A344 / `arXiv:2408.03614` (2024) — continuum polarization of featureless (`DC`) white dwarfs.
47. Bagnulo and Landstreet, *Astron. Astrophys.* / `arXiv:2611.06548` (2026) — magnetism in the oldest cool `DC` white dwarfs.
48. Hacker News item `34249489` (and parent story `34238028`, 2023-01-04) and Orion's Arm Encyclopaedia Galactica article *"Magmatter"* (`https://www.orionsarm.com/eg-article/48630634d2591`, Campbell 2008; rev. 2014).

### 1.1b Sources Read in Full Text Except Missing Supplement or XML Display Equations
1. Irons, David, and Teale, *J. Chem. Theory Comput.* **17**, 2166–2185 (2021) — analytical London-orbital nuclear gradients and geometry optimization *(all prose, tables, and numerical results read; PubMed Central XML extraction omitted display-equation math blocks)*.
2. Åström and Lehtola, *J. Phys. Chem. A* **127**, 10872 / `arXiv:2307.02635` (2023) — Gaussian basis-set truncation errors in strong magnetic fields *(full main text read)*.
3. Cheng and Teale, *J. Chem. Theory Comput.* (2023) — `GFN1-xTB-M1` tight-binding model in magnetic fields *(prose/tables XML extraction without PDF)*.
4. Lü, Fu, Gong, and Xiang, `arXiv:2609.18826` (2026) — gauge-including neural-network VMC (`GINN`) *(complete main text read; supplementary information not bundled in arXiv PDF)*.

### 1.2 Sources Checked via Bibliographic Metadata / Abstracts or Cited Indirectly
- **Checked via bibliographic / abstract metadata or secondary citations**: Lieb, Solovej, and Yngvason, *Commun. Pure Appl. Math.* **47**, 513–591 (1994) and *Commun. Math. Phys.* **161**, 77–124 (1994); Taubes, *Commun. Math. Phys.* **86**, 257 & 299 (1982); Atiyah and Hitchin, *The Geometry and Dynamics of Magnetic Monopoles* (1988); Reynolds and Shiozaki, *Phys. Chem. Chem. Phys.* **17**, 14280 (2015); Farhaz, Bischoff, Blaschke, and Stopkowicz, *J. Chem. Phys.* **163**, 044106 (2025); Caplan and Horowitz, *Rev. Mod. Phys.* **89**, 041002 (2017).
- **Unavailable / Not Retrieved Directly**:
  1. Tellgren, Reine, and Helgaker, *Phys. Chem. Chem. Phys.* **14**, 9492 (2012) — analytical GIAO integral derivatives (analytical gradient formulas were instead reconstructed directly from Tellgren et al. 2008 and Irons et al. 2021).
  2. Tellgren, Helgaker, and Soncini, *Phys. Chem. Chem. Phys.* **11**, 5489 (2009) — author-hosted PDF returned HTTP 403.
  3. Wibowo, Irons, and Teale (2022) on excited-state `MOM` optimization of triangular $^3\text{H}_3^+$ and $^4\text{H}_3$ — closed-access journal article; we therefore recomputed the equilateral triangular quartet $^4\text{H}_3$ surface directly at exact `Complex FCI` level in this repository.
  4. Orion's Arm 2014 member-only board thread behind the revised `300 GeV` magatom binding estimate — private forum not in public web archives; we instead solved the regulated two-body radial Dirac equation directly in `src/monopole.rs`.

---

## 2. Audit of `sources/04-claude-sf-and-untouched.md` (*Dragon's Egg*)

| Claim in `04-claude-sf-and-untouched.md` | Verdict | Primary-Source Evidence |
|---|---|---|
|HN `34249489` (2023-01-04) quote on Cheela reaction speed and entropy throughput | **Verified** | Exact verbatim quote from Hacker News item `34249489` (commenting on item `34238028`). |
|Forward's Cheela parameters: sesame-seed-sized, $10^6\times$ faster, $10^{12}\text{ G}$, $6.7\times 10^{10}\,g$, inspired by Frank Drake (1973) | **Verified as literary history** | Matches Forward's *Dragon's Egg* (1980) technical appendix ($B = 10^{12}\text{ G}$, $g = 6.7\times 10^{10}\,g_\oplus$, $T \approx 8200\text{ K}$, $\sim 0.5\times 5\text{ mm}$ flattened body) and Frank Drake, *Astronomy* (Dec. 1973, p. 5). |
|*"because the calculation was out of reach: strongly magnetised nuclear many-body structure"* and linking *"Nuclear pasta molecular dynamics ... (Horowitz, Caplan)"* to *"atoms in magnetar-strength fields form polymer chains (Ruderman 1971; Lai 2001)"* | **Conflates three distinct physical layers** | **Three distinct neutron-star strata must be kept separate:**<br>1. **Surface/envelope Landau chains** ($\rho \sim 10^0\text{–}10^6\text{ g cm}^{-3}$, Ruderman 1971; Lai 2001; Medin & Lai 2006–2007): internuclear spacing $a \sim 0.05\text{–}0.5\,a_0 \sim 2.5\times 10^3\text{–}2.5\times 10^4\text{ fm}$; bonding is purely **electromagnetic** ($n_L = 0$ Landau electrons, $10\text{–}10^3\text{ eV}$). While young pulsars ($T \sim 10^6\text{ K}$) are hot and gravitationally stratified, **old isolated pulsars cool below $4.2\times 10^4\text{ K}$** (`PSR J2144-3933` at $B = 1.9\times 10^{12}\text{ G}$ has $k_B T < 3.62\text{ eV}$ against $32\text{–}60\text{ eV}$ $\text{H}_2$/chain bonds; Guillot et al. 2019), well inside molecular/condensed territory.<br>2. **Outer/accreted multi-species Coulomb crusts** ($\rho \sim 10^7\text{–}10^{11}\text{ g cm}^{-3}$, Horowitz & Hughto 2008; Horowitz & Kadau 2009; Caplan et al. 2018): pressure-ionized multi-component Coulomb solids where chemical separation upon freezing occurs by construction; gravitational stratification of a fluid atmosphere does *not* eliminate multi-species crustal solid chemistry, which remains an independent open question.<br>3. **Inner-crust nuclear pasta** ($\rho \approx (0.5\text{–}1.5)\times 10^{14}\text{ g cm}^{-3}$, ~1 km deep; Caplan & Horowitz 2017): MeV strong-force rods/slabs where $\mu_N B \approx 3.15\text{ keV} \ll E_F \sim 80\text{ MeV}$ at $10^{12}\text{ G}$, so pasta dynamics is nearly unmagnetized. |
|*"atoms in magnetar-strength fields form polymer chains, which is established theory (Ruderman 1971; Lai 2001)"* | **Requires element & field qualification** | Ruderman (1971) claimed bound **iron** ($Z=26$) chains at ordinary pulsar fields $B \sim 10^{12}\text{ G}$. Neuhauser, Koonin, and Langanke (1987), Lai (2001, Sec. V.C), and Medin and Lai (2006 I & II) **refuted Ruderman for iron at $10^{12}\text{–}10^{13}\text{ G}$**: $\text{H}$, $\text{He}$, and $\text{C}$ chains bind at $B \ge 10^{12}\text{ G}$, whereas $\text{Fe}_2/\text{Fe}_3$ are unbound at $5\times 10^{12}\text{ G}$ and $\text{Fe}_\infty$ chains become strongly bound only at magnetar fields $B \gtrsim 10^{14}\text{ G}$ ($b \gtrsim 2 Z^3$). |
|*"Opens. The first quantitative statement about non-electromagnetic life."* | **False category label** | Magnetized surface polymer chains are **electromagnetic** (Coulomb + Lorentz QED), not strong-force matter. |

---

## 3. Audit of `sources/47-claude-orions-arm.md` (*Magmatter / Monopolium*)

| Claim in `47-claude-orions-arm.md` | Verdict | Primary-Source & Mathematical Evidence |
|---|---|---|
|Verbatim quote and numbers from Orion's Arm *"Magmatter"* (`3e-19 m` diameter, `300 GeV / 13.7 eV` energy ratio, `7e18` force ratio, `1.5 TeV` magtron, `1e33 kg/m^3` density) | **Verified quote from OA article** | Exact match to Campbell (2008, rev. 2014) at `orionsarm.com/eg-article/48630634d2591`. |
|*"Solve the Dirac equation for a light monopole bound to a heavy one of opposite charge with coupling g squared about 34 (non-perturbative)... the 'magatom' may not have a discrete spectrum at all."* | **Confirmed in single-particle Dirac; superseded in non-Abelian soliton theory** | By Dirac quantization $e g_D = \frac{1}{2}\hbar c$, minimal opposite Dirac monopoles have $\alpha_g = g_D^2 / (\hbar c) = 1/(4\alpha_e) \approx 34.259$.<br>• **Point-source Abelian Dirac verdict**: For $V(r) = -Z_m \alpha_g / r$, $\gamma = \sqrt{\kappa^2 - (Z_m \alpha_g)^2} \in i\mathbb{R}^+$ for all $|\kappa| \le 34 Z_m$ (Weyl limit-circle / "fall to the center"; Case 1950; Epele et al. 2008). With a finite core regulator $R_c$ (`src/monopole.rs`), discrete levels in $(-mc^2, +mc^2)$ exist only above $R_{\text{crit}}$ ($24.8156\,\hbar/(mc)$ uniform sphere, $14.7620\,\hbar/(mc)$ exponential for $Z_m = 1, \kappa = -1$).<br>• **Non-Abelian gauge-soliton verdict**: At $\alpha_g \approx 34.26$, Epele's single-particle regulated-Coulomb frame is itself inadequate. In $SU(2)$ Yang–Mills–Higgs theory, the ’t Hooft–Polyakov core radius is fixed by vector-boson mass $R_c \sim \hbar/(M_W c)$, a static monopole–antimonopole ($Q=0$) dipole configuration ($E / E_\infty = 1.697 / 2.000$ at $d = 4.23/(g\eta)$ for $\lambda = 0$; Kleihaus & Kunz 1999, `hep-th/9909037`) is an **unstable Taubes saddle point (sphaleron)** rather than a stable bound state, and like-sign BPS monopoles experience zero static force with slow dynamics governed by geodesics on the Atiyah–Hitchin manifold (Atiyah & Hitchin 1988). |

---

## 4. Audit and Refinements of `sources/00-survey-2026-11-27.md`

### 4.1 Verification of All `"from memory"` Items in `00-survey-2026-11-27.md`
1. **Millisecond pulsar fields `1e8 to 1e9 G` (`0.04 to 0.4 B0`, line 66)**: **Verified**, though slightly narrow at the top end — Lai (2001, Sec. I.A) gives $10^8\text{–}10^9\text{ G}$, while Potekhin (2014, Sec. 2.2) gives $10^8\text{–}10^{10}\text{ G}$ ($0.04\text{–}4\,B_0$).
2. **Central compact object `1E 1207.4-5209` (`about 1e11 G`, `about 40 B0`, `2e6 K`, line 67)**: **Verified under the standard electron-cyclotron model, but model-dependent** — interpreting the $0.7, 1.4, 2.1, 2.8\text{ keV}$ absorption features as fundamental + harmonic electron cyclotron lines gives surface $B \approx (0.7\text{–}1.0)\times 10^{11}\text{ G} \approx 30\text{–}42\,B_0$ (Potekhin 2014, Secs. 3.4 & 8.3; Halpern & Gotthelf 2010 spin-down dipole $\approx 9.8\times 10^{10}\text{ G}$), with $T_{\text{eff}} \approx (1.4\text{–}1.9)\times 10^6\text{ K}$ (Turbiner 2005, citing Sanwal et al. 2002; note Potekhin 2014 Sec. 8.3 also reviews alternative ionic/atomic interpretations that reached up to $\sim 10^{13}\text{ G}$).
3. **Helium singlet–triplet crossing `"near 0.7 B0, from memory"` (line 104)**: **Needs numerical correction to `~0.79 B0` (`0.75–0.80 B0`)**. Both Stopkowicz et al. (2015, p. 7, `CCSD(T)/u-d-aug-cc-pVQZ`) and Austad et al. (2020, p. 7, `FCI/Lu-aug-cc-pVQZ`) locate the $\text{He}\;1^1S_0(1s^2) \to 1^3P_{-1}(1s 2p_{-1})$ crossing **"around $0.8\,B_0$"** ($\approx 0.79\,B_0$; Hartree–Fock without correlation underbinds the singlet and crosses artificially early).
4. **Lieb, Solovej, and Yngvason (1994) five regimes & `"only part of this subject with theorems"` (lines 146–148)**: **Five regimes verified; exclusivity claim overstated**. The five asymptotic $(B, Z)$ regimes separated by $b \sim Z^{4/3}$ and $b \sim Z^3$ are exact (*CPAM* 47:513 and *CMP* 161:77, 1994; Lai 2001 Sec. III.C.2), plus molecular convexity/binding theorems in *PRL* 69:749 (1992). However, rigorous theorems also exist for pseudomomentum separation and atomic/$\text{H}_2^+$ binding in homogeneous fields (Avron, Herbst, and Simon, 1978–1981) and for magnetic/current-DFT foundations (Tellgren, Laestadius, Penz, et al.).
5. **Minkowski bands in `Grw+70 8247` at `"a few hundred MG"` (line 153)**: **Verified** — polar dipole field $B_p = 320 \pm 20\text{ MG}$ ($160\text{–}320\text{ MG}$ across the surface, Ferrario et al. 2015, Sec. 2.1 & Table 1; mean modulus $\langle|B|\rangle = 200\text{ MG}$ in Bagnulo & Landstreet 2021, Table 3).
6. **Cool DQ white-dwarf dredged-up carbon at `1e-7 to 1e-3` by number (line 191)**: **Mostly verified, with mass-track distinction** — Blouin and Dufour (2019, Sec. 1 & Table 2) report $-7.8 \le \log(\text{C/He}) \le -2.0$, showing two distinct sequences: normal-mass convective dredge-up (`log C/He` $\approx -7.8$ to $-4.5$, up to $\sim -3$ in warmer DQs) vs. massive merger-remnant `DQpec` stars (`log C/He` $\approx -5.5$ to $-2.0$).

### 4.2 Verification of All `"(abstract)"` Items in `00-survey-2026-11-27.md`
Every `"(abstract)"`-tagged number in `00-survey-2026-11-27.md` was checked against the full papers and **holds**:
- Bagnulo & Landstreet (2021): $20\text{ pc}$ sample spans $40\text{ kG}$ to $300\text{ MG}$ (Sec. 6.3.1 & Table 3).
- Hollands et al. (2023): chaotic transition wavelengths above $\sim 100\text{ MG}$ for H and already at tens of MG for metals (Sec. 1 & Sec. 4).
- Detmer, Schmelcher, & Cederbaum (1998): parallel $\text{H}_2$ $1^1\Sigma_g^+ \to 1^3\Sigma_u^+$ crossing at $0.18\,B_0$, $1^1\Sigma_g^+ \to 1^3\Pi_u$ at $0.39\,B_0$, and $1^3\Sigma_u^+ \to 1^3\Pi_u$ at $12.3\,B_0$ (Sec. V).
- Hardy, Dufour, & Jordan (2023): 8 `DBH` stars fit with offset dipoles ($1.97\text{–}85.6\text{ MG}$), 15 magnetic `DBH`s requiring complex/non-dipole fields or composition, and 8 massive hot `DC`s with field-smeared lines (Tables 3–5).
- Vornanen et al. (2010, 2013) & Kowalski (2010): `GJ 841B` polarized $\text{CH}$ and $\text{C}_2$ Swan bands at $B_l = 1.3\pm 0.5\text{ MG}$, $T = 6100\pm 200\text{ K}$ (`G 99-37` refined to $7.3\pm 0.3\text{ MG}$); Kowalski's theoretical $\Delta T_e = 1.6\,\rho_{\text{He}}\text{ eV cm}^3\text{ g}^{-1}$ vs. empirical $0.2\text{ eV cm}^3\text{ g}^{-1}$ (Blouin & Dufour 2019).
- Bagnulo & Landstreet (2026) & Berdyugin et al. (2024): $10\text{–}14\%$ magnetic incidence among old featureless `DC` white dwarfs via continuum polarimetry.

### 4.3 Substantive Factual Corrections to `00-survey-2026-11-27.md`
Reading the full corpus uncovered four factual errors in `00-survey-2026-11-27.md` where papers had previously been skimmed or cited from abstracts only:

1. **Dynamics timescales and finite-temperature simulations (Survey Sec. 3 line 339 & Sec. 4 item 6 lines 367–368)**:
   - *Survey claim*: *"Dynamics: One or two molecules, a few trajectories, hundreds of femtoseconds"* and *"No condensed-phase or finite-temperature simulation in the intermediate regime."*
   - *Correction from primary text*: While no condensed-phase simulation exists, **picosecond trajectories and finite-temperature canonical ensembles do exist** for isolated diatomics. Specifically, Monzel et al. (*J. Chem. Phys.* **157**, 054106, 2022) ran $20\text{ ps}$ validation trajectories (Fig. 4), **200 $\text{H}_2$ trajectories of $70\text{ ps}$ each** across $0 \le B \le 2\,B_0$ (Sec. IV.D, Fig. 5), and **2,000-trajectory canonical $(N,V,T)$ ensembles at $T = 1500\text{ K}$** ($1\text{ ps}$ per trajectory, Maxwell–Boltzmann velocity sampling, Sec. IV.E, Fig. 6) on `MP2/def2-TZVP` + `GHF` Berry-curvature surfaces.
2. **Equilibrium chemistry on magnetized neutron stars (Survey Sec. 4 item 3 lines 359–361)**:
   - *Survey claim*: *"No equilibrium chemistry. Nobody has turned field-dependent bond energies and partition functions into abundances for a white-dwarf atmosphere. The neutron-star hydrogen models do it with fitting formulae valid when molecules are rare."*
   - *Correction from primary text*: The white-dwarf half of this statement **holds**, and no multi-element reaction-network equilibrium exists in either regime. However, for neutron stars, Medin and Lai (*MNRAS* **382**, 1833, 2007, Sec. 3) went beyond hydrogen: they constructed explicit **saturated-vapor chemical equilibria with translational/electronic partition functions** between condensed chains and gas-phase atoms/molecules ($\text{He}_N$, $\text{C}_N$, $\text{Fe}_N$ plus ions) for pure helium, carbon, and iron surfaces.
3. **Precedent for heteronuclear Landau-regime chains and isomers (Survey Sec. 0 line 47 & Sec. 4 item 7 lines 369–370)**:
   - *Survey claim*: *"Every chain calculation is homonuclear, aligned, and at infinite nuclear mass"* (Sec. 0) and *"No heteronuclear, defective or non-aligned chains in the Landau regime beyond one- and two-electron ions. No isomer has been looked for."* (Sec. 4.7).
   - *Refinement from primary text*: Turbiner, López Vieyra, and Guevara (*Phys. Rev. A* **81**, 042503, 2010, Sec. IV) **did** compare symmetric two-electron **charged** heteronuclear sequence isomers at $B = 10^5\text{–}10^7\,B_0$ — specifically $(\text{H–He–He–H})^{4+}$ vs. $(\text{He–H–H–He})^{4+}$ ($\sim 700\text{–}1000\text{ eV}$ isomer splitting) and $(\text{H–He–H–He–H})^{5+}$ vs. $(\text{He–H–H–H–He})^{5+}$ — finding the central-helium isomers lower in total energy and metastable against Coulomb explosion. What has **never** been computed in the literature is any **charge-neutral** heteronuclear Landau molecule/polymer, non-palindromic sequence isomer, neighbour-swap barrier, or inter-chain sequence-registry energy.
4. **Core gap confirmed (`No transition state for a chemical reaction at finite field`, Survey Sec. 4 item 1), with precise taxonomy of non-reactive barriers**:
   - Across all 62 papers in the literature corpus, **zero** transition states, activation energies, or intrinsic reaction coordinates (`IRC`s) for a bond-forming or bond-breaking chemical reaction in a finite magnetic field have been reported.
   - Precision distinctions on non-reactive barriers in `00-survey-2026-11-27.md`:
     1. Detmer, Schmelcher, and Cederbaum (1998) did report radial potential maxima separating inner and outer wells on excited parallel $\text{H}_2$ $\Pi$-manifold curves (`1^1\Pi_g` and `1^3\Pi_u`), so shorthand `"not even one barrier"` should always read **"not even one chemical-reaction transition state"**.
     2. Cheng and Teale (*J. Chem. Theory Comput.*, 2023, `GFN1-xTB-M1`) optimized the `tub` and `planar` conformers of cyclooctatetraene (`COT`) and compared their relative conformer energies, rather than locating a ring-inversion saddle point (`Survey` line 333).
     3. While no *unbiased high-spin carbon-cluster structure search* above $0.1\,B_0$ exists (`Survey` Sec. 4.4), parallel-field $\text{C}_2/\text{CN}$ excitations up to $0.4\,B_0$ (Lü et al. 2026, whose supplement also includes a perpendicular triplet $\text{H}_2$ benchmark) and constrained $\text{CH}_4/\text{C}_2\text{H}_4$ curves up to $0.5\,B_0$ (Kitsaras & Stopkowicz 2023) do exist.
     4. Lehtola et al. (2020)'s `> 1000 kcal/mol` error is the worst-case absolute HF energy error of `u-aug-cc-pVTZ` at $10\,B_0$ (`BH` triplet); over $0 \le B \le 1\,B_0$, `u-aug-cc-pVTZ` errors vs. `HelFEM` CBS are typically $0.2\text{–}3.3\text{ kcal mol}^{-1}$ for $\sigma/\pi$ diatomics (`Survey` line 373).
5. **Minor errata in primary tables noted for benchmarkers**:
   - Lü, Fu, Gong, and Xiang (`arXiv:2609.18826`, 2026) Table I reports orbital energies omitting the spin-Zeeman term $-\frac{1}{2}B = -0.5\,E_h$ for $\text{H}$ at $B = 1.0\,B_0$ (`-0.3308 Ha` printed vs. `-0.8308 Ha` total).
   - Medin and Lai (*Phys. Rev. A* **74**, 062507, 2006) Table I contains three misprints: $\text{H}_6$ excited spacing at $B_{12}=10$ (`0.86` $\to$ `0.086`), $\text{H}_8$ ground-state occupation at $B_{12}=10$ (`(8,2,0)` $\to$ `(6,2,0)`), and $\text{H}_6$ spacing at $B_{12}=1000$ (`0.22` $\to$ `0.022`).
   - Åström and Lehtola (2023) used real spherical harmonics in `ERKALE`, introducing $10\text{–}40\text{ m}E_h$ artificial errors on $|\Delta m| > 0$ states that were resolved with complex spherical harmonics in Åström and Lehtola (`arXiv:2606.27160`, 2026).
