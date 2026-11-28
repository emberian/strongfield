# Blind framing review and laboratory analogues

**Status:** complete report; written independently from the four permitted files in `sources/` and `START.md`. Numerical values labelled “scaled” or “estimated” are model extrapolations, not new ab initio electronic-structure results. Primary papers consulted online are linked at the point of use; claims taken only from the supplied survey are identified as such.

## Section 1 — Where strong-field chemistry actually lives

### 1.1 The useful distinction is not “white dwarf versus neutron star”

The survey is right that \(B_0=2.3505\times10^5\,\mathrm T\) is the natural scale for **ordinary-vacuum, free-electron atomic chemistry**, and right to distinguish perpendicular paramagnetic bonding near \(B_0\) from Landau-regime covalent bonding at \(B\gg B_0\). But \(B_0\) is not a universal boundary for “strong-field chemistry”: it changes under effective-mass scaling (Section 2), and different physical questions become interesting at very different fields. Atomic spectroscopy, spin-state changes, molecular binding, reaction barriers, condensation, and nuclear-crust structure should not share one threshold.

There are also four hidden steps in the survey’s thermal argument that need to be made explicit:

1. **A dissociation energy is not a phase diagram.** \(D_e\gtrsim k_BT\) is a useful survival heuristic, but molecular abundance also depends on density, ionization, entropy, and the free energies of all competing fragments. A dilute vapor can contain almost no molecules even when \(D_e/k_BT>1\); conversely, a condensed phase can be stable when its *cohesive* energy, not a selected dimer’s \(D_e\), is the relevant quantity.
2. **Observed neutron-star temperatures are not bounded below by \(10^5\) K.** The quoted \(10^5\)–\(10^7\) K interval describes many detected thermal sources, not the coldest allowed old pulsars.
3. **The surface/envelope is not the crust.** Electronic Landau chains in a low-density envelope and Coulomb crystals or nuclear pasta in a dense, fully ionized crust are different models with different degrees of freedom.
4. **A cold bound system is not automatically a sequence polymer.** Mixed-chain mixing energies, diffusion, exchange barriers, finite-temperature abundances, and gravitational settling remain independent questions. Coldness removes one objection; it does not establish heredity or even a mixed chain.

### 1.2 Old cold pulsars change the neutron-star verdict

The strongest directly relevant observational counterexample is PSR J2144−3933. [Guillot et al., ApJ 874, 175 (2019), read in full](https://arxiv.org/html/1901.07998v2) report HST optical/FUV nondetections, characteristic age 333 Myr, inferred dipole field \(B=1.9\times10^{12}\) G, and a **conservative blackbody upper bound** \(T_s<42{,}000\) K (unredshifted), with \(T_s\simeq31{,}950\)–36,250 K for their central assumptions. This is an upper bound, not a detection; the actual bulk temperature may be much lower. It is also a whole-surface blackbody bound, with atmosphere/condensed-surface composition still uncertain. At the bound,

\[
 k_BT_s<3.61928\ \mathrm{eV}.
\]

For comparison, the same primary paper summarizes PSR B0950+08 at 130,000–250,000 K (\(B\simeq2.4\times10^{11}\) G) and PSR J2124−3358 at 50,000–260,000 K. Thus the old-pulsar population spans both cold and reheated objects; a single “neutron-star temperature” is not a sound premise.

At J2144’s field (\(B_{12}=1.9\)), the survey’s own H\(_2\) benchmark at \(B_{12}=1\), \(D_e\simeq46\) eV including no proton zero-point correction, already gives \(k_BT/D_e<0.0787\). A purely indicative log–log interpolation of Lai’s tabulated 46 eV at \(B_{12}=1\) and 150 eV at \(B_{12}=10\) gives 64.0 eV and \(k_BT/D_e<0.0566\) at 1.9; this interpolation is **not a substitute for an electronic-structure calculation**. The proton-zero-point-inclusive values are smaller, so one should quote ratios with the convention attached.

For infinite chains, [Medin & Lai, Phys. Rev. A 74, 062508 (2006), primary paper consulted](https://arxiv.org/pdf/astro-ph/0607277) obtain \(Q_\infty=59.6\) eV for H and 58.9 eV for He at \(B_{12}=1\), and \(Q_\infty=219.7\) eV for H at \(B_{12}=10\). Therefore even the conservative temperature bound gives, at \(B_{12}=1\),

\[
 k_BT/Q_\infty<0.0607\ ({\rm H}),\qquad <0.0614\ ({\rm He}).
\]

A log–log interpolation of the two H values to J2144’s field gives \(Q_\infty\simeq85.7\) eV and \(k_BT/Q_\infty<0.0422\), again only an estimate. Carbon chains are weak at the low-field edge and their chain energy must not be conflated with the more strongly bound three-dimensional condensate.

The condensed-surface criterion is more decisive. [Medin & Lai, MNRAS 382, 1833 (2007), read in relevant sections](https://arxiv.org/html/0708.3863v2) find approximately \(k_BT_{\rm crit}\simeq0.08Q_s\), with

\[
T_{\rm crit}({\rm He})\simeq(0.8,3,20,90)\times10^5\ \mathrm K,
\]
\[
T_{\rm crit}({\rm C})\simeq(0.9,3,30,200)\times10^5\ \mathrm K
\]

at \(B_{12}=(1,10,100,1000)\), respectively. At \(B_{12}=1\), J2144’s bound is already below both critical temperatures: \(T/T_{\rm crit}<0.525\) for He and \(<0.467\) for C. Log–log interpolation to \(B_{12}=1.9\) gives \(T_{\rm crit}\simeq116\) kK (He) and 126 kK (C), hence \(T/T_{\rm crit}<0.363\) and 0.334, or equivalently \(k_BT/Q_s\lesssim0.0291\) and 0.0267. These are model extrapolations and the original authors themselves emphasize the approximate vapor/condensate treatment and factor-of-two electronic-structure uncertainties. Nevertheless, “neutron stars have harsh \(k_BT/D_e\)” is false as a blanket statement: **the coldest observed pulsar is comfortably inside the published He/C condensed-surface regime if its surface has that composition.**

The same interpolation logic for H is less clean because different models differ. [Potekhin, Chabrier & Yakovlev, Astrophys. Space Sci. 308, 353 (2007), read in relevant sections](https://arxiv.org/html/astro-ph/0611014v3) quote \(T_c\simeq3\times10^5B_{12}^{0.39}\) K for one hydrogen plasma-phase-transition model and note \(T_c\lesssim10^{5.5}B_{12}^{0.4}\) K as an earlier estimate. The former gives \(T_c\simeq385\) kK at \(B_{12}=1.9\), so 42 kK is only \(0.109T_c\). Zero-pressure condensation densities from the approximate formula in the same paper, \(\rho_s\simeq560AZ^{-0.6}B_{12}^{1.2}\,\mathrm{g\,cm^{-3}}\), are about \(1.21\times10^3\) (H), \(3.19\times10^3\) (He), and \(4.95\times10^3\,\mathrm{g\,cm^{-3}}\) (C) at \(B_{12}=1.9\). These densities demonstrate why this is no longer a dilute molecular gas.

**Correct conclusion:** old, cold, magnetized neutron stars are a legitimate regime for Landau-regime chains and condensed surfaces. What remains unestablished is chemically diverse, metastable, information-bearing chemistry. The next calculation should be a mixed-chain/free-energy and kinetics study at \(T\lesssim42\) kK, not another generic comparison at \(10^6\) K.

### 1.3 Envelope chains and multi-species crusts are separate layers

| Layer | Typical density and state | What the magnetic field does | Correct theoretical tool/question |
|---|---|---|---|
| Atmosphere / low-density envelope | Dilute gas above the surface; at low \(T\), possibly a thin vapor over a condensate | Quantizes electronic motion; Landau atoms and field-aligned covalent chains at \(B\gg B_0\) | Finite-field electronic structure, chemical equilibrium, radiative transfer |
| Zero-pressure condensed surface | Approx.\ \(10^3\)–\(10^4\,\mathrm{g\,cm^{-3}}\) for H/He/C near \(B_{12}\sim2\), model dependent | Chains pack into a 3D solid; cohesive energy controls vapor pressure | Chain and condensed-phase DFT or better; sublimation and composition |
| Outer crust | Fully pressure-ionized Coulomb lattice, extending through roughly \(10^6\)–\(4\times10^{11}\,\mathrm{g\,cm^{-3}}\) (composition dependent) | Landau quantization and anisotropic electron transport; at sufficiently strong field, ion phonons are magnetized | Screened ionic lattice plus degenerate electrons; magnetized transport |
| Inner crust / pasta | Neutron drip above \(\sim4\times10^{11}\,\mathrm{g\,cm^{-3}}\); pasta typically near \(10^{14}\,\mathrm{g\,cm^{-3}}\) | Main cited pasta MD does **not** simulate electronic molecular chemistry; magnetic effects enter transport/field evolution more than nuclear bonding | Nuclear many-body dynamics, electron scattering, superfluid neutrons |

This separation invalidates a simple substitution of envelope \(H_N,He_N,C_N\) calculations for the *Dragon’s Egg* crust question. In the crust, nuclei are pressure ionized, electrons are degenerate, and “molecule” is generally not the right quasiparticle. In the envelope, the nuclei retain bound electronic structure and Landau chains are meaningful.

The multi-species crust literature is nevertheless relevant to sequence scrambling and metastability. [Horowitz, Caballero & Berry, Phys. Rev. E 79, 026103 (2009), primary paper consulted](https://arxiv.org/pdf/0804.4409) use screened Coulomb molecular dynamics for rp-process ash and find chemical separation on freezing into low-\(Z\)- and high-\(Z\)-enriched regions, not a uniformly mixed ideal solid. This is phase separation of **fully ionized nuclei**, not demixing of electronic Landau chains; it supplies an analogue and a warning, not the answer to Route F.

For lattice dynamics, [Baiko, Phys. Rev. E 80, 046405 (2009), read in relevant sections](https://arxiv.org/html/0910.0171v1) shows that ion magnetization is controlled by \(b_{\rm ion}=\omega_B/\omega_p=v_A/c=B/(c\sqrt{4\pi\rho})\) in Gaussian units, not by the electronic ratio \(B/B_0\). Numerically, \(b_{\rm ion}\simeq9.41\times10^{-5}\) at \(B=10^{12}\) G and \(\rho=10^{10}\,\mathrm{g\,cm^{-3}}\), but \(0.941\) at \(10^{14}\) G and \(10^6\,\mathrm{g\,cm^{-3}}\); at pasta density \(10^{14}\,\mathrm{g\,cm^{-3}}\), even \(10^{14}\) G gives only \(9.41\times10^{-5}\). Thus direct ion-phonon magnetization is primarily a low-density/high-field outer-crust or magnetar effect, not automatically an inner-crust pasta effect. Electron transport can still be strongly magnetic where ions are not. [Baiko, MNRAS (2016), primary paper consulted](https://arxiv.org/pdf/1602.08969) finds soft \(\omega\propto k^2\) magnetized phonons and increased electron–phonon resistivity at low/intermediate temperature for \(b_{\rm ion}\sim1\), while explicitly noting that the calculation becomes unreliable when only the electron ground Landau level is occupied.

Finally, [Horowitz et al., Phys. Rev. Lett. 114, 031102 (2015), primary paper consulted](https://arxiv.org/html/1410.2197v1) simulate \(n=0.05\,\mathrm{fm^{-3}}\) (\(\sim10^{14}\,\mathrm{g\,cm^{-3}}\)) nuclear pasta with a nucleon potential plus screened Coulomb term at \(T=1\) MeV and find persistent topological defects. That work addresses disorder and electron scattering; it neither includes nor substitutes for strong-field molecular electronic structure. A scientifically clean *Dragon’s Egg* program therefore has **two separate calculations**: mixed Landau-chain chemistry in cold envelopes/condensates, and metastable compositional/topological order in dense crusts. Combining their density, temperature, or binding scales would be a category error.

## Section 2 — Laboratory perpendicular paramagnetic bonding

### 2.1 Exact scaling, and what it does not prove

For two shallow donors in a direct-gap, isotropic, nondegenerate band, the infinite-nuclear-mass effective-mass Hamiltonian is

\[
H=\sum_{i=1}^2\left[\frac{(\mathbf p_i+e\mathbf A_i)^2}{2m^*}
-\frac{e^2}{4\pi\varepsilon_0\varepsilon_r|\mathbf r_i-\mathbf R_1|}
-\frac{e^2}{4\pi\varepsilon_0\varepsilon_r|\mathbf r_i-\mathbf R_2|}\right]
+\frac{e^2}{4\pi\varepsilon_0\varepsilon_r r_{12}}
+\frac{e^2}{4\pi\varepsilon_0\varepsilon_r R}
+g^*\mu_B\mathbf B\cdot\mathbf S/\hbar ,
\]

with \(\mathbf A=\tfrac12\mathbf B\times\mathbf r\). Define \(\mu=m^*/m_e\) and

\[
a_B^*=\frac{4\pi\varepsilon_0\varepsilon_r\hbar^2}{m^*e^2}
=\frac{\varepsilon_r}{\mu}a_0,\qquad
E_h^*=\frac{\hbar^2}{m^*a_B^{*2}}=\frac{\mu}{\varepsilon_r^2}E_h,
\qquad B_0^*=\frac{\hbar}{ea_B^{*2}}
=\frac{\mu^2}{\varepsilon_r^2}B_0 .
\]

With \(\mathbf r=a_B^*\mathbf x\), \(R=a_B^*X\), and \(\gamma=B/B_0^*\), the **orbital** Hamiltonian obeys

\[
H_{\rm orb}(R,\theta,B)=E_h^*\,H_{\rm H_2}^{\rm atomic}(X,\theta,\gamma).
\]

Thus every orbital potential surface, equilibrium length, and dissociation energy in isotropic effective-mass theory maps exactly:

\[
D_e^*(B,\theta)=E_h^*D_e^{\rm H_2}(\gamma,\theta)/E_h,
\qquad R_e^*=a_B^*R_e^{\rm H_2}(\gamma)/a_0 .
\]

The prefactor \(B_0^*=\hbar/(ea_B^{*2})\) is not an approximation. However, a value of \(D_e^*\) at an arbitrary \(\gamma\) still requires solving the two-electron problem. The only quantitative curve used here is the published FCI triplet-H\(_2\) benchmark at \(\gamma=2.25\): \(D_e=38\,\mathrm{kJ\,mol^{-1}}\), \(R_e=92\) pm, and parallel–perpendicular barrier 34 kJ mol\(^{-1}\) ([Lange et al., Science 337, 327 (2012), DOI](https://doi.org/10.1126/science.1219703); values quoted in the supplied survey and cross-checked against accessible article excerpts, full article not re-read here). In exact atomic units these are \(D_e/E_h=0.01447344\), \(R_e/a_0=1.738548\), and \(\Delta E_{\rm rot}/E_h=0.01294992\). Here \(\Delta E_{\rm rot}=E(0^\circ)-E(90^\circ)>0\).

The physical spin term does **not** obey the same scaling. At fixed \(\gamma\),

\[
\frac{|g^*|\mu_BB}{E_h^*}=|g^*|\frac{\varepsilon_r^2}{2\mu}\gamma .
\]

Consequently spin polarization occurs at a much smaller laboratory \(\gamma\) than in literal hydrogen when \(E_h^*\) is small. This does not prevent the triplet experiment—it makes preparation of the required spin manifold easier—but the triplet’s spin sign follows \(g^*\), and spin relaxation and hyperfine effects must be included.

### 2.2 Direct-gap shallow-donor platforms

Representative low-temperature band parameters used for the calculation are \((\mu,\varepsilon_r)=(0.067,12.9)\) for Si:GaAs, \((0.014,17.7)\) for InSb, and \((0.096,10.2)\) for CdTe. GaAs parameters are tabulated by the [Ioffe semiconductor database](https://www.ioffe.ru/SVA/NSM/Semicond/GaAs/basic.html); the CdTe values are used explicitly in [this open donor/exciton effective-mass treatment](https://pmc.ncbi.nlm.nih.gov/articles/PMC8619694/); InSb’s approximately 0.7 meV shallow-donor ionization energy is tabulated [here](https://www.ioffe.ru/SVA/NSM/Semicond/InSb/bandstr.html), consistent with \(E_h^*/2=0.608\) meV below. These are parameter choices, not claims of a complete materials uncertainty analysis. Nonparabolicity, polaron effects, central-cell corrections, surfaces, and disorder become additional errors in a real sample.

| Platform | \(a_B^*\) (nm) | \(E_h^*\) (meV) | \(B_0^*\) (T) | \(\gamma\) at 6.6 T / 45 T |
|---|---:|---:|---:|---:|
| Si:GaAs | 10.1886 | 10.9558 | 6.34065 | 1.041 / 7.097 |
| InSb | 66.9031 | 1.21600 | 0.147053 | 44.88 / 306.0 |
| CdTe | 5.62251 | 25.1085 | 20.8212 | 0.3170 / 2.1613 |

At the FCI benchmark \(\gamma=2.25\), exact isotropic rescaling gives:

| Platform | \(B\) (T) | \(R_e^*\) (nm) | \(D_e^*\) (meV) | \(D_e^*/k_B\) (K) | \(\Delta E_{\rm rot}\) (meV) | \(D_e^*/k_BT\) at 10 / 100 mK |
|---|---:|---:|---:|---:|---:|---:|
| Si:GaAs | 14.266 | 17.713 | 0.15857 | 1.840 | 0.14188 | 184 / 18.4 |
| InSb | 0.33087 | 116.31 | 0.017600 | 0.20424 | 0.015747 | 20.4 / 2.04 |
| CdTe | 46.848 | 9.7750 | 0.36341 | 4.217 | 0.32515 | 422 / 42.2 |

These values are **conditional predictions of isotropic effective-mass theory at exactly \(\gamma=2.25\)**, not numerical solutions at every field in the requested 6.6–45 T interval. In particular:

- **Si:GaAs is the best field/temperature match.** It crosses \(\gamma\simeq1\) at 6.6 T and reaches the accurately scaled benchmark at 14.3 T. At 45 T, \(\gamma\simeq7.1\), the system is approaching the Landau-chain regime and one cannot reuse the 2.25 value.
- **InSb reaches the same universal curve at only 0.331 T.** At 6.6–45 T, \(\gamma=45\)–306, so this is not a scan of the intermediate perpendicular-paramagnetic regime. Its tiny binding, huge \(g^*\), nonparabolicity, and 116 nm length make pair control difficult.
- **CdTe at 45 T is already at \(\gamma=2.16\)**, close to the benchmark and within a 45 T hybrid magnet. Its 46.85 T benchmark value is just beyond that field; a new calculation at 2.16 is needed for the exact number. The [45 T hybrid facility supports magneto-optics](https://nationalmaglab.org/user-facilities/dc-field/magnets-instruments/hybrid-magnets/).

A thermal ratio much greater than one is encouraging but not sufficient. The fixed donor lattice prevents literal free-molecule dissociation; phonons, compensation, random electric fields, pair-distance inhomogeneity, and spin/valley relaxation can broaden or shift the much smaller pair signature.

### 2.3 Silicon donor pairs: anisotropy and valleys are not optional

For one silicon valley with its longitudinal axis \(\hat{\mathbf v}\), the kinetic operator is

\[
T=-\frac{\hbar^2}{2m_t}\nabla_\perp^2-\frac{\hbar^2}{2m_l}\partial_{\hat v}^2,
\qquad m_t\simeq0.19m_e,\quad m_l\simeq0.98m_e .
\]

There is therefore no single isotropic \(a_B^*,E_h^*\), or \(B_0^*\) that exactly maps Si:P onto H\(_2\). The often quoted operational \(B_0^*=32.8\) T comes from the experimentally calibrated donor magnetospectrum of [Murdin et al., Nat. Commun. 4, 1469 (2013)](https://doi.org/10.1038/ncomms2466); it must not be inserted into an isotropic two-donor formula as though it removed anisotropy.

The full envelope is a sum over six conduction valleys,

\[
F(\mathbf r)=\sum_{v=1}^6 c_v F_v(\mathbf r)e^{i\mathbf k_v\cdot\mathbf r},
\]

and the short-range central-cell potential splits the six \(1s\) combinations into \(A_1\), \(T_2\), and \(E\). For P:Si the observed binding energies are approximately 45.5, 33.9, and 32.6 meV respectively, so \(A_1-T_2\simeq11.6\) meV and \(A_1-E\simeq12.9\) meV; see the level data summarized in [Beck’s thesis](https://repo.uni-hannover.de/bitstreams/1de3e62b-dd39-4d0c-82b3-10cff94eae1f/download) and the ab initio comparison by [Smith et al.](https://arxiv.org/html/1612.00569v1). These splittings exceed any reasonable sub-meV paramagnetic pair well. They therefore do not merely add a small perturbation: separated atoms relax to \(1s(A_1)\), while the relevant dimer antibonding orbital is \(2p_{-1}\)-like and anisotropic. A valid \(D_e\) must use those actual asymptotes and a multivalley, two-electron calculation.

Valley interference has two distinct effects:

1. **It masks a clean universal signature.** Exchange and tunnel couplings oscillate with lattice registry through factors such as \(e^{i(\mathbf k_v-\mathbf k_{v'})\cdot\mathbf R}\), directly imaged by [Voisin et al., Nat. Commun. 11, 6124 (2020)](https://doi.org/10.1038/s41467-020-19835-1). An arbitrary P pair cannot be assigned an H\(_2\)-like energy from distance alone.
2. **It can help only by controlled selection.** A symmetric valley combination can enhance or suppress overlap at chosen sites; atomically registered pairs let one select rather than average over this interference. But the \(2p_{-1}\) state is not the \(1s(A_1)\) ground state, so there is no general theorem that valley interference enhances the paramagnetic stabilization.

The cleanest crystal/field choice is **\(\mathbf B\parallel[111]\)**, for which all six valleys make the same angle with the field, and a donor-pair axis \(\mathbf R\parallel[1\bar10]\), exactly perpendicular to it. [Lewis et al., Sci. Rep. 3, 2720 (2013), read in full](https://pmc.ncbi.nlm.nih.gov/articles/PMC3860012/) experimentally demonstrate the simpler Si:P spectrum in this orientation. For \(\mathbf B\parallel[001]\), the two axial and four transverse valleys have different kinetic/magnetic response and produce a richer split spectrum; that is useful as a control but inferior for first detection. Surface fields and gate confinement also break bulk valley equivalence and must be characterized.

For spacing, an isotropic estimate using a few-nm effective donor radius suggests starting around \(R\sim4\)–8 nm, not the weak-exchange 16 nm device scale. This is a search range, **not a predicted \(R_e\)**. The benchmark field \(2.25(32.8\,\mathrm T)=73.8\) T is beyond a 45 T DC magnet; 45 T corresponds to \(\gamma\simeq1.37\) on Murdin’s operational scale. The next theory milestone is therefore a multivalley anisotropic two-electron surface at 30–45 T. [Broome et al., Nat. Commun. 9, 980 (2018), read in relevant sections](https://pmc.ncbi.nlm.nih.gov/articles/PMC5841377/) demonstrate the necessary STM placement and two-electron spin readout, albeit at \(16\pm1\) nm; [Tankasala et al., Phys. Rev. B 105, 155158 (2022)](https://doi.org/10.1103/PhysRevB.105.155158) provide the atomistic full-CI framework for such pairs.

### 2.4 Rydberg atoms and excitons: scales are accessible, the H2 analogy is not established

For an effective principal quantum number \(n_*\), use \(a_n=n_*^2a_0\) and \(E_n=E_h/n_*^2\). The quadratic Zeeman term in atomic units is \(H_D=(\gamma^2/8)\rho^2\), with \(\rho\sim n_*^2\). Comparing it with the Rydberg binding \(E_n\) gives the order-of-magnitude crossover

\[
\gamma^2n_*^4\sim n_*^{-2}\quad\Longrightarrow\quad
B_n\sim B_0/n_*^3 .
\]

This is a binding-versus-diamagnetism criterion, not the unique field for a particular avoided crossing. Adjacent-\(n\) mixing involves the smaller \(n_*^{-3}\) energy spacing; quantum defects and core scattering matter in Rb/Cs/Sr. For an exciton, replace \(a_0,E_h,B_0\) by the reduced-mass exciton units and \(n_*\) by \(n-\delta_l\). [Heckötter et al., Phys. Rev. B 96, 125142 (2017), read in relevant sections](https://arxiv.org/html/1704.00974v1) experimentally and theoretically confirm an \(n^{-3}\) Coulomb-to-magnetoexciton crossover, while particular level crossings have different scalings.

For orientation, a hypothetical fully hydrogenic excited-state dimer would scale \(R_n=n_*^2R_e\), \(D_n=n_*^{-2}D_e\), and at fixed nuclear mass its curvature-based vibrational frequency would scale as \(n_*^{-3}\). For an Rb pair, the latter follows from \(k\sim E_n/a_n^2\) and gives \(T_{\rm vib}\simeq T_{\rm vib,H_2}n_*^3\sqrt{\mu_{\rm Rb_2}/\mu_{\rm H_2}}\). Using 4401.21 cm\(^{-1}\) for zero-field H\(_2\) only as a frequency normalization gives the following **formal scaling illustration**, not a predicted Rb molecular potential:

| \(n_*\) | \(B_n\) (T) | \(2.25B_n\) (T) | \(R_n\) at the H2 benchmark (nm) | \(D_n\) (meV; K) | formal \(T_{\rm vib}\) |
|---:|---:|---:|---:|---:|---:|
| 30 | 8.706 | 19.59 | 82.8 | 0.4376; 5.078 K | 1.90 ns |
| 50 | 1.880 | 4.231 | 230.0 | 0.1575; 1.828 K | 8.80 ns |
| 70 | 0.6853 | 1.542 | 450.8 | 0.08038; 0.9327 K | 24.1 ns |

The lifetimes are potentially long enough for many such periods: Rb Rydberg lifetimes are tens to hundreds of microseconds and are strongly blackbody-radiation dependent; see the measurements for \(28\le n\le45\) by [Branden et al., J. Phys. B 43, 015002 (2010), read in relevant sections](https://arxiv.org/html/0910.1073v2) and BBR calculations by [Beterov et al.](https://arxiv.org/pdf/0810.0339). Cryogenic blackbody suppression helps. But actual tweezer separations are commonly micrometres, not the tabulated 0.08–0.45 µm, and ordinary Rydberg–Rydberg interactions are dominated by resonant dipole or van der Waals terms. The electronic state has a core and quantum defects; it is not two ground-state hydrogen atoms uniformly dilated by \(n^2\). **No bound perpendicular paramagnetic Rydberg dimer can be inferred from these scales.** A two-atom finite-field electronic-structure calculation with the actual Rydberg pair Hamiltonian is required before assigning even the sign of the anisotropic well.

Cu2O is experimentally attractive for single-exciton magneto-optics. Using the directly tabulated P-exciton radius \(a_X\simeq1.11\) nm and Rydberg energy \(\mathcal R\simeq90\) meV from Heckötter et al. gives \(E_{h,X}=2\mathcal R\simeq180\) meV and \(B_{0,X}=\hbar/(ea_X^2)\simeq534\) T. Hence \(B_n\sim0.534,0.0342,0.0198\) T at \(n=10,25,30\), and \(a_Xn^2\simeq111,694,999\) nm. These are ideal hydrogenic scales; quantum defects and nonparabolicity are significant at low angular momentum. High-\(n\) states up to 25–30 and giant diamagnetism are observed ([Kazimierczuk et al., Nature 514, 343 (2014)](https://doi.org/10.1038/nature13592); [Versteegh et al., Phys. Rev. B 104, 245206 (2021)](https://doi.org/10.1103/PhysRevB.104.245206)). But an exciton pair is a four-carrier problem with strong interactions and no two-fixed-positive-centre H2 limit. Moreover, directly measured Cu2O S/D lifetimes rise only to about 20 ps and plateau for \(n\gtrsim7\) in the measured samples ([Chakrabarti et al., 2024, read in full](https://arxiv.org/html/2410.07355v1)). This is radically less favorable than the atomic microsecond scale for resolving a hypothetical ns vibrational period. Cu2O is therefore an excellent **single-Rydberg magneto-optical analogue**, not currently a credible first dimer experiment.

### 2.5 The exact first observable

**Recommended first experiment:** an isotropically hydrogenic two-donor, two-electron triplet in Si:GaAs at \(R\simeq18\) nm and \(B\simeq14.3\) T, at 10–20 mK. Rotate the sample so the fixed pair axis goes from \(\theta=90^\circ\) to \(0^\circ\). Measure the **pair-specific THz addition-energy or photoionization threshold** with a charge sensor or differential far-IR magneto-optical spectroscopy. The effective-mass FCI-scaled target is a parallel-minus-perpendicular shift

\[
\Delta E_{\rm rot}=0.1419\ \mathrm{meV}
=34.32\ \mathrm{GHz}\times h ,
\]

and a perpendicular binding energy 0.1586 meV (38.35 GHz in frequency units). The detection requirement is a line/threshold that (i) appears only for coupled pairs, (ii) disperses with \(R\) in the predicted way, (iii) has the fully spin-polarized assignment, and (iv) reverses its anisotropic shift when the field is rotated. An isolated donor’s \(2p_{-1}\) Zeeman line is a control, not evidence of bonding.

If atomic-precision GaAs pairs are unavailable, the practical near-term alternative is a gate-defined isotropic GaAs double dot calibrated against donor energies, or a CdTe pair ensemble at 45 T. Silicon offers the best placement/readout but requires the anisotropic multivalley calculation first. None of these experiments should be described as already guaranteed to bind: the calculation supplies a precise target and scaling, while the actual sample Hamiltonian must be validated.

## Section 3 — Gauge-field critique of “magmatter”

### 3.1 Why a cutoff Dirac–Coulomb spectrum is not yet a soliton calculation

For a Dirac-quantized minimal charge, the natural dimensionless magnetic coupling is

\[
\alpha_g=\frac{g^2}{4\pi\hbar c}=\frac{1}{4\alpha_e}=34.25899977,
\qquad \alpha_g^2=1173.6791 .
\]

An opposite-charge point pair has \(V(r)=-\alpha_g\hbar c/r\). Equal masses give reduced mass \(M/2\), so the formal nonrelativistic ground-state expressions would be

\[
E_1=-\frac14 Mc^2\alpha_g^2=-293.420\,Mc^2,
\qquad a_g=\frac{2}{\alpha_g}\frac{\hbar}{Mc}.
\]

Binding hundreds of times the rest energy makes the nonrelativistic answer internally invalid. The point Dirac–Coulomb radial problem is worse: its small-\(r\) exponents contain \(\sqrt{1-\alpha_g^2}\), which is imaginary here. The usual distinguished self-adjoint point-Coulomb construction does not extend through \(\alpha_g=34.259\); the boundary condition is then physical input, not a technical detail. For background on Dirac–Coulomb self-adjointness and its critical coupling, see [Dolbeault, Esteban & Séré and related mathematical literature](https://arxiv.org/html/1706.00700v4).

A finite core \(R_c\) regularizes this problem, but it also sets the answer. Merely evaluating the uncut potential at \(R_c=1.5\times10^{-19}\) m gives \(|V|=45.07\) TeV. This is not a predicted magmatter energy; it demonstrates the sensitivity to a length that a hand-picked model chooses. Vacuum polarization does not supply a unique answer unless the charged field content and renormalized coupling are specified. A Higgs term likewise cannot be inserted as an arbitrary bond-strength correction without deriving it from the soliton profiles.

The decisive field-theory issue is that a monopole–antimonopole pair has total topological charge zero. Its configuration can continuously relax to the vacuum and radiate. A regulated two-body Hamiltonian can describe a useful long-distance or phenomenological approximation, but it discards exactly the annihilation channel, gauge/Higgs core dynamics, and strong-coupling radiation that determine whether a discrete state is stable. Thus “solve the Dirac equation with a chosen core” is not enough to establish either magnetic hydrogen or a second periodic table.

### 3.2 What actually regularizes a ’t Hooft–Polyakov core

The Georgi–Glashow model has an SU(2) gauge field and adjoint Higgs, with static energy (one common normalization)

\[
E=\int d^3x\left[\frac14F_{ij}^aF_{ij}^a+
\frac12(D_i\Phi^a)(D_i\Phi^a)+
\frac{\lambda}{4}(\Phi^a\Phi^a-v^2)^2\right].
\]

The ’t Hooft–Polyakov ansatz is

\[
\Phi^a=v\,h(r)\hat r^a,\qquad
A_i^a=\frac{1-K(r)}{g r}\epsilon_{aij}\hat r^j .
\]

Regularity requires \(h(r)=O(r)\) and \(1-K(r)=O(r^2)\) at the origin: the Higgs vanishes and the non-Abelian gauge field cancels the Dirac singularity. At infinity \(h\to1\), \(K\to0\), leaving an unbroken U(1) field with magnetic charge \(4\pi/g\). The relevant mass and length scales are

\[
M_W=gv,\qquad M_H=\sqrt{2\lambda}\,v,\qquad
r_W\sim M_W^{-1},\quad r_H\sim M_H^{-1},
\]

with \(E_{\rm mon}=4\pi v/g\,f(\lambda/g^2)\); in the BPS limit \(f=1\). These follow from the coupled non-Abelian field equations, not from an arbitrary Coulomb cutoff. The original papers are [’t Hooft, Nucl. Phys. B 79, 276 (1974)](https://doi.org/10.1016/0550-3213(74)90486-6) and [Polyakov, JETP Lett. 20, 194 (1974)](http://jetpletters.ru/ps/1789/article_27297.shtml) (originals not read directly). The exact BPS profiles and mass were given by Prasad & Sommerfeld, Phys. Rev. Lett. 35, 760 (1975), and Bogomolny, Sov. J. Nucl. Phys. 24, 449 (1976).

The **Cho–Maison electroweak monopole is different**. [Cho & Maison, Phys. Lett. B 391, 360 (1997)](https://arxiv.org/abs/hep-th/9601028) construct a hybrid with a regularized/dressed SU(2) part but a pointlike hypercharge-U(1) contribution. Its magnetic charge is \(4\pi/e\) after electroweak symmetry breaking. The hypercharge Maxwell energy has the asymptotic form

\[
E_Y\sim C\int^\infty dr\,r^2\frac1{r^4}
=C\int^\infty\frac{dr}{r^2},
\]

which diverges linearly at the origin for a nonzero constant \(C\). The SU(2)/Higgs core does not remove this separate U(1) singularity. Consequently the classical Standard Model configuration has no finite mass from which to derive a unique monopolium spectrum. Born–Infeld terms, running couplings, or a larger gauge group can regularize it, but those are different UV completions with different masses and cores; see the explicit recent stability discussion by [Mavromatos & Sarkar (2026)](https://arxiv.org/html/2602.01921). Calling the divergence “merely classical” does not eliminate the model dependence.

### 3.3 Monopole–antimonopole: a twisted saddle on the way to annihilation

Taubes proved a nonminimal SU(2) Yang–Mills–Higgs solution using a noncontractible loop in the **vacuum sector** ([Commun. Math. Phys. 86, 257 and 299 (1982)](https://doi.org/10.1007/BF01206014)). The loop is made from a monopole–antimonopole pair whose relative internal phase (twist) winds by \(2\pi\). Because

\[
\pi_1\!\left(\operatorname{Map}_0(S^2,S^2)\right)\simeq\pi_3(S^2)=\mathbb Z,
\]

the loop cannot contract to the vacuum. Minimizing the maximum energy over the loop produces a saddle, not a stable ground state. At relative twist \(\pi\), non-Abelian repulsion can balance long-range attraction at finite separation. The solution is a distorted magnetic dipole with energy below two infinitely separated monopoles, but it has an unstable untwisting/annihilation direction. [Manton’s 2019 review, read in full](https://royalsocietypublishing.org/rsta/article/377/2161/20180327/58171/The-inevitability-of-sphalerons-in-field) gives this topological interpretation and distinguishes it carefully from a minimum.

[Kleihaus & Kunz, Phys. Rev. D 61, 025003 (2000)](https://doi.org/10.1103/PhysRevD.61.025003) numerically constructed the axisymmetric pair; [Kleihaus, Kunz & Shnir, Phys. Lett. B 570, 237 (2003), primary paper consulted](https://arxiv.org/pdf/hep-th/0307110) extended this to alternating monopole–antimonopole chains. The latter are explicitly **static energy saddle points**, with discrete Higgs zeros and calculable magnetic dipole moments. This is richer than a featureless Coulomb point-pair, but it is not evidence for stable magmatter. It is closer to a set of transition states in field-configuration space.

Time-dependent evidence points the same way. [Vachaspati, Phys. Rev. D 93, 045008 (2016), read in full](https://arxiv.org/html/1511.05095v2) finds annihilation in untwisted scattering over the studied parameter range; twisted pairs can reflect and temporarily remain bound but eventually annihilate as radiation damps their motion. This does not mathematically forbid every long-lived resonance, but it directly contradicts treating a classical Coulomb bound state as proof of persistent matter.

### 3.4 Like-sign monopoles, dyons, and BPS moduli

Away from BPS, well-separated like-sign monopoles experience both vector magnetic repulsion and scalar Higgs attraction. Their ranges are set respectively by \(M_W^{-1}\) and \(M_H^{-1}\); the net sign depends on coupling/mass ratio and separation. At the BPS point (\(\lambda\to0\) with fixed \(v\)), these forces cancel exactly. Static charge-\(k\) solutions form a \(4k\)-dimensional moduli space: asymptotically three positions and one internal phase per monopole. There is no classical binding potential selecting a bond length.

[Manton’s moduli-space approximation, Phys. Lett. B 110, 54 (1982)](https://doi.org/10.1016/0370-2693(82)90950-9) describes slow motion by geodesics of the metric induced by the field kinetic energy. For two centred monopoles the nontrivial relative space is the four-dimensional, hyperkähler Atiyah–Hitchin manifold; the full two-monopole space also contains centre-of-mass and overall-phase factors. Head-on like-monopole scattering famously becomes \(90^\circ\) scattering. The reference calculation is [Gibbons & Manton, Nucl. Phys. B 274, 183 (1986)](https://doi.org/10.1016/0550-3213(86)90624-3), with the geometry given by Atiyah & Hitchin, *The Geometry and Dynamics of Magnetic Monopoles* (1988). This is dynamics on a curved collective-coordinate manifold, not two point particles in \(-\alpha_g/r\).

Julia–Zee dyons turn on \(A_0\), equivalently motion in the internal phase coordinate, and carry electric as well as magnetic charge ([Julia & Zee, Phys. Rev. D 11, 2227 (1975)](https://doi.org/10.1103/PhysRevD.11.2227)). BPS dyons with proportional electric/magnetic charges also satisfy no-force conditions; their low-energy quantum theory is obtained by quantizing moduli, including electric-charge momenta. In \(N=4\) supersymmetric theory, [Sen, Phys. Lett. B 329, 217 (1994)](https://arxiv.org/abs/hep-th/9402032) related S-duality-predicted dyon–monopole bound states to normalizable self-dual harmonic forms on multi-monopole moduli space.

A blanket claim that “BPS monopoles have no discrete bound states” would therefore be too strong. [Boulton, Schroers & Smedley-Williams (2018), primary paper consulted](https://arxiv.org/html/1708.08363v2) rigorously prove infinitely many Coulomb-like eigenstates in selected channels of the Atiyah–Hitchin Laplacian, in addition to known scattering and resonance phenomena. Sen’s BPS states are another, supersymmetric, discrete spectrum. But these facts do **not** rescue the proposed chemistry:

- the classical BPS energy is independent of separation; there is no covalent potential well or preferred equilibrium bond length;
- the states live in specific topological, electric-charge, angular, and supersymmetric channels, not as arbitrary neutral atoms forming interchangeable valence bonds;
- many interesting moduli eigenstates are resonances or sit relative to a sector-dependent essential spectrum, so “discrete eigenvalue” is not synonymous with indefinitely stable matter;
- away from BPS, like-sign static forces return, and known opposite-sign pair/chain solutions are saddles with annihilation channels.

### 3.5 Verdict and a scientifically valid replacement problem

**Magmatter as a robust second periodic table is not supported by the regulated Dirac–Coulomb model.** The core scale, stability, and spectrum are model dependent; actual non-Abelian theory supplies regular cores, moduli, twisted saddles, scattering, and annihilation rather than a universal Coulomb chemistry. Nor is the correct answer an absolute “no discrete states”: BPS/S-duality and Atiyah–Hitchin quantization provide precise counterexamples. What is absent is evidence for a rich set of stable, combinable, spatially bound neutral building blocks.

The well-posed replacement is: choose a definite UV-complete Yang–Mills–Higgs theory and its couplings; compute the classical pair/chain solution and all negative modes; quantize its moduli; then calculate annihilation widths and couplings to radiation. Only if a state has negative energy relative to every accessible decay channel and a sufficiently long lifetime does a “bond” become meaningful. A lattice or variational Dirac calculation can remain a phenomenological benchmark, but it must be labelled as such and its cutoff/UV-completion extrapolation shown explicitly.


## Section 4 — Integrated conclusions and next calculations

1. **Astrophysics:** replace the generic \(10^5\)–\(10^7\) K neutron-star assumption with object-specific bounds. At PSR J2144−3933, \(k_BT_s<3.62\) eV, H/He chain cohesive energies exceed this by more than an order of magnitude in the low-field tabulations, and published He/C condensation thresholds exceed the surface-temperature bound. The open problem is mixed-chain stability and kinetics, while crust phase separation and pasta are separate dense-matter questions.
2. **Laboratory:** Si:GaAs gives the cleanest isotropic target: \(B_0^*=6.341\) T, with a scaled triplet well \(D_e^*=0.1586\) meV at 14.27 T, \(R_e^*=17.71\) nm, and 0.1419 meV rotational anisotropy. CdTe reaches nearly the same dimensionless field at 45 T. Silicon needs an anisotropic multivalley pair calculation before a quantitative bond prediction; Rydberg/exciton scaling alone does not establish a dimer.
3. **Solitons:** a cutoff point-monopole Dirac spectrum is not evidence for magmatter. A definite UV-complete theory, its actual classical solutions, moduli-space quantization, and annihilation widths are required. Discrete quantum moduli states do exist, but no stable, valence-like second chemistry follows from them.

The order of operations should therefore be: compute the cold mixed-chain free energies and barriers; compute and then measure the isotropic donor-pair orientation surface; and treat monopole chemistry as a stability problem in a specified gauge theory rather than as a coupling-constant scaling exercise.
