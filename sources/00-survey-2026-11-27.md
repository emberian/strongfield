# 8. Chemistry in strong magnetic fields

Written 2026-11-27 from the primary literature. Papers fetched for this are in `/Users/ember/paperbin/` with the
prefix `sf-` (58 PDFs and 62 text extractions, 155 MB; three ACS papers are text only because PubMed Central
refused the PDF, and Helgaker's 2024 talk is text only because the PDF was 97 MB).

**What I read, and how closely.**
Read in full: Lange, Tellgren, Hoffmann, Helgaker, *Science* 337:327 (2012); Pemberton, Irons, Helgaker,
Teale, *J. Chem. Phys.* 156:204113 (2022); Lü, Fu, Gong, Xiang, arXiv:2609.18826 (2026), main text without
its supplement.
Read in the sections I rely on: Lai, *Rev. Mod. Phys.* 73:629 (2001) (III.D, IV, V.A to V.C, VII.A, VII.B,
Table I); Austad et al., arXiv:2005.04638 (results at B0 and conclusions); Potekhin, *Phys. Usp.* 2014,
arXiv:1403.0074 (section 5.4 and the equation-of-state passage); Ferrario, de Martino, Gänsicke,
arXiv:1504.08072 (abstract, history, the helium and DQ passages); Hollands et al., arXiv:2301.04665 (the
line-identification section); Medin and Lai, arXiv:0708.3863 (critical temperatures) and
astro-ph/0607277 (comparison of cohesive energies); Blaschke and Stopkowicz, arXiv:2108.11370 (timings);
Blaschke, Kitsaras, Stopkowicz, arXiv:2409.20267 (conclusion); Irons, David, Teale, JCTC 2021 (searched
for barriers and transition states).
Everything else is cited from its abstract only, and is marked "(abstract)" where a number depends on it.
Statements marked "from memory" were not checked against a source in this session.

---

## 0. The short version

The reader's lead is real, but the regime where it matters is not where the reader put it.

1. There are three regimes, not one, and the chemistry in each has a different limit.
   - Below about 0.1 B0 (under roughly 200 MG, which is nearly every magnetic white dwarf): ordinary covalent
     chemistry with Zeeman and Paschen-Back perturbations. What limits richness is temperature (4000 K and
     up), not the field. Observed molecules are C2, CH and probably CN, plus H2 in non-magnetic stars.
   - Between about 0.2 B0 and a few B0 (the top handful of white dwarfs reach 0.2 to 0.4 B0): the spin-Zeeman
     energy exceeds covalent bond energies, covalent singlets stop being ground states, and what replaces
     them are high-spin, planar clusters held by perpendicular paramagnetic bonding. Those bonds are weak:
     about 1 kJ/mol at 0.4 B0, tens of kJ/mol at B0. No known astrophysical surface is both that magnetised
     and that cold.
   - Far above B0 (neutron stars, 400 to 400,000 B0): Landau-regime covalent bonding along the field,
     binding energies of tens of eV to keV, no valence saturation, hence chains. Temperatures are 10^5 to
     10^7 K, so the ratio of thermal energy to bond energy is no kinder than on a white dwarf.
2. The claim "nobody has put neural-network wavefunctions with London phases on molecules in a field" was
   true until 16 September 2026 and is no longer true (arXiv:2609.18826, Fudan). The claim "nobody has done
   reaction networks" holds, and holds more strongly than stated: I could not find a single reaction barrier
   (a transition state for a bond-making or bond-breaking step) computed with a gauge-including method at
   finite field. The largest unbiased structure search in the literature covers five atoms.
3. The question that actually corresponds to *Dragon's Egg*, whether a chain along a field line in the Landau
   regime can carry a sequence of different nuclei and whether that sequence is stable or copyable, has never
   been asked. Every chain calculation is homonuclear, aligned, and at infinite nuclear mass.

---

## 1. Physics and regimes

### 1.1 The scale

The atomic unit of field is B0 = 2.3505e5 T = 2.35e9 G. At B0 the cyclotron energy equals one hartree and
the magnetic length equals the Bohr radius, so the terms in the Hamiltonian that are linear in B (orbital
and spin Zeeman) and quadratic in B (diamagnetic) are the same size as the Coulomb terms. Astronomers
write field as megagauss: 1 MG = 100 T = 4.25e-4 B0.

| Where | Field | In B0 | Temperature |
|---|---|---|---|
| Strongest laboratory pulse (flux compression) | about 1e3 T | 0.005 | |
| Magnetic white dwarfs, whole observed range | 1e3 to 1e9 G | 4e-7 to 0.43 | 4000 to 50,000 K |
| 20 pc volume-limited sample (Bagnulo and Landstreet 2021, abstract) | 40 kG to 300 MG | to 0.13 | |
| GD 229, HE 1043-0502 (dipole models quoted in Ferrario 2015) | 520 MG, 820 MG polar | 0.22, 0.35 | |
| Millisecond pulsars (from memory) | 1e8 to 1e9 G | 0.04 to 0.4 | |
| Central compact objects such as 1E 1207.4-5209 (from memory) | about 1e11 G | about 40 | 2e6 K |
| Ordinary pulsars and the thermally emitting isolated neutron stars | 1e12 to 1e13 G | 400 to 4000 | 1e5 to 3e6 K |
| Magnetars | 1e14 to 1e15 G | 4e4 to 4e5 | several 1e6 K |
| QED field B_Q | 4.4e13 G | 1.9e4 | |

Ferrario et al. state that the upper cutoff near 1e9 G for white dwarfs "appears to be real". So no white
dwarf reaches B0. The Science paper's phrase "white dwarfs (on the order of 10^5 teslas)" refers to that
upper edge, and its headline numbers are at 2.25 and 2.5 B0, five to six times beyond it.

### 1.2 What changes in atoms and bonds

**Perturbative regime (B much less than B0).** Linear Zeeman, then Paschen-Back, then the quadratic
(diamagnetic) shift proportional to B^2 and to the square of orbital size, so excited states leave the
perturbative regime first. Line positions become "chaotic" above about 100 MG (Hollands 2023, abstract);
what survives in a spectrum are *stationary* components, transitions whose wavelength passes through an
extremum as B varies, since the field varies by a factor of two over a dipole surface.

**Intermediate regime (B of order B0).** Neither Coulomb nor magnetic terms can be treated as a
perturbation (Lai III.D). Three things happen to chemistry.

- *Spin-Zeeman bond breaking.* Flipping one electron to spin-down gains B hartree. A covalent singlet
  competes with spin-polarised fragments once B times the change in |Ms| exceeds the bond energy. For H2
  (De 0.174 Eh) that is B about 0.17 B0; Detmer, Schmelcher, Cederbaum (physics/9711003, abstract) find the
  singlet ground state gives way at 0.18 a.u. The same arithmetic for CO, CH and C-H bonds gives 0.15 to
  0.25 B0 (my arithmetic, consistent with Pemberton's finding that methane's ground state is already Ms=-2
  at 0.2 B0). This is 350 to 600 MG: above almost all white dwarfs, below the top few.
- *Perpendicular paramagnetic bonding.* Lange et al. (read in full): the antibonding 1σu* orbital of H2
  correlates, in the united-atom limit, with 2p0 when the bond is parallel to B and with 2p-1 when it is
  perpendicular; 2p-1 is lowered by the orbital Zeeman term. So an occupied antibonding orbital is
  stabilised, relative to the separated atoms, in the perpendicular orientation. The bond comes from a
  lowering of kinetic energy; it is neither charge-shift nor dispersion, and Hartree-Fock gets it
  qualitatively (bond lengths 1.5 to 4% long, dissociation energies 25 to 49% low). Numbers, FCI in
  uncontracted aug-cc-pVTZ: triplet H2 at 2.25 B0 is bound by 38 kJ/mol at 92 pm with a 34 kJ/mol barrier
  to rotation; singlet He2 at 2.5 B0 is bound by 31 kJ/mol at 94 pm. Covalent singlet H2 meanwhile shortens
  from 74 to 56 pm and its De rises from 455 to 834 kJ/mol at 2.25 B0, preferring the parallel orientation
  with a 239 kJ/mol rotation barrier.
- *Atomic ground states change.* Helium's ground state becomes the triplet 1s2p-1 below 1 B0 (Pemberton;
  the crossing is near 0.7 B0, from memory). Carbon at 1 B0 occupies 3d-2 (Pemberton). Standard basis sets
  were not built for these states (section 4).

Priority: the paper itself credits Hartree-Fock calculations by Zaucer and Azman (1978) and Kubo (2007)
that already found triplet H2 bound in the perpendicular orientation. Lange et al. confirmed it at FCI
level, extended it to He2, and supplied the orbital explanation. Lai's 2001 review records the puzzle that
this resolved: the 3Σu state "was not demonstrated" to bind in the parallel-only calculations of 1997 to
1998, "in contradiction" to the strong-field limit. Everyone had computed the wrong orientation.

**Landau regime (B much greater than B0).** Electrons sit in the lowest Landau level with spins
anti-aligned to B; atoms are cylinders of radius b^(-1/2) Bohr (b = B/B0) and length about 1/ln b; hydrogen's
ionisation energy grows as (ln b)^2 (161 eV at 1e12 G). The adiabatic picture needs b much greater than
2 Z^3 (Lai IV.F), which is 1e12 G for carbon and about 8e13 G for iron. Bonding (Lai IV.A): two ground-state
atoms cannot bond because their spins are parallel, so one electron is promoted from Landau orbital m to
m+1, which is cheap, and the two then form an ordinary covalent bond along the field. Because every further
atom can use the next m, there is no valence saturation: H_N exists for all N, the energy per atom
saturates at N_s of about b^(1/5), which is 2 to 6 for real fields, and beyond that the molecule is a
piece of an infinite chain. This is Ruderman's 1971 chain (*Phys. Rev. Lett.* 27:1306, cited through Lai;
not fetched).

From Lai's Table I (hydrogen, energies in eV; brackets include proton zero-point energy):

| B (1e12 G) | e + p → H | H + H → H2 | chain: H∞ + H → H∞+1 |
|---|---|---|---|
| 0.1 | 76 | 14 (13) | 3.8 (1.2) |
| 1 | 161 | 46 (32) | 29 (20) |
| 10 | 310 | 150 (110) | 141 (113) |
| 100 | 541 | 378 (311) | 520 (435) |
| 1000 | 871 | 740 (634) | 1630 (1350) |

Medin and Lai (2006, two papers, density-functional theory in the adiabatic approximation, abstracts plus
the comparison section) computed H_N to N=10, He_N to 8, C_N to 5, Fe_N to 3 and infinite chains of H, He,
C, Fe from 1e12 to 2e15 G. Hydrogen, helium and carbon chains are bound at all those fields (carbon only
weakly below a few 1e12 G); iron is not bound at 1e12 to 1e13 G and is significantly bound above 1e14 G.
Their hydrogen chain cohesive energies are 60, 220 and 713 eV at 1e12, 1e13 and 1e14 G, about twice Lai's
Hartree-Fock values at the low end, which shows how soft these numbers are. Three-dimensional condensed
matter, built from interacting chains in a body-centred tetragonal lattice, is bound for all four elements,
with cohesive energy rising rapidly with B.
Medin and Lai (2007): a condensed surface forms when kT is below about 8% of the cohesive energy; critical
temperatures for helium are 8e4, 3e5, 2e6, 9e6 K and for carbon 9e4, 3e5, 3e6, 2e7 K at 1e12, 1e13, 1e14,
1e15 G.

A fact I have from memory and did not fetch: Lieb, Solovej and Yngvason (1994) proved the asymptotics of
heavy atoms in strong fields rigorously, in five regimes ordered by B against Z^(4/3) and Z^3. That is the
only part of this subject with theorems.

### 1.3 What is observed on magnetic white dwarfs

- **Hydrogen.** The "Minkowski bands" of Grw+70 8247 (1938) stayed unidentified until hydrogen in strong
  fields was computed in the mid-1980s; they are stationary hydrogen lines at a few hundred MG (the field value is from memory).
- **Helium.** GD 229's features "remained a mystery for more than 20 years" until He I in strong fields was
  computed; Jordan, Schmelcher, Becken, Schweizer (1998) read them as stationary helium lines at 300 to
  700 MG. Ferrario et al. note a remaining mismatch, attributed to He I bound-free resonances "for which
  there is at present no adequate theory". Hardy, Dufour, Jordan (2023, abstract) fit 8 magnetic helium
  stars with offset dipoles; "several others seem to require either a more complex geometry or a different
  chemical composition", and a group of hot featureless stars is probably highly magnetic with lines
  smeared out.
- **Carbon and molecules.** G 99-37 shows circularly polarised CH and C2 bands; Berdyugina, Berdyugin,
  Piirola (2007) modelled the molecular Paschen-Back effect and got about 7.5 MG. GJ 841B is the second
  (CH A-X and B-X bands, first unambiguous polarised Swan bands, 1.3 MG, 6100 K; Vornanen 2010, abstract).
  These are the only secure molecular identifications in magnetic stars, and both fields are tiny on the
  B0 scale (0.003 B0 and below).
- **The DQpec problem.** A set of very cool carbon stars shows Swan-like troughs displaced 100 to 300 Å to
  the blue. Proposed: C2H (Schmidt 1995), a magnetic effect (two polarised examples, LP 790-29 and
  LHS 2229, with rough fields near 100 MG), or pressure. Kowalski (2010, abstract) showed dense helium
  raises the Swan electronic transition energy by 1.6 eV per g/cm^3; Blouin and Dufour (2019) fit most
  DQpec stars with an empirical 0.2 eV per g/cm^3 and find the transition happens near photospheric
  densities of 0.15 g/cm^3. The 2026 neural-network Monte Carlo paper adds that a Swan transition moves by
  less than 1500 cm^-1 up to 0.4 B0 and in the wrong direction, so pressure is the cause. Vornanen 2013
  still lists "peculiar DQs with unidentified molecular absorption bands".
- **Hot DQ stars.** Carbon-dominated atmospheres at 18,000 to 24,000 K (Dufour 2008), many of them magnetic
  at the MG level; too hot for molecules.
- **Metals.** SDSS J1143+6615 is a helium-atmosphere star with metal lines at 30 MG. Hollands et al.
  identified Na, Mg and Ca lines using finite-field coupled-cluster data and report that "many anomalous
  features ... remain unclassified", including strong broad features at 4570 and 4660 Å for which iron is
  the suspect. Iron in a 30 MG field is beyond what has been computed.
- **Featureless magnetic stars.** A tenth or more of the cool featureless (DC) stars are magnetic by
  continuum polarisation (Bagnulo and Landstreet 2026, abstract; Berdyugin 2024). Their composition and
  any spectral content is unknown by construction.
- **H2** has been seen (Lyman and Werner bands) in three non-magnetic hydrogen stars cooler than 14,000 K
  (Xu et al. 2013).

### 1.4 Conditions

White dwarf photospheres: log g about 8; hydrogen-rich photospheres are thin gas; cool helium-rich
photospheres are dense fluids, 0.1 to a few g/cm^3 below 8000 K (Kowalski; Blouin and Dufour quote 0.7 g/cm^3
for one star). Composition is stratified by gravity into nearly pure layers: H, or He, or He with dredged-up
carbon at 1e-7 to 1e-3 by number (from memory), or carbon and oxygen in hot DQs, or helium with accreted
rock.

Neutron star envelopes (Lai VII; Potekhin): scale height 0.08 cm at 1e5 K; photosphere of H, He, or carbon
(Cas A, about 2e6 K), or iron; heavy elements settle through a hydrogen photosphere in about a second;
condensed hydrogen at zero pressure has density 561 B12^(6/5) g/cm^3. Potekhin's assessment of molecules:
"studied during almost 40 years, but remain insufficiently known", their abundance in real atmospheres "is
extremely small", and every calculation assumed infinitely massive nuclei. The hydrogen equation of state
he uses includes H2 and chains through Lai's fitting formulae and is "reliable only when the molecular
fraction is small".

### 1.5 The arithmetic that decides the question

kT is 42 kJ/mol at 5000 K and 83 kJ/mol at 10,000 K. Against that:

| Species, field | Binding to the cheapest fragment | Source |
|---|---|---|
| He5, 0.4 B0 | 1.2 kJ/mol | Pemberton Table II |
| He5, 0.6 / 0.8 / 1.0 B0 | 8.8 / 73 / 136 kJ/mol | same |
| CH4 at zero field | 547 kJ/mol | Pemberton Table III |
| CH4 (Ms=-2), 0.2 B0 | 0.34 kJ/mol | same |
| CH4 (Ms=-4), 0.4 / 0.6 / 1.0 B0 | 5.2 / 32 / 49 kJ/mol | same |
| He2 singlet, B0 | 3.3 kJ/mol | Austad |
| He2 quintet (global ground state), B0 | 52 kJ/mol | Austad |
| H2 triplet, 2.25 B0 | 38 kJ/mol | Lange |

So on the white dwarfs that exist, paramagnetically bonded species are bound by a few percent of kT. The
inference is mine; I did not find it stated in these papers, which describe white-dwarf relevance in
general terms. Where the mechanism could still show up observationally is in the pair potential of a dense
fluid: collision-induced absorption, pressure shifts and line shapes in a helium atmosphere at 100 MG and
above. Blaschke, Kitsaras and Stopkowicz found exactly that kind of effect (the helium pressure shift of
magnesium lines is close to its field-free value at 3000 T and "decreased drastically" at 30,000 T) and
end by saying that dynamics and temperature are needed.

On neutron stars the ratio is similar for a different reason: at 1e12 G and 1e6 K, kT is 86 eV against a
32 eV H2 bond. Molecules and chains matter only for the cold or the very strongly magnetised: condensation
needs kT under 8% of the cohesive energy.

---

## 2. Methods and codes

The central technical device is the London orbital (gauge-including atomic orbital): a Gaussian multiplied
by a plane wave whose wave vector is the vector potential at the Gaussian's centre. It makes energies
independent of the gauge origin in a finite basis. Costs relative to field-free work: integrals are
complex, electron-repulsion integrals have 4-fold instead of 8-fold permutational symmetry, the Boys
function needs complex arguments, wavefunctions are complex and usually two-component (spin non-collinear),
and point groups shrink to Abelian groups with complex characters (Pausch, Gebele, Klopper 2021; Kitsaras
and Stopkowicz 2026).

| Code | Access | Finite-field capability | Largest reported |
|---|---|---|---|
| **LONDON** (Tellgren, Soncini, Lange; Oslo) | Not public. `londonprogram.org` now returns a University of Oslo "page not found" (checked today). C++ with some Fortran. | HF (restricted, unrestricted, general), Kohn-Sham and current-DFT, MP2, coupled cluster, FCI, CASSCF, linear response, gradients, Berry curvature, molecular dynamics, non-uniform fields | C20 was "large" in 2010 (Helgaker's slides); FCI on He2 |
| **QUEST** (Teale; Nottingham) | Private GitLab, "group members and authorised collaborators only" (quest.codes). Python with NumPy and Numba. | HF, current-DFT with meta-GGAs (cTPSS), MP2, CCSD(T), analytic gradients with density fitting, real-time TD, embedded fragments, tight binding (GFN1-xTB-M1), structure search | 103 water molecules, over 12,000 basis functions, by fragment embedding (Speake 2022) |
| **CFOUR** and the Stopkowicz group's own finite-field programs (Mainz, Saarbrücken) | CFOUR has a free academic licence and is not open source; I did not establish which finite-field parts ship with it | CCSD, CCSD(T), CCSDT, CC2, CC3, EOM-CC (excitation, spin-flip, ionisation, attachment), transition moments, unitary CC, Cholesky decomposition | MP2 on hexabenzocoronene C42H18 with 2052 functions in four days; C60; MgHe12 and MgHe56 clusters with Cholesky-decomposed coupled cluster |
| **TURBOMOLE** (Klopper, Pausch, Holzer; Karlsruhe) | Commercial | Two-component HF and current-DFT with density fitting, gradients, MP2, CC2, GW and Bethe-Salpeter, RPA, magnetic circular dichroism, Berry curvature and Berry charges (v7.9), X2C relativistic | Molecular dynamics of H2 and LiH at MP2 |
| **ChronusQ** (Li; Washington) | Open source, GitHub | Complex general HF with London orbitals, real-time and response, X2C; the 2019 release supported London orbitals at HF level only. Authors call it the only public two-component London implementation. | A dichromium complex (spin phase transitions) |
| **BAGEL** (Shiozaki) | Open source, GPL | London-orbital HF and four-component Dirac-HF with density fitting; field costs 10 to 13% extra (abstract) | "more than 100 atoms with a few heavy elements" |
| **GQCP** (Ghent) with **PySCF** | Open source | London integrals in GQCP feeding PySCF correlated methods; a public example repo (`Physfock/dboc-magnetic-field`) uses ChronusQ integrals with PySCF UHF and CISD | H2, HeH+, LiH |
| **HelFEM** (Lehtola; Helsinki) | Open source | Fully numerical HF for atoms and diatomics, field parallel to the axis only, complete-basis-limit | Benchmarks to 10 B0 |
| **MADNESS** (Bischoff) | Open source | Multiresolution HF in a field, any orientation | H3; He2, CH, H2O to 5 B0 |
| Fudan plane-wave code (Lü et al. 2025) | Not stated | Crystals at rational flux with non-local pseudopotentials | Magnetic bands, magnetisabilities |

Method by method:

- **Hartree-Fock.** Tellgren, Soncini, Helgaker 2008 founded the approach. General (non-collinear) HF is
  needed for spin-phase transitions (Sun et al. 2019; Lemmens et al. 2022).
- **Density-functional theory.** The density alone is not enough; current-DFT in the Vignale-Rasolt form
  with the kinetic-energy density made gauge invariant (cTPSS) is the working choice (Tellgren 2014;
  Furness 2015). Ordinary GGAs are poor for paramagnetic bonding. The functional has never been validated
  beyond small molecules.
- **Coupled cluster.** Stopkowicz, Gauss, Lange, Tellgren, Helgaker 2015 (arXiv:1505.08045), then EOM
  (Hampe 2017), transition moments (2019), full triples (2020), CC2 and CC3 (Kitsaras 2024), perturbative
  triples for all EOM variants (2025), unitary CC (Grazioli 2025; Culpitt 2023 for quantum computers).
  Single-reference CC degrades at the many field-induced crossings.
- **FCI and CASSCF.** LONDON only; two to four atoms.
- **Explicitly correlated and exact few-body.** Explicitly correlated Gaussians without the
  Born-Oppenheimer approximation for HD and HD+ (Adamowicz with Tellgren, Helgaker, 2015 to 2020);
  three-electron atoms (Salas, Pelaschier, Varga 2015); Hylleraas lithium; Turbiner and López Vieyra's
  variational trial functions for one- and two-electron chains. Nothing with more than a few electrons.
- **Quantum Monte Carlo.** Released-phase and fixed-phase diffusion Monte Carlo for atoms (Jones, Ortiz,
  Ceperley, 1990s; Bücheler et al. 2007 for Z = 2 to 26 at neutron-star fields; Boblest, Schimeczek, Wunner
  2014 for helium to neon). I found no conventional QMC for molecules in the intermediate regime.
- **Neural-network wavefunctions.** Lü, Fu, Gong, Xiang (arXiv:2609.18826, read in full). A complex
  FermiNet-type wavefunction is multiplied by an analytic many-electron phase,
  χ = -(1/2) Σ_i B · [R̄_i × (r_i - C_Z)], where R̄_i is a softmax-weighted nuclear position for electron i.
  This plays the role of the London phase: translating methane by 16 bohr changes the energy by 0.29 mHa
  with the factor and 9.8 mHa without; separated hydrogen chains H2 to H8 at 1 a.u. are size-consistent to
  0.22 mHa per atom with it and off by 22 mHa per atom without. Validated on magnetisabilities and on H2
  bond contraction in a parallel field (1.403, 1.335, 1.236 bohr at 0, 0.5, 1 a.u., against 1.404, 1.332,
  1.230 from CCSD). Applied to the CN red and C2 Swan systems, axis parallel to the field, up to 0.4 a.u.
  No code link in the paper; cost not stated in the main text (training runs to 200,000 iterations).
  Earlier neural work in fields was on electron gases and quantum Hall states only.
- **Real-time methods.** Wibowo, Irons, Teale 2021 (real-time HF and current-DFT, absorption spectra versus
  field and orientation); Ofstad et al. 2023 (magnetic optical rotation); Culpitt et al. 2023 (nuclear-
  electronic orbital TDHF, proton vibrations of HCN and FHF-).
- **Molecular dynamics.** The bare Lorentz force on a nucleus is cancelled, for a neutral atom, by the
  electrons; the cancellation appears as the Berry curvature of the electronic state with respect to
  nuclear positions, a velocity-dependent force. Culpitt, Peters, Tellgren, Helgaker 2021 to 2022 computed
  it (finite difference, then analytically, at roughly the cost of a Hessian); Peters et al. built
  propagators (the auxiliary-coordinates-and-momenta scheme costs three force evaluations a step);
  applications are He and H2 at HF/cc-pVDZ with three trajectories per condition (0.1 and 1 B0), and H2 and
  LiH at MP2 (Monzel 2022, time steps down to 0.024 fs). Spectra show rotations hindered into librations
  and coupling to cyclotron motion. Kronenberger et al. 2025 extend the curvature to current-DFT.
- **Geometry optimisation.** Tellgren, Reine, Helgaker 2012 (HF gradients, helium clusters); Irons, David,
  Teale 2021 (current-DFT with density fitting; benzene); Pemberton 2022 (random structure search). Excited
  states by the maximum overlap method (Wibowo 2022: triplet H3+ and quartet H3 become bound equilateral
  triangles).
- **Vibrations.** Tellgren et al. 2023 give the theory of normal modes with velocity-dependent forces.
  Yenugu, Tiwari, Sen 2025 to 2026 solve the nuclear problem quantum mechanically on a grid for diatomics.
  López-Rodríguez et al. 2026: the diagonal Born-Oppenheimer correction shifts vibrational intervals by 1
  to 15 cm^-1, more than the 0.1 to 2 cm^-1 accuracy they quote as attainable for white-dwarf lines.
- **Semiempirical.** Cheng and Teale 2023, GFN1-xTB-M1: tight binding with London orbitals, used for
  conformer searches on cyclooctatetraene and currents in infinitene (C48H24).

---

## 3. What has been computed

**Systems.** One and two electrons: H2+, H2, HeH+, H3 2+, He2 3+ and chains to H5 4+ (Schmelcher's group;
Turbiner and López Vieyra, to 1e16 G). Atoms to Z = 26 at neutron-star fields and Z = 18 at white-dwarf
fields. Diatomics at correlated level: H2, He2, HeH+, LiH, BH, CH+, CH, and now C2 and CN. Small
polyatomics: He3, He_n to 5, H3, H3+, H4, CH_n to 4, H2O, HCN, FHF-. Aromatics at mean-field level:
benzene, cyclooctatetraene, corannulene, hexabenzocoronene, C60, infinitene, porphyrin nanorings. Water
clusters to 103 molecules by fragment embedding. Neutron-star regime: H_N to 10, He_N to 8, C_N to 5, Fe_N
to 3 and infinite chains, all linear and aligned.

**Bond energies and geometries versus field and orientation.** Full E(R, θ) surfaces exist for H2 singlet
and triplet (Lange, at 1 B0) and for He2 singlet, triplet and quintet (Austad, at 1 B0). Elsewhere:
curves at 0° and 90°. Potekhin, citing Kubo, notes that at b = 10 the H2 ground state sits at 37° to the
field.

**Structures from unbiased search.** Pemberton et al. only: 92 random starts per composition, HF screening
then cTPSS, 0 to 1 B0 in steps of 0.2. Result: with rising field the ground state moves to the most
negative Ms, covalent bonds break, and the atoms rearrange into a plane perpendicular to the field; at
1 B0 methane's carbon leaves the plane again because the hydrogens have been squeezed together. The energy
is a convex function of B only if the geometry is re-optimised at every field.

**Reactivity.** Conceptual-DFT descriptors only: electronegativity, hardness and Fukui functions of atoms
and small molecules versus field (Francotte 2022), π systems (Wibowo-Teale 2024), nitrite and thiocyanate
to 0.3 B0 (Huynh 2026, which finds their ambident character "largely preserved").

**Barriers.** Rotation of a diatomic against the field; the tub-to-planar change of cyclooctatetraene.
Nothing for a chemical reaction.

**Chains, rings, extended structures.** Intermediate regime: none beyond the planar clusters above.
Landau regime: the homonuclear chains and their three-dimensional packing.

**Dynamics.** One or two molecules, a few trajectories, hundreds of femtoseconds.

**Spectra for comparison with observation.** Atoms: hydrogen and helium tables (Tübingen, Heidelberg,
Stuttgart groups), and Na, Mg, Ca by finite-field EOM-CC, which produced an actual identification
(Hollands 2023). Molecules: CH low-lying states at CC3 and CCSDT with the field at 60° (Kitsaras 2024);
C2 and CN shifts in a parallel field (Lü 2026); rovibrational H2 from dynamics. The models astronomers
use for G 99-37 and GJ 841B are perturbative Paschen-Back treatments, adequate at 1 to 10 MG.

---

## 4. What nobody has done, and why

Stated as precisely as my search supports. "Not found" means: not in the arXiv listing searches I ran, not
among the 95 OpenAlex records citing Lange 2012, and not surfaced by thirteen targeted web searches.

1. **No transition state for a chemical reaction at finite field.** Not even H + H2. Irons et al. 2021
   name "transition states, and intrinsic reaction coordinates" as future work. No rate theory has been
   worked out for a potential surface that depends on orientation and comes with a velocity-dependent
   force.
2. **No reaction network, no kinetics, no catalysis.** Nothing combinatorial beyond five atoms.
3. **No equilibrium chemistry.** Nobody has turned field-dependent bond energies and partition functions
   into abundances for a white-dwarf atmosphere. The neutron-star hydrogen models do it with fitting
   formulae valid when molecules are rare.
4. **No carbon clusters in the high-spin regime.** C2, C3, C2H and anything larger above 0.1 B0: not
   found. The reader's "exotic carbon clusters oriented perpendicular to B" is not in the literature;
   the nearest thing is Pemberton's CH_n.
5. **No extended paramagnetically bonded matter.** Sheets, chains across the field, or a bulk phase at
   B0: not found. The periodic code that exists has been shown on magnetisabilities and bands.
6. **No condensed-phase or finite-temperature simulation** in the intermediate regime. The dense helium
   fluid of a cool magnetic star has been modelled as a static hcp cluster around one magnesium atom.
7. **No heteronuclear, defective or non-aligned chains in the Landau regime** beyond one- and
   two-electron ions. No isomer has been looked for. No sequence.
8. **No uniform method across regimes.** London-orbital Gaussians are trustworthy to about 0.2 B0 with
   standard sets and unreliable beyond 1 B0 (Farhaz, Bischoff, Blaschke, Stopkowicz 2025, abstract;
   Lehtola 2020 finds truncation errors over 1000 kcal/mol at 10 B0). The adiabatic approximation needs
   b much greater than 2 Z^3. Between 1 and a few hundred B0, where central compact objects sit, only
   atoms and parallel diatomics have been done.
9. **No orientation-averaged molecular band profile from first principles** at fields where perturbation
   theory fails.

What stands in the way:

- **Basis sets.** No Gaussian basis has been designed for fields. Anisotropic Gaussians (Schmelcher and
  Cederbaum 1988; Kubo 2007; Zhu and Trickey) help but are tied to the field direction and are not in the
  production codes. Åström and Lehtola (2023, 2026) are mapping the failures atom by atom.
- **Gauge.** Solved for energies by London orbitals. It returns in new forms: the geometric gauge of
  non-adiabatic couplings (Culpitt 2024), and the many-electron phase needed by neural wavefunctions.
- **Orientation.** Every energy is a function of geometry and of two angles; symmetry falls to at most
  C∞h; the number of minima grows (Pemberton quotes the exponential count of minima and argues it is worse
  in a field).
- **Spin.** The ground state changes multiplicity repeatedly between 0 and 1 B0. Whether a real system
  follows the ground state depends on spin relaxation, which nobody has computed. Single-reference methods
  struggle at each crossing.
- **Nuclear motion.** Berry curvature is needed for forces (Hessian-like cost). For a neutral molecule
  the centre of mass couples to internal motion through the pseudomomentum: a molecule crossing the field
  at thermal speed sees a motional electric field v × B, about 2e8 V/m (5e-4 a.u.) for hydrogen at 5000 K
  and 0.1 B0, and of order 10 a.u. on a neutron star (my arithmetic), where atoms become "decentred". For
  an ion the centre of mass does not separate at all, and ions are half of any gas-phase chemistry.
- **Finite temperature and density**, as above.
- **Non-uniform fields.** Sen and Tellgren treat small molecules in linearly varying fields. Real
  gradients are negligible on the molecular scale; the dipole variation matters for spectra, not bonding.
- **Cost and access.** Complex arithmetic and lost symmetry cost a small factor. The larger obstacle is
  that the two most capable codes are closed and I found no GPU implementation of London-orbital integrals
  at all.

---

## 5. What could be built

Each route is given with its first hard problem, what exists to start from, and what a week and three
months would yield. They are different bets; several feed each other.

### Route A. Drive existing codes across a systematic set: the field-dependent thermochemistry atlas

*Aim.* Every species of H, He, C, N, O up to some size, every spin projection, an orientation grid, fields
0 to 1 B0: ground states, bond energies, spin-crossing fields, vibrational data; then partition functions
and a law-of-mass-action solver that takes (T, density, B, composition) and returns abundances. That is
the first quantitative answer to "which molecules exist where" on a magnetic white dwarf, and it is the
input astronomers lack.

*Start from.* ChronusQ for London integrals and general HF; the GQCP and PySCF pipeline for correlated
methods with complex integrals; HelFEM and MADNESS as basis-free references; published FCI numbers (Lange;
Austad) and Pemberton's tables as regression targets. Ask Nottingham for QUEST and Saarbrücken for the
CFOUR modules; both groups say they collaborate.

*First hard problem.* State tracking. Between 0 and 1 B0 the lowest state at each geometry and orientation
changes character many times, and a basis adequate for one is poor for the next. An atlas is only as good
as its ability to follow a state through a crossing and to know its basis error.

*A week.* Lange's four curves and Pemberton's He5 and CH4 tables reproduced with open code, with
basis-error bars from HelFEM.
*Three months.* All species to four heavy atoms at current-DFT with coupled-cluster spot checks; abundance
maps along published model atmospheres; a statement of which stars, if any, can hold anything beyond
diatomics.

### Route B. A GPU finite-field electronic-structure code

*Aim.* London-orbital integrals, density fitting or Cholesky, general HF and current-DFT, gradients and
Berry curvature, on GPUs, open. It would be the first, and would make routes A, D and E cheap.

*Start from.* The recurrences are published: Tellgren 2008 (McMurchie-Davidson), Irons, Zemen, Teale 2017,
Pausch and Klopper 2020 (three-centre), Sun et al. 2019 (recursive), Blaschke and Stopkowicz (Cholesky;
a 2024 ChemRxiv paper on screening). Field-free GPU integral engines show the shape of the kernel.

*First hard problem.* The Boys function of complex argument, evaluated stably and fast in single or mixed
precision, and screening when integrals are complex and their magnitudes depend on the field. Second:
anisotropic Gaussians, which the stronger fields need and no production code has.

*A week.* Integrals and general HF on H2 and He2, matching published totals to microhartree, with
gauge-origin and rigid-translation invariance as the test that must fail when a phase is wrong.
*Three months.* Density-fitted current-DFT with gradients on hundreds of atoms; molecular dynamics with
Berry screening at thousands of steps per hour instead of per week.
*The Lean part.* Gauge covariance and magnetic-translation covariance of the discretised Hamiltonian are
exact algebraic statements about the integral formulas, so they can be theorems about the code's kernel
and not just tests.

### Route C. Neural wavefunctions, opened up and pushed across regimes

*Aim.* A public gauge-including neural variational Monte Carlo code, then the things the Fudan paper did
not do: arbitrary orientation, perpendicular paramagnetic bonding, high-spin clusters, excited states with
oscillator strengths, and fields above 1 B0 where Gaussian-basis methods stop.

*Start from.* The published phase factor (one equation); open FermiNet and Psiformer implementations;
Pfau et al. 2024 for excited states. Benchmarks exist exactly where needed: FCI for triplet H2 at 2.25 B0
and for He2 in three spin states at 1 B0; Lai's Table I and Medin and Lai for the Landau regime.

*First hard problem.* The envelope. A network with zero-field exponential envelopes must learn Landau
confinement from scratch at 100 B0. Envelopes that interpolate from hydrogenic to Landau-orbital form
would give one method from 0 to 1e5 B0, which nothing has. Second: the phase structure of states with
nodes that the analytic factor does not supply.

*A week.* The H2 singlet and triplet surfaces at 1 B0 over all angles, against Lange.
*Three months.* Orientation-resolved band shifts and intensities for C2, CH and CN to 0.4 B0, ready for an
atmosphere code; an independent check of cTPSS on He_n and CH_n; H2 to H10 at 1e12 to 1e14 G as the first
explicitly correlated numbers for neutron-star molecules, where Hartree-Fock and DFT disagree by a factor
of two.

### Route D. A reactive potential carrying the field, then large-scale dynamics

*Aim.* Simulate the dense fluid: helium with hydrogen, carbon and metals at 0.01 to 1 g/cm^3, 4000 to
10,000 K, 0 to 0.5 B0, with 1e4 atoms. Outputs: pair correlations, lifetimes of transient bound species,
equation of state, collision-induced absorption, line shifts.

*Start from.* GFN1-xTB-M1 shows a cheap model can follow the field. Kowalski's zero-field DFT dynamics is
the template for the observable. The Berry-curvature dynamics papers give the equations of motion and
propagators.

*First hard problem.* The potential is not a scalar function of geometry alone. It depends on orientation
relative to B (symmetry is rotation about B, inversion, and time reversal combined with field reversal),
it needs a second learned object, the Berry curvature tensor, to give the right forces, and the electronic
state switches spin manifold as atoms approach. A model that silently averages over spin states is wrong
in the regime of interest.

*A week.* Pair potentials V(R, θ; B) for He-He, H-H, He-H, He-C from open codes, and two-body dynamics with
the screened Lorentz force.
*Three months.* A fitted many-body model with a curvature head, validated against direct dynamics on small
clusters; the Swan band shift as a function of density and field together; the magnesium line shape that
Blaschke et al. said needs dynamics.

### Route E. Reaction-network exploration at finite field

*Aim.* Take the question literally. Enumerate stationary points and the paths between them for small
H/He/C/N/O systems at fixed field; compute rates; assemble the network; ask whether it contains cycles,
autocatalysis, or any family of long-lived interconvertible isomers.

*Start from.* Random structure search in a field exists (Pemberton). Gradients exist. Single-ended and
double-ended path methods are standard at zero field.

*First hard problem.* Transition-state theory in a field. The dividing surface, the count of states and
the tunnelling correction all assume a kinetic energy quadratic in momenta with no velocity-dependent
force and a potential invariant under rotation. Tellgren et al. 2023 give the generalised normal modes;
the rate theory on top of them has not been written. Then: spin crossings as the rate-limiting step.

*A week.* The H3 surface (doublet and quartet) over field and orientation at FCI with open code, and the
H + H2 exchange barrier as a function of B and angle: the first reaction barrier in a field.
*Three months.* A network for systems to six atoms at 0.05, 0.2, 0.5 and 1 B0 with rates; either a
family of metastable isomers with lifetimes, or a quantified negative.

### Route F. The Landau-regime sequence polymer: the *Dragon's Egg* calculation

*Aim.* Decide whether chains along the field in neutron-star envelopes can hold and transmit a sequence.
A homonuclear chain is a uniform wire and carries nothing. A chain of mixed nuclei (H, He, C, O) is a
string over an alphabet. Questions with numbers for answers: is a mixed chain bound against separating
into pure chains; what is the barrier for two neighbours to exchange places, given that in a
one-dimensional chain they cannot pass without one leaving; does the lateral chain-chain attraction that
builds three-dimensional matter depend on the registry of the two sequences, which is what templating
would need; what do finite nuclear mass and 1e5 to 1e6 K do to all of it.

*Start from.* Medin and Lai's method is a set of one-dimensional Kohn-Sham equations, one per Landau
orbital, and is cheap enough for a laptop; their tables for H, He, C, Fe are the regression target.
Turbiner's mixed helium-hydrogen ions are the only heteronuclear precedent.

*First hard problem.* Accuracy of differences. Cohesive energies from different methods disagree by a
factor of two at 1e12 G, and sequence effects are differences of differences. This is where route C's
correlated numbers on short chains become the calibration.

*A week.* Atoms, H2 to H10 and the infinite hydrogen and carbon chains reproduced at 1e12 to 1e15 G.
*Three months.* Mixing energies, exchange barriers and registry-dependent chain-chain energies across
alphabet and field; a kinetic model at envelope temperatures; an information density and error rate, or a
proof that the sequence scrambles or demixes faster than anything could read it. Gravity is against it
(carbon settles through hot hydrogen in a second) and the result should say so with a number.

### Route G. Laboratory analogue design

Murdin et al. (2013, abstract) reached the equivalent of 1e5 T on phosphorus donors in silicon at 32.8 T,
because effective mass and dielectric constant rescale B0, and they point at helium and H2 analogues and
at He2. Nobody appears to have designed the donor-pair experiment that would show perpendicular
paramagnetic bonding. The calculation is an effective-mass version of route A on two or three centres.
It is the only route that ends in a measurement.

---

## 6. People and places

**Quantum chemistry in finite fields.**
- Oslo, Hylleraas Centre: Trygve Helgaker, Erik Tellgren; former members Kai Lange, Alessandro Soncini,
  Jon Austad, Alex Borgoo, Sarah Reimann, Tanner Culpitt (now publishing with Xiaosong Li), Laurens Peters,
  Sangita Sen. Helgaker's own strong-field papers thin out after 2024; Tellgren's recent work is
  mathematical DFT with Laestadius, Penz and Csirik.
- Nottingham: Andrew Teale (publishing as Wibowo-Teale since about 2024), Tom Irons, Meilani
  Wibowo-Teale, Bang Huynh (symmetry in fields, QSym2), Chi Cheng, Miles Pemberton, Benjamin Speake,
  Grégoire David (now Rennes). With Frank De Proft and Paul Geerlings (Brussels) on reactivity
  descriptors.
- Saarbrücken and Mainz: Stella Stopkowicz, Jürgen Gauss, Florian Hampe, Simon Blaschke, Marios-Petros
  Kitsaras (now with Loos in Toulouse), Laura Grazioli, Laurenz Monzel. This is the group that works with
  astronomers.
- Karlsruhe: Wim Klopper, Christof Holzer, Ansgar Pausch (2026 preprint with Lucas Visscher, Amsterdam, on
  relativistic hydrogen-like atoms in a field), Laurenz Monzel earlier.
- Helsinki: Susi Lehtola, Hugo Åström, Dage Sundholm (currents).
- Berlin: Florian Bischoff (multiresolution).
- Seattle: Xiaosong Li, Shichao Sun (ChronusQ).
- Ghent: Guillaume Acke, Patrick Bultinck (GQCP, spin phases).
- Kolkata: Sangita Sen (non-uniform fields; quantum rovibrational spectra).
- St Petersburg: Zalialiutdinov, Solovyev (open-code CC, Born-Oppenheimer corrections).
- Fudan: Hongjun Xiang, Xin-Gao Gong, Chengye Lü, Weizhong Fu (crystals in fields; neural QMC).
- Earlier and adjacent: Peter Schmelcher (Hamburg; wrote the *Science* perspective on Lange 2012),
  Lorenz Cederbaum, Alexander Turbiner and Juan Carlos López Vieyra (UNAM), Ludwik Adamowicz (Arizona),
  Günter Wunner and Christoph Schimeczek (Stuttgart, atomic data), Anand Thirumalai and Jeremy Heyl.

**Reviews.** Lai 2001; Harding and Lai 2006; Potekhin 2014; Turbiner and López Vieyra, *Phys. Rep.* 2006
(one-electron systems; not fetched); Stopkowicz, "Perspective: coupled cluster theory for atoms and
molecules in strong magnetic fields", *Int. J. Quantum Chem.* 2018; Ferrario, de Martino, Gänsicke 2015;
Ferrario, Wickramasinghe, Kawka 2020 (not fetched). I found no review of molecular chemistry in the
intermediate regime as such.

**Theses.** Confirmed: Benjamin Speake, "Electronic structure methods for large molecular systems and
materials in strong magnetic fields", Nottingham, July 2023. In OpenAlex: Jon Austad (2013) and Jostein
Trøyflat (2015), Oslo master's theses. Others surely exist (Hampe, Kitsaras, Blaschke at Mainz; Pausch,
Monzel at Karlsruhe; Pemberton at Nottingham) but I did not locate them.

**Astronomers who would care.**
- Spectra needing atomic and molecular data: Mark Hollands, Boris Gänsicke, Pier-Emmanuel Tremblay
  (Warwick); Patrick Dufour, François Hardy (Montréal); Stefan Jordan (Heidelberg); Simon Blouin and
  Piotr Kowalski (dense helium atmospheres).
- Polarimetry and the molecular stars: Stefano Bagnulo (Armagh), John Landstreet, Andrei Berdyugin,
  Svetlana Berdyugina, Vilppu Piirola, Tommi Vornanen.
- Populations and theory: Lilia Ferrario, Adela Kawka, Stéphane Vennes, Ilaria Caiazzo, Christopher
  Manser.
- Neutron-star surfaces: Alexander Potekhin, Wynn Ho, Dong Lai, Zach Medin, Valery Suleimanov, Gilles
  Chabrier.

---

## 7. The reader's claims

| Claim | Verdict |
|---|---|
| Lange, Tellgren, Hoffmann, Helgaker, *Science* 337:327 (2012) found a third bonding mechanism, perpendicular paramagnetic bonding | Holds. Those are the authors' words. Hartree-Fock precedents from 1978 and 2007 are credited in the paper. |
| LONDON does non-perturbative quantum chemistry with London orbitals; arXiv 1505.08045, 2005.04638, 2105.04225 | Holds. The three identifiers are real and are the coupled-cluster paper, the helium-dimer paper and the dynamics paper. The program is not public and its website is gone. |
| He2 and other species unbound on Earth bind | Holds for triplet H2, He2, He_n, quartet H3, triplet H3+, high-spin CH_n. "Triplet H3" in the note should be triplet H2. |
| They "bind strongly" in fields of 1e2 to 1e5 T | Does not hold. Strong binding needs B0 and above, beyond any white dwarf. At 0.4 B0 (about 1e5 T) it is 1 to 5 kJ/mol; below 1e4 T it is nothing. |
| "Exotic carbon clusters oriented perpendicular to B" | Not found in the literature. |
| This is the chemistry of outer magnetar envelopes | Does not hold. Magnetars are in the Landau regime, where bonding is covalent along the field (Ruderman, Lai, Medin and Lai), a different mechanism. |
| Nobody has put gauge-including neural-network wavefunctions on molecules in a field | Was true; overtaken by arXiv:2609.18826 in September 2026. |
| Nobody has coupled modern methods to reaction-network exploration | Holds. There is not even one reaction barrier. |
| The catalogue's "atoms in magnetar-strength fields form polymer chains, established theory" | Holds for H, He and C. Iron chains are unbound near 1e12 G and bind only above about 1e14 G. All chains studied are homonuclear. |
