# Independent primary-source fact audit

## Scope, method, and limits

Audited in full:

- `README.md`
- `TERMINAL.md`
- `sources/00-survey-2026-11-27.md`
- `sources/04-claude-sf-and-untouched.md`
- `sources/47-claude-orions-arm.md`

The primary corpus was the 61 distinct `paperbin/sf-*.txt` extractions. The similarly named non-`sf-` Lange, Tellgren, Lai, Austad, Stopkowicz, and Lehtola files are duplicate renderings, not independent evidence. I read the papers listed in the ledger below end to end, searched all 61 `sf-` files for reaction, barrier, saddle, multiple-minimum, isomer, mixed-chain, and sequence terminology, and checked the relevant tables and surrounding discussion rather than relying on keyword hits alone.

All source citations below are to `paperbin/`; survey citations are to `00-survey-2026-11-27.md` unless stated otherwise. Line counts in the ledger are `wc -l` counts. A few extractions have a final unterminated line, so an interactive reader may display one more line than `wc -l`.

**Verdicts.** **Verified** means the full text supports the claim with the stated identity, direction, and scale. **Refine** means the core is supported but the wording, scope, uncertainty, or numerical context is materially incomplete. **Wrong** means the supplied primary text contradicts it. **Author inference** labels the survey's arithmetic, interpretation, or proposal rather than a result stated by a source. **Not established here** means that the supplied corpus cannot test the claim; it does **not** mean the claim is false. Corpus-absence statements below are not claims that no paper exists anywhere.

Two important source-availability limits are that **Farhaz et al. 2025 and Wibowo et al. 2022 are not present as full `.txt` papers** in the supplied corpus. Their abstract/memory-derived claims therefore remain unverified. Murdin et al. 2013, Berdyugina et al. 2007, the monopole literature, and the nuclear-pasta literature likewise are not supplied as relevant full papers.

## Executive verdict

The survey is strongest on its central bonding mechanism, most tabulated dissociation energies, the standard field conversions, Pemberton's tables, Lai's hydrogen data, and the basic astrophysical identifications. It is not reliable as written on several of its highest-level negative claims.

The most consequential corrections are:

1. **The dynamics characterization is wrong.** Existing work includes 20 ps and 70 ps trajectories, 200 ps comparisons, and 2,000-trajectory canonical ensembles at 1500 K. “A few trajectories, hundreds of femtoseconds” and the blanket “no finite-temperature simulation” are contradicted by Peters 2021, Monzel 2022, and Tellgren 2022 (`sf-peters-2021-aimd-screened-lorentz-forces-ii-propagators-rovib-2105.04225.txt:569-589`; `sf-monzel-2022-molecular-dynamics-linear-molecules-strong-fields-jcp-157-054106.txt:502-531,657-665,869-874`; `sf-tellgren-2022-molecular-vibrations-velocity-dependent-forces-2212.10246.txt:641-647`).
2. **The unqualified homonuclear-chain/never-asked-sequence claim is wrong.** Turbiner et al. explicitly optimize mixed H/He chains, including same-composition nuclear sequences with different energies and bond lengths. These are constitutional sequence isomers in ordinary chemical terminology, although the paper does not call them isomers and computes no path between them (`sf-turbiner-2009-charged-hydrogen-helium-chains-strong-field-0909.1910.txt:1215-1258,1290-1336`).
3. **“There is not even one reaction barrier” is too broad.** No supplied study locates an H+H₂ chemical transition state or follows an IRC, but Detmer computes radial maxima separating minima on H₂ potential curves, Lange computes rotational saddle barriers, and Furness reports method-induced radial barriers. These categories must not be collapsed (`sf-detmer-1997-h2-magnetic-pi-manifold-global-ground-state-physics-9711003.txt:172-177,185-220,644-703,737-764`; `sf-lange-2012-paramagnetic-bonding-mechanism-diatomics-science-337-327.txt:191-213`; `sf-furness-2015-cdft-meta-gga-1505.07989.txt:545-550`).
4. **The cyclooctatetraene item is mislabeled as a barrier.** Cheng–Teale optimize tub and planar conformers and compare their energies; no connecting transition state or activation barrier is reported (`sf-cheng-teale-2023-semiempirical-methods-strong-magnetic-fields-jctc.txt:764-791`).
5. **“No equilibrium chemistry” is only defensible for magnetic white-dwarf atmospheres.** Medin–Lai formulate phase equilibrium, partition functions, and saturated-vapor densities for He, C, and Fe, not just critical temperatures (`sf-medin-lai-2007-condensed-surfaces-magnetic-neutron-stars-0708.3863.txt:217-226,299-346,402-447`).
6. **The Gaussian cutoff is overgeneralized.** Lehtola's >1000 kcal/mol value is a worst-case absolute HF energy error for uncontracted aug-cc-pVTZ at 10B₀. At B₀ singlet errors are 0.5–2.3 kcal/mol, most triplet errors over 0–B₀ are 0.2–3.3 kcal/mol, and larger bases can remain useful above B₀ (`sf-lehtola-2019-fully-numerical-diatomics-magnetic-fields-helfem-1812.06274.txt:23-33,647-650,805-815`).
7. **The 2023 basis-error interpretation needs the 2026 correction.** Åström–Lehtola find that their real-orbital constraint mixed configurations and that some earlier CBS calculations had silently converged to saddle-point SCF solutions. Not every 2023 discrepancy is pure basis truncation (`sf-astrom-lehtola-2026-real-quantum-chemistry-complex-orbitals-2606.27160.txt:79-85,191-197`).
8. **The literal no-carbon-systems statement is internally inconsistent and too broad.** The corpus contains C₂/CN spectral calculations up to 0.4B₀ and constrained CH₄/C₂H₄ optimizations to 0.5B₀. The defensible gap is no *unbiased high-spin carbon-cluster structure search*, not no carbon-bearing calculation above 0.1B₀ (`sf-xie-2026-gauge-including-neural-network-qmc-molecules-magnetic-fields-2609.18826.txt:262-275`; `sf-kitsaras-2023-cc2-cc3-finite-magnetic-field-2311.15455.txt:748-753,844-866`).
9. **Route C misstates what the Fudan paper did.** Its main text explicitly says a perpendicular-field triplet H₂ case is in the supplement. Arbitrary orientation and a published arbitrary-angle surface remain open, but “perpendicular paramagnetic bonding” cannot simply be listed as not done (`sf-xie-2026-gauge-including-neural-network-qmc-molecules-magnetic-fields-2609.18826.txt:307-314`).
10. **1E 1207.4−5209 has no single model-independent field/temperature pair.** Potekhin's 1E 1207 section discusses a cyclotron interpretation near 7×10¹⁰ G, a separate oxygen-atmosphere model at 10¹² G, and an observational constraint below 3.3×10¹¹ G that favors the cyclotron reading. Turbiner's molecular model instead assumes about 4.4×10¹³ G. The table's approximately 10¹¹ G and 2×10⁶ K must therefore be labeled model-dependent. The 1.5×10¹³ G value in adjacent Potekhin text concerns RX J1856.5−3754, not 1E 1207 (`sf-potekhin-2014-atmospheres-radiating-surfaces-neutron-stars-1403.0074.txt:2364-2377,2384-2427`; `sf-turbiner-2005-helium-hydrogenic-atmosphere-1e1207-astro-ph-0506677.txt:17-23,72-75`).

## Full-read ledger

The following exact files were read in full, including continuations where the extraction exceeded one read window:

```text
sf-lange-2012-paramagnetic-bonding-mechanism-diatomics-science-337-327.txt — 418 lines
sf-pemberton-2022-exotic-structure-molecules-strong-fields-jcp-156-204113.txt — 730 lines
sf-irons-2021-optimizing-molecular-geometries-strong-magnetic-fields-jctc.txt — 1255 lines
sf-detmer-1997-h2-magnetic-pi-manifold-global-ground-state-physics-9711003.txt — 929 lines
sf-turbiner-2009-charged-hydrogen-helium-chains-strong-field-0909.1910.txt — 1504 lines
sf-nader-2019-h3-chain-h2minus-strong-magnetic-field-1903.06533.txt — 370 lines
sf-cheng-teale-2023-semiempirical-methods-strong-magnetic-fields-jctc.txt — 1019 lines
sf-xie-2026-gauge-including-neural-network-qmc-molecules-magnetic-fields-2609.18826.txt — 505 lines
sf-astrom-lehtola-2023-gaussian-basis-truncation-magnetic-fields-2307.02635.txt — 1278 lines
sf-astrom-lehtola-2026-real-quantum-chemistry-complex-orbitals-2606.27160.txt — 741 lines
sf-lehtola-2019-fully-numerical-diatomics-magnetic-fields-helfem-1812.06274.txt — 2043 lines
sf-austad-2020-helium-dimer-bonding-strong-magnetic-fields-2005.04638.txt — 1789 lines
sf-helgaker-2024-molecules-in-strong-magnetic-fields-talk-sut.txt — 915 lines
sf-turbiner-2005-helium-hydrogenic-atmosphere-1e1207-astro-ph-0506677.txt — 253 lines
sf-kitsaras-2023-cc2-cc3-finite-magnetic-field-2311.15455.txt — 1453 lines
sf-kitsaras-2025-eom-cc-perturbative-triples-strong-magnetic-fields-2505.06976.txt — 1449 lines
sf-kitsaras-2026-complex-abelian-point-groups-2602.12457.txt — 1061 lines
sf-culpitt-2021-aimd-screened-lorentz-forces-i-berry-curvature-2104.14861.txt — 984 lines
sf-culpitt-2023-tdneo-hf-strong-magnetic-field-jcp-158-114115.txt — 1306 lines
sf-culpitt-2023-ucc-quantum-computation-strong-magnetic-field-2309.12240.txt — 524 lines
sf-monzel-2022-molecular-dynamics-linear-molecules-strong-fields-jcp-157-054106.txt — 1021 lines
sf-peters-2021-aimd-screened-lorentz-forces-ii-propagators-rovib-2105.04225.txt — 947 lines
sf-peters-2023-propagators-molecular-dynamics-magnetic-field-2306.08332.txt — 764 lines
sf-tellgren-2022-molecular-vibrations-velocity-dependent-forces-2212.10246.txt — 947 lines
sf-lai-2001-matter-in-strong-magnetic-fields-rmp-astro-ph-0009333.txt — 2802 lines
sf-medin-lai-2006-dft-strong-fields-i-atoms-molecules-astro-ph-0607166.txt — 1107 lines
sf-medin-lai-2006-dft-strong-fields-ii-chains-condensed-astro-ph-0607277.txt — 1822 lines
sf-medin-lai-2007-condensed-surfaces-magnetic-neutron-stars-0708.3863.txt — 1581 lines
sf-date-havenith-2021-quantum-chemical-molecules-magnetic-field-2105.13535.txt — 1235 lines
sf-bagnulo-landstreet-2021-magnetism-volume-limited-white-dwarfs-2106.11109.txt — 3660 lines
sf-bagnulo-landstreet-2026-magnetism-oldest-white-dwarfs-2611.06548.txt — 1375 lines
sf-ferrario-2015-magnetic-white-dwarfs-review-1504.08072.txt — 2956 lines
```

Other supplied papers, including Potekhin 2014, Hollands 2023, Blaschke 2024, Furness 2015, Speake 2022, and the observational DQ/H₂ papers, were checked at the specific sections and tables cited below. They are not represented here as end-to-end reads.

## Mandatory question: did the survey miss a barrier?

### Direct answer

**No computed chemical-reaction or isomerization activation barrier was found. Barrier-containing electronic potentials were missed, however: yes if “barrier” includes maxima on computed electronic potentials, no if it means a located chemical-reaction transition state, reaction activation energy, or intrinsic reaction coordinate for a bond-making/bond-breaking reaction.** The survey alternates between these meanings, which makes its broad summary false and its narrow gauge-including H+H₂ gap unnecessarily difficult to assess.

| Source | What was actually computed | Audit classification |
|---|---|---|
| Detmer 1997 | H₂ Π-state potential curves, with maxima and multiple minima. At zero field singlet ¹Πg has an outer minimum at R=8.14a₀, E=−0.625803 Eh, Dₑ=8.038×10⁻⁴ Eh, and an intervening maximum at R=4.24a₀, E=−0.616547 Eh. At B=0.2B₀ the first-well metastability barrier magnitude Emax−Et1 is 0.011130 Eh. At B=100B₀ triplet ³Πu has a second minimum at R=4.51a₀, Dₑ=4.604×10⁻⁵ Eh, and a maximum at R=3.11a₀ with Et2=−6.424605 and Emax=−6.424531 Eh. | **Genuine radial barrier-containing potentials**, not a reaction TS search or IRC. Detmer uses optimized nonspherical Gaussians in the parallel configuration, not a general London-orbital arbitrary-orientation calculation. `:185-220,247-267,282-290,644-671,737-764` |
| Lange 2012 | Singlet H₂ rotational barrier 239 kJ/mol; triplet H₂ barrier 34 kJ/mol, with saddle points at R=241 pm. | **Rotational saddle points**, explicitly acknowledged by the survey; not chemical reaction TSs. `:191-213` |
| Monzel 2022 / Peters 2021 / 2026 quantum rovibrational work | Angular barriers and libration/rotation dynamics. | **Rotational barriers**, not reaction barriers. |
| Furness 2015 | KT3 gives an “unphysical barrier” at intermediate separation; B98 gives an even more pronounced barrier. | **Computed but spurious method-induced radial barrier**, not a physical chemical barrier. `:539-555` |
| Austad 2020 | A double minimum in the second excited perpendicular He₂ singlet and two minima on the lowest quintet surface. | **Multiple minima without a located connecting TS or reported isomerization barrier.** `:1034-1057,1582-1604` |
| Cheng–Teale 2023 | Independently optimized tub and planar COT conformers and their relative energies. | **No connecting barrier computed.** Calling the tub-to-planar change a “barrier” is wrong. `:764-791` |
| Culpitt 2023 UCC | H₂ dissociation and square/rectangular H₄ strong-correlation scans. | Method benchmark and geometry scan, **not an isomerization path or reaction TS**. `:190-227,282-350` |
| Irons 2021 | Minima and stationary-point geometry optimization; future applications include “minima, transition states, and intrinsic reaction coordinates.” | **Capability/future-work remark, not an actual TS calculation.** `:86-90,1219-1223` |
| Huynh 2026 | Conceptual-DFT/Fukui descriptors predict favorable geometries of attack. | **Reactivity descriptors only**, no TS or activation energy. `:29-32,1819-1823` |
| Lai 2001 / Medin–Lai 2006 | “Activation energy” for promoting an atom's electron from Landau orbital m to m+1. | **Atomic electronic excitation cost**, not a molecular reaction barrier. `sf-lai-2001-matter-in-strong-magnetic-fields-rmp-astro-ph-0009333.txt:905-918` |
| Medin–Lai 2007 | Electron work function and ion-emission barriers at a condensed surface. | **Surface-emission barriers**, unrelated to molecular reaction TSs. `:563-575,667-675` |

No supplied paper computes an H+H₂ exchange barrier, a chemical-reaction IRC, a reaction rate from a located molecular TS, or a chain-isomer exchange barrier. That narrower negative finding survives this audit. Detmer nevertheless prevents the accurate shorthand “no barriers at all,” and Route E's proposed H+H₂ calculation should be called the first **chemical-reaction transition-state/IRC calculation in the searched corpus**, not the first barrier of any kind.

## Mandatory question: did the survey miss heteronuclear chain isomers?

**Yes.** Turbiner, López Vieyra, and Guevara compute both four-centre and five-centre same-composition sequences. “Constitutional sequence isomer” is the auditor's chemical classification, not a phrase used by the paper.

For the two-electron four-centre systems, Table VII tabulates double ionization energy EI; total energy is ET=−EI. The optimized sequences and total energies are:

| Composition and sequence | B=10⁵ au | B=10⁶ au | B=10⁷ au |
|---|---:|---:|---:|
| H–He–He–H (pααp2e) | −275 Ry | −585.0 Ry | −979.1 Ry |
| He–H–H–He (αppα2e) | −223 Ry | −510.4 Ry | −885.2 Ry |

Both have the same two protons, two α particles, and two electrons but distinct optimized geometries; Table VIII separately lists their R₁ and R₂ values (`sf-turbiner-2009-charged-hydrogen-helium-chains-strong-field-0909.1910.txt:1041-1070,1096-1125,1215-1246`).

For the two-electron, two-α/three-proton five-centre systems, Table IX gives:

| Sequence | ET at B=10⁶ au | ET at B=10⁷ au |
|---|---:|---:|
| He–H–H–H–He | −414.5 Ry | −792.6 Ry |
| H–He–H–He–H | −485.3 Ry | −873.9 Ry |

The text explicitly says both symmetric configurations are bound and compares which is more bound (`:1248-1258,1290-1336`). These calculations are linear, parallel, clamped-nucleus, highly charged one-/two-electron systems. They do **not** establish stable neutral information-carrying polymers, demixing energies, exchange paths, finite-temperature persistence, or copying. They do establish that the existence and relative energetics of a mixed sequence *has* been asked quantitatively.

Therefore:

- Short-version lines 45–47, “every chain calculation is homonuclear” and “sequence … has never been asked,” are **wrong**.
- Line 614, “all chains studied are homonuclear,” is **wrong**.
- The narrower line 369 exception for “one- and two-electron ions” preserves the existence caveat, but its accompanying unqualified “No isomer has been looked for. No sequence.” must be restricted to **many-electron/neutral Landau-regime chain models beyond those ions**.
- No isomerization path or isomerization barrier connecting the Turbiner sequences was found.

## Claim-by-claim audit of `00-survey-2026-11-27.md`

### Provenance note and short version (lines 1–48)

- **Lines 3–20 — Refine.** The statement that “everything else” was abstract-only describes the survey author's session, not the present corpus. There are now 61 `sf-` text papers, including full texts for many items marked abstract-only. The current inventory does not by itself prove the original PDF/text counts were wrong when written.
- **Lines 28–39 — Refine; author synthesis.** The three-regime picture is useful, but 0.1/0.2B₀ and “a few B₀” are heuristic boundaries, not universal thresholds. Spin crossing depends on species, state, geometry, and orientation. The claim that nearly every magnetic WD is below 0.1B₀ is supported by the observed 10³–10⁹ G range, but “nearly every” should not be turned into a population fraction without a model. Temperature limitation is a separate, composition-dependent inference.
- **Observed C₂/CH — Verified; CN — Not established here.** CH and polarized C₂ are secure in G 99-37 and GJ 841B (`sf-vornanen-2010-gj841b-dq-polarized-ch-bands-1008.3903.txt:13-22`). The supplied observational texts do not substantiate “probably CN”; the Fudan CN calculation is not an observation.
- **Lines 40–44 — Partly wrong.** The Fudan paper supersedes the neural-wavefunction priority claim. No reaction network was found, but the absolute barrier wording fails as detailed above. Pemberton's unbiased AIRSS search is indeed limited to five atoms, but larger constrained/conformer calculations exist.
- **Lines 45–47 — Wrong as written.** Mixed chains and sequence isomers exist in Turbiner 2009. “Aligned and infinite nuclear mass” remains true of the supplied Landau-chain calculations; finite-nuclear-mass and copying questions remain open.

### Scale and astrophysical fields (lines 51–74)

- **B₀ and unit conversions — Verified.** B₀=2.3505×10⁵ T=2.3505×10⁹ G; 1 MG=100 T≈4.255×10⁻⁴B₀. The table conversions are numerically sound: 10³ T≈0.00425B₀; 10³–10⁹ G≈4.3×10⁻⁷–0.43B₀; 10¹⁴–10¹⁵ G≈4.3×10⁴–4.3×10⁵B₀; BQ=4.414×10¹³ G≈1.88×10⁴B₀. “Cyclotron energy equals one hartree” and magnetic length≈Bohr radius are the intended atomic-unit scaling statements.
- **WD range and upper cutoff — Verified with detection caveat.** Ferrario gives 10³–10⁹ G and says the upper cutoff appears real while the lower one is sensitivity-limited (`sf-ferrario-2015-magnetic-white-dwarfs-review-1504.08072.txt:23-27,1371-1373`). No observed WD reaches B₀ on this range.
- **20 pc sample — Verified and refined by full text.** Bagnulo–Landstreet cover about 152 WDs, obtain useful constraints for 149, and find 33 magnetic; the extrapolated Galactic fraction is 22±4%. Observed fields run roughly uniformly per decade from 40 kG to 300 MG (`sf-bagnulo-landstreet-2021-magnetism-volume-limited-white-dwarfs-2106.11109.txt:24-33,208-210,485-488,669-674,826-829`). The survey's 40 kG–300 MG, upper 0.13B₀ conversion is correct. The absence below 40 kG is not a proven hard physical cutoff: the authors discuss incomplete sensitivity, a 26% null probability in one illustrative calculation, and candidates outside 20 pc (`:884-918`).
- **GD 229 and HE 1043−0502 — Verified.** Ferrario's centred-dipole models use polar fields 520 and 820 MG respectively (`sf-ferrario-2015-magnetic-white-dwarfs-review-1504.08072.txt:677-681`). These are model-dependent polar fields, not universal mean surface fields.
- **Millisecond pulsars 10⁸–10⁹ G — Not established here.** The “from memory” label should remain until an observational primary source is supplied.
- **1E 1207 — Refine strongly.** A single approximately 10¹¹ G, 2 MK entry hides incompatible model interpretations. Potekhin's 1E 1207 section gives 7×10¹⁰ G for the cyclotron reading, an alternative oxygen-atmosphere model at 10¹² G, and a constraint B<3.3×10¹¹ G that favors the cyclotron interpretation (`sf-potekhin-2014-atmospheres-radiating-surfaces-neutron-stars-1403.0074.txt:2364-2377,2384-2427`). Turbiner's molecular atmosphere instead assumes approximately 4.4×10¹³ G and cites roughly 1.4–1.9 MK (`sf-turbiner-2005-helium-hydrogenic-atmosphere-1e1207-astro-ph-0506677.txt:17-23,72-75,191-196`). The 1.5×10¹³ G estimate in Potekhin's adjacent left-hand column belongs to RX J1856.5−3754 and must not be assigned to 1E 1207. Present model assumptions rather than one settled field/temperature pair.
- **Ordinary pulsars/magnetars and temperatures — Refine.** These are useful order-of-magnitude ranges, not class-wide measured surface-field and photosphere-temperature distributions established by the supplied papers.
- **Science's 10⁵ T wording — Verified with context.** It points to the upper WD edge; 2.25B₀ and 2.5B₀ are approximately 5.3×10⁵ and 5.9×10⁵ T, beyond the observed WD maximum.

### Atomic and molecular physics (lines 76–148)

- **Perturbative trends and stationary components — Verified qualitatively.** Hollands says wavelengths become chaotic for fields ≳100 MG (`sf-hollands-2023-dz-white-dwarf-30mg-magnetic-field-2301.04665.txt:23-35,63-69`). Stationary transitions are important over a spatially varying stellar field. “Above 100 MG” is a practical spectral-complexity scale, not a sharp failure point for every transition.
- **H₂ spin crossing — Verified only for the parallel configuration.** Detmer finds ¹Σg→³Σu at about 0.18 au, ³Σu unbound from 0.18 to 12.3 au, and strongly bound ³Πu above 12.3 au (`sf-detmer-1997-h2-magnetic-pi-manifold-global-ground-state-physics-9711003.txt:415-456,514-527`). The survey should state **parallel H₂** every time it uses 0.18B₀; arbitrary orientation can change the global ground state.
- **CO/CH/C–H crossing 0.15–0.25B₀ — Author arithmetic, not source calculations.** It is a reasonable Zeeman-versus-bond-energy estimate, not a set of computed crossing fields. Pemberton's CH₄ result supports the scale but does not validate each claimed molecular crossing.
- **Lange mechanism and all quoted headline energies/geometries — Verified.** The antibonding orbital correlates to 2p₀ parallel and 2p₋₁ perpendicular; the bond is kinetic-energy driven and neither charge displacement nor dispersion. HF gives the qualitative mechanism. Triplet H₂ at 2.25B₀: 38 kJ/mol, 92 pm, 34 kJ/mol rotation barrier. Singlet He₂ at 2.5B₀: 31 kJ/mol, 94 pm. Singlet H₂: 74→56 pm and 455→834 kJ/mol, with 239 kJ/mol rotation barrier (`sf-lange-2012-paramagnetic-bonding-mechanism-diatomics-science-337-327.txt:31-37,185-213,264-298`).
- **HF errors 1.5–4% in length and 25–49% in energy — Verified for Lange's comparisons**, not universal error bars for other species/bases/fields.
- **Priority — Verified.** Lange credits Žaucer/Ažman 1978 and Kubo 2007 with HF indications of perpendicular triplet H₂ binding (`:63-76`). Lange's contribution is the FCI characterization, He₂ extension, and orbital explanation. “Everyone had computed the wrong orientation” is rhetorical overstatement; prior parallel-only adiabatic work missed the perpendicular minimum, but not every prior calculation made the same assumption.
- **He singlet/triplet crossing — Refine.** Austad puts the correlated atomic ground-state reordering at about 0.8B₀ (`sf-austad-2020-helium-dimer-bonding-strong-magnetic-fields-2005.04638.txt:374-380,524-529`); Turbiner quotes approximately 0.75B₀ (`sf-turbiner-2009-charged-hydrogen-helium-chains-strong-field-0909.1910.txt:1029-1036`). “Near 0.7B₀” is a rough historical approximation, not the best current rounded value. Use “approximately 0.8B₀ (older estimates around 0.75B₀).” Carbon 3d₋₂ occupation at B₀ is supported by Pemberton.
- **Landau scalings — Verified as asymptotic estimates.** Lowest-Landau-level spin polarization, transverse size b⁻¹ᐟ², longitudinal scale roughly 1/ln b, and hydrogen binding growth roughly (ln b)² are in Lai. They are not equally accurate at every astrophysically relevant field; Potekhin warns that a bare (ln γ)² formula can err by more than a factor of two (`sf-potekhin-2014-atmospheres-radiating-surfaces-neutron-stars-1403.0074.txt:1296-1325`).
- **Adiabatic condition — Verified but scope/cross-reference need correction.** b≫2Z³ applies to heavy many-electron neutral atoms/molecules in Lai's approximation; one-electron ions use γ≫Z². It is Lai Eq. 3.14 in section III.C, also used for heavy molecules in IV.F, not a universal condition for every system (`sf-lai-2001-matter-in-strong-magnetic-fields-rmp-astro-ph-0009333.txt:538-558,1142-1148`; `sf-potekhin-2014-atmospheres-radiating-surfaces-neutron-stars-1403.0074.txt:1383-1389`). Carbon and Fe conversions, about 10¹² and 8×10¹³ G, are correct.
- **No valence saturation and HN chains — Verified with terminology caveat.** The Ruderman/Lai mechanism permits chains beyond ordinary valence limits. Nₛ∼b¹ᐟ⁵ is a crossover to chain-like energy-per-atom behavior, not a contradiction of indefinite chain growth.
- **Lai Table I — Verified exactly.** Q₁=76.4,161,310,541,871 eV at B₁₂=0.1,1,10,100,1000; H₂ Q₂=14(13),46(32),150(110),378(311),740(634) eV; chain Q∞=3.8(1.2),29(20),141(113),520(435),1630(1350) eV. Parentheses include proton zero-point energy. Lai states general accuracy within about 10% (`sf-lai-2001-matter-in-strong-magnetic-fields-rmp-astro-ph-0009333.txt:473-494`). The survey rounds 76.4 to 76 appropriately.
- **Medin–Lai system sizes and field range — Verified.** HN to N=10, HeN to 8, CN to 5, FeN to 3, from 10¹² to 2×10¹⁵ G (`sf-medin-lai-2006-dft-strong-fields-i-atoms-molecules-astro-ph-0607166.txt:10-14,473-474`). H, He, C chains are bound with the stated weak-C/low-field and Fe thresholds as summarized in paper II.
- **Hydrogen cohesive energies — Numbers verified; interpretation refine.** Medin–Lai give 59.6,219.7,712.7 eV at B₁₂=1,10,100 versus Lai HF 28.9,141,520 eV (`sf-medin-lai-2006-dft-strong-fields-ii-chains-condensed-astro-ph-0607277.txt:727-731`). This is not a clean “DFT versus HF error bar”: exchange-correlation is included in the chain but not needed for the H atom, and the older calculation uses a simplified uniform longitudinal density. The survey's “soft numbers” caution is fair; treating factor two as a calibrated uncertainty is not.
- **3D condensed matter — Verified with approximation caveat.** The body-centred-tetragonal interacting-chain model is bound and its cohesive energy grows rapidly (`:24-29,1116-1122`). It is an approximate frozen-chain/local-correction construction, not a fully self-consistent all-electron 3D band calculation.
- **Critical temperatures — Verified.** He: 8×10⁴,3×10⁵,2×10⁶,9×10⁶ K; C: 9×10⁴,3×10⁵,3×10⁶,2×10⁷ K at B₁₂=1,10,100,1000. Fe at B₁₂=5,10,100,500,1000: 6×10⁵,7×10⁵,3×10⁶,10⁷,2×10⁷ K. kTcrit∼0.08Qs is approximate, and Medin–Lai explicitly flag uncertainty near Tcrit (`sf-medin-lai-2007-condensed-surfaces-magnetic-neutron-stars-0708.3863.txt:419-447`).
- **Lieb–Solovej–Yngvason — Five regimes verified; “only part with theorems” unsupported.** Lai reviews the rigorous heavy-atom asymptotics and orders regimes by Z and b. The supplied plane-wave paper itself proves translational/band properties (`sf-lu-2025-crystals-in-finite-magnetic-fields-2505.06585.txt:18-25`), so “only part of this subject with theorems” is not sustainable even within this corpus. Say “a major rigorous asymptotic part of the atomic literature.”

### Observations and conditions (lines 150–200)

- **Grw+70°8247/Minkowski bands — Verified and refined.** Ferrario dates Minkowski's bands to 1938 and their identification to mid-1980s hydrogen calculations. Historical models give 100–320 MG; Ferrario's table gives Bp=320±20 MG, while Bagnulo–Landstreet 2021 discusses a mean field around 200 MG (`sf-ferrario-2015-magnetic-white-dwarfs-review-1504.08072.txt:136-156,2634`; `sf-bagnulo-landstreet-2021-magnetism-volume-limited-white-dwarfs-2106.11109.txt:666-669`). Specify the field convention/model instead of treating “a few hundred MG” as one timeless value.
- **GD 229 helium identification — Verified.** Jordan et al. report stationary features over 300–700 MG; Ferrario gives the 520 MG dipole model and notes the remaining He I bound-free opacity mismatch (`sf-jordan-2001-stationary-components-hei-magnetic-db-astro-ph-0106560.txt:215-223`; `sf-ferrario-2015-magnetic-white-dwarfs-review-1504.08072.txt:677-681`).
- **Hardy 2023 — Verified.** Eight successful offset-dipole fits, several objects requiring other geometry/composition, and hot featureless probable high-field objects are explicit (`sf-hardy-2023-magnetic-white-dwarfs-ii-helium-rich-2301.06605.txt:38-43`).
- **G 99-37/GJ 841B — Verified, with uncertainty restored.** GJ 841B has CH A–X and B–X, first unambiguous polarized C₂ Swan bands, longitudinal field 1.3±0.5 MG, and absorbing-region temperature 6100±200 K. The same paper's new G 99-37 fit gives 7.3±0.3 MG, consistent with the survey's approximately 7.5 MG from Berdyugina 2007 (`sf-vornanen-2010-gj841b-dq-polarized-ch-bands-1008.3903.txt:13-22,153-157`). These fields are 0.0031B₀ and 0.00055B₀, so “0.003B₀ and below” is fine.
- **“Only secure molecular identifications” — Refine.** It is defensible for secure identifications on *magnetic* WDs in the supplied observational corpus; H₂ on the three nonmagnetic stars is treated separately. CN remains unsubstantiated here.
- **DQpec numbers — Verified; conclusion too categorical.** Kowalski gives 100–300 Å blueshifts and ΔTe≈1.6ρ eV with ρ in g/cm³ (`sf-kowalski-2010-peculiar-molecular-bands-cool-dq-1008.4542.txt:21-37`). Blouin–Dufour use empirical α=0.2 and find most DQ→DQpec transitions above about 0.15 g/cm³ (`sf-blouin-dufour-2019-carbon-polluted-white-dwarfs-low-teff-1910.06168.txt:32-37,89-93`). But they also identify problematic objects and possible magnetic contributions (`:239-262`). Replace “so pressure is the cause” with “pressure explains most objects in the Blouin–Dufour fits; some outliers remain and magnetic effects may contribute.” The Fudan parallel-field C₂ result alone does not exclude every orientation/environment.
- **Hot DQ — Verified for Dufour 2008, refine magnetism wording.** Carbon-dominated atmospheres and 18,000–24,000 K are explicit. Dufour 2008 directly detects a weak field in one and suspects two others; “many magnetic at MG level” needs the later population source rather than this paper alone (`sf-dufour-2008-hot-dq-white-dwarfs-0805.0331.txt:10-20`). “Too hot for molecules” is a reasonable equilibrium inference, not a measured universal absence.
- **SDSS J1143+6615 — Verified.** Na/Mg/Ca assignments at 30 MG, many unclassified features, and broad 4570/4660 Å features with Fe as candidate are explicit (`sf-hollands-2023-dz-white-dwarf-30mg-magnetic-field-2301.04665.txt:30-35,564-576`). Some Ca assignments are themselves uncertain; do not imply every line identification is equally secure. “Fe at 30 MG is beyond what has been computed” is not established corpus-wide, although Hollands does not supply such Fe data.
- **DC magnetic fraction — Verified only for the selected detectable population.** Bagnulo–Landstreet 2026 compile 205 DC-selected objects, 24 firm and four marginal detections, and infer 10–14% depending on classification. Continuum polarimetry is typically sensitive only around 5–10 MG or roughly 10 MG mean surface field (`sf-bagnulo-landstreet-2026-magnetism-oldest-white-dwarfs-2611.06548.txt:21-33,47-52,114-120`). This is not a tenth of all cool DC stars at all field strengths.
- **H₂ detections — Verified.** Three stars below 14,000 K, with Lyman/Werner features; derived temperatures are 11,800–13,700 K (`sf-xu-2013-molecular-hydrogen-white-dwarf-atmospheres-1302.6619.txt:12-16,87-95,149-154`). The paper supports the detections; the “non-magnetic” classification is contextual rather than demonstrated by that calculation.
- **WD density/composition — Mostly verified/refined.** Kowalski gives fluid-like densities up to a few g/cm³ below 8000 K; Blouin–Dufour quote approximately 0.7 g/cm³ for the coolest fits. The memory value C/He=10⁻⁷–10⁻³ is supported by Dufour's log(C/He)≈−7 to −3 range (`sf-dufour-2008-hot-dq-white-dwarfs-0805.0331.txt:93-99`). These ranges vary strongly with temperature and object.
- **Neutron-star scale height and settling — Refine.** Potekhin's formula kBT/(mig)≈(0.83/A)(T6/g14) cm gives about 0.083 cm for hydrogen at 10⁵ K and g14=1, so the survey value is sound under those assumptions (`sf-potekhin-2014-atmospheres-radiating-surfaces-neutron-stars-1403.0074.txt:445-452`). “Heavy elements settle in about a second” is model/parameter-specific, not a universal envelope constant; Potekhin gives a scaling formula and says settling is fast compared with ages (`:427-451`).
- **Condensed hydrogen density — Verified for hydrogen.** Lai's general formula is ρs,0≈561AZ⁻³ᐟ⁵B₁₂⁶ᐟ⁵ g cm⁻³; setting A=Z=1 gives the survey's expression (`sf-lai-2001-matter-in-strong-magnetic-fields-rmp-astro-ph-0009333.txt:1340-1345,1942-1947`).
- **Potekhin molecular assessment — Quotes verified; universal infinite-mass wording refine.** “Almost 40 years,” insufficient knowledge, very low abundances, and the small-molecular-fraction EOS limitation are supported (`sf-potekhin-2014-atmospheres-radiating-surfaces-neutron-stars-1403.0074.txt:1362-1368,1391-1418,1712-1734`). “Every calculation assumed infinitely massive nuclei” should read “all the heavy-molecule neutron-star calculations reviewed in that passage”; non-BO HD/HD⁺ calculations elsewhere in the survey are an obvious counterexample to a universal reading.

### Bond/thermal arithmetic (lines 202–227)

- **kT values — Verified.** RT=41.6 kJ/mol at 5000 K and 83.1 kJ/mol at 10,000 K; kBT=86.2 eV at 10⁶ K.
- **Pemberton He₅ and CH₄ table — Verified exactly.** He₅ values are 1.23,8.84,73.35,136.03 kJ/mol at 0.4,0.6,0.8,1.0B₀; CH₄ values are 546.71 at zero field, 0.34 at 0.2B₀ (Ms=−2), and 5.23,31.95,49.29 kJ/mol at 0.4,0.6,1.0B₀ (Ms=−4) (`sf-pemberton-2022-exotic-structure-molecules-strong-fields-jcp-156-204113.txt:372-389,511-528`). These are **lowest-energy dissociation paths**, not necessarily a single isolated bond's De.
- **Austad He₂ table — Verified.** BSSE-corrected singlet De=1.264 mEh≈3.319 kJ/mol at R=3.01a₀, θ=90°. Global quintet minimum De=19.56 mEh≈51.35 kJ/mol (rounded 52) at R=3.61a₀, θ=90°; a second quintet minimum has De=11.7 mEh at R=3.5a₀, θ=24°. Deepest/shallower triplet values are 0.1376 Eh at R=1.80a₀, θ=0° and 0.07676 Eh at R=1.99a₀ (`sf-austad-2020-helium-dimer-bonding-strong-magnetic-fields-2005.04638.txt:1582-1604,1624-1628`).
- **Thermal-survival inference — Author inference; not a universal abundance rule.** Comparing De to kT is a useful first screen, but equilibrium populations also depend on partition functions, densities, fugacities, and all competing fragments. “A few percent of kT” applies to the low-field He₅/CH₄ examples, not every paramagnetic species at every WD temperature. At B₁₂=1 and 10⁶ K, 32 eV H₂ versus 86 eV kT is much less unfavorable than 1.2 kJ/mol versus 42 kJ/mol, so “ratio is similar” is not general.
- **Blaschke pressure effect — Verified.** At 3000 T field-free pressure shifts can approximate the magnetic case; at 30,000 T the pressure effect decreases drastically, and the authors call for dynamic environments and temperature (`sf-blaschke-2024-ff-cd-cc-mg-he-pressure-broadening-magnetic-2409.20267.txt:1597-1615`). This does not itself demonstrate an observable paramagnetically bonded fluid species.
- **Condensation threshold — Verified only as approximate phase-equilibrium rule**, not the condition for every molecule/chain to matter spectroscopically.

### Methods, codes, and capabilities (lines 231–305)

- **London-orbital definition and gauge-origin role — Verified.** Finite-basis gauge-origin independence follows from attaching the appropriate field/gauge-origin-dependent phase to each atom-centred Gaussian. The listed complex-integral, reduced-permutation, complex-wavefunction, and Abelian-symmetry costs are supported by Tellgren, Stopkowicz, Kitsaras, and related texts.
- **Code table scientific capabilities — Mostly consistent with supplied abstracts/full texts.** HelFEM is fully numerical HF for parallel-axis atoms/diatomics; Speake demonstrates 103 waters/>12,000 equivalent basis functions (`sf-speake-2022-embedded-fragment-method-strong-magnetic-fields-jctc.txt:17-30`); the Fudan plane-wave method supports arbitrary rational flux and nonlocal pseudopotentials with magnetizability/current/band demonstrations (`sf-lu-2025-crystals-in-finite-magnetic-fields-2505.06585.txt:18-25,55-61`). The MP2/Cholesky, MgHe₁₂/MgHe₅₆, ChronusQ, and dynamics capabilities are also represented in the corpus.
- **Current access/licence/website/language details — Not established here.** Private/public status, the dead London URL, Quest's current NumPy/Numba implementation, CFOUR's shipped modules, commercial terms, and “only public two-component implementation” are time-sensitive software-project claims, not facts established by the scientific articles. They require dated repository/licence captures.
- **“Largest reported” rows — Refine.** These mix all-electron conventional calculations, fragment-equivalent size, basis-function count, and different methods. They are valid examples but not directly comparable size records.
- **HF/CDFT/CC development history — Broadly verified.** Tellgren 2008 is foundational for nonperturbative London-orbital HF; Stopkowicz 2015 is the finite-field CC paper; Kitsaras 2025 implements EE/SF/IP/EA perturbative triples (`sf-kitsaras-2025-eom-cc-perturbative-triples-strong-magnetic-fields-2505.06976.txt:22-28`). “Single-reference CC degrades at crossings” is correct but should retain method/state dependence: CC3 can be excellent for single-excitation states, while CC2 and approximate triples can fail qualitatively for double-excitation/avoided-crossing cases (`:840-853,918-930`).
- **“Functional never validated beyond small molecules” — Not established here.** Large water-cluster applications are not the same as systematic validation, but the universal negative needs a defined validation set and search scope.
- **FCI/CASSCF “LONDON only; two to four atoms” — Refine to the surveyed production implementations/corpus.** It is not a general theorem that no other code can consume complex two-electron integrals for correlated calculations.
- **QMC — Needs qualification.** The supplied Medin–Lai review explicitly notes prior QMC calculations of H₂ in strong fields (`sf-medin-lai-2006-dft-strong-fields-i-atoms-molecules-astro-ph-0607166.txt:99-104`). The survey may mean no conventional *intermediate-field arbitrary-orientation molecular* QMC in its search, but “I found no conventional QMC for molecules in the intermediate regime” is not established without the Ortiz paper and a precise field range.
- **Neural-wavefunction equation, translation, size-consistency, bond lengths, and spectra — Verified.** 16 bohr CH₄ drift 9.81→0.29 mHa; H₂–H₈ residual about 0.22 versus 22.24 mHa/atom; Req=1.403/1.335/1.236 bohr versus CCSD 1.404/1.332/1.230 at 0/0.5/1 au; CN/C₂ calculations are parallel-field (`sf-xie-2026-gauge-including-neural-network-qmc-molecules-magnetic-fields-2609.18826.txt:74-79,93-99,117-127,262-275,304-314`). Training to 200,000 iterations is stated; no main-text timing/code link was found. “Earlier neural work only electron gases/quant Hall” is a priority negative not proved by this corpus.
- **Culpitt NEO-TDHF — Verified and richer than the survey states.** HCN and FHF⁻ are studied. HCN has a crossing between 0.3 and 0.4B₀ associated with C–N triple-bond reduction to a single bond (`sf-culpitt-2023-tdneo-hf-strong-magnetic-field-jcp-158-114115.txt:25-36,817-833`).
- **Culpitt UCC/VQE — Verified; not quantum hardware.** L-STO-3G H₂/H₄ classical calculations are reported; real devices are future work. CCSD imaginary components reach 4×10⁻⁴ Eh and UCCSD recovers up to 98.8% correlation (`sf-culpitt-2023-ucc-quantum-computation-strong-magnetic-field-2309.12240.txt:190-227,279-282,313-350,347-363`).
- **Dynamics method summary — Method correct; sampling wrong.** Berry screening, ACM three-force cost, 0.1/1B₀ He/H₂ HF/cc-pVDZ, and small MP2 time steps are supported. “Three trajectories” are integration-error indicators, not total scientific sampling. Actual runs are 20 ps; Monzel uses 200 H₂ spectra at 70 ps, illustrative 20 ps runs, and 2,000-spectrum 1500 K canonical ensembles of 1 ps each, plus 2,000 LiH spectra. Tellgren uses 200 ps (`sf-peters-2021-aimd-screened-lorentz-forces-ii-propagators-rovib-2105.04225.txt:569-589`; `sf-monzel-2022-molecular-dynamics-linear-molecules-strong-fields-jcp-157-054106.txt:502-531,657-665,817-819,852-874`; `sf-tellgren-2022-molecular-vibrations-velocity-dependent-forces-2212.10246.txt:641-647`).
- **Wibowo 2022 H₃/H₃⁺ — Not established here.** The alleged equilateral quartet H₃ and triplet H₃⁺ result cannot be confirmed from the absent full paper. Helgaker's slides are not a substitute for checking the primary calculation. Do not mark it either verified or refuted.
- **Geometry/conformer and vibration summaries — Verified with context.** Irons discusses TS/IRC as future work, not completed examples. Cheng–Teale cover COT and infinitene, but COT supplies conformer energies rather than an isomerization barrier. López-Rodríguez reports fundamental DBOC shifts around 1 cm⁻¹ and higher-level shifts up to 15 cm⁻¹, compared with stated WD line accuracies of 0.1–2.0 cm⁻¹; these are level/species-dependent ranges, not uniform shifts (`sf-lopez-rodriguez-2026-dboc-strong-magnetic-fields-diatomics-2609.15327.txt:20-27,968-980,1068-1080`).

### What has been computed (lines 308–345)

- **System inventory — Broadly verified but incomplete.** The listed atoms, diatomics, small polyatomics, aromatics, water clusters, and Landau chains are represented. Add **C₂H₄**: Kitsaras performs constrained CC2/CCSD geometry optimizations of methane and ethylene up to 0.5B₀ in 0.05B₀ steps, and ethylene dissociates above roughly 0.30B₀ in the studied perpendicular orientation (`sf-kitsaras-2023-cc2-cc3-finite-magnetic-field-2311.15455.txt:748-753,844-866`). Mixed H/He chains must be added to the chain inventory. “All linear and aligned” is valid for the supplied many-electron Medin–Lai chains and Turbiner's ground-state chain models.
- **Potential surfaces — Verified with state/orientation precision.** Lange gives H₂ singlet/triplet E(R,θ) and Austad He₂ singlet/triplet/quintet surfaces at B₀. Potekhin's 37° statement is specifically the H₂ ground state at γ=10, citing Kubo (`sf-potekhin-2014-atmospheres-radiating-surfaces-neutron-stars-1403.0074.txt:1381-1389`).
- **Pemberton AIRSS — Verified exactly.** The 92 starts comprise 32 3D, 48 2D, and 12 1D structures, not 92 identical random samples. Fields run 0–1B₀ in 0.2B₀ increments; HF screening precedes cTPSS. The planar rearrangement, changing spin, and methane carbon leaving the plane at B₀ are reported (`sf-pemberton-2022-exotic-structure-molecules-strong-fields-jcp-156-204113.txt:174-206,335-359`). “Ground state moves to the most negative Ms” is a trend across the studied systems, not a requirement that every successive field step changes spin monotonically. The convex-hull statement applies to separately optimized structures at each field/spin; fixed-geometry energy curves need not have the same property.
- **Reactivity — Verified with a scope caveat.** Francotte/Wibowo-Teale/Huynh compute descriptors rather than reactive trajectories. Huynh's “largely preserved” ambident character coexists with field-dependent changes in local Fukui minima and predicted attack geometry; do not paraphrase it as no reactivity change (`sf-huynh-2026-reactivity-ambident-nucleophiles-magnetic-fields-2607.22177.txt:29-32,1819-1841`).
- **Barriers — Wrong taxonomy.** Rotation barriers are real. COT supplies a change in which conformer is lower, not a computed barrier. Detmer's radial maxima and Furness's unphysical barriers are omitted; neither supplies the desired chemical-reaction TS.
- **Chains/rings — Refine.** No many-electron intermediate-field extended paramagnetically bonded chain/sheet was found. The Landau statement must include mixed one-/two-electron H/He chains and their sequence isomers.
- **Dynamics — Wrong.** Replace with small-system BOMD spanning 1–200 ps and large trajectory ensembles, while emphasizing no reactive or condensed-phase field-aware MD was found.
- **Spectra — Verified but incomplete.** CH/CH⁺ work covers 0°,30°,60°,90°, not only 60°. The 2023 paper presents detailed 60°/90° comparisons and points to the other orientations; 2025 explicitly applies all four over 0–0.5B₀ (`sf-kitsaras-2023-cc2-cc3-finite-magnetic-field-2311.15455.txt:456-560,736-740`; `sf-kitsaras-2025-eom-cc-perturbative-triples-strong-magnetic-fields-2505.06976.txt:827-831`). Kitsaras 2026 supports the complex-Abelian point-group methodology, not a universal cost factor independent of basis and molecule. The observational models at 1–10 MG are perturbative Paschen–Back treatments as stated.

### “What nobody has done” (lines 349–402)

1. **No chemical-reaction TS — Supported only in narrow form.** No supplied paper locates such a TS or IRC. Irons's future-work remark is verified. Detmer and rotational saddle points must be acknowledged. “No rate theory has been worked out” was not found in this corpus, but a universal priority claim would require a broader mathematical-dynamics search.
2. **No reaction network/kinetics/catalysis — Refine.** No field-aware molecular reaction network or catalytic cycle was found. Do not erase non-network kinetics such as surface emission or astrophysical pycnonuclear rates. “Nothing combinatorial beyond five atoms” is literally false because COT conformer searches and much larger clusters exist; say “no combinatorial *reaction* network, and no unbiased AIRSS composition search beyond five atoms in the supplied corpus.”
3. **No equilibrium chemistry — Wrong as a general statement; supported for magnetic WD atmospheres only.** Medin–Lai compute He/C/Fe phase equilibria and vapor abundances with partition functions. Potekhin also reviews helium as well as hydrogen plasma modeling. The desired new work is field-dependent molecular equilibrium in WD atmosphere models, not equilibrium chemistry from scratch.
4. **No carbon clusters — Wrong literally; narrower gap supported.** C₂ and CN transitions, CHn structures, and C₂H₄ optimizations exist above 0.1B₀. No unbiased high-spin C₂/C₃/C₂H/larger-carbon cluster search was found. “Exotic perpendicular carbon clusters” remains unlocated, but should not be phrased as no carbon-bearing calculations.
5. **No extended paramagnetically bonded matter — Not found in the supplied corpus.** This is distinct from Landau-regime chains/condensed matter and from large water clusters whose binding is not the proposed perpendicular paramagnetic mechanism.
6. **No condensed-phase or finite-temperature simulation — Half wrong.** No field-aware condensed-phase reactive fluid simulation was found. Finite-temperature canonical MD at 1500 K exists. The static hcp MgHe cluster description is accurate for Blaschke, but does not negate Monzel.
7. **No heteronuclear/defective/nonaligned Landau chains — Refine.** The “beyond one-/two-electron ions” exception is essential. Within that exception Turbiner already computes heteronuclear sequences and sequence isomers. Beyond it, no many-electron mixed/defective/nonaligned chain was found. No isomerization mechanism or exchange barrier was found in either category.
8. **No uniform method/basis cutoff — Refine heavily.** Standard contracted Gaussian sets can degrade badly, but there is no universal trustworthy-only-to-0.2B₀ rule. Lehtola supports useful uncontracted bases around and above B₀ with state-dependent errors. The 10B₀ >1000 kcal/mol figure is an absolute HF total-energy worst case, not a dissociation-energy error at B₀. The adiabatic condition needs the species-dependent qualification above. “Only atoms and parallel diatomics between 1 and a few hundred B₀” is also too broad without defining method/system class, because fully numerical diatomic work and high-field chain ions cover additional cases.
9. **No orientation-averaged first-principles band profile — Not found in the supplied corpus.** This is a well-scoped gap. Spatial dipole averaging and finite-temperature/orientation averaging should be distinguished.

**Obstacles:**

- **Basis sets — Core problem verified; wording refine.** Standard sets were overwhelmingly designed at zero field, and Åström–Lehtola aim to guide future field-specific optimization. AHGBSP sets are large hydrogenic benchmarks, not yet a generally adopted field-optimized molecular family; Åström–Lehtola 2026 explicitly calls systematic finite-field optimization upcoming (`sf-astrom-lehtola-2023-gaussian-basis-truncation-magnetic-fields-2307.02635.txt:23-30,271-286`; `sf-astrom-lehtola-2026-real-quantum-chemistry-complex-orbitals-2606.27160.txt:290-318`). The 2023 real-orbital and saddle-convergence caveats must accompany numerical comparisons.
- **Anisotropic Gaussians absent from production codes — Not established corpus-wide.** Detmer uses optimized nonspherical Gaussians; the intended point about general-purpose London production codes needs a code-by-code qualification.
- **Gauge/orientation/spin problems — Verified qualitatively; some statements are author inference.** Exponential minima scaling is quoted from Lennard-Jones cluster studies, while “worse in a field” is Pemberton's argument, not a measured universal scaling. Repeated multiplicity changes and single-reference difficulty are documented. No spin-relaxation calculation was found here.
- **Nuclear motion — Theory verified; motional-field values are author arithmetic.** At 5000 K a hydrogen thermal speed of order 10⁴ m/s times 0.1B₀≈2.35×10⁴ T gives a few 10⁸ V/m, approximately 5×10⁻⁴ atomic units, so the estimate is reasonable. The neutron-star “order 10 au” depends on the chosen speed, field, and screening and is not a sourced universal value. Centre-of-mass nonseparability for ions is correct.
- **Field gradients — Author physical assessment.** Molecular-scale gradients are negligible for standard stellar dipoles, but the claim needs the assumed stellar radius/field geometry. Spectral integration over the stellar field distribution is a separate issue.
- **Cost/access/GPU — Partly verified, partly not testable.** Complex arithmetic and lost symmetry raise cost. “No GPU London-integral implementation at all” and closed-code access are not established by article absence; retain only as a dated search result with repositories cited.

### Proposed Routes A–G (lines 406–549)

These are recommendations and resource estimates, not literature results. The week/three-month outputs, laptop-cost claims, and expected performance gains are **author projections**, not facts validated by the papers.

- **Route A — Scientifically coherent proposal; projections unverified.** Published FCI/Austad/Pemberton data are suitable regression targets, but reproducing them “with open code” is not guaranteed by the existence of separate integral and correlated-method packages. State tracking and basis/state-dependent error are correctly identified. The abundance solver would fill the *WD* equilibrium gap, not the first equilibrium chemistry anywhere.
- **Route B — “First GPU” not established.** Recurrence references and complex Boys-function/screening challenges are appropriate. Microhartree reproduction and thousands of steps/hour are proposed acceptance targets, not sourced benchmarks. Gauge/magnetic-translation covariance can be tested/formalized, but a theorem about a discretized kernel does not by itself prove the full electronic-structure calculation correct.
- **Route C — Correct the Fudan and QMC baselines.** A perpendicular triplet case is reported in the Fudan supplement, so the genuinely new targets are arbitrary orientation, open code, full perpendicular surfaces, excited intensities, and validated high-field envelopes. “First explicitly correlated numbers for neutron-star molecules” is not safe for H₂: Medin–Lai explicitly record prior molecular H₂ QMC (`sf-medin-lai-2006-dft-strong-fields-i-atoms-molecules-astro-ph-0607166.txt:99-104`). A systematic correlated H₂–H₁₀ series could still be new. HF/DFT cohesive-energy disagreement by factor two is not a general error estimate.
- **Route D — Proposal, with correct conceptual warning.** Scalar orientation-dependent potentials plus Berry curvature are a reasonable model statement within BO screened-Lorentz dynamics. Spin-surface switching is an additional state-tracking problem. The 10⁴-atom, density, field, and throughput figures are design targets, not demonstrated costs.
- **Route E — Rename the priority claim.** The H₃/FCI and H+H₂ plan addresses a real gap, but “first reaction barrier in a field” must exclude Detmer's PEC maxima and rotational barriers. Use “first located H+H₂ chemical-reaction TS/activation barrier and IRC in the searched corpus.” The claim that all TST assumptions fail is too categorical: standard TST can be generalized to Hamiltonian systems with magnetic terms, but the appropriate dividing surface, flux normalization, modes, and spin/orientation treatment need development.
- **Route F — Strong remaining questions, wrong starting premise if sequence existence is claimed new.** Mixing energies, neighbour-exchange barriers, registry-dependent chain-chain interactions, finite nuclear mass, thermal scrambling, and copying remain uncomputed. Turbiner is indeed the supplied heteronuclear precedent and already provides same-composition sequence energies/geometries. Gravity/settling is a relevant environmental constraint, but one second is model-dependent.
- **Route G — Murdin numbers not independently checked.** The absent primary paper prevents verification of 32.8 T, effective 10⁵ T, or the proposed He/H₂ analogues. Effective-mass rescaling is plausible author reasoning. “Only route that ends in a measurement” is rhetorical: computational routes can be compared with existing WD spectra, as the survey itself proposes.

### People, reviews, theses, and reader-claim verdicts (lines 551–614)

- **Author lists and many affiliations — Partially verified by title pages.** The papers support the named research networks and authorship. Current employment, “now with,” publication thinning, who collaborates, and group-membership histories are time-sensitive biographical claims not established by the article corpus.
- **Review/thesis bibliography — Mostly bibliographic, not fully audited.** Lai, Potekhin, Ferrario, and Stopkowicz reviews are real. The claim that no intermediate-regime molecular-chemistry review exists is a search outcome, not a proved universal absence. Thesis titles/availability and “others surely exist” require repository records, not these papers.
- **Lange third bonding mechanism — Verified, with HF precedents retained.**
- **London identifiers — Verified.** arXiv:1505.08045 is Stopkowicz CC, 2005.04638 is Austad He₂, and 2105.04225 is Peters dynamics. Current website status remains externally unchecked here.
- **Unbound-on-Earth species — Verified for H₂ triplet, He₂/He clusters and high-spin CHn; H₃/H₃⁺ remains unverified from the absent Wibowo paper.** “Triplet H₃” in the original note should indeed be triplet H₂ if Lange is the intended source.
- **“Bind strongly at 10²–10⁵ T” — Correctly challenged for exotic perpendicular binding.** The quoted 1–5 kJ/mol scale near 0.4B₀ is supported. “Below 10⁴ T it is nothing” should be read as negligible *field-induced exotic bonding*, not zero ordinary chemical binding.
- **Exotic perpendicular carbon clusters — Not found, with the narrowed carbon-cluster wording above.**
- **Magnetar mechanism distinction — Verified.** Magnetar fields motivate Landau-regime, predominantly field-aligned bonding rather than the 1–few-B₀ perpendicular paramagnetic examples. Real magnetar envelopes can span field strengths and compositions; do not make the regime boundary sharper than the physics.
- **Neural priority — Verified as superseded by arXiv:2609.18826**, without proving the historical “was true until” across all prior literature.
- **Reaction-network row — Core network gap supported; “not even one reaction barrier” must be replaced.**
- **Catalogue chain row — H/He/C and Fe qualification broadly verified; “all chains homonuclear” wrong.** Turbiner supplies mixed charged H/He chains. Also, chain binding does not by itself establish stable, information-bearing chemistry under magnetar crust temperatures and densities.

## Audit of `04-claude-sf-and-untouched.md`

This note mixes fiction, scientific motivation, and a research proposal. It should not be treated as a primary-source literature review.

- **Cheela size, million-times-faster life, 10¹² G, 67-billion-g — Literary premises, not verified physics results.** The quoted HN comment is speculation about entropy and rates, not evidence for life or chemistry.
- **Forward/Drake history and “calculation was out of reach” — Not established here.** No supplied primary historical source substantiates the motivation or priority narrative.
- **Nuclear-pasta GPU MD with millions of nucleons — Not established here.** The relevant Horowitz/Caplan papers are absent. It may be true, but it cannot be marked verified in this audit.
- **“Atoms in magnetar-strength fields form polymer chains, established theory” — Verified in qualified form.** Ruderman/Lai/Medin–Lai support field-aligned chains, especially H, He, and C under their adiabatic approximations. Binding thresholds, zero-point motion, finite temperature, composition, and Fe's weaker low-field behavior matter. It is not a blanket theorem that every atom in every magnetar crust forms a stable polymer.
- **Metastable isomers as a precondition for heredity — Author hypothesis, not established necessity.** It is a reasonable search criterion, but heredity could in principle use other degrees of freedom; metastability alone does not imply heredity, copying, evolvability, or life.
- **Reaction-network success/negative criterion — Proposal.** “More than a handful” is not a quantitative scientific threshold. The note should specify lifetimes against actual destruction/scrambling times, network connectivity, and robustness to temperature/field/composition.
- **“First quantitative statement about non-electromagnetic life” — Unsupported priority and overly broad outcome.** A chain simulation would quantify candidate structures/rates, not demonstrate life.

The most important cross-document correction is that mixed-chain **sequence isomers already have computed equilibrium energies/geometries** in the two-electron Turbiner systems. What remains missing is the many-electron/neutral extension and the dynamical/isomerization/copying analysis, not the first recognition that sequence could vary.

## Audit of `47-claude-orions-arm.md`

No supplied `sf-` paper is a primary source for magmatter, monopolium, or MoEDAL. This entire item therefore has a different evidence status from the strong-field chemistry survey.

- **Orion's Arm quotation and revision history — Provenance only.** The quoted website is worldbuilding/technical speculation, not peer-reviewed primary physics. The member-only revision argument is unavailable, so the 2014 changes and their derivation cannot be checked.
- **7×10¹⁸ force ratio — Arithmetic internally consistent, physics not independently validated.** Using 300 GeV/13.7 eV≈2.19×10¹⁰ and a length ratio of 3×10⁸ gives about 6.6×10¹⁸, rounded to 7×10¹⁸. This verifies only the scaling arithmetic from the quoted assumptions, not the existence of a bound magatom or the chosen energy/length scales.
- **3×10⁻¹⁹ m, 300-million-fold size, 1.5 TeV magtron, charge 137/2, 300 TeV naive binding, Higgs term, density 10³³ kg/m³ — Not established here.** These are model inputs or speculative derived values, not quantities corroborated by the supplied corpus.
- **g²≈34 and nonperturbative two-body problem — Plausible proposal but not a calculated result.** The note does not specify normalization/conventions sufficiently to audit the coupling number independently. Strong coupling does motivate nonperturbative methods; it does not by itself prove or disprove a discrete spectrum.
- **“Magatom may not have a discrete spectrum” — Correctly framed as an open possibility.** A yes/no spectrum calculation is a research plan, not an established property.
- **Monopolium as real MoEDAL-era study and need for a clean spectrum — Not established here.** “Real object of study” means an investigated hypothetical bound state, not an experimentally observed object. That distinction should be explicit.

## Recommended replacement wording for the survey's central gap statements

**Reaction barriers and isomers**

> Within the supplied corpus, no study locates a chemical-reaction transition state, reports an H+H₂ activation barrier, or follows an intrinsic reaction coordinate at finite field. Barrier-containing electronic potentials do exist: Detmer reports maxima separating H₂ wells, rotational saddle barriers are characterized, and some approximate density functionals generate unphysical radial barriers. Turbiner's one-/two-electron mixed H/He chains include same-composition nuclear-sequence isomers with different optimized energies and bond lengths, but no isomerization path or exchange barrier is computed. No many-electron or neutral mixed-chain sequence model was found.

**Dynamics**

> Existing finite-field BOMD is limited to a few small species, but includes 20–70 ps trajectories, 200 ps harmonic/anharmonic comparisons, and 2,000-trajectory canonical ensembles at 1500 K. The open gap is reactive, condensed-phase, and more chemically diverse dynamics with field-aware forces—not finite-temperature sampling per se.

**Equilibrium and basis coverage**

> No supplied study combines field-dependent molecular energies and partition functions into a magnetic white-dwarf atmosphere abundance model. Neutron-star work already includes approximate phase and chemical equilibrium for H, He, C, and Fe. Standard Gaussian basis errors are strongly state-, basis-, and field-dependent: uncontracted aug-cc-pVTZ can remain useful around B₀ but can fail badly at 10B₀, and some earlier atomic discrepancies included real-orbital and SCF-convergence artifacts rather than pure basis truncation.

**Carbon systems**

> No unbiased structure search for high-spin carbon clusters or extended perpendicular paramagnetically bonded carbon matter was found. This is narrower than saying C₂, C₂H, or larger carbon-bearing molecules have not been calculated above 0.1B₀.

## Claims that still require sources outside the supplied corpus

- Farhaz et al. 2025's exact basis-truncation conclusions and any universal 0.2B₀ cutoff.
- Wibowo et al. 2022's equilateral quartet H₃ and triplet H₃⁺ geometries/binding.
- Murdin et al. 2013's 32.8 T/effective-10⁵ T laboratory analogue numbers.
- Berdyugina et al. 2007's original G 99-37 7.5 MG fit, although Vornanen 2010 independently gives a consistent 7.3±0.3 MG.
- The observational basis for “probably CN.”
- Millisecond-pulsar field ranges as a sourced population statement.
- Current code licences, repository access, implementation languages, website status, and absence of GPU implementations.
- Current personnel locations, thesis completeness, and literature-wide priority/absence claims beyond the corpus.
- Nuclear-pasta GPU scale, Forward/Drake history, and every quantitative magmatter/monopolium assertion.

## Bottom line

The survey's central scientific distinction—ordinary low-field molecular spectroscopy, intermediate-field perpendicular paramagnetic bonding, and Landau-regime field-aligned chains—is supported as a qualitative framework. Most of its key bonding and dissociation numbers are accurate. Its literature-gap conclusions need substantial tightening, however. The two clearest missed results are **Detmer's barrier-containing H₂ potentials** and **Turbiner's mixed-chain constitutional sequence isomers**; the clearest outright sampling error is the assertion of only femtosecond/few-trajectory, no-finite-temperature dynamics. None of the supplied papers yet closes the more specific gap the project cares about: a many-electron, chemically realistic reactive or isomerizing system with a located transition state, activation barrier, and finite-temperature kinetics.
