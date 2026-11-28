**Short version:** the published tables were computed in uncontracted aug-cc-pVTZ with spherical harmonics, not in the basis the paper names or the file the repo ships. The atomic-limit discrepancy is plausibly explained but not yet proved.

## 1. Can the shipped `unc-cc-pvtz.gbs` give `-1.1221275009`? No.

**What the file is.** Despite its name, it is contracted cc-pVTZ: the header says `cc-pVTZ`, and H has a 3-primitive contracted S shell. It contains none of the diffuse exponents (`s=0.02526, p=0.102, d=0.247`).

**Why it cannot reach the number.** Two-electron FCI is variational, and every way of reading the file spans a subspace of its uncontracted Cartesian primitive set. At `B=0` London orbitals reduce to ordinary GTOs, so your Piece 3 numbers apply directly:

| Reading of the shipped file | H2, B=0, R=1.0 | Gap to published |
|---|---|---|
| As-is, spherical | `-1.121440052` | 6.9e-4 above |
| As-is, Cartesian | `-1.121631430` | 5.0e-4 above |
| Uncontracted at runtime, spherical | `-1.122013536` | 1.14e-4 above |
| Uncontracted at runtime, Cartesian (the floor) | `-1.122058625` | 6.9e-5 above |

The published value lies below the lowest energy that primitive set can produce, by about 10⁵ times the reproduction tolerance.

**What `snorm` does.** It is a single global scalar, so it cannot change the spanned space:
- `S·snorm` and `eri·snorm²` are exactly what you get from rescaling every basis function by `√snorm`, so that function 0 has unit self-overlap. The energy is invariant under that.
- The extra `1/2` on `h_core` is not a renormalisation. It can only be undoing a factor-of-2 convention in the exported core Hamiltonian; that reading is an inference, not something the code shows.
- If the `1/2` were not compensating such a factor, the kinetic and nuclear-attraction terms would be halved relative to repulsion. That shifts energies by order 1 Eh, not 1e-4, and could not match another basis on nine rows to 4.4e-10.

**Proved:** neither the file nor `snorm` can produce the published numbers. **Not established:** whether ChronusQ ever read this file, or why it is named `unc-`.

## 2. Which basis, and the H-atom reconciliation

**Basis: un-aug-cc-pVTZ, spherical, London orbitals.**
- Your value matches `-1.122127501` to all printed digits.
- All nine rows across three field strengths, two geometries and two molecules agree to 4.4e-10, which is the rounding floor of the 9-decimal tables.
- The nearest alternative, un-aug Cartesian, is off by 5.0e-5; everything else is further.

Strictly, this is identification by reproduction, but nine independent matches at the rounding floor leave no realistic alternative. The paper's "unc-cc-pVTZ" label and the repo file are therefore both inconsistent with the paper's own numbers. Whether that is a dropped "aug", a wrong file uploaded, or something else is unknown.

**Atom limit.** The paper's `-0.499826` is not an isolated-atom energy. By its own words it is half the H2 energy at R = 10 bohr. That differs from the isolated atom in two ways, both of which lower the energy:
- residual H–H attraction at 10 bohr (the exact interaction there is roughly -9e-6 Eh for the pair, from memory of the dispersion coefficients);
- each atom borrowing the other centre's basis functions, especially the diffuse ones.

The required lowering is 2 × (0.499826 − 0.499821317) ≈ 9.4e-6 Eh per pair, ±1e-6 from the 6-decimal rounding. The sign and size are right, but this is a plausibility argument, not a proof.

**The clinching calculation.** Run H2 two-electron FCI at R = 10 bohr, B = 0, in un-aug-cc-pVTZ spherical. Half of it should round to `-0.499826`, so the total should fall in about [-0.999653, -0.999651]. Run the same in un-cc-pVTZ as a negative control.

**The 119.5 cm⁻¹ figure cannot discriminate.** Assuming the limit is 2·|E_A|·mₑ/M_A (my inference; the excerpt does not give the formula), `-0.499826` gives 119.49 cm⁻¹. Using `-0.499821` instead changes it by about 0.001 cm⁻¹.

## 3. Wording for the test and the audit note

**Test**
- Name it for what it checks, e.g. `london_fci_reproduces_arxiv_2609_15327_tables_in_un_aug_cc_pvtz_spherical`, not "the paper's unc-cc-pVTZ".
- Assert the nine energies at a tolerance of 1e-9 (observed 4.4e-10; the tables carry ±5e-10 rounding).
- Add a negative control: un-cc-pVTZ spherical H2 at B=0, R=1.0 gives `-1.122013536`, which differs from the table by 1.14e-4.
- Add the R = 10 half-energy assertion only once it has been run and passes.

**Audit note**, in three tiers:
- **Established:**
  - Tables I and II and `PEC_CI_*.txt` are reproduced to 4.4e-10 Eh on 9 of 9 rows by London-FCI in uncontracted aug-cc-pVTZ, spherical.
  - The shipped `unc-cc-pvtz.gbs` is contracted cc-pVTZ and cannot reach the H2 value under any contraction or spherical/Cartesian choice; its variational floor is 6.9e-5 Eh too high.
  - `snorm` is a global scalar and does not alter the basis.
- **Consistent but unverified:** E_H = `-0.499826` is half of E(H2, R = 10) in the same basis, differing from the isolated atom (`-0.499821317`) by residual interaction and partner-centre basis functions. This is pending the R = 10 calculation.
- **Unknown, and not to be asserted:** why the text says "unc-cc-pVTZ", why the repo ships that file, which file ChronusQ actually read, and the origin of the `1/2` on `h_core`.

Say "the stated basis label is inconsistent with the published energies; the energies themselves are independently reproduced". Avoid "the paper is wrong": the physics and the numbers check out, and only the provenance label does not ( •̀ᴗ•́ )و
