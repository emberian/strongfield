# Open

The hard things that remain. A milestone counts only if it closes or narrows one of these.

1. **The H + H2 barrier above 0.2 B0, and on the right spin surface.** Barriers exist at 0, 0.1 and 0.2 B0 on the
   M_S = -1/2 doublet (`results/h3/SUMMARY.md`). At 0.5 and 1.0 B0 no exchange saddle was found: one bent,
   asymmetric first-order point at 0.5 B0 is unclassified (no path following to reactants and products), and
   the other searches did not converge or ended at loose H2...H arrangements. From about 0.18 B0 the quartet
   asymptote (three spin-down atoms) is below H + H2, so the physically relevant surface there is the quartet,
   where no search has been run at all.
2. **An independent check in a perpendicular field.** Every perpendicular number rests on this code alone. An
   open London-orbital code (ChronusQ, BAGEL, QUEST if obtainable) on H3 at 0.2 B0, perpendicular, would
   settle it. Not attempted.
3. **A basis-limit error bar for the barrier.** Triple zeta at the double-zeta geometry lowers the barrier by
   0.4 to 0.5 kcal/mol. No reoptimization in triple zeta, no quadruple zeta, and no comparison with the
   Landau-level basis (`src/landau_full.rs`), which is itself 10 mEh from converged at 1 B0.
4. **A rate.** There is a barrier height and an unstable frequency, and no rate constant: no zero-point or
   tunnelling correction has been reported for the finite-field saddles, the reactant partition function with
   hindered rotation has not been evaluated on these surfaces, and no trajectory has been run on the ab initio
   surface. The statement kappa = lambda/omega_b is tested on a quadratic model only.
5. **Spin relaxation.** The doublet-quartet coupling uses the one-electron spin-orbit term only, along a
   breathing path that is not a minimum-energy crossing. Two-electron spin-orbit and spin-spin (dipolar)
   terms are of comparable size for hydrogen and are absent.
6. **Quintet He2 at 1 B0 is 0.248 mEh above Austad et al. (2020) Table IV.** Ruled out: rotation, translation
   and gauge dependence; eigensolver convergence; the position of the minimum. Not ruled out: a difference in
   the helium basis (exponents of the augmented shells), or the reference. An unexplained coincidence worth
   one run: this code's well depth (19.53 mEh) is within 0.03 mEh of the paper's counterpoise-corrected one
   (19.56) and 0.25 from its uncorrected one (19.774).
7. **Analytic London gradients and Berry curvature.** Every force, Hessian and curvature is a finite
   difference of FCI energies or overlaps (73 energies per Hessian of H3). This is what limits the searches
   to double zeta.
8. **Nothing beyond three hydrogen atoms.** No isomerization, no heavier element, no chain result; the Landau
   chain and laboratory-analogue modules have run but their numbers are unaudited.
