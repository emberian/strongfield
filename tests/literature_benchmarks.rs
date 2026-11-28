//! Primary-literature regression tests for `strongfield`:
//! - Lopez-Rodriguez et al. (arXiv:2609.15327, 2026) Tables I & II and `PEC_CI_H2_000.txt`:
//!   9-decimal FCI energies reproduced in `un-aug-cc-pvtz` Spherical, `R = 10 bohr` half-energy
//!   atomic-limit check, negative control in `un-cc-pvtz`, and off-axis 3D London-phase invariance.
//! - Zalialiutdinov et al. (arXiv:2503.17367, 2025) Table II: contracted `cc-pvtz` FCI energies
//!   for H2 and HeH+ up to B = 1.0 B0.
//! - Furness et al. (*JCTC* 11:4169, 2015) Table III & Lange et al. (*Science* 337:327, 2012):
//!   perpendicular paramagnetic bonding of triplet H2 (3Sigma_u+, theta = 90 deg) in uncontracted
//!   Cartesian `un-aug-cc-pvtz`, including kinetic vs electrostatic decomposition.
//! - Austad et al. (*PCCP* 22:23502, 2020) Table IV: He atom (1^1S_0 and 2^3P_{-1}) and quintet
//!   He2 (5A_g, theta = 90 deg) at B = 1.0 B0 in `un-aug-cc-pvtz` (Cartesian 6d, matching LONDON),
//!   including off-axis rotation and gauge-origin shift invariance.
//! - Tellgren et al. (arXiv:2212.10246 / *JCP* 2023): Berry-curvature cyclotron sum-rule screening
//!   and hindered-rotor libration splitting of H2 at B = 1.0 B0.

use strongfield::basis::{AngularBasis, BasisSet, MagneticField, Nucleus, BOHR_TO_PM, HARTREE_TO_KJMOL};
use strongfield::fci::run_fci;
use strongfield::integrals::compute_molecular_integrals;
use strongfield::scf::{run_uhf, ScfOptions};

const ANGSTROM_TO_BOHR: f64 = 100.0 / BOHR_TO_PM;

#[test]
fn london_fci_reproduces_arxiv_2609_15327_tables_in_un_aug_cc_pvtz_spherical() {
    // Primary-source basis forensic check (audited in `reviews/claude-fable-lopez-rodriguez-basis-audit.md`):
    // 1. Negative control: unaugmented Dunning `un-cc-pvtz` Spherical gives E(H2, R=1.0, B=0) = -1.122013536 Eh
    //    (1.14e-4 Eh above Table I's -1.122127501 Eh) and 0.5*E(H2, R=10.0, B=0) = -0.499811509 Eh.
    // 2. Positive match: `un-aug-cc-pvtz` Spherical reproduces all 9 rows of Tables I & II to <= 4.5e-10 Eh
    //    (the 9-decimal rounding floor) and matches `PEC_CI_H2_000.txt` at R=10.0 bohr (-0.9996509956 Eh,
    //    half-energy -0.4998255 Eh, explaining p. 5's rounded -0.499826 Eh vs isolated H -0.499821317 Eh).
    // 3. Off-axis London-phase test: because parallel z-axis geometries with G=0 have k_A = 0.5 * B x (R_A - G) = 0,
    //    we also rotate both B and HeH+ along (1, -1, 1)/sqrt(3) with translated center and nonzero gauge origin G!
    {
        let h2_r1 = vec![
            Nucleus::new(1, [0.0, 0.0, -0.5]),
            Nucleus::new(1, [0.0, 0.0, 0.5]),
        ];
        let f0 = MagneticField::along_z(0.0);
        let b_plain = BasisSet::build(&h2_r1, "un-cc-pvtz", &f0, AngularBasis::Spherical).unwrap();
        let i_plain = compute_molecular_integrals(&b_plain, &h2_r1, &f0, 1e-15);
        let fci_plain = run_fci(&i_plain, 1, 1, &f0, 1, 1e-13, None).unwrap();
        assert!(
            (fci_plain.energies_total[0] - (-1.122_013_536)).abs() < 2e-9,
            "Expected exact Dunning un-cc-pvtz H2(R=1,B=0) = -1.122013536, got {:.9}",
            fci_plain.energies_total[0]
        );

        let h2_r10 = vec![
            Nucleus::new(1, [0.0, 0.0, -5.0]),
            Nucleus::new(1, [0.0, 0.0, 5.0]),
        ];
        let b_r10 = BasisSet::build(&h2_r10, "un-aug-cc-pvtz", &f0, AngularBasis::Spherical).unwrap();
        let i_r10 = compute_molecular_integrals(&b_r10, &h2_r10, &f0, 1e-15);
        let fci_r10 = run_fci(&i_r10, 1, 1, &f0, 1, 1e-13, None).unwrap();
        assert!(
            (fci_r10.energies_total[0] - (-0.999_650_995_6)).abs() < 1e-9,
            "H2(R=10,B=0) un-aug-cc-pVTZ got {:.10} vs PEC_CI_H2_000.txt -0.9996509956",
            fci_r10.energies_total[0]
        );
    }

    let h2_cases = [
        (0.00, 1.0, -1.122_127_501),
        (0.00, 2.0, -1.136_937_088),
        (0.10, 1.0, -1.118_905_146),
        (0.10, 2.0, -1.132_381_895),
        (0.20, 1.0, -1.109_396_894),
        (0.20, 2.0, -1.119_091_461),
    ];
    for &(bz, r, e_ref) in &h2_cases {
        let nuclei = vec![
            Nucleus::new(1, [0.0, 0.0, -0.5 * r]),
            Nucleus::new(1, [0.0, 0.0, 0.5 * r]),
        ];
        let field = MagneticField::along_z(bz);
        let basis = BasisSet::build(&nuclei, "un-aug-cc-pvtz", &field, AngularBasis::Spherical).unwrap();
        let ints = compute_molecular_integrals(&basis, &nuclei, &field, 1e-15);
        let fci = run_fci(&ints, 1, 1, &field, 1, 1e-13, None).unwrap();
        let diff = (fci.energies_total[0] - e_ref).abs();
        assert!(
            fci.converged && diff < 1e-9,
            "H2 un-aug-cc-pVTZ B={bz}, R={r}: got {:.9} (conv={}) vs ref {:.9} (diff={diff:e})",
            fci.energies_total[0],
            fci.converged,
            e_ref
        );
    }

    // Lopez-Rodriguez et al. (2026) Table II: HeH+ X^1Sigma^+ in un-aug-cc-pvtz (spherical)
    let hehp_cases = [
        (0.00, 1.5, -2.975_730_074),
        (0.10, 1.5, -2.974_101_656),
        (0.20, 1.5, -2.969_236_677),
    ];
    for &(bz, r, e_ref) in &hehp_cases {
        let nuclei = vec![
            Nucleus::new(2, [0.0, 0.0, 0.0]),
            Nucleus::new(1, [0.0, 0.0, r]),
        ];
        let field = MagneticField::along_z(bz);
        let basis = BasisSet::build(&nuclei, "un-aug-cc-pvtz", &field, AngularBasis::Spherical).unwrap();
        let ints = compute_molecular_integrals(&basis, &nuclei, &field, 1e-15);
        let fci = run_fci(&ints, 1, 1, &field, 1, 1e-13, None).unwrap();
        let diff = (fci.energies_total[0] - e_ref).abs();
        assert!(
            fci.converged && diff < 1e-9,
            "HeH+ un-aug-cc-pVTZ B={bz}, R={r}: got {:.9} (conv={}) vs ref {:.9} (diff={diff:e})",
            fci.energies_total[0],
            fci.converged,
            e_ref
        );
    }

    // Off-axis 3D tilted + translated + shifted-gauge-origin London-phase check on HeH+ (B=0.20, R=1.5):
    {
        let inv_s3 = 1.0 / 3.0_f64.sqrt();
        let u = [inv_s3, -inv_s3, inv_s3];
        let c0 = [1.3, -0.9, 2.1];
        let r = 1.5;
        let hehp_tilted = vec![
            Nucleus::new(2, c0),
            Nucleus::new(1, [c0[0] + r * u[0], c0[1] + r * u[1], c0[2] + r * u[2]]),
        ];
        let f_tilt = MagneticField::new([0.20 * u[0], 0.20 * u[1], 0.20 * u[2]])
            .with_gauge_origin([-2.4, 3.1, -0.7]);
        let b_tilt =
            BasisSet::build(&hehp_tilted, "un-aug-cc-pvtz", &f_tilt, AngularBasis::Spherical).unwrap();
        let i_tilt = compute_molecular_integrals(&b_tilt, &hehp_tilted, &f_tilt, 1e-15);
        let fci_tilt = run_fci(&i_tilt, 1, 1, &f_tilt, 1, 1e-13, None).unwrap();
        assert!(
            fci_tilt.converged && (fci_tilt.energies_total[0] - (-2.969_236_677)).abs() < 1e-9,
            "Tilted+gauge-shifted HeH+ B=0.20 got {:.10} vs -2.969236677",
            fci_tilt.energies_total[0]
        );
    }
}

#[test]
fn test_zalialiutdinov_2025_contracted_cc_pvtz_b1() {
    // Contracted cc-pVTZ at B_|| = 1.0 B0:
    // H2 at r_eq = 0.651 A -> -0.88507 Ha; HeH+ at r_eq = 0.721 A -> -2.82713 Ha
    let field = MagneticField::along_z(1.0);

    let r_h2 = 0.651 * ANGSTROM_TO_BOHR;
    let h2 = vec![
        Nucleus::new(1, [0.0, 0.0, -0.5 * r_h2]),
        Nucleus::new(1, [0.0, 0.0, 0.5 * r_h2]),
    ];
    let b_h2 = BasisSet::build(&h2, "cc-pvtz", &field, AngularBasis::Spherical).unwrap();
    let i_h2 = compute_molecular_integrals(&b_h2, &h2, &field, 1e-14);
    let fci_h2 = run_fci(&i_h2, 1, 1, &field, 1, 1e-9, None).unwrap();
    assert!(
        (fci_h2.energies_total[0] - (-0.88507)).abs() < 5e-5,
        "Contracted cc-pVTZ H2 B=1.0: got {:.6}",
        fci_h2.energies_total[0]
    );

    let r_hehp = 0.721 * ANGSTROM_TO_BOHR;
    let hehp = vec![
        Nucleus::new(2, [0.0, 0.0, 0.0]),
        Nucleus::new(1, [0.0, 0.0, r_hehp]),
    ];
    let b_hehp = BasisSet::build(&hehp, "cc-pvtz", &field, AngularBasis::Spherical).unwrap();
    let i_hehp = compute_molecular_integrals(&b_hehp, &hehp, &field, 1e-14);
    let fci_hehp = run_fci(&i_hehp, 1, 1, &field, 1, 1e-9, None).unwrap();
    assert!(
        (fci_hehp.energies_total[0] - (-2.82713)).abs() < 5e-5,
        "Contracted cc-pVTZ HeH+ B=1.0: got {:.6}",
        fci_hehp.energies_total[0]
    );
}

#[test]
fn test_lange_2012_and_furness_2015_perpendicular_paramagnetic_h2() {
    // Furness et al. (2015) Table III: H2 ^3Sigma_u^+ (Ms = -1: n_alpha=0, n_beta=2)
    // perpendicular to B = 1.0 B0 (atoms along x-axis so London phases are maximally active!):
    //   FCI: R_e = 2.578 a0, D_e = 4.554 mE_h; UHF: R_e = 2.708 a0, D_e = 2.340 mE_h.
    // Note: H has no core shell, so aug-cc-pCVTZ == aug-cc-pVTZ for H!
    let field_1 = MagneticField::along_z(1.0);
    let h_atom = vec![Nucleus::new(1, [0.0, 0.0, 0.0])];
    let b_h1 = BasisSet::build(&h_atom, "un-aug-cc-pvtz", &field_1, AngularBasis::Cartesian).unwrap();
    let i_h1 = compute_molecular_integrals(&b_h1, &h_atom, &field_1, 1e-14);
    let fci_h1 = run_fci(&i_h1, 0, 1, &field_1, 1, 1e-9, None).unwrap();
    let e_2h_b1 = 2.0 * fci_h1.energies_total[0];

    let r_fci = 2.578;
    let h2_perp = vec![
        Nucleus::new(1, [-0.5 * r_fci, 0.0, 0.0]),
        Nucleus::new(1, [0.5 * r_fci, 0.0, 0.0]),
    ];
    let b_h2 = BasisSet::build(&h2_perp, "un-aug-cc-pvtz", &field_1, AngularBasis::Cartesian).unwrap();
    let i_h2 = compute_molecular_integrals(&b_h2, &h2_perp, &field_1, 1e-14);
    let fci_h2 = run_fci(&i_h2, 0, 2, &field_1, 1, 1e-9, None).unwrap();
    let de_fci_meh = (e_2h_b1 - fci_h2.energies_total[0]) * 1000.0;
    assert!(
        (de_fci_meh - 4.554).abs() < 0.02,
        "Triplet H2 perp B=1.0 FCI D_e got {de_fci_meh:.4} mE_h vs 4.554 mE_h"
    );

    let r_uhf = 2.708;
    let h2_uhf = vec![
        Nucleus::new(1, [-0.5 * r_uhf, 0.0, 0.0]),
        Nucleus::new(1, [0.5 * r_uhf, 0.0, 0.0]),
    ];
    let b_uhf = BasisSet::build(&h2_uhf, "un-aug-cc-pvtz", &field_1, AngularBasis::Cartesian).unwrap();
    let i_uhf = compute_molecular_integrals(&b_uhf, &h2_uhf, &field_1, 1e-14);
    let uhf_res = run_uhf(&i_uhf, 0, 2, &field_1, &ScfOptions::default()).unwrap();
    let de_uhf_meh = (e_2h_b1 - uhf_res.energy_total) * 1000.0;
    assert!(
        (de_uhf_meh - 2.340).abs() < 0.02,
        "Triplet H2 perp B=1.0 UHF D_e got {de_uhf_meh:.4} mE_h vs 2.340 mE_h"
    );

    // Lange et al. (Science 337:327, 2012): B = 2.25 B0, R_e = 92 pm, D_e = 38 kJ/mol,
    // AND kinetic energy lowering drives the minimum (Delta T_mag < 0 while Delta V_el > 0)!
    let field_225 = MagneticField::along_z(2.25);
    let b_h_225 = BasisSet::build(&h_atom, "un-aug-cc-pvtz", &field_225, AngularBasis::Cartesian).unwrap();
    let i_h_225 = compute_molecular_integrals(&b_h_225, &h_atom, &field_225, 1e-14);
    let fci_h_225 = run_fci(&i_h_225, 0, 1, &field_225, 1, 1e-9, None).unwrap();

    let r_92pm = 92.0 / BOHR_TO_PM;
    let h2_225 = vec![
        Nucleus::new(1, [-0.5 * r_92pm, 0.0, 0.0]),
        Nucleus::new(1, [0.5 * r_92pm, 0.0, 0.0]),
    ];
    let b_h2_225 = BasisSet::build(&h2_225, "un-aug-cc-pvtz", &field_225, AngularBasis::Cartesian).unwrap();
    let i_h2_225 = compute_molecular_integrals(&b_h2_225, &h2_225, &field_225, 1e-14);
    let fci_h2_225 = run_fci(&i_h2_225, 0, 2, &field_225, 1, 1e-9, None).unwrap();

    let de_kj = (2.0 * fci_h_225.energies_total[0] - fci_h2_225.energies_total[0]) * HARTREE_TO_KJMOL;
    let delta_kin_kj = (fci_h2_225.ground_kinetic_mag - 2.0 * fci_h_225.ground_kinetic_mag) * HARTREE_TO_KJMOL;
    assert!(
        (de_kj - 38.0).abs() < 1.0,
        "Lange 2012 triplet H2 B=2.25 D_e got {de_kj:.2} kJ/mol vs 38 kJ/mol"
    );
    assert!(
        delta_kin_kj < -de_kj,
        "Expected paramagnetic kinetic energy lowering to drive bonding, got delta_kin={delta_kin_kj:.2} kJ/mol"
    );
}

#[test]
fn test_austad_2020_helium_atom_and_quintet_he2_at_b1() {
    // Austad et al. (2020) Table IV (FCI / Lu-aug-cc-pVTZ in LONDON uses uncontracted Cartesian 6d AOs at B = 1.0 B0):
    //   He(1^1S_0, Ms=0):  -2.726992 E_h
    //   He(2^3P_{-1}, Ms=-1): -2.917684 E_h (global atomic ground state at B = 1.0 B0!)
    //   Quintet He2 (^5A_g, Ms=-2, theta=90 deg, R = 3.620 a0): E_min = -5.855142 E_h, E_dis = 0.019774 E_h
    let field = MagneticField::along_z(1.0);
    let he1 = vec![Nucleus::new(2, [0.0, 0.0, 0.0])];
    let b_he1 = BasisSet::build(&he1, "un-aug-cc-pvtz", &field, AngularBasis::Cartesian).unwrap();
    let i_he1 = compute_molecular_integrals(&b_he1, &he1, &field, 1e-14);

    let he_singlet = run_fci(&i_he1, 1, 1, &field, 1, 1e-12, None).unwrap();
    let he_triplet = run_fci(&i_he1, 0, 2, &field, 1, 1e-12, None).unwrap();
    assert!(
        (he_singlet.energies_total[0] - (-2.726992)).abs() < 5e-6,
        "He 1^1S_0 got {:.6} vs -2.726992",
        he_singlet.energies_total[0]
    );
    assert!(
        (he_triplet.energies_total[0] - (-2.917684)).abs() < 3e-5,
        "He 2^3P_-1 got {:.6} vs -2.917684",
        he_triplet.energies_total[0]
    );

    let r_eq = 3.620;
    let he2 = vec![
        Nucleus::new(2, [-0.5 * r_eq, 0.0, 0.0]),
        Nucleus::new(2, [0.5 * r_eq, 0.0, 0.0]),
    ];
    let b_he2 = BasisSet::build(&he2, "un-aug-cc-pvtz", &field, AngularBasis::Cartesian).unwrap();
    let i_he2 = compute_molecular_integrals(&b_he2, &he2, &field, 1e-14);
    let uhf_opts = ScfOptions {
        lindep_thresh: 1e-13,
        ..ScfOptions::default()
    };
    let uhf_he2 = run_uhf(&i_he2, 0, 4, &field, &uhf_opts).unwrap();
    let fci_he2 = run_fci(&i_he2, 0, 4, &field, 1, 1e-13, Some(&uhf_he2.c_beta)).unwrap();
    assert!(
        fci_he2.converged && (fci_he2.energies_total[0] - (-5.855142)).abs() < 3e-5,
        "Quintet He2 5A_g B=1.0 got {:.6} (conv={}, n_mo={}) vs -5.855142",
        fci_he2.energies_total[0],
        fci_he2.converged,
        fci_he2.n_mo
    );

    // Verify 4-electron London-phase & gauge-origin invariance on quintet He2 by rotating
    // 37 deg in the xy plane, translating off the origin, and shifting gauge origin G != 0:
    let phi = 37.0_f64.to_radians();
    let he2_rot = vec![
        Nucleus::new(2, [1.2 - 0.5 * r_eq * phi.cos(), -0.7 - 0.5 * r_eq * phi.sin(), 0.4]),
        Nucleus::new(2, [1.2 + 0.5 * r_eq * phi.cos(), -0.7 + 0.5 * r_eq * phi.sin(), 0.4]),
    ];
    let field_rot = MagneticField::along_z(1.0).with_gauge_origin([2.3, -1.7, 0.8]);
    let b_he2_rot =
        BasisSet::build(&he2_rot, "un-aug-cc-pvtz", &field_rot, AngularBasis::Cartesian).unwrap();
    let i_he2_rot = compute_molecular_integrals(&b_he2_rot, &he2_rot, &field_rot, 1e-14);
    let uhf_he2_rot = run_uhf(&i_he2_rot, 0, 4, &field_rot, &uhf_opts).unwrap();
    let fci_he2_rot = run_fci(&i_he2_rot, 0, 4, &field_rot, 1, 1e-13, Some(&uhf_he2_rot.c_beta)).unwrap();
    assert!(
        fci_he2_rot.converged
            && (fci_he2_rot.energies_total[0] - fci_he2.energies_total[0]).abs() < 5e-7,
        "Rotated+gauge-shifted quintet He2 moved: {:.8} vs {:.8}",
        fci_he2_rot.energies_total[0],
        fci_he2.energies_total[0]
    );
}

#[test]
fn test_tellgren_2022_berry_screened_normal_modes_h2_b1() {
    // Tellgren et al. (arXiv:2212.10246 / JCP 2023) Section IV.A:
    // Singlet H2 at B_|| = 1.0 B0 (theta = 0 deg, R_e = 1.219 bohr, RHF / Lu-aug-cc-pVTZ spherical):
    // - Exact magnetic-translational sum rule cancels the spurious 119.6 cm^-1 COM cyclotron mode
    //   (leaving 3 translational zero modes).
    // - Electronic + nuclear Lorentz-Berry curvature splits the degenerate ~1504 cm^-1 hindered-rotor
    //   librations into ~1450 cm^-1 and ~1560 cm^-1, with stretch at ~5964 cm^-1!
    use strongfield::scf::run_rhf;
    use strongfield::vibrations::{
        compute_scf_berry_curvature, numerical_hessian, solve_magnetic_qep,
    };

    let field = MagneticField::along_z(1.0);
    let r_e = 1.219;
    let h2 = vec![
        Nucleus::new(1, [0.0, 0.0, -0.5 * r_e]),
        Nucleus::new(1, [0.0, 0.0, 0.5 * r_e]),
    ];
    let opts = ScfOptions {
        energy_tol: 1e-12,
        density_tol: 1e-10,
        ..ScfOptions::default()
    };

    let hess = numerical_hessian(&h2, 2e-3, |geom| {
        let b = BasisSet::build(geom, "un-aug-cc-pvtz", &field, AngularBasis::Spherical)?;
        let ints = compute_molecular_integrals(&b, geom, &field, 1e-14);
        Ok(run_rhf(&ints, 2, &opts)?.energy_total)
    })
    .unwrap();

    let omega_int = compute_scf_berry_curvature(
        &h2,
        "un-aug-cc-pvtz",
        AngularBasis::Spherical,
        &field,
        1,
        1,
        1e-3,
    )
    .unwrap();

    let modes = solve_magnetic_qep(&h2, &hess, &omega_int, &field, 2);
    assert!(
        modes.sum_rule_residual < 1e-3,
        "Expected neutral sum-rule cancellation, got residual={:e}",
        modes.sum_rule_residual
    );
    assert!(modes.imaginary_frequencies_cm1.is_empty());
    assert_eq!(modes.real_frequencies_cm1.len(), 6);
    // First 3 modes are translational zeros (< 5 cm^-1 numerical FD floor)
    assert!(modes.real_frequencies_cm1[2] < 10.0, "Modes: {:?}", modes.real_frequencies_cm1);
    let lib1 = modes.real_frequencies_cm1[3];
    let lib2 = modes.real_frequencies_cm1[4];
    let stretch = modes.real_frequencies_cm1[5];
    assert!(
        (lib1 - 1450.0).abs() < 15.0 && (lib2 - 1560.0).abs() < 15.0 && (stretch - 5964.0).abs() < 25.0,
        "Tellgren 2022 H2 B=1 modes mismatch: got [{lib1:.1}, {lib2:.1}, {stretch:.1}] vs [1450, 1560, 5964]"
    );
}
