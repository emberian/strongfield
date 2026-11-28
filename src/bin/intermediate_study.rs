//! Comprehensive Intermediate-Regime ($0 \le B \le 2.25\,B_0$) Reactivity & Cluster Study:
//! 1. Exact Complex FCI potential surfaces, reaction transition states, 9D Hessians, Berry-screened
//!    QEP normal modes, and Magnetic TST rates for $\text{H} + \text{H}_2 \rightleftharpoons \text{H}_3^\ddagger \rightleftharpoons \text{H}_2 + \text{H}$
//!    across both Doublet ($M_s = -1/2$) and Quartet ($M_s = -3/2$) manifolds vs $B$ and angle $\theta$.
//! 2. Exact Complex FCI proton-transfer / isomer energetics for $\text{HeH}^+ + \text{H} \rightleftharpoons \text{He} + \text{H}_2^+$.
//! 3. Exact Complex FCI isomerism and $\text{H}_2 + \text{H}_2 \rightleftharpoons \text{H}_4$ exchange barrier across singlet, triplet,
//!    and quintet ($M_s = -2$) manifolds.
//! 4. Paramagnetic $\text{He}_3$ ($M_s = -3$) and $\text{He}_4$ ($M_s = -4$) cluster geometries vs $B$.
//! 5. High-spin Carbon species ($\text{C}$, $\text{C}_2$, $\text{C}_3$, $\text{C}_2\text{H}$) across spin projections $M_s$ and orientations
//!    for $0 \le B \le 1.0\,B_0$.

use serde::Serialize;
use std::fs;
use strongfield::basis::{
    default_nuclear_mass_au, AngularBasis, BasisSet, MagneticField, Nucleus, HARTREE_TO_EV,
    HARTREE_TO_KJMOL,
};
use strongfield::fci::run_fci;
use strongfield::integrals::compute_molecular_integrals;
use strongfield::reactions::{
    climbing_image_neb, compute_atom_diatom_magnetic_tst, locate_saddle_eigenvector_following,
    optimize_minimum_bfgs, BimolecularMagneticTst,
};
use strongfield::scf::{run_rhf, run_uhf, ScfOptions};
use strongfield::vibrations::{compute_scf_berry_curvature, numerical_hessian, solve_magnetic_qep};

#[derive(Debug, Serialize)]
struct H3StationaryRecord {
    b_au: f64,
    theta_deg: f64,
    spin_manifold: String,
    geometry_type: String,
    basis: String,
    r_diatom_bohr: f64,
    e_atom_ha: f64,
    e_diatom_ha: f64,
    r_stationary_bohr: f64,
    e_stationary_ha: f64,
    barrier_or_binding_kjmol: f64,
    barrier_zpve_corrected_kjmol: Option<f64>,
    morse_index_full_3d: Option<usize>,
    qep_real_cm1: Vec<f64>,
    qep_imag_cm1: Vec<f64>,
    bare_imag_cm1: Vec<f64>,
    kappa_gyro: Option<f64>,
    sum_rule_residual: Option<f64>,
    tst_rates: Vec<BimolecularMagneticTst>,
}

#[derive(Debug, Serialize)]
struct NebProfileRecord {
    b_au: f64,
    theta_deg: f64,
    basis: String,
    images_r12_r23: Vec<[f64; 2]>,
    energies_rel_kjmol: Vec<f64>,
    climbing_image_idx: usize,
}

#[derive(Debug, Serialize)]
struct HeH2PlusRecord {
    b_au: f64,
    theta_deg: f64,
    spin_manifold: String,
    e_hehp_plus_h_ha: f64,
    e_he_plus_h2p_ha: f64,
    reaction_delta_e_kjmol: f64,
    r_he_h_complex_bohr: f64,
    r_h_h_complex_bohr: f64,
    e_stationary_ha: f64,
    rel_to_hehp_h_kjmol: f64,
}

#[derive(Debug, Serialize)]
struct H4IsomerRecord {
    b_au: f64,
    spin_manifold: String,
    ms: i32,
    e_two_h2_ref_ha: f64,
    square_perp_r_bohr: f64,
    square_perp_e_ha: f64,
    square_rel_2h2_kjmol: f64,
    rhombus_perp_params: [f64; 2],
    rhombus_perp_e_ha: f64,
    rhombus_rel_2h2_kjmol: f64,
    linear_para_r_bohr: f64,
    linear_para_e_ha: f64,
    linear_para_rel_2h2_kjmol: f64,
    linear_perp_r_bohr: f64,
    linear_perp_e_ha: f64,
    linear_perp_rel_2h2_kjmol: f64,
}

#[derive(Debug, Serialize)]
struct HeliumClusterRecord {
    species: String,
    b_au: f64,
    geometry: String,
    method_and_basis: String,
    r_opt_bohr: f64,
    e_cluster_ha: f64,
    e_atoms_ha: f64,
    binding_de_kjmol: f64,
}

#[derive(Debug, Serialize)]
struct CarbonClusterRecord {
    species: String,
    b_au: f64,
    ms: f64,
    geometry: String,
    r_opt_bohr: f64,
    energy_uhf_ha: f64,
    e_atoms_lowest_ha: f64,
    binding_vs_ground_atoms_kjmol: f64,
    binding_ev: f64,
}

#[derive(Debug, Serialize)]
struct IntermediateStudyOutput {
    h3_reactions_and_intermediates: Vec<H3StationaryRecord>,
    h3_ci_neb_paths: Vec<NebProfileRecord>,
    heh2_plus_proton_transfer: Vec<HeH2PlusRecord>,
    h4_isomers_and_exchange: Vec<H4IsomerRecord>,
    helium_paramagnetic_clusters: Vec<HeliumClusterRecord>,
    high_spin_carbon_clusters: Vec<CarbonClusterRecord>,
}

fn eval_fci_energy(
    nuclei: &[Nucleus],
    basis_name: &str,
    angular: AngularBasis,
    field: &MagneticField,
    n_alpha: usize,
    n_beta: usize,
) -> Result<f64, String> {
    let basis = BasisSet::build(nuclei, basis_name, field, angular)?;
    let ints = compute_molecular_integrals(&basis, nuclei, field, 1e-13);
    let opts = ScfOptions::default();
    let seed = if n_alpha + n_beta <= 1 {
        None
    } else if n_alpha == n_beta {
        run_rhf(&ints, n_alpha + n_beta, &opts).ok().map(|r| r.c_mo)
    } else {
        run_uhf(&ints, n_alpha, n_beta, field, &opts)
            .ok()
            .map(|u| if n_beta >= n_alpha { u.c_beta } else { u.c_alpha })
    };
    let fci = run_fci(&ints, n_alpha, n_beta, field, 1, 1e-10, seed.as_ref())?;
    Ok(fci.energies_total[0])
}

fn eval_uhf_energy(
    nuclei: &[Nucleus],
    basis_name: &str,
    angular: AngularBasis,
    field: &MagneticField,
    n_alpha: usize,
    n_beta: usize,
) -> Result<f64, String> {
    let basis = BasisSet::build(nuclei, basis_name, field, angular)?;
    let ints = compute_molecular_integrals(&basis, nuclei, field, 1e-12);
    let opts = ScfOptions {
        max_iter: 160,
        energy_tol: 1e-10,
        density_tol: 1e-8,
        ..ScfOptions::default()
    };
    if n_alpha == n_beta {
        // Check both RHF and broken-symmetry UHF, take lower variational solution
        let e_rhf = run_rhf(&ints, n_alpha + n_beta, &opts)
            .map(|r| r.energy_total)
            .unwrap_or(f64::INFINITY);
        let e_uhf = run_uhf(&ints, n_alpha, n_beta, field, &opts)
            .map(|u| u.energy_total)
            .unwrap_or(f64::INFINITY);
        let best = e_rhf.min(e_uhf);
        if best.is_finite() {
            Ok(best)
        } else {
            Err("SCF failed".to_string())
        }
    } else {
        Ok(run_uhf(&ints, n_alpha, n_beta, field, &opts)?.energy_total)
    }
}

fn unit_axis(theta_deg: f64) -> [f64; 3] {
    let th = theta_deg.to_radians();
    [th.sin(), 0.0, th.cos()]
}

fn main() -> Result<(), String> {
    fs::create_dir_all("results").map_err(|e| e.to_string())?;

    let mut h3_records = Vec::new();
    let mut neb_records = Vec::new();
    let h_mass = default_nuclear_mass_au(1);

    // =========================================================================
    // 1. H + H2 <-> H3^‡ <-> H2 + H (Exact Complex FCI in `aug-cc-pvdz` + `aug-cc-pvtz` key points)
    // =========================================================================
    println!("=== [1/5] Computing H + H2 <-> H3 FCI Reaction Barriers & Quartet Intermediates ===");
    let b_grid = [0.00, 0.05, 0.10, 0.18, 0.25, 0.50, 1.00, 1.50, 2.25];
    let basis_h3 = "aug-cc-pvdz"; // 9*3 = 27 spherical AOs -> exact Complex FCI in ~0.04s/eval enabling full 9D Hessians across all B & angles!

    for &b_au in &b_grid {
        let field = MagneticField::along_z(b_au);
        let h1 = [Nucleus::new(1, [0.0, 0.0, 0.0])];
        let e_h_beta = eval_fci_energy(&h1, basis_h3, AngularBasis::Spherical, &field, 0, 1)?;

        // Optimize singlet H2 (theta = 0 deg, ground singlet orientation) and triplet H2 (theta = 90 deg, paramagnetic orientation)
        let h2_sing_opt = optimize_minimum_bfgs(
            &[1.40],
            Some(&[(0.7, 3.0)]),
            1e-3,
            1e-6,
            30,
            |p| {
                let r = p[0];
                vec![
                    Nucleus::new(1, [0.0, 0.0, -0.5 * r]),
                    Nucleus::new(1, [0.0, 0.0, 0.5 * r]),
                ]
            },
            |g| eval_fci_energy(g, basis_h3, AngularBasis::Spherical, &field, 1, 1),
        )?;

        // Compute QEP normal modes of reactant singlet H2 at theta = 0 deg for exact TST rates:
        let hess_h2 = numerical_hessian(&h2_sing_opt.nuclei, 2e-3, |g| {
            eval_fci_energy(g, basis_h3, AngularBasis::Spherical, &field, 1, 1)
        })?;
        let omega_h2 = compute_scf_berry_curvature(
            &h2_sing_opt.nuclei,
            basis_h3,
            AngularBasis::Spherical,
            &field,
            1,
            1,
            1e-3,
        )?;
        let modes_h2 = solve_magnetic_qep(&h2_sing_opt.nuclei, &hess_h2, &omega_h2, &field, 2);

        // --- 1A. Doublet Manifold (Ms = -1/2: n_alpha=1, n_beta=2) Collinear Saddle at theta = 0, 45, 90 deg ---
        for &theta_deg in &[0.0_f64, 45.0, 90.0] {
            let u = unit_axis(theta_deg);
            // Locate exact 2D collinear saddle (r12, r23) along axis u(theta):
            let saddle = locate_saddle_eigenvector_following(
                &[1.76, 1.76],
                1.5e-3,
                1e-6,
                25,
                0.15,
                |p| {
                    let (r12, r23) = (p[0], p[1]);
                    // Center of mass at origin: z1 = -(2*r12 + r23)/3, z2 = (r12 - r23)/3, z3 = (r12 + 2*r23)/3
                    let s1 = -(2.0 * r12 + r23) / 3.0;
                    let s2 = (r12 - r23) / 3.0;
                    let s3 = (r12 + 2.0 * r23) / 3.0;
                    vec![
                        Nucleus::new(1, [s1 * u[0], s1 * u[1], s1 * u[2]]),
                        Nucleus::new(1, [s2 * u[0], s2 * u[1], s2 * u[2]]),
                        Nucleus::new(1, [s3 * u[0], s3 * u[1], s3 * u[2]]),
                    ]
                },
                |g| eval_fci_energy(g, basis_h3, AngularBasis::Spherical, &field, 1, 2),
            )?;

            // Full 9x9 3D Cartesian FCI Hessian + UHF Berry curvature at the stationary point!
            let hess_ts = numerical_hessian(&saddle.nuclei, 2e-3, |g| {
                eval_fci_energy(g, basis_h3, AngularBasis::Spherical, &field, 1, 2)
            })?;
            let omega_ts = compute_scf_berry_curvature(
                &saddle.nuclei,
                basis_h3,
                AngularBasis::Spherical,
                &field,
                1,
                2,
                1e-3,
            )?;
            let modes_ts = solve_magnetic_qep(&saddle.nuclei, &hess_ts, &omega_ts, &field, 3);
            let morse_3d = modes_ts.bare_hessian_imag_cm1.len();

            let dv_kj = (saddle.energy_ha - (e_h_beta + h2_sing_opt.energy_ha)) * HARTREE_TO_KJMOL;
            let de0_kj = if morse_3d == 1 {
                Some(
                    (saddle.energy_ha + modes_ts.zpve_hartree
                        - (e_h_beta + h2_sing_opt.energy_ha + modes_h2.zpve_hartree))
                        * HARTREE_TO_KJMOL,
                )
            } else {
                None
            };

            let mut tst_list = Vec::new();
            if morse_3d == 1 {
                // Spin degeneracy ratio for H(2S) + H2(1Sigma) -> H3(2Sigma_u):
                // At B = 0: doublet H3 has g = 2, H has g = 2, H2 has g = 1 -> g_ts / (g_A g_B) = 2 / (2*1) = 1.0!
                // At B > 0: lower Ms = -1/2 Zeeman branch of H3 correlates 1-to-1 with H(ms=-1/2) + H2(Ms=0) -> ratio = 1.0!
                for &temp_k in &[300.0, 1000.0, 5000.0] {
                    tst_list.push(compute_atom_diatom_magnetic_tst(
                        temp_k,
                        e_h_beta,
                        h_mass,
                        h2_sing_opt.energy_ha,
                        &h2_sing_opt.nuclei,
                        &modes_h2,
                        2.0, // homonuclear H2 sigma = 2
                        saddle.energy_ha,
                        &saddle.nuclei,
                        &modes_ts,
                        2.0, // D_inf_h symmetric H3^‡ sigma = 2
                        1.0,
                    ));
                }
            }

            println!(
                "  Doublet H3 B={b_au:.2} th={theta_deg:4.0}: R‡={:.4}, dV‡={dv_kj:.2} kJ/mol, Morse3D={morse_3d}, imag={:?}, kappa={:.4}",
                saddle.parameters[0], modes_ts.imaginary_frequencies_cm1, modes_ts.gyroscopic_kappa
            );

            h3_records.push(H3StationaryRecord {
                b_au,
                theta_deg,
                spin_manifold: "doublet_Ms=-1/2".to_string(),
                geometry_type: "collinear_saddle".to_string(),
                basis: basis_h3.to_string(),
                r_diatom_bohr: h2_sing_opt.parameters[0],
                e_atom_ha: e_h_beta,
                e_diatom_ha: h2_sing_opt.energy_ha,
                r_stationary_bohr: saddle.parameters[0],
                e_stationary_ha: saddle.energy_ha,
                barrier_or_binding_kjmol: dv_kj,
                barrier_zpve_corrected_kjmol: de0_kj,
                morse_index_full_3d: Some(morse_3d),
                qep_real_cm1: modes_ts.real_frequencies_cm1,
                qep_imag_cm1: modes_ts.imaginary_frequencies_cm1,
                bare_imag_cm1: modes_ts.bare_hessian_imag_cm1,
                kappa_gyro: Some(modes_ts.gyroscopic_kappa),
                sum_rule_residual: Some(modes_ts.sum_rule_residual),
                tst_rates: tst_list,
            });
        }

        // Also run `aug-cc-pvtz` (69 spherical AOs) Complex FCI spot-check at B = 0.0, 0.25, 1.0, 2.25 B0 (theta = 0 & 90)!
        if [0.00, 0.25, 1.00, 2.25].contains(&b_au) {
            let b_tz = "aug-cc-pvtz";
            let e_h_tz = eval_fci_energy(&h1, b_tz, AngularBasis::Spherical, &field, 0, 1)?;
            let h2_tz = optimize_minimum_bfgs(
                &[h2_sing_opt.parameters[0]],
                Some(&[(0.7, 2.8)]),
                1.5e-3,
                5e-6,
                15,
                |p| {
                    vec![
                        Nucleus::new(1, [0.0, 0.0, -0.5 * p[0]]),
                        Nucleus::new(1, [0.0, 0.0, 0.5 * p[0]]),
                    ]
                },
                |g| eval_fci_energy(g, b_tz, AngularBasis::Spherical, &field, 1, 1),
            )?;
            for &theta_deg in &[0.0_f64, 90.0] {
                let u = unit_axis(theta_deg);
                // Symmetric collinear R_‡ optimization (1D maximum along symmetric stretch? No: at R12=R23=R,
                // symmetric stretch is a MINIMUM! So minimizing E(R, R) over R locates the exact D_{inf h} collinear saddle!)
                let sym_ts = optimize_minimum_bfgs(
                    &[1.75],
                    Some(&[(1.0, 2.6)]),
                    1.5e-3,
                    5e-6,
                    15,
                    |p| {
                        let r = p[0];
                        vec![
                            Nucleus::new(1, [-r * u[0], -r * u[1], -r * u[2]]),
                            Nucleus::new(1, [0.0, 0.0, 0.0]),
                            Nucleus::new(1, [r * u[0], r * u[1], r * u[2]]),
                        ]
                    },
                    |g| eval_fci_energy(g, b_tz, AngularBasis::Spherical, &field, 1, 2),
                )?;
                let dv_tz = (sym_ts.energy_ha - (e_h_tz + h2_tz.energy_ha)) * HARTREE_TO_KJMOL;
                println!(
                    "  [TZ FCI check] Doublet H3 B={b_au:.2} th={theta_deg:4.0}: R‡={:.4}, dV‡={dv_tz:.2} kJ/mol",
                    sym_ts.parameters[0]
                );
                h3_records.push(H3StationaryRecord {
                    b_au,
                    theta_deg,
                    spin_manifold: "doublet_Ms=-1/2".to_string(),
                    geometry_type: "collinear_saddle_TZ_benchmark".to_string(),
                    basis: b_tz.to_string(),
                    r_diatom_bohr: h2_tz.parameters[0],
                    e_atom_ha: e_h_tz,
                    e_diatom_ha: h2_tz.energy_ha,
                    r_stationary_bohr: sym_ts.parameters[0],
                    e_stationary_ha: sym_ts.energy_ha,
                    barrier_or_binding_kjmol: dv_tz,
                    barrier_zpve_corrected_kjmol: None,
                    morse_index_full_3d: None,
                    qep_real_cm1: vec![],
                    qep_imag_cm1: vec![],
                    bare_imag_cm1: vec![],
                    kappa_gyro: None,
                    sum_rule_residual: None,
                    tst_rates: vec![],
                });
            }
        }

        // --- 1B. Quartet Manifold (Ms = -3/2: n_alpha=0, n_beta=3) ---
        // Optimize perpendicular paramagnetic triplet H2 (theta = 90 deg, Ms = -1):
        let h2_trip_opt = optimize_minimum_bfgs(
            &[if b_au < 0.2 { 4.5 } else { 2.6 / b_au.sqrt().max(0.6) }],
            Some(&[(1.2, 8.0)]),
            2e-3,
            5e-6,
            30,
            |p| {
                vec![
                    Nucleus::new(1, [-0.5 * p[0], 0.0, 0.0]),
                    Nucleus::new(1, [0.5 * p[0], 0.0, 0.0]),
                ]
            },
            |g| eval_fci_energy(g, "un-aug-cc-pvtz", AngularBasis::Cartesian, &field, 0, 2),
        )?;
        let e_h_un = eval_fci_energy(&h1, "un-aug-cc-pvtz", AngularBasis::Cartesian, &field, 0, 1)?;

        // Optimize Equilateral Triangle Quartet ^4H_3 in xy-plane perpendicular to B (`un-aug-cc-pvtz` Cartesian FCI!):
        let tri_perp = optimize_minimum_bfgs(
            &[if b_au < 0.2 { 4.5 } else { 2.6 / b_au.sqrt().max(0.6) }],
            Some(&[(1.2, 8.0)]),
            2e-3,
            5e-6,
            30,
            |p| {
                let r = p[0];
                let rad = r / 3.0_f64.sqrt();
                vec![
                    Nucleus::new(1, [rad, 0.0, 0.0]),
                    Nucleus::new(1, [-0.5 * rad, 0.5 * 3.0_f64.sqrt() * rad, 0.0]),
                    Nucleus::new(1, [-0.5 * rad, -0.5 * 3.0_f64.sqrt() * rad, 0.0]),
                ]
            },
            |g| eval_fci_energy(g, "un-aug-cc-pvtz", AngularBasis::Cartesian, &field, 0, 3),
        )?;

        // Also optimize Linear Perpendicular Quartet ^4H_3 along x-axis (transition state for isomerization / exchange of ^4H_3!):
        let lin_perp_q = optimize_minimum_bfgs(
            &[if b_au < 0.2 { 4.5 } else { 2.6 / b_au.sqrt().max(0.6) }],
            Some(&[(1.2, 8.0)]),
            2e-3,
            5e-6,
            30,
            |p| {
                let r = p[0];
                vec![
                    Nucleus::new(1, [-r, 0.0, 0.0]),
                    Nucleus::new(1, [0.0, 0.0, 0.0]),
                    Nucleus::new(1, [r, 0.0, 0.0]),
                ]
            },
            |g| eval_fci_energy(g, "un-aug-cc-pvtz", AngularBasis::Cartesian, &field, 0, 3),
        )?;

        // At B = 1.0 and 2.25 B0, compute full 9x9 Hessian + Berry QEP on Equilateral Triangle ^4H_3 in `aug-cc-pvdz`
        // to prove Morse index == 0 (true 3D local minimum!)!
        let mut q_morse = None;
        let mut q_real = vec![];
        let mut q_imag = vec![];
        if [1.00, 2.25].contains(&b_au) {
            let tri_dz = optimize_minimum_bfgs(
                &[tri_perp.parameters[0]],
                Some(&[(1.2, 6.0)]),
                2e-3,
                5e-6,
                25,
                |p| {
                    let rad = p[0] / 3.0_f64.sqrt();
                    vec![
                        Nucleus::new(1, [rad, 0.0, 0.0]),
                        Nucleus::new(1, [-0.5 * rad, 0.5 * 3.0_f64.sqrt() * rad, 0.0]),
                        Nucleus::new(1, [-0.5 * rad, -0.5 * 3.0_f64.sqrt() * rad, 0.0]),
                    ]
                },
                |g| eval_fci_energy(g, basis_h3, AngularBasis::Spherical, &field, 0, 3),
            )?;
            let h_q = numerical_hessian(&tri_dz.nuclei, 2e-3, |g| {
                eval_fci_energy(g, basis_h3, AngularBasis::Spherical, &field, 0, 3)
            })?;
            let om_q = compute_scf_berry_curvature(
                &tri_dz.nuclei,
                basis_h3,
                AngularBasis::Spherical,
                &field,
                0,
                3,
                1e-3,
            )?;
            let m_q = solve_magnetic_qep(&tri_dz.nuclei, &h_q, &om_q, &field, 3);
            q_morse = Some(m_q.bare_hessian_imag_cm1.len());
            q_real = m_q.real_frequencies_cm1;
            q_imag = m_q.imaginary_frequencies_cm1;
        }

        // Negative value means BOUND intermediate below H(1s^beta) + ^3H2(perp)!
        let d_tri_vs_h_h2_kj =
            (tri_perp.energy_ha - (e_h_un + h2_trip_opt.energy_ha)) * HARTREE_TO_KJMOL;
        let d_lin_vs_h_h2_kj =
            (lin_perp_q.energy_ha - (e_h_un + h2_trip_opt.energy_ha)) * HARTREE_TO_KJMOL;
        println!(
            "  Quartet ^4H3 (un-aug-cc-pVTZ FCI) B={b_au:.2}: D3h_perp R={:.3} dE(vs H+3H2)={d_tri_vs_h_h2_kj:+.2} kJ/mol | Lin_perp R={:.3} dE={d_lin_vs_h_h2_kj:+.2} kJ/mol",
            tri_perp.parameters[0], lin_perp_q.parameters[0]
        );

        h3_records.push(H3StationaryRecord {
            b_au,
            theta_deg: 90.0,
            spin_manifold: "quartet_Ms=-3/2".to_string(),
            geometry_type: "equilateral_triangle_perp_B".to_string(),
            basis: "un-aug-cc-pvtz".to_string(),
            r_diatom_bohr: h2_trip_opt.parameters[0],
            e_atom_ha: e_h_un,
            e_diatom_ha: h2_trip_opt.energy_ha,
            r_stationary_bohr: tri_perp.parameters[0],
            e_stationary_ha: tri_perp.energy_ha,
            barrier_or_binding_kjmol: d_tri_vs_h_h2_kj,
            barrier_zpve_corrected_kjmol: None,
            morse_index_full_3d: q_morse,
            qep_real_cm1: q_real,
            qep_imag_cm1: q_imag,
            bare_imag_cm1: vec![],
            kappa_gyro: None,
            sum_rule_residual: None,
            tst_rates: vec![],
        });

        h3_records.push(H3StationaryRecord {
            b_au,
            theta_deg: 90.0,
            spin_manifold: "quartet_Ms=-3/2".to_string(),
            geometry_type: "linear_perp_B".to_string(),
            basis: "un-aug-cc-pvtz".to_string(),
            r_diatom_bohr: h2_trip_opt.parameters[0],
            e_atom_ha: e_h_un,
            e_diatom_ha: h2_trip_opt.energy_ha,
            r_stationary_bohr: lin_perp_q.parameters[0],
            e_stationary_ha: lin_perp_q.energy_ha,
            barrier_or_binding_kjmol: d_lin_vs_h_h2_kj,
            barrier_zpve_corrected_kjmol: None,
            morse_index_full_3d: None,
            qep_real_cm1: vec![],
            qep_imag_cm1: vec![],
            bare_imag_cm1: vec![],
            kappa_gyro: None,
            sum_rule_residual: None,
            tst_rates: vec![],
        });
    }

    // 7-image CI-NEB minimum-energy path verification on H + H2 <-> H2 + H at B = 0 and B = 1.0 B0!
    for &b_au in &[0.0_f64, 1.0] {
        let field = MagneticField::along_z(b_au);
        let r_asym = if b_au == 0.0 { 1.41 } else { 1.25 };
        let (path, energies, ci_idx) = climbing_image_neb(
            &[r_asym, 4.2],
            &[4.2, r_asym],
            7,
            0.05,
            2e-3,
            35,
            |p| {
                let (r12, r23) = (p[0], p[1]);
                let z1 = -(2.0 * r12 + r23) / 3.0;
                let z2 = (r12 - r23) / 3.0;
                let z3 = (r12 + 2.0 * r23) / 3.0;
                vec![
                    Nucleus::new(1, [0.0, 0.0, z1]),
                    Nucleus::new(1, [0.0, 0.0, z2]),
                    Nucleus::new(1, [0.0, 0.0, z3]),
                ]
            },
            |g| eval_fci_energy(g, basis_h3, AngularBasis::Spherical, &field, 1, 2),
        )?;
        let e_ref = energies[0].min(energies[6]);
        let rel_kj: Vec<f64> = energies.iter().map(|&e| (e - e_ref) * HARTREE_TO_KJMOL).collect();
        neb_records.push(NebProfileRecord {
            b_au,
            theta_deg: 0.0,
            basis: basis_h3.to_string(),
            images_r12_r23: path.into_iter().map(|v| [v[0], v[1]]).collect(),
            energies_rel_kjmol: rel_kj,
            climbing_image_idx: ci_idx,
        });
    }

    // =========================================================================
    // 2. HeH+ + H <-> [He-H-H]+ <-> He + H2+ (2 electrons, Exact Complex FCI in `cc-pvtz`)
    // =========================================================================
    println!("=== [2/5] Computing HeH+ + H <-> He + H2+ Proton-Transfer Energetics ===");
    let mut heh2p_records = Vec::new();
    for &b_au in &[0.0_f64, 0.2, 0.5, 1.0] {
        let field = MagneticField::along_z(b_au);
        let he1 = [Nucleus::new(2, [0.0, 0.0, 0.0])];
        let h1 = [Nucleus::new(1, [0.0, 0.0, 0.0])];
        let e_h = eval_fci_energy(&h1, "cc-pvtz", AngularBasis::Spherical, &field, 0, 1)?;
        let e_he_s = eval_fci_energy(&he1, "cc-pvtz", AngularBasis::Spherical, &field, 1, 1)?;
        let e_he_t = eval_fci_energy(&he1, "cc-pvtz", AngularBasis::Spherical, &field, 0, 2)?;

        let hehp_s = optimize_minimum_bfgs(
            &[1.46],
            Some(&[(0.9, 3.0)]),
            1.5e-3,
            1e-5,
            25,
            |p| vec![Nucleus::new(2, [0.0, 0.0, 0.0]), Nucleus::new(1, [0.0, 0.0, p[0]])],
            |g| eval_fci_energy(g, "cc-pvtz", AngularBasis::Spherical, &field, 1, 1),
        )?;
        let h2p = optimize_minimum_bfgs(
            &[2.0],
            Some(&[(1.0, 3.5)]),
            1.5e-3,
            1e-5,
            25,
            |p| {
                vec![
                    Nucleus::new(1, [0.0, 0.0, -0.5 * p[0]]),
                    Nucleus::new(1, [0.0, 0.0, 0.5 * p[0]]),
                ]
            },
            |g| eval_fci_energy(g, "cc-pvtz", AngularBasis::Spherical, &field, 0, 1),
        )?;

        // Singlet [He-H-H]+ ion-dipole intermediate along B (theta = 0):
        let comp_s = optimize_minimum_bfgs(
            &[1.60, 2.10],
            Some(&[(1.0, 4.5), (1.0, 4.5)]),
            2e-3,
            2e-5,
            30,
            |p| {
                vec![
                    Nucleus::new(2, [0.0, 0.0, 0.0]),
                    Nucleus::new(1, [0.0, 0.0, p[0]]),
                    Nucleus::new(1, [0.0, 0.0, p[0] + p[1]]),
                ]
            },
            |g| eval_fci_energy(g, "cc-pvtz", AngularBasis::Spherical, &field, 1, 1),
        )?;

        let e_react_s = hehp_s.energy_ha + e_h;
        let e_prod_s = e_he_s + h2p.energy_ha;
        heh2p_records.push(HeH2PlusRecord {
            b_au,
            theta_deg: 0.0,
            spin_manifold: "singlet_Ms=0".to_string(),
            e_hehp_plus_h_ha: e_react_s,
            e_he_plus_h2p_ha: e_prod_s,
            reaction_delta_e_kjmol: (e_prod_s - e_react_s) * HARTREE_TO_KJMOL,
            r_he_h_complex_bohr: comp_s.parameters[0],
            r_h_h_complex_bohr: comp_s.parameters[1],
            e_stationary_ha: comp_s.energy_ha,
            rel_to_hehp_h_kjmol: (comp_s.energy_ha - e_react_s) * HARTREE_TO_KJMOL,
        });

        // Triplet [He-H-H]+ (Ms = -1: 0 alpha, 2 beta) perpendicular to B (theta = 90):
        let comp_t = optimize_minimum_bfgs(
            &[2.20, 2.20],
            Some(&[(1.1, 5.0), (1.1, 5.0)]),
            2e-3,
            2e-5,
            30,
            |p| {
                vec![
                    Nucleus::new(2, [0.0, 0.0, 0.0]),
                    Nucleus::new(1, [p[0], 0.0, 0.0]),
                    Nucleus::new(1, [p[0] + p[1], 0.0, 0.0]),
                ]
            },
            |g| eval_fci_energy(g, "cc-pvtz", AngularBasis::Spherical, &field, 0, 2),
        )?;
        let e_prod_t = e_he_t + h2p.energy_ha;
        heh2p_records.push(HeH2PlusRecord {
            b_au,
            theta_deg: 90.0,
            spin_manifold: "triplet_Ms=-1".to_string(),
            e_hehp_plus_h_ha: e_react_s,
            e_he_plus_h2p_ha: e_prod_t,
            reaction_delta_e_kjmol: (e_prod_t - e_react_s) * HARTREE_TO_KJMOL,
            r_he_h_complex_bohr: comp_t.parameters[0],
            r_h_h_complex_bohr: comp_t.parameters[1],
            e_stationary_ha: comp_t.energy_ha,
            rel_to_hehp_h_kjmol: (comp_t.energy_ha - e_prod_t) * HARTREE_TO_KJMOL,
        });
    }

    // =========================================================================
    // 3. H4 Isomers & Bimolecular H2 + H2 <-> H4 Exchange Saddle (Exact Complex FCI in `cc-pvdz`)
    // =========================================================================
    println!("=== [3/5] Computing H4 Isomerism & H2 + H2 Exchange across Singlet/Triplet/Quintet ===");
    let mut h4_records = Vec::new();
    for &b_au in &[0.0_f64, 0.2, 0.5, 1.0, 2.0] {
        let field = MagneticField::along_z(b_au);
        let h2_s = optimize_minimum_bfgs(
            &[1.40],
            Some(&[(0.7, 3.0)]),
            2e-3,
            1e-5,
            25,
            |p| {
                vec![
                    Nucleus::new(1, [0.0, 0.0, -0.5 * p[0]]),
                    Nucleus::new(1, [0.0, 0.0, 0.5 * p[0]]),
                ]
            },
            |g| eval_fci_energy(g, "cc-pvdz", AngularBasis::Spherical, &field, 1, 1),
        )?;
        let h2_t = optimize_minimum_bfgs(
            &[if b_au < 0.2 { 4.5 } else { 2.5 / b_au.sqrt().max(0.6) }],
            Some(&[(1.0, 7.0)]),
            2e-3,
            1e-5,
            25,
            |p| {
                vec![
                    Nucleus::new(1, [-0.5 * p[0], 0.0, 0.0]),
                    Nucleus::new(1, [0.5 * p[0], 0.0, 0.0]),
                ]
            },
            |g| eval_fci_energy(g, "cc-pvdz", AngularBasis::Spherical, &field, 0, 2),
        )?;

        for &(label, ms, na, nb, e_2h2) in &[
            ("singlet", 0_i32, 2usize, 2usize, 2.0 * h2_s.energy_ha),
            ("triplet", -1_i32, 1usize, 3usize, h2_s.energy_ha + h2_t.energy_ha),
            ("quintet", -2_i32, 0usize, 4usize, 2.0 * h2_t.energy_ha),
        ] {
            // 1. Planar Square D_4h in xy-plane (perp to B): side length R -> vertices (+-R/2, +-R/2, 0)
            let sq = optimize_minimum_bfgs(
                &[2.2],
                Some(&[(1.0, 6.0)]),
                2e-3,
                2e-5,
                25,
                |p| {
                    let h = 0.5 * p[0];
                    vec![
                        Nucleus::new(1, [-h, -h, 0.0]),
                        Nucleus::new(1, [h, -h, 0.0]),
                        Nucleus::new(1, [h, h, 0.0]),
                        Nucleus::new(1, [-h, h, 0.0]),
                    ]
                },
                |g| eval_fci_energy(g, "cc-pvdz", AngularBasis::Spherical, &field, na, nb),
            )?;

            // 2. Planar Rhombus D_2h in xy-plane: diagonals (2*a, 2*b)
            let rh = optimize_minimum_bfgs(
                &[1.6, 2.4],
                Some(&[(0.7, 5.5), (0.7, 5.5)]),
                2e-3,
                3e-5,
                25,
                |p| {
                    vec![
                        Nucleus::new(1, [p[0], 0.0, 0.0]),
                        Nucleus::new(1, [-p[0], 0.0, 0.0]),
                        Nucleus::new(1, [0.0, p[1], 0.0]),
                        Nucleus::new(1, [0.0, -p[1], 0.0]),
                    ]
                },
                |g| eval_fci_energy(g, "cc-pvdz", AngularBasis::Spherical, &field, na, nb),
            )?;

            // 3. Linear chain parallel to B (z-axis, uniform spacing R):
            let lp = optimize_minimum_bfgs(
                &[1.8],
                Some(&[(0.8, 5.5)]),
                2e-3,
                2e-5,
                25,
                |p| {
                    let r = p[0];
                    vec![
                        Nucleus::new(1, [0.0, 0.0, -1.5 * r]),
                        Nucleus::new(1, [0.0, 0.0, -0.5 * r]),
                        Nucleus::new(1, [0.0, 0.0, 0.5 * r]),
                        Nucleus::new(1, [0.0, 0.0, 1.5 * r]),
                    ]
                },
                |g| eval_fci_energy(g, "cc-pvdz", AngularBasis::Spherical, &field, na, nb),
            )?;

            // 4. Linear chain perpendicular to B (x-axis, uniform spacing R):
            let lx = optimize_minimum_bfgs(
                &[2.2],
                Some(&[(0.9, 5.5)]),
                2e-3,
                2e-5,
                25,
                |p| {
                    let r = p[0];
                    vec![
                        Nucleus::new(1, [-1.5 * r, 0.0, 0.0]),
                        Nucleus::new(1, [-0.5 * r, 0.0, 0.0]),
                        Nucleus::new(1, [0.5 * r, 0.0, 0.0]),
                        Nucleus::new(1, [1.5 * r, 0.0, 0.0]),
                    ]
                },
                |g| eval_fci_energy(g, "cc-pvdz", AngularBasis::Spherical, &field, na, nb),
            )?;

            println!(
                "  H4 {label:7} B={b_au:.1}: Sq_perp={:+.1} kJ/mol, Rhomb={:+.1}, Lin_para={:+.1}, Lin_perp={:+.1}",
                (sq.energy_ha - e_2h2) * HARTREE_TO_KJMOL,
                (rh.energy_ha - e_2h2) * HARTREE_TO_KJMOL,
                (lp.energy_ha - e_2h2) * HARTREE_TO_KJMOL,
                (lx.energy_ha - e_2h2) * HARTREE_TO_KJMOL,
            );

            h4_records.push(H4IsomerRecord {
                b_au,
                spin_manifold: label.to_string(),
                ms,
                e_two_h2_ref_ha: e_2h2,
                square_perp_r_bohr: sq.parameters[0],
                square_perp_e_ha: sq.energy_ha,
                square_rel_2h2_kjmol: (sq.energy_ha - e_2h2) * HARTREE_TO_KJMOL,
                rhombus_perp_params: [rh.parameters[0], rh.parameters[1]],
                rhombus_perp_e_ha: rh.energy_ha,
                rhombus_rel_2h2_kjmol: (rh.energy_ha - e_2h2) * HARTREE_TO_KJMOL,
                linear_para_r_bohr: lp.parameters[0],
                linear_para_e_ha: lp.energy_ha,
                linear_para_rel_2h2_kjmol: (lp.energy_ha - e_2h2) * HARTREE_TO_KJMOL,
                linear_perp_r_bohr: lx.parameters[0],
                linear_perp_e_ha: lx.energy_ha,
                linear_perp_rel_2h2_kjmol: (lx.energy_ha - e_2h2) * HARTREE_TO_KJMOL,
            });
        }
    }

    // =========================================================================
    // 4. Paramagnetic Helium Clusters He3 (Ms = -3) & He4 (Ms = -4) in `un-aug-cc-pvdz`
    // =========================================================================
    println!("=== [4/5] Computing Paramagnetic He3 and He4 Clusters ===");
    let mut he_clusters = Vec::new();
    for &b_au in &[0.5_f64, 0.8, 1.0, 1.5, 2.0] {
        let field = MagneticField::along_z(b_au);
        let he1 = [Nucleus::new(2, [0.0, 0.0, 0.0])];
        let e_he_t = eval_uhf_energy(&he1, "un-aug-cc-pvdz", AngularBasis::Spherical, &field, 0, 2)?;

        // He3 Equilateral Triangle in xy-plane (Ms = -3: 0 alpha, 6 beta):
        let he3_tri = optimize_minimum_bfgs(
            &[3.4 / b_au.sqrt().max(0.7)],
            Some(&[(1.5, 6.5)]),
            3e-3,
            3e-5,
            25,
            |p| {
                let rad = p[0] / 3.0_f64.sqrt();
                vec![
                    Nucleus::new(2, [rad, 0.0, 0.0]),
                    Nucleus::new(2, [-0.5 * rad, 0.5 * 3.0_f64.sqrt() * rad, 0.0]),
                    Nucleus::new(2, [-0.5 * rad, -0.5 * 3.0_f64.sqrt() * rad, 0.0]),
                ]
            },
            |g| eval_uhf_energy(g, "un-aug-cc-pvdz", AngularBasis::Spherical, &field, 0, 6),
        )?;
        he_clusters.push(HeliumClusterRecord {
            species: "He3_septet_Ms=-3".to_string(),
            b_au,
            geometry: "D3h_perp_B".to_string(),
            method_and_basis: "UHF/un-aug-cc-pvdz".to_string(),
            r_opt_bohr: he3_tri.parameters[0],
            e_cluster_ha: he3_tri.energy_ha,
            e_atoms_ha: 3.0 * e_he_t,
            binding_de_kjmol: (3.0 * e_he_t - he3_tri.energy_ha) * HARTREE_TO_KJMOL,
        });

        // He3 Linear parallel to B:
        let he3_para = optimize_minimum_bfgs(
            &[3.2 / b_au.sqrt().max(0.7)],
            Some(&[(1.5, 6.5)]),
            3e-3,
            3e-5,
            25,
            |p| {
                let r = p[0];
                vec![
                    Nucleus::new(2, [0.0, 0.0, -r]),
                    Nucleus::new(2, [0.0, 0.0, 0.0]),
                    Nucleus::new(2, [0.0, 0.0, r]),
                ]
            },
            |g| eval_uhf_energy(g, "un-aug-cc-pvdz", AngularBasis::Spherical, &field, 0, 6),
        )?;
        he_clusters.push(HeliumClusterRecord {
            species: "He3_septet_Ms=-3".to_string(),
            b_au,
            geometry: "linear_para_B".to_string(),
            method_and_basis: "UHF/un-aug-cc-pvdz".to_string(),
            r_opt_bohr: he3_para.parameters[0],
            e_cluster_ha: he3_para.energy_ha,
            e_atoms_ha: 3.0 * e_he_t,
            binding_de_kjmol: (3.0 * e_he_t - he3_para.energy_ha) * HARTREE_TO_KJMOL,
        });

        // He4 Planar Square in xy-plane (Ms = -4: 0 alpha, 8 beta):
        let he4_sq = optimize_minimum_bfgs(
            &[3.5 / b_au.sqrt().max(0.7)],
            Some(&[(1.5, 6.5)]),
            3e-3,
            3e-5,
            25,
            |p| {
                let h = 0.5 * p[0];
                vec![
                    Nucleus::new(2, [-h, -h, 0.0]),
                    Nucleus::new(2, [h, -h, 0.0]),
                    Nucleus::new(2, [h, h, 0.0]),
                    Nucleus::new(2, [-h, h, 0.0]),
                ]
            },
            |g| eval_uhf_energy(g, "un-aug-cc-pvdz", AngularBasis::Spherical, &field, 0, 8),
        )?;
        he_clusters.push(HeliumClusterRecord {
            species: "He4_nonet_Ms=-4".to_string(),
            b_au,
            geometry: "D4h_square_perp_B".to_string(),
            method_and_basis: "UHF/un-aug-cc-pvdz".to_string(),
            r_opt_bohr: he4_sq.parameters[0],
            e_cluster_ha: he4_sq.energy_ha,
            e_atoms_ha: 4.0 * e_he_t,
            binding_de_kjmol: (4.0 * e_he_t - he4_sq.energy_ha) * HARTREE_TO_KJMOL,
        });
    }

    // =========================================================================
    // 5. High-Spin Carbon Clusters Above 0.1 B0 (C2, C3, C2H in `cc-pvdz`, Survey Gap 4.4)
    // =========================================================================
    println!("=== [5/5] Computing High-Spin Carbon Species C2, C3, C2H (0 to 1.0 B0) ===");
    let mut carbon_records = Vec::new();
    for &b_au in &[0.0_f64, 0.2, 0.5, 1.0] {
        let field = MagneticField::along_z(b_au);
        let c1 = [Nucleus::new(6, [0.0, 0.0, 0.0])];
        let h1 = [Nucleus::new(1, [0.0, 0.0, 0.0])];
        let e_h = eval_uhf_energy(&h1, "cc-pvdz", AngularBasis::Spherical, &field, 0, 1)?;

        // Ground-state C atom across Ms = 0 (3,3), -1 (2,4), -2 (1,5):
        let mut e_c_ground = f64::INFINITY;
        for &(na, nb) in &[(3, 3), (2, 4), (1, 5)] {
            if let Ok(ec) = eval_uhf_energy(&c1, "cc-pvdz", AngularBasis::Spherical, &field, na, nb) {
                e_c_ground = e_c_ground.min(ec);
            }
        }

        // C2 (12 electrons) across Ms = 0 (6,6), -2 (4,8), -4 (2,10) in parallel & perpendicular orientations:
        for &(na, nb, ms) in &[(6usize, 6usize, 0.0_f64), (4, 8, -2.0), (2, 10, -4.0)] {
            for &(geom_lbl, axis) in &[("parallel_B", [0.0, 0.0, 1.0]), ("perp_B", [1.0, 0.0, 0.0])] {
                if let Ok(opt) = optimize_minimum_bfgs(
                    &[2.45],
                    Some(&[(1.6, 5.0)]),
                    3e-3,
                    5e-5,
                    22,
                    |p| {
                        let h = 0.5 * p[0];
                        vec![
                            Nucleus::new(6, [-h * axis[0], -h * axis[1], -h * axis[2]]),
                            Nucleus::new(6, [h * axis[0], h * axis[1], h * axis[2]]),
                        ]
                    },
                    |g| eval_uhf_energy(g, "cc-pvdz", AngularBasis::Spherical, &field, na, nb),
                ) {
                    let de_kj = (2.0 * e_c_ground - opt.energy_ha) * HARTREE_TO_KJMOL;
                    println!(
                        "  C2 B={b_au:.1} Ms={ms:+.0} {geom_lbl:10}: R={:.3} a0, De(vs 2C_gs)={de_kj:+.1} kJ/mol",
                        opt.parameters[0]
                    );
                    carbon_records.push(CarbonClusterRecord {
                        species: "C2".to_string(),
                        b_au,
                        ms,
                        geometry: geom_lbl.to_string(),
                        r_opt_bohr: opt.parameters[0],
                        energy_uhf_ha: opt.energy_ha,
                        e_atoms_lowest_ha: 2.0 * e_c_ground,
                        binding_vs_ground_atoms_kjmol: de_kj,
                        binding_ev: (2.0 * e_c_ground - opt.energy_ha) * HARTREE_TO_EV,
                    });
                }
            }
        }

        // C3 (18 electrons) across Ms = 0 (9,9), -2 (7,11), -4 (5,13), -6 (3,15):
        // Compare Linear parallel B, Linear perp B, and Equilateral Triangle D_3h perp B!
        for &(na, nb, ms) in &[
            (9usize, 9usize, 0.0_f64),
            (7, 11, -2.0),
            (5, 13, -4.0),
            (3, 15, -6.0),
        ] {
            // Linear parallel B:
            if let Ok(opt_lp) = optimize_minimum_bfgs(
                &[2.50],
                Some(&[(1.7, 5.0)]),
                3e-3,
                1e-4,
                20,
                |p| {
                    vec![
                        Nucleus::new(6, [0.0, 0.0, -p[0]]),
                        Nucleus::new(6, [0.0, 0.0, 0.0]),
                        Nucleus::new(6, [0.0, 0.0, p[0]]),
                    ]
                },
                |g| eval_uhf_energy(g, "cc-pvdz", AngularBasis::Spherical, &field, na, nb),
            ) {
                carbon_records.push(CarbonClusterRecord {
                    species: "C3".to_string(),
                    b_au,
                    ms,
                    geometry: "linear_para_B".to_string(),
                    r_opt_bohr: opt_lp.parameters[0],
                    energy_uhf_ha: opt_lp.energy_ha,
                    e_atoms_lowest_ha: 3.0 * e_c_ground,
                    binding_vs_ground_atoms_kjmol: (3.0 * e_c_ground - opt_lp.energy_ha)
                        * HARTREE_TO_KJMOL,
                    binding_ev: (3.0 * e_c_ground - opt_lp.energy_ha) * HARTREE_TO_EV,
                });
            }

            // Equilateral triangle D_3h in xy-plane (perp to B):
            if let Ok(opt_tri) = optimize_minimum_bfgs(
                &[2.65],
                Some(&[(1.7, 5.2)]),
                3e-3,
                1e-4,
                20,
                |p| {
                    let rad = p[0] / 3.0_f64.sqrt();
                    vec![
                        Nucleus::new(6, [rad, 0.0, 0.0]),
                        Nucleus::new(6, [-0.5 * rad, 0.5 * 3.0_f64.sqrt() * rad, 0.0]),
                        Nucleus::new(6, [-0.5 * rad, -0.5 * 3.0_f64.sqrt() * rad, 0.0]),
                    ]
                },
                |g| eval_uhf_energy(g, "cc-pvdz", AngularBasis::Spherical, &field, na, nb),
            ) {
                let de_kj = (3.0 * e_c_ground - opt_tri.energy_ha) * HARTREE_TO_KJMOL;
                println!(
                    "  C3 B={b_au:.1} Ms={ms:+.0} D3h_perp  : R={:.3} a0, De(vs 3C_gs)={de_kj:+.1} kJ/mol",
                    opt_tri.parameters[0]
                );
                carbon_records.push(CarbonClusterRecord {
                    species: "C3".to_string(),
                    b_au,
                    ms,
                    geometry: "D3h_triangle_perp_B".to_string(),
                    r_opt_bohr: opt_tri.parameters[0],
                    energy_uhf_ha: opt_tri.energy_ha,
                    e_atoms_lowest_ha: 3.0 * e_c_ground,
                    binding_vs_ground_atoms_kjmol: de_kj,
                    binding_ev: (3.0 * e_c_ground - opt_tri.energy_ha) * HARTREE_TO_EV,
                });
            }
        }

        // C2H radical (13 electrons) across Ms = -0.5 (6,7), -2.5 (4,9), -4.5 (2,11):
        for &(na, nb, ms) in &[(6usize, 7usize, -0.5_f64), (4, 9, -2.5), (2, 11, -4.5)] {
            for &(geom_lbl, axis) in &[("linear_para_B", [0.0, 0.0, 1.0]), ("linear_perp_B", [1.0, 0.0, 0.0])] {
                if let Ok(opt_c2h) = optimize_minimum_bfgs(
                    &[2.35, 2.05],
                    Some(&[(1.6, 4.8), (1.4, 4.5)]),
                    3e-3,
                    1e-4,
                    20,
                    |p| {
                        let (rcc, rch) = (p[0], p[1]);
                        vec![
                            Nucleus::new(6, [-0.5 * rcc * axis[0], 0.0, -0.5 * rcc * axis[2]]),
                            Nucleus::new(6, [0.5 * rcc * axis[0], 0.0, 0.5 * rcc * axis[2]]),
                            Nucleus::new(1, [(0.5 * rcc + rch) * axis[0], 0.0, (0.5 * rcc + rch) * axis[2]]),
                        ]
                    },
                    |g| eval_uhf_energy(g, "cc-pvdz", AngularBasis::Spherical, &field, na, nb),
                ) {
                    let e_atoms = 2.0 * e_c_ground + e_h;
                    carbon_records.push(CarbonClusterRecord {
                        species: "C2H".to_string(),
                        b_au,
                        ms,
                        geometry: geom_lbl.to_string(),
                        r_opt_bohr: opt_c2h.parameters[0],
                        energy_uhf_ha: opt_c2h.energy_ha,
                        e_atoms_lowest_ha: e_atoms,
                        binding_vs_ground_atoms_kjmol: (e_atoms - opt_c2h.energy_ha) * HARTREE_TO_KJMOL,
                        binding_ev: (e_atoms - opt_c2h.energy_ha) * HARTREE_TO_EV,
                    });
                }
            }
        }
    }

    let out = IntermediateStudyOutput {
        h3_reactions_and_intermediates: h3_records,
        h3_ci_neb_paths: neb_records,
        heh2_plus_proton_transfer: heh2p_records,
        h4_isomers_and_exchange: h4_records,
        helium_paramagnetic_clusters: he_clusters,
        high_spin_carbon_clusters: carbon_records,
    };

    let json = serde_json::to_string_pretty(&out).map_err(|e| e.to_string())?;
    fs::write("results/intermediate_reactions.json", json).map_err(|e| e.to_string())?;
    println!("=== Wrote results/intermediate_reactions.json successfully! ===");
    Ok(())
}
