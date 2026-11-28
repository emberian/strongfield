//! Freed full-6D H + H2 <-> H3^+ FCI reaction-barrier study:
//! 1. Exact complex FCI (un-aug-cc-pvtz, 69 AOs; aug-cc-pvtz comparison) saddle
//!    searches in the translation-free 6D Jacobi space (orientation of the whole
//!    H3 axis relative to B is a real degree of freedom at B > 0), from seeds at
//!    theta_0 in {0,30,45,60,90} deg with genuine out-of-plane bend perturbations.
//! 2. QEP Berry-screened normal modes, ZPVE-corrected barriers, Magnetic-TST rates.
//! 3. Direct Berry-Lorentz trajectory test of kappa_mag = lambda/omega_b on (a) the
//!    exact quadratic saddle model and (b) an Eckart-Morse model fitted to the FCI
//!    saddle, N >= 50,000 trajectories.
//! 4. Spin-crossing seams: FCI doublet (1,2) vs quartet (0,3) H3 and singlet (1,1)
//!    vs triplet (0,2) He2; two-spinor SO coupling + Landau-Zener probabilities.

use serde::Serialize;
use std::fs;
use strongfield::basis::{
    default_nuclear_mass_au, AngularBasis, BasisSet, MagneticField, Nucleus, HARTREE_TO_KJMOL,
};
use strongfield::fci::run_fci;
use strongfield::integrals::compute_molecular_integrals;
use strongfield::reactions::{
    compute_atom_diatom_magnetic_tst, flux_transmission_mc, jacobi_seed_hhh,
    locate_saddle_eigenvector_following, optimize_minimum_bfgs, nuclei_to_jacobi,
    FluxTrajectoryConfig, BimolecularMagneticTst,
};
use strongfield::spin_crossing::{
    ao_atom_centered_l, fci_spin_flip_coupling, landau_zener, so_spin_flip_mo_matrix,
    thermal_mean_rel_speed_au,
};
use strongfield::vibrations::{
    compute_scf_berry_curvature, numerical_hessian, solve_magnetic_qep,
};
use nalgebra::DMatrix;

fn eval_fci(
    nuclei: &[Nucleus],
    basis_name: &str,
    angular: AngularBasis,
    field: &MagneticField,
    na: usize,
    nb: usize,
) -> Result<f64, String> {
    let basis = BasisSet::build(nuclei, basis_name, field, angular)?;
    let ints = compute_molecular_integrals(&basis, nuclei, field, 1e-13);
    let fci = run_fci(&ints, na, nb, field, 1, 1e-10, None)?;
    Ok(fci.energies_total[0])
}

#[derive(Debug, Clone, Serialize)]
struct SaddleRec {
    b_au: f64,
    seed_theta_deg: f64,
    seed_bend_deg: f64,
    spin_manifold: String,
    basis: String,
    converged: bool,
    morse_index_reduced: usize,
    morse_index_full_3d: Option<usize>,
    r12_bohr: f64,
    r23_bohr: f64,
    r13_bohr: f64,
    bond_angle_deg: f64,
    axis_theta_deg: f64,
    axis_phi_deg: f64,
    e_ts_ha: f64,
    delta_v_kjmol: f64,
    delta_e0_kjmol: Option<f64>,
    qep_real_cm1: Vec<f64>,
    qep_imag_cm1: Vec<f64>,
    bare_imag_cm1: Vec<f64>,
    kappa_gyro: Option<f64>,
    sum_rule_residual: Option<f64>,
    tst_rates: Vec<BimolecularMagneticTst>,
}

#[derive(Debug, Serialize)]
struct TrajRec {
    model: String,
    n_trajectories: usize,
    kappa_traj: f64,
    kappa_stderr: f64,
    lambda_qep: f64,
    omega_b: f64,
    kappa_predicted: f64,
    abs_deviation: f64,
}

#[derive(Debug, Serialize)]
struct SpinCrossingRec {
    system: String,
    b_au: f64,
    seam_param: f64,
    e_low_ha: f64,
    e_high_ha: f64,
    gap_ha: f64,
    v_so_ha: f64,
    delta_f_ha_per_bohr: f64,
    lz_prob: Vec<(f64, f64)>, // (T_K, P_spin_flip)
    mean_rel_speed_au: Vec<f64>,
}

#[derive(Debug, Serialize)]
struct StudyOut {
    doublet_saddles: Vec<SaddleRec>,
    quartet_records: Vec<SaddleRec>,
    trajectory_tests: Vec<TrajRec>,
    spin_crossings: Vec<SpinCrossingRec>,
    basis_comparison: Vec<SaddleRec>,
}

fn geom_stats(nuc: &[Nucleus]) -> (f64, f64, f64, f64, f64, f64) {
    let d = |a: usize, b: usize| {
        ((nuc[a].position[0] - nuc[b].position[0]).powi(2)
            + (nuc[a].position[1] - nuc[b].position[1]).powi(2)
            + (nuc[a].position[2] - nuc[b].position[2]).powi(2))
        .sqrt()
    };
    let r12 = d(0, 1);
    let r23 = d(1, 2);
    let r13 = d(0, 2);
    // angle at atom 2 (middle of chain ordering used by jacobi_seed_hhh: 1-2-3)
    let v1 = [
        nuc[0].position[0] - nuc[1].position[0],
        nuc[0].position[1] - nuc[1].position[1],
        nuc[0].position[2] - nuc[1].position[2],
    ];
    let v2 = [
        nuc[2].position[0] - nuc[1].position[0],
        nuc[2].position[1] - nuc[1].position[1],
        nuc[2].position[2] - nuc[1].position[2],
    ];
    let cosang = (v1[0] * v2[0] + v1[1] * v2[1] + v1[2] * v2[2]) / (r12 * r23);
    let angle = cosang.clamp(-1.0, 1.0).acos().to_degrees();
    let jac = nuclei_to_jacobi(nuc);
    let axis_th = jac[1].to_degrees();
    let axis_ph = jac[2].to_degrees();
    (r12, r23, r13, angle, axis_th, axis_ph)
}

fn fci_modes(
    nuc: &[Nucleus],
    basis_name: &str,
    field: &MagneticField,
    na: usize,
    nb: usize,
) -> Result<strongfield::vibrations::MagneticNormalModes, String> {
    let hess = numerical_hessian(nuc, 2e-3, |g| {
        eval_fci(g, basis_name, AngularBasis::Spherical, field, na, nb)
    })?;
    let om = compute_scf_berry_curvature(
        nuc, basis_name, AngularBasis::Spherical, field, na, nb, 1e-3,
    )?;
    solve_magnetic_qep(nuc, &hess, &om, field, nuc.len())
}

fn main() -> Result<(), String> {
    fs::create_dir_all("results").map_err(|e| e.to_string())?;
    let h_mass = default_nuclear_mass_au(1);
    let b_grid = [0.0_f64, 0.10, 0.25, 0.50, 1.00, 1.50, 2.25];
    let basis_fci = "un-aug-cc-pvtz";
    let basis_cmp = "aug-cc-pvtz";
    let temps = [300.0_f64, 1000.0, 5000.0];
    let mut out = StudyOut {
        doublet_saddles: vec![],
        quartet_records: vec![],
        trajectory_tests: vec![],
        spin_crossings: vec![],
        basis_comparison: vec![],
    };

    for &b_au in &b_grid {
        let field = MagneticField::along_z(b_au);
        let h1 = [Nucleus::new(1, [0.0, 0.0, 0.0])];
        let e_h = eval_fci(&h1, basis_fci, AngularBasis::Spherical, &field, 0, 1)?;

        // Singlet H2 reactant: optimize R (axis || B is the energetic minimum).
        let h2opt = optimize_minimum_bfgs(
            &[1.40],
            Some(&[(0.7, 3.5)]),
            1e-3,
            1e-6,
            30,
            |p| {
                vec![
                    Nucleus::new(1, [0.0, 0.0, -0.5 * p[0]]),
                    Nucleus::new(1, [0.0, 0.0, 0.5 * p[0]]),
                ]
            },
            |g| eval_fci(g, basis_fci, AngularBasis::Spherical, &field, 1, 1),
        )?;
        let e_h2 = h2opt.energy_ha;
        let modes_h2 = fci_modes(&h2opt.nuclei, basis_fci, &field, 1, 1)?;
        println!("B={b_au}: E_H={e_h:.6} E_H2={e_h2:.6} R_H2={:.4}", h2opt.parameters[0]);

        let mut traj_model: Option<(nalgebra::DMatrix<f64>, nalgebra::DMatrix<f64>, Vec<f64>, f64)> = None;
        let mut best_ts_e = f64::INFINITY;
        // ---- Doublet H3 saddle (1,2): freed 6D Jacobi P-RFO from tilted seeds ----
        for &th_deg in &[0.0_f64, 30.0, 45.0, 60.0, 90.0] {
            for &bend_deg in &[0.5_f64, 2.0] {
                let x0 = jacobi_seed_hhh(1.50, 1.90, th_deg, bend_deg);
                let eval = |g: &[Nucleus]| {
                    eval_fci(g, basis_fci, AngularBasis::Spherical, &field, 1, 2)
                };
                let res = locate_saddle_eigenvector_following(
                    &x0, 1e-3, 5e-5, 60, 0.10,
                    |p| strongfield::reactions::triatomic_jacobi_geometry(p, 1),
                    eval,
                );
                match res {
                    Ok(sad) => {
                        let modes = fci_modes(&sad.nuclei, basis_fci, &field, 1, 2)?;
                        if b_au == 1.0 && sad.morse_index_reduced == 1 && sad.energy_ha < best_ts_e {
                            best_ts_e = sad.energy_ha;
                            let mut masses = Vec::new();
                            for n in &sad.nuclei { for _ in 0..3 { masses.push(n.mass_au); } }
                            let dim = masses.len();
                            let mut h_mw = DMatrix::<f64>::zeros(dim, dim);
                            let mut o_mw = DMatrix::<f64>::zeros(dim, dim);
                            for a in 0..dim { for b in 0..dim {
                                h_mw[(a,b)] = modes.hessian[(a,b)] / (masses[a]*masses[b]).sqrt();
                                o_mw[(a,b)] = modes.omega_total[(a,b)] / (masses[a]*masses[b]).sqrt();
                            } }
                            traj_model = Some((h_mw, o_mw, masses, sad.energy_ha - e_h - e_h2));
                        }
                        let dv_ha = sad.energy_ha - e_h - e_h2;
                        let de0_ha = dv_ha + modes.zpve_hartree - modes_h2.zpve_hartree;
                        let n_imag: usize = modes
                            .bare_hessian_imag_cm1
                            .iter()
                            .filter(|w| **w > 30.0)
                            .count();
                        let (r12, r23, r13, ang, ath, aph) = geom_stats(&sad.nuclei);
                        let tst: Vec<BimolecularMagneticTst> = temps
                            .iter()
                            .map(|&t| {
                                compute_atom_diatom_magnetic_tst(
                                    t, e_h, h_mass, e_h2, &h2opt.nuclei, &modes_h2, 2.0,
                                    sad.energy_ha, &sad.nuclei, &modes, 2.0, 1.0,
                                )
                            })
                            .collect();
                        out.doublet_saddles.push(SaddleRec {
                            b_au, seed_theta_deg: th_deg, seed_bend_deg: bend_deg,
                            spin_manifold: "doublet".into(), basis: basis_fci.into(),
                            converged: sad.converged,
                            morse_index_reduced: sad.morse_index_reduced,
                            morse_index_full_3d: Some(n_imag),
                            r12_bohr: r12, r23_bohr: r23, r13_bohr: r13,
                            bond_angle_deg: ang, axis_theta_deg: ath, axis_phi_deg: aph,
                            e_ts_ha: sad.energy_ha,
                            delta_v_kjmol: dv_ha * HARTREE_TO_KJMOL,
                            delta_e0_kjmol: Some(de0_ha * HARTREE_TO_KJMOL),
                            qep_real_cm1: modes.real_frequencies_cm1.clone(),
                            qep_imag_cm1: modes.imaginary_frequencies_cm1.clone(),
                            bare_imag_cm1: modes.bare_hessian_imag_cm1.clone(),
                            kappa_gyro: Some(modes.gyroscopic_kappa),
                            sum_rule_residual: Some(modes.sum_rule_residual),
                            tst_rates: tst,
                        });
                    }
                    Err(e) => eprintln!("B={b_au} th={th_deg} bend={bend_deg}: {e}"),
                }
            }
        }

        // ---- aug-cc-pvtz comparison: single tilted seed ----
        {
            let x0 = jacobi_seed_hhh(1.50, 1.90, 45.0, 2.0);
            let res = locate_saddle_eigenvector_following(
                &x0, 1e-3, 5e-5, 60, 0.10,
                |p| strongfield::reactions::triatomic_jacobi_geometry(p, 1),
                |g| eval_fci(g, basis_cmp, AngularBasis::Spherical, &field, 1, 2),
            );
            if let Ok(sad) = res {
                let (r12, r23, r13, ang, ath, aph) = geom_stats(&sad.nuclei);
                let dv_ha = sad.energy_ha - e_h - e_h2;
                out.basis_comparison.push(SaddleRec {
                    b_au, seed_theta_deg: 45.0, seed_bend_deg: 2.0,
                    spin_manifold: "doublet".into(), basis: basis_cmp.into(),
                    converged: sad.converged, morse_index_reduced: sad.morse_index_reduced,
                    morse_index_full_3d: None,
                    r12_bohr: r12, r23_bohr: r23, r13_bohr: r13,
                    bond_angle_deg: ang, axis_theta_deg: ath, axis_phi_deg: aph,
                    e_ts_ha: sad.energy_ha, delta_v_kjmol: dv_ha * HARTREE_TO_KJMOL,
                    delta_e0_kjmol: None,
                    qep_real_cm1: vec![], qep_imag_cm1: vec![], bare_imag_cm1: vec![],
                    kappa_gyro: None, sum_rule_residual: None, tst_rates: vec![],
                });
            }
        }


        // ---- Direct Berry-Lorentz trajectory test of kappa_mag at B = 1.0 ----
        if let Some((h_mw, om_mw, _masses, dv_ha)) = &traj_model {
            let cfg = FluxTrajectoryConfig {
                n_trajectories: 50_000,
                temperature_k: 1000.0,
                dt: 0.5,
                max_time: 40_000.0,
                commit_dist: 3.0,
                seed: 0x9E3779B97F4A7C15,
            };
            let h_q = h_mw.clone();
            let res_quad = flux_transmission_mc(h_mw, om_mw, move |y| {
                let mut f = vec![0.0; y.len()];
                for a in 0..y.len() {
                    for b in 0..y.len() { f[a] -= h_q[(a, b)] * y[b]; }
                }
                f
            }, &cfg)?;
            out.trajectory_tests.push(TrajRec {
                model: "quadratic-FCI-fit".into(),
                n_trajectories: res_quad.n_trajectories,
                kappa_traj: res_quad.kappa_traj,
                kappa_stderr: res_quad.kappa_stderr,
                lambda_qep: res_quad.lambda_qep,
                omega_b: res_quad.omega_b,
                kappa_predicted: res_quad.kappa_predicted,
                abs_deviation: (res_quad.kappa_traj - res_quad.kappa_predicted).abs(),
            });
            // Eckart-Morse anharmonic fit: V(s) = D sech^2(s/a) on unstable eigenvector.
            let eig = h_mw.clone().symmetric_eigen();
            let mut ord: Vec<usize> = (0..h_mw.nrows()).collect();
            ord.sort_by(|a, b| eig.eigenvalues[*a].partial_cmp(&eig.eigenvalues[*b]).unwrap());
            let w_b = (-eig.eigenvalues[ord[0]]).sqrt();
            let u: Vec<f64> = eig.eigenvectors.column(ord[0]).iter().copied().collect();
            let bound: Vec<(f64, Vec<f64>)> = ord[1..].iter().map(|&c| (
                eig.eigenvalues[c],
                eig.eigenvectors.column(c).iter().copied().collect(),
            )).collect();
            let depth = dv_ha.max(1e-3);
            let a_eck = (2.0 * depth).sqrt() / w_b;
            let force_eck = move |y: &[f64]| {
                let s_c: f64 = y.iter().zip(&u).map(|(yi, ui)| yi * ui).sum();
                let ch = (s_c / a_eck).cosh();
                let th = (s_c / a_eck).tanh();
                let dvds = -2.0 * depth * th / (a_eck * ch * ch);
                let mut f = vec![0.0; y.len()];
                for a in 0..y.len() { f[a] -= dvds * u[a]; }
                for (lam, vec) in &bound {
                    let c: f64 = y.iter().zip(vec).map(|(yi, vi)| yi * vi).sum();
                    for a in 0..y.len() { f[a] -= lam * c * vec[a]; }
                }
                f
            };
            let res_anh = flux_transmission_mc(h_mw, om_mw, force_eck, &cfg)?;
            out.trajectory_tests.push(TrajRec {
                model: "eckart-FCI-fit".into(),
                n_trajectories: res_anh.n_trajectories,
                kappa_traj: res_anh.kappa_traj,
                kappa_stderr: res_anh.kappa_stderr,
                lambda_qep: res_anh.lambda_qep,
                omega_b: res_anh.omega_b,
                kappa_predicted: res_anh.kappa_predicted,
                abs_deviation: (res_anh.kappa_traj - res_anh.kappa_predicted).abs(),
            });
        }
        }
        // ---- Quartet manifold (0,3): D3h minimum + freed exchange saddle ----
        // Perpendicular triplet H2 (^3Sigma_u+, M_S=-1) reactant at theta=90 deg.
        let h2t_res = optimize_minimum_bfgs(
            &[1.90],
            Some(&[(0.7, 4.0)]),
            1e-3,
            1e-6,
            30,
            |p| {
                vec![
                    Nucleus::new(1, [-0.5 * p[0], 0.0, 0.0]),
                    Nucleus::new(1, [0.5 * p[0], 0.0, 0.0]),
                ]
            },
            |g| eval_fci(g, basis_fci, AngularBasis::Spherical, &field, 0, 2),
        );
        if let Ok(h2t) = h2t_res {
            // D3h equilateral ^4H3 minimum in the xy-plane (perpendicular to B).
            let qmin = optimize_minimum_bfgs(
                &[2.2],
                Some(&[(1.0, 5.0)]),
                1e-3,
                1e-6,
                30,
                |p| {
                    let a = p[0];
                    let r = a / 3.0_f64.sqrt();
                    vec![
                        Nucleus::new(1, [r, 0.0, 0.0]),
                        Nucleus::new(1, [-0.5 * r, 0.866_025_403_78 * r, 0.0]),
                        Nucleus::new(1, [-0.5 * r, -0.866_025_403_78 * r, 0.0]),
                    ]
                },
                |g| eval_fci(g, basis_fci, AngularBasis::Spherical, &field, 0, 3),
            )?;
            let modes_q = fci_modes(&qmin.nuclei, basis_fci, &field, 0, 3)?;
            let (r12, r23, r13, ang, ath, aph) = geom_stats(&qmin.nuclei);
            out.quartet_records.push(SaddleRec {
                b_au, seed_theta_deg: 90.0, seed_bend_deg: 0.0,
                spin_manifold: "quartet-D3h-min".into(), basis: basis_fci.into(),
                converged: qmin.converged, morse_index_reduced: 0,
                morse_index_full_3d: Some(0),
                r12_bohr: r12, r23_bohr: r23, r13_bohr: r13,
                bond_angle_deg: ang, axis_theta_deg: ath, axis_phi_deg: aph,
                e_ts_ha: qmin.energy_ha,
                delta_v_kjmol: (qmin.energy_ha - e_h - h2t.energy_ha) * HARTREE_TO_KJMOL,
                delta_e0_kjmol: None,
                qep_real_cm1: modes_q.real_frequencies_cm1.clone(),
                qep_imag_cm1: vec![], bare_imag_cm1: vec![],
                kappa_gyro: None, sum_rule_residual: Some(modes_q.sum_rule_residual),
                tst_rates: vec![],
            });
            // Quartet exchange/dissociation saddle: freed 6D P-RFO, perpendicular seeds.
            for &th_deg in &[60.0_f64, 90.0] {
                let x0 = jacobi_seed_hhh(h2t.parameters[0], 2.6, th_deg, 3.0);
                let res = locate_saddle_eigenvector_following(
                    &x0, 1e-3, 5e-5, 60, 0.10,
                    |p| strongfield::reactions::triatomic_jacobi_geometry(p, 1),
                    |g| eval_fci(g, basis_fci, AngularBasis::Spherical, &field, 0, 3),
                );
                if let Ok(sad) = res {
                    let (r12, r23, r13, ang, ath, aph) = geom_stats(&sad.nuclei);
                    let dv_ha = sad.energy_ha - e_h - h2t.energy_ha;
                    out.quartet_records.push(SaddleRec {
                        b_au, seed_theta_deg: th_deg, seed_bend_deg: 3.0,
                        spin_manifold: "quartet-saddle".into(), basis: basis_fci.into(),
                        converged: sad.converged, morse_index_reduced: sad.morse_index_reduced,
                        morse_index_full_3d: None,
                        r12_bohr: r12, r23_bohr: r23, r13_bohr: r13,
                        bond_angle_deg: ang, axis_theta_deg: ath, axis_phi_deg: aph,
                        e_ts_ha: sad.energy_ha, delta_v_kjmol: dv_ha * HARTREE_TO_KJMOL,
                        delta_e0_kjmol: None,
                        qep_real_cm1: vec![], qep_imag_cm1: vec![], bare_imag_cm1: vec![],
                        kappa_gyro: None, sum_rule_residual: None, tst_rates: vec![],
                    });
                }
            }
        }

    } // end b_grid
    // ---- Spin-crossing seam: H3 doublet (1,2) vs quartet (0,3) ----
    let mu_h3 = h_mass * 2.0 * h_mass / (3.0 * h_mass);
    for &b_au in &[0.15_f64, 0.25, 0.50, 1.00] {
        let field = MagneticField::along_z(b_au);
        let mut prev: Option<(f64, f64)> = None;
        let mut seam: Option<(f64, f64)> = None;
        for k in 15..=80 {
            let r = 0.2 * k as f64;
            let x = jacobi_seed_hhh(1.55, r, 0.0, 0.0);
            let nuc = strongfield::reactions::triatomic_jacobi_geometry(&x, 1);
            let basis = BasisSet::build(&nuc, basis_fci, &field, AngularBasis::Spherical)?;
            let ints = compute_molecular_integrals(&basis, &nuc, &field, 1e-13);
            let ed = run_fci(&ints, 1, 2, &field, 1, 1e-10, None)?.energies_total[0];
            let eq = run_fci(&ints, 0, 3, &field, 1, 1e-10, None)?.energies_total[0];
            let gap = ed - eq;
            if let Some((rp, gp)) = prev {
                if gp.signum() != gap.signum() {
                    let r_star = rp - gp * (r - rp) / (gap - gp);
                    let dr = 0.05_f64;
                    let eval_gap = |rr: f64| -> Result<f64, String> {
                        let xx = jacobi_seed_hhh(1.55, rr, 0.0, 0.0);
                        let nn = strongfield::reactions::triatomic_jacobi_geometry(&xx, 1);
                        let bb = BasisSet::build(&nn, basis_fci, &field, AngularBasis::Spherical)?;
                        let ii = compute_molecular_integrals(&bb, &nn, &field, 1e-13);
                        let e1 = run_fci(&ii, 1, 2, &field, 1, 1e-10, None)?.energies_total[0];
                        let e2 = run_fci(&ii, 0, 3, &field, 1, 1e-10, None)?.energies_total[0];
                        Ok(e1 - e2)
                    };
                    let df = ((eval_gap(r_star + dr)? - eval_gap(r_star - dr)?) / (2.0 * dr)).abs();
                    seam = Some((r_star, df));
                    break;
                }
            }
            prev = Some((r, gap));
        }
        if let Some((r_star, df)) = seam {
            let x = jacobi_seed_hhh(1.55, r_star, 0.0, 0.0);
            let nuc = strongfield::reactions::triatomic_jacobi_geometry(&x, 1);
            let basis = BasisSet::build(&nuc, basis_fci, &field, AngularBasis::Spherical)?;
            let ints = compute_molecular_integrals(&basis, &nuc, &field, 1e-13);
            let fci_d = run_fci(&ints, 1, 2, &field, 1, 1e-10, None)?;
            let fci_q = run_fci(&ints, 0, 3, &field, 1, 1e-10, Some(&fci_d.mo_coeffs))?;
            let l_atom = ao_atom_centered_l(&basis, &nuc);
            let v_mo = so_spin_flip_mo_matrix(&l_atom, &nuc, &fci_d.mo_coeffs);
            let v_so = fci_spin_flip_coupling(&fci_d, &fci_q, &v_mo).norm();
            let speeds: Vec<f64> = temps.iter().map(|&t| thermal_mean_rel_speed_au(t, mu_h3)).collect();
            let lz: Vec<(f64, f64)> = temps.iter().zip(&speeds)
                .map(|(&t, &v)| (t, landau_zener(v_so, v, df).0)).collect();
            out.spin_crossings.push(SpinCrossingRec {
                system: "H3-doublet-quartet".into(), b_au, seam_param: r_star,
                e_low_ha: fci_d.energies_total[0].min(fci_q.energies_total[0]),
                e_high_ha: fci_d.energies_total[0].max(fci_q.energies_total[0]),
                gap_ha: (fci_d.energies_total[0] - fci_q.energies_total[0]).abs(),
                v_so_ha: v_so, delta_f_ha_per_bohr: df,
                lz_prob: lz, mean_rel_speed_au: speeds,
            });
        }
    }

    // ---- He2 singlet (1,1) vs triplet (0,2) seam ----
    let m_he = default_nuclear_mass_au(2);
    let mu_he = 0.5 * m_he;
    for &b_au in &[0.5_f64, 1.0] {
        let field = MagneticField::along_z(b_au);
        let mut prev: Option<(f64, f64)> = None;
        let mut seam: Option<(f64, f64)> = None;
        for k in 10..=60 {
            let r = 0.2 * k as f64;
            let nuc = vec![Nucleus::new(2, [0.0, 0.0, -0.5 * r]), Nucleus::new(2, [0.0, 0.0, 0.5 * r])];
            let basis = BasisSet::build(&nuc, basis_fci, &field, AngularBasis::Spherical)?;
            let ints = compute_molecular_integrals(&basis, &nuc, &field, 1e-13);
            let es = run_fci(&ints, 1, 1, &field, 1, 1e-10, None)?.energies_total[0];
            let et = run_fci(&ints, 0, 2, &field, 1, 1e-10, None)?.energies_total[0];
            let gap = es - et;
            if let Some((rp, gp)) = prev {
                if gp.signum() != gap.signum() {
                    let r_star = rp - gp * (r - rp) / (gap - gp);
                    let dr = 0.05_f64;
                    let eval_gap = |rr: f64| -> Result<f64, String> {
                        let nn = vec![Nucleus::new(2, [0.0, 0.0, -0.5 * rr]), Nucleus::new(2, [0.0, 0.0, 0.5 * rr])];
                        let bb = BasisSet::build(&nn, basis_fci, &field, AngularBasis::Spherical)?;
                        let ii = compute_molecular_integrals(&bb, &nn, &field, 1e-13);
                        let e1 = run_fci(&ii, 1, 1, &field, 1, 1e-10, None)?.energies_total[0];
                        let e2 = run_fci(&ii, 0, 2, &field, 1, 1e-10, None)?.energies_total[0];
                        Ok(e1 - e2)
                    };
                    let df = ((eval_gap(r_star + dr)? - eval_gap(r_star - dr)?) / (2.0 * dr)).abs();
                    seam = Some((r_star, df));
                    break;
                }
            }
            prev = Some((r, gap));
        }
        if let Some((r_star, df)) = seam {
            let nuc = vec![Nucleus::new(2, [0.0, 0.0, -0.5 * r_star]), Nucleus::new(2, [0.0, 0.0, 0.5 * r_star])];
            let basis = BasisSet::build(&nuc, basis_fci, &field, AngularBasis::Spherical)?;
            let ints = compute_molecular_integrals(&basis, &nuc, &field, 1e-13);
            let fci_s = run_fci(&ints, 1, 1, &field, 1, 1e-10, None)?;
            let fci_t = run_fci(&ints, 0, 2, &field, 1, 1e-10, Some(&fci_s.mo_coeffs))?;
            let l_atom = ao_atom_centered_l(&basis, &nuc);
            let v_mo = so_spin_flip_mo_matrix(&l_atom, &nuc, &fci_s.mo_coeffs);
            let v_so = fci_spin_flip_coupling(&fci_s, &fci_t, &v_mo).norm();
            let speeds: Vec<f64> = temps.iter().map(|&t| thermal_mean_rel_speed_au(t, mu_he)).collect();
            let lz: Vec<(f64, f64)> = temps.iter().zip(&speeds)
                .map(|(&t, &v)| (t, landau_zener(v_so, v, df).0)).collect();
            out.spin_crossings.push(SpinCrossingRec {
                system: "He2-singlet-triplet".into(), b_au, seam_param: r_star,
                e_low_ha: fci_s.energies_total[0].min(fci_t.energies_total[0]),
                e_high_ha: fci_s.energies_total[0].max(fci_t.energies_total[0]),
                gap_ha: (fci_s.energies_total[0] - fci_t.energies_total[0]).abs(),
                v_so_ha: v_so, delta_f_ha_per_bohr: df,
                lz_prob: lz, mean_rel_speed_au: speeds,
            });
        }
    }

    let json = serde_json::to_string_pretty(&out).map_err(|e| e.to_string())?;
    fs::write("results/h3_barriers_and_spin.json", &json).map_err(|e| e.to_string())?;
    println!("wrote results/h3_barriers_and_spin.json ({} bytes)", json.len());
    Ok(())
}
