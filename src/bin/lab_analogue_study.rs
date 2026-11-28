//! Full Laboratory-Analogue Study Driver (`src/bin/lab_analogue_study.rs`):
//! Computes exact Complex FCI potential energy curves, singlet–triplet crossover maps,
//! equilibrium perpendicular paramagnetic well depths, rotational barriers, angle-dependent
//! exchange $J(B, \theta)$, far-IR/THz optical dipole transitions, anisotropic multi-valley
//! `Si:P` STM donor-pair curves (including central-cell and Koiller valley-interference effects),
//! and ultracold $^{87}\text{Rb}$ Rydberg-pair feasibility metrics, writing `results/lab_analogues.json`.

use serde::Serialize;
use std::fs;
use strongfield::basis::{
    AngularBasis, BasisSet, MagneticField, Nucleus, B0_TESLA, BOHR_TO_PM, HARTREE_TO_EV,
};
use strongfield::integrals::compute_molecular_integrals;
use strongfield::lab_analogues::{
    analyze_rydberg_pair, build_sip_valley_basis, compute_anisotropic_mass_1e_integrals,
    compute_anisotropic_mass_integrals, compute_ao_dipole_matrices, evaluate_isotropic_donor_pair,
    evaluate_sip_donor_pair, koiller_valley_interference_factor, solve_one_electron_spectrum,
    solve_two_electron_fci_spin_adapted, CentralCellPotential, DipoleTransitionRecord,
    DonorHostParams, DonorPairObservables, RydbergPairAnalysis, ScaledAtomicUnits,
    ValleyOrientation, DILUTION_20MK_UEV, GHZ_PER_MEV, KELVIN_PER_MEV, SI_LATTICE_A_NM,
};

#[derive(Debug, Serialize)]
struct HostScalingEntry {
    host: String,
    m_eff_rel: f64,
    m_long_rel: f64,
    gamma_aniso: f64,
    eps_r: f64,
    g_star_zero_field: f64,
    g_eff_star_zero_field: f64,
    a0_star_nm: f64,
    eh_star_mev: f64,
    rydberg_star_mev: f64,
    b0_star_tesla: f64,
    b0_rydberg_tesla: f64,
    b_for_0p18_b0_star_tesla: f64,
    b_for_1p00_b0_star_tesla: f64,
    b_for_2p25_b0_star_tesla: f64,
}

#[derive(Debug, Serialize)]
struct FieldWellSummary {
    host: String,
    basis: String,
    b_tesla: f64,
    b_au_star: f64,
    g_eff_star: f64,
    singlet_para_re_bohr_star: f64,
    singlet_para_re_nm: f64,
    singlet_para_de_mev: f64,
    singlet_para_de_kelvin: f64,
    singlet_perp_re_bohr_star: f64,
    singlet_perp_re_nm: f64,
    singlet_perp_de_mev: f64,
    triplet_perp_bound: bool,
    triplet_perp_re_bohr_star: Option<f64>,
    triplet_perp_re_nm: Option<f64>,
    triplet_perp_de_uev: f64,
    triplet_perp_de_mev: f64,
    triplet_perp_de_mk: f64,
    triplet_perp_de_kelvin: f64,
    triplet_perp_ratio_to_20mk: f64,
    triplet_delta_kinetic_uev: f64,
    triplet_rot_barrier_uev: f64,
    triplet_rot_barrier_mev: f64,
    triplet_rot_barrier_mk: f64,
    r_cross_perp_polarized_bohr_star: Option<f64>,
    r_cross_perp_polarized_nm: Option<f64>,
    r_cross_perp_orbital_j0_bohr_star: Option<f64>,
    r_cross_perp_orbital_j0_nm: Option<f64>,
    global_unclamped_triplet_ground: bool,
    global_min_t_minus_s_mev: f64,
    clamped_at_triplet_re_is_ground: bool,
    delta_e_ts_at_triplet_re_uev: f64,
    j0_orbital_at_triplet_re_uev: f64,
    j0_orbital_at_triplet_re_ghz: f64,
}

#[derive(Debug, Serialize)]
struct BasisCompressionCheck {
    host: String,
    b_tesla: f64,
    b_au_star: f64,
    r_bohr_star: f64,
    r_nm: f64,
    de_un_aug_cc_pvtz_uev: f64,
    de_aniso_london_z_uev: f64,
    relative_diff_percent: f64,
}

#[derive(Debug, Serialize)]
struct AngleSweepObservable {
    host: String,
    b_tesla: f64,
    b_au_star: f64,
    r_nm: f64,
    r_bohr_star: f64,
    theta_deg: f64,
    j0_orbital_uev: f64,
    j0_orbital_ghz: f64,
    delta_e_ts_polarized_uev: f64,
    delta_e_ts_polarized_ghz: f64,
    binding_triplet_uev: f64,
    singlet_lowest_thz: Option<DipoleTransitionRecord>,
    triplet_lowest_thz: Option<DipoleTransitionRecord>,
}

#[derive(Debug, Serialize)]
struct SiPSingleDonorBenchmark {
    b_tesla: f64,
    valley: String,
    central_cell: bool,
    ground_1s_mev: f64,
    excited_levels_mev: Vec<f64>,
    lyman_transitions: Vec<DipoleTransitionRecord>,
}

#[derive(Debug, Serialize)]
struct SiPLatticeInterferencePoint {
    direction: String,
    step_index: usize,
    r_nm: f64,
    koiller_cos2_x100: f64,
    koiller_cos2_y010: f64,
    koiller_cos2_z001: f64,
    bulk_unstrained_6valley_weight: f64,
    strained_sige_z001_weight: f64,
}

#[derive(Debug, Serialize)]
struct LabAnaloguesStudyOutput {
    dilution_fridge_20mk_uev: f64,
    host_scaling_atlas: Vec<HostScalingEntry>,
    gaas_field_summaries: Vec<FieldWellSummary>,
    gaas_full_pec_curves: Vec<DonorPairObservables>,
    gaas_45t_basis_check: BasisCompressionCheck,
    gaas_angle_and_thz_sweeps: Vec<AngleSweepObservable>,
    insb_field_summaries: Vec<FieldWellSummary>,
    cdte_field_summaries: Vec<FieldWellSummary>,
    cdmnte_field_summaries: Vec<FieldWellSummary>,
    sip_single_donor_benchmarks: Vec<SiPSingleDonorBenchmark>,
    sip_pair_summaries: Vec<FieldWellSummary>,
    sip_valley_and_cc_point_comparisons: Vec<DonorPairObservables>,
    sip_koiller_lattice_interference: Vec<SiPLatticeInterferencePoint>,
    rydberg_tweezer_feasibility: Vec<RydbergPairAnalysis>,
}

/// Exact dimensionless spatial Complex FCI data (`un-aug-cc-pvtz` Cartesian) at a single $\tilde{b} = B / B_0^*$:
/// because the effective-mass spatial Hamiltonian in $(a_0^*, E_h^*, B_0^*)$ units is strictly host-invariant
/// across all isotropic $\Gamma$-valley semiconductors (`Si:GaAs`, `InSb`, `CdTe`, `CdMnTe`),
/// solving each dimensionless $\tilde{b}$ slice once yields exact machine-precision FCI curves
/// for any isotropic host at $B_{\text{Tesla}} = \tilde{b}\,B_0^*$ with its exact $g_{\text{eff}}^*(B)$!
#[derive(Debug, Clone)]
struct DimensionlessSpatialPoint {
    r_bohr_star: f64,
    theta_deg: f64,
    e_singlet_spatial_eh: f64,
    e_triplet_spatial_eh: f64,
    triplet_kin_mag_eh: f64,
}

#[derive(Debug, Clone)]
struct DimensionlessBSlice {
    b_au: f64,
    basis_name: String,
    one_donor_spatial_eh: f64,
    one_donor_kin_eh: f64,
    perp_points: Vec<DimensionlessSpatialPoint>,
    para_points: Vec<DimensionlessSpatialPoint>,
    /// Refined perpendicular triplet spatial minimum `(r_opt_bohr, e_t_spatial_min, kin_t_at_min, e_s_spatial_at_min, e_t_para_at_r_opt)`
    refined_triplet_min: (f64, f64, f64, f64, f64),
}

fn compute_dimensionless_b_slice(
    basis_name: &str,
    b_au: f64,
    r_grid: &[f64],
) -> Result<DimensionlessBSlice, String> {
    let ref_units = DonorHostParams::si_gaas().scaled_units();
    let mut field = MagneticField::along_z(b_au);
    field.g_spin = 0.0; // pure spatial eigenvalues

    let one_nuc = [Nucleus::new(1, [0.0, 0.0, 0.0])];
    let b_one = BasisSet::build(&one_nuc, basis_name, &field, AngularBasis::Cartesian)?;
    let ints_one =
        compute_anisotropic_mass_1e_integrals(&b_one, &one_nuc, &field, [1.0, 1.0, 1.0], None);
    let spec_one = solve_one_electron_spectrum(&ints_one, None, &field, &ref_units, true, 1e-9, 1);
    let one_donor_spatial_eh = spec_one.energies_spatial_eh_star[0];
    let one_donor_kin_eh = spec_one.ground_kinetic_mag_eh_star;

    let eval_pt = |r: f64, theta_deg: f64| -> Result<DimensionlessSpatialPoint, String> {
        let th = theta_deg.to_radians();
        let half_r = 0.5 * r;
        let nuclei = [
            Nucleus::new(1, [-half_r * th.sin(), 0.0, -half_r * th.cos()]),
            Nucleus::new(1, [half_r * th.sin(), 0.0, half_r * th.cos()]),
        ];
        let bas = BasisSet::build(&nuclei, basis_name, &field, AngularBasis::Cartesian)?;
        let ints = compute_molecular_integrals(&bas, &nuclei, &field, 1e-14);
        let fci = solve_two_electron_fci_spin_adapted(&ints, None, &field, &ref_units, 1e-9, 1, 1)?;
        Ok(DimensionlessSpatialPoint {
            r_bohr_star: r,
            theta_deg,
            e_singlet_spatial_eh: fci.singlet.energies_spatial_total_eh_star[0],
            e_triplet_spatial_eh: fci.triplet.energies_spatial_total_eh_star[0],
            triplet_kin_mag_eh: fci.triplet.ground_kinetic_mag_eh_star,
        })
    };

    let mut perp_points = Vec::with_capacity(r_grid.len());
    let mut para_points = Vec::with_capacity(r_grid.len());
    for &r in r_grid {
        perp_points.push(eval_pt(r, 90.0)?);
        para_points.push(eval_pt(r, 0.0)?);
    }

    // Parabolic refinement of perpendicular triplet spatial minimum:
    let e_t_vec: Vec<f64> = perp_points.iter().map(|p| p.e_triplet_spatial_eh).collect();
    let idx_t = e_t_vec
        .iter()
        .enumerate()
        .min_by(|a, b| a.1.partial_cmp(b.1).unwrap())
        .unwrap()
        .0;
    let (r_opt, _) = refine_parabolic_min(r_grid, &e_t_vec, idx_t);
    let exact_perp = eval_pt(r_opt, 90.0)?;
    let exact_para = eval_pt(r_opt, 0.0)?;

    Ok(DimensionlessBSlice {
        b_au,
        basis_name: basis_name.to_string(),
        one_donor_spatial_eh,
        one_donor_kin_eh,
        perp_points,
        para_points,
        refined_triplet_min: (
            r_opt,
            exact_perp.e_triplet_spatial_eh,
            exact_perp.triplet_kin_mag_eh,
            exact_perp.e_singlet_spatial_eh,
            exact_para.e_triplet_spatial_eh,
        ),
    })
}

fn map_slice_to_host(
    slice: &DimensionlessBSlice,
    host: &DonorHostParams,
    store_curves_into: Option<&mut Vec<DonorPairObservables>>,
) -> FieldWellSummary {
    let units = host.scaled_units();
    let b_tesla = slice.b_au * units.b0_star_tesla;
    let g_eff = host.effective_g_eff_star_at_field(b_tesla);
    // Spin-Zeeman shift for 2 spin-aligned electrons (or 2 separated ground-state donors):
    // E_spin(2 donors) = E_spin(Triplet_low) = -0.5 * |g_eff*| * b_au (in Eh* units); Singlet = 0.0!
    let spin_shift_eh = -0.5 * g_eff.abs() * slice.b_au;
    let two_donor_thresh_eh = 2.0 * slice.one_donor_spatial_eh + spin_shift_eh;
    let two_donor_kin_eh = 2.0 * slice.one_donor_kin_eh;

    let make_obs = |pt: &DimensionlessSpatialPoint| -> DonorPairObservables {
        let e_s_eh = pt.e_singlet_spatial_eh;
        let e_t_m0_eh = pt.e_triplet_spatial_eh;
        let e_t_low_eh = e_t_m0_eh + spin_shift_eh;
        let bind_s_mev = (two_donor_thresh_eh - e_s_eh) * units.eh_star_mev;
        let bind_t_mev = (two_donor_thresh_eh - e_t_low_eh) * units.eh_star_mev;
        let bind_t_uev = bind_t_mev * 1000.0;
        let bind_t_k = bind_t_mev * KELVIN_PER_MEV;
        let j0_mev = (e_t_m0_eh - e_s_eh) * units.eh_star_mev;
        let d_ts_mev = (e_t_low_eh - e_s_eh) * units.eh_star_mev;
        DonorPairObservables {
            host: host.name.clone(),
            basis: slice.basis_name.clone(),
            b_tesla,
            b_au_star: slice.b_au,
            theta_deg: pt.theta_deg,
            r_bohr_star: pt.r_bohr_star,
            r_nm: pt.r_bohr_star * units.a0_star_nm,
            g_eff_star_used: g_eff,
            two_donor_threshold_eh_star: two_donor_thresh_eh,
            e_singlet_eh_star: e_s_eh,
            e_singlet_mev: e_s_eh * units.eh_star_mev,
            e_triplet_low_eh_star: e_t_low_eh,
            e_triplet_low_mev: e_t_low_eh * units.eh_star_mev,
            e_triplet_m0_eh_star: e_t_m0_eh,
            binding_singlet_mev: bind_s_mev,
            binding_singlet_kelvin: bind_s_mev * KELVIN_PER_MEV,
            binding_triplet_mev: bind_t_mev,
            binding_triplet_uev: bind_t_uev,
            binding_triplet_kelvin: bind_t_k,
            binding_triplet_mk: bind_t_k * 1000.0,
            ratio_to_20mk: bind_t_uev / DILUTION_20MK_UEV,
            j0_orbital_mev: j0_mev,
            j0_orbital_uev: j0_mev * 1000.0,
            j0_orbital_ghz: j0_mev * GHZ_PER_MEV,
            delta_e_ts_polarized_mev: d_ts_mev,
            delta_e_ts_polarized_uev: d_ts_mev * 1000.0,
            delta_e_ts_polarized_ghz: d_ts_mev * GHZ_PER_MEV,
            triplet_is_ground_state: e_t_low_eh < e_s_eh,
            triplet_delta_kinetic_uev: (pt.triplet_kin_mag_eh - two_donor_kin_eh)
                * units.eh_star_mev
                * 1000.0,
            singlet_thz_transitions: Vec::new(),
            triplet_thz_transitions: Vec::new(),
        }
    };

    let perp_obs: Vec<DonorPairObservables> = slice.perp_points.iter().map(make_obs).collect();
    let para_obs: Vec<DonorPairObservables> = slice.para_points.iter().map(make_obs).collect();
    let r_grid: Vec<f64> = slice.perp_points.iter().map(|p| p.r_bohr_star).collect();

    let thresh_mev = two_donor_thresh_eh * units.eh_star_mev;

    let e_s_para: Vec<f64> = para_obs.iter().map(|p| p.e_singlet_mev).collect();
    let idx_s_para = e_s_para
        .iter()
        .enumerate()
        .min_by(|a, b| a.1.partial_cmp(b.1).unwrap())
        .unwrap()
        .0;
    let (re_s_para, emin_s_para) = refine_parabolic_min(&r_grid, &e_s_para, idx_s_para);
    let de_s_para_mev = thresh_mev - emin_s_para;

    let e_s_perp: Vec<f64> = perp_obs.iter().map(|p| p.e_singlet_mev).collect();
    let idx_s_perp = e_s_perp
        .iter()
        .enumerate()
        .min_by(|a, b| a.1.partial_cmp(b.1).unwrap())
        .unwrap()
        .0;
    let (re_s_perp, emin_s_perp) = refine_parabolic_min(&r_grid, &e_s_perp, idx_s_perp);
    let de_s_perp_mev = thresh_mev - emin_s_perp;

    let idx_t_perp = perp_obs
        .iter()
        .enumerate()
        .min_by(|a, b| a.1.e_triplet_low_mev.partial_cmp(&b.1.e_triplet_low_mev).unwrap())
        .unwrap()
        .0;

    let (r_opt, e_t_sp_min, kin_t_min, e_s_sp_at_min, e_t_para_sp) = slice.refined_triplet_min;
    let e_t_low_min_eh = e_t_sp_min + spin_shift_eh;
    let de_t_mev = (two_donor_thresh_eh - e_t_low_min_eh) * units.eh_star_mev;
    let de_t_uev = de_t_mev * 1000.0;
    let de_t_k = de_t_mev * KELVIN_PER_MEV;
    let bound = idx_t_perp + 1 < r_grid.len() && de_t_uev > 0.3;

    let rot_barrier_mev = (e_t_para_sp - e_t_sp_min) * units.eh_star_mev;
    let delta_kin_uev = (kin_t_min - two_donor_kin_eh) * units.eh_star_mev * 1000.0;
    let j0_at_re_mev = (e_t_sp_min - e_s_sp_at_min) * units.eh_star_mev;
    let d_ts_at_re_mev = (e_t_low_min_eh - e_s_sp_at_min) * units.eh_star_mev;

    let diff_pol: Vec<f64> = perp_obs.iter().map(|p| p.delta_e_ts_polarized_mev).collect();
    let diff_orb: Vec<f64> = perp_obs.iter().map(|p| p.j0_orbital_mev).collect();
    let r_cross_pol = find_s_to_t_crossing(&r_grid, &diff_pol);
    let r_cross_orb = find_s_to_t_crossing(&r_grid, &diff_orb);

    let global_diff_mev = (e_t_low_min_eh * units.eh_star_mev) - emin_s_para;

    if let Some(dst) = store_curves_into {
        dst.extend(perp_obs);
        dst.extend(para_obs);
    }

    FieldWellSummary {
        host: host.name.clone(),
        basis: slice.basis_name.clone(),
        b_tesla,
        b_au_star: slice.b_au,
        g_eff_star: g_eff,
        singlet_para_re_bohr_star: re_s_para,
        singlet_para_re_nm: re_s_para * units.a0_star_nm,
        singlet_para_de_mev: de_s_para_mev,
        singlet_para_de_kelvin: de_s_para_mev * KELVIN_PER_MEV,
        singlet_perp_re_bohr_star: re_s_perp,
        singlet_perp_re_nm: re_s_perp * units.a0_star_nm,
        singlet_perp_de_mev: de_s_perp_mev,
        triplet_perp_bound: bound,
        triplet_perp_re_bohr_star: if bound { Some(r_opt) } else { None },
        triplet_perp_re_nm: if bound {
            Some(r_opt * units.a0_star_nm)
        } else {
            None
        },
        triplet_perp_de_uev: if bound { de_t_uev } else { 0.0 },
        triplet_perp_de_mev: if bound { de_t_mev } else { 0.0 },
        triplet_perp_de_mk: if bound { de_t_k * 1000.0 } else { 0.0 },
        triplet_perp_de_kelvin: if bound { de_t_k } else { 0.0 },
        triplet_perp_ratio_to_20mk: if bound {
            de_t_uev / DILUTION_20MK_UEV
        } else {
            0.0
        },
        triplet_delta_kinetic_uev: delta_kin_uev,
        triplet_rot_barrier_uev: if bound {
            rot_barrier_mev * 1000.0
        } else {
            0.0
        },
        triplet_rot_barrier_mev: if bound { rot_barrier_mev } else { 0.0 },
        triplet_rot_barrier_mk: if bound {
            rot_barrier_mev * KELVIN_PER_MEV * 1000.0
        } else {
            0.0
        },
        r_cross_perp_polarized_bohr_star: r_cross_pol,
        r_cross_perp_polarized_nm: r_cross_pol.map(|r| r * units.a0_star_nm),
        r_cross_perp_orbital_j0_bohr_star: r_cross_orb,
        r_cross_perp_orbital_j0_nm: r_cross_orb.map(|r| r * units.a0_star_nm),
        global_unclamped_triplet_ground: global_diff_mev < 0.0,
        global_min_t_minus_s_mev: global_diff_mev,
        clamped_at_triplet_re_is_ground: bound && d_ts_at_re_mev < 0.0,
        delta_e_ts_at_triplet_re_uev: d_ts_at_re_mev * 1000.0,
        j0_orbital_at_triplet_re_uev: j0_at_re_mev * 1000.0,
        j0_orbital_at_triplet_re_ghz: j0_at_re_mev * GHZ_PER_MEV,
    }
}

/// Parabolic 3-point minimum refinement around discrete grid index `idx`.
fn refine_parabolic_min(r_grid: &[f64], e_grid: &[f64], idx: usize) -> (f64, f64) {
    if idx == 0 || idx + 1 >= r_grid.len() {
        return (r_grid[idx], e_grid[idx]);
    }
    let (x1, x2, x3) = (r_grid[idx - 1], r_grid[idx], r_grid[idx + 1]);
    let (y1, y2, y3) = (e_grid[idx - 1], e_grid[idx], e_grid[idx + 1]);
    let denom = (x1 - x2) * (x1 - x3) * (x2 - x3);
    if denom.abs() < 1e-15 {
        return (x2, y2);
    }
    let a = (x3 * (y2 - y1) + x2 * (y1 - y3) + x1 * (y3 - y2)) / denom;
    let b = (x3 * x3 * (y1 - y2) + x2 * x2 * (y3 - y1) + x1 * x1 * (y2 - y3)) / denom;
    if a <= 1e-14 {
        return (x2, y2);
    }
    let x_min = (-b / (2.0 * a)).clamp(x1, x3);
    let c = y2 - a * x2 * x2 - b * x2;
    let y_min = a * x_min * x_min + b * x_min + c;
    (x_min, y_min)
}

fn find_s_to_t_crossing(r_grid: &[f64], diff_t_minus_s: &[f64]) -> Option<f64> {
    for i in 0..r_grid.len().saturating_sub(1) {
        let d0 = diff_t_minus_s[i];
        let d1 = diff_t_minus_s[i + 1];
        if d0 > 0.0 && d1 <= 0.0 {
            let frac = d0 / (d0 - d1);
            return Some(r_grid[i] + frac * (r_grid[i + 1] - r_grid[i]));
        }
    }
    if !diff_t_minus_s.is_empty() && diff_t_minus_s[0] <= 0.0 {
        return Some(r_grid[0]);
    }
    None
}

fn summarize_sip_pair_at_field(
    sip: &DonorHostParams,
    valley: ValleyOrientation,
    cc: Option<CentralCellPotential>,
    b_tesla: f64,
    r_grid: &[f64],
    n_s_basis: usize,
) -> Result<FieldWellSummary, String> {
    let units = sip.scaled_units();
    let eta = valley.inverse_mass_weights(units.gamma_aniso);
    let b_au = b_tesla / units.b0_star_tesla;
    let g_eff = sip.effective_g_eff_star_at_field(b_tesla);
    let mut field = MagneticField::along_z(b_au);
    field.g_spin = g_eff;

    // Single-donor threshold computed ONCE per (b_tesla, valley, cc):
    let one_nuc = [Nucleus::new(1, [0.0, 0.0, 0.0])];
    let b_one = build_sip_valley_basis(
        &one_nuc,
        &field,
        valley,
        units.gamma_aniso,
        n_s_basis,
        true,
        true,
        false,
    );
    let ints_one = compute_anisotropic_mass_1e_integrals(&b_one, &one_nuc, &field, eta, cc);
    let spec_one = solve_one_electron_spectrum(&ints_one, None, &field, &units, true, 1e-8, 1);
    let two_donor_thresh = 2.0 * spec_one.energies_total_eh_star[0];
    let two_donor_kin = 2.0 * spec_one.ground_kinetic_mag_eh_star;
    let thresh_mev = two_donor_thresh * units.eh_star_mev;

    let eval_pair = |r: f64, theta_deg: f64| -> Result<(f64, f64, f64, f64, String), String> {
        let th = theta_deg.to_radians();
        let half_r = 0.5 * r;
        let nuclei = [
            Nucleus::new(1, [-half_r * th.sin(), 0.0, -half_r * th.cos()]),
            Nucleus::new(1, [half_r * th.sin(), 0.0, half_r * th.cos()]),
        ];
        let basis = build_sip_valley_basis(
            &nuclei,
            &field,
            valley,
            units.gamma_aniso,
            n_s_basis,
            true,
            true,
            false,
        );
        let ints = compute_anisotropic_mass_integrals(&basis, &nuclei, &field, eta, cc, 1e-13);
        let fci = solve_two_electron_fci_spin_adapted(&ints, None, &field, &units, 1e-8, 1, 1)?;
        Ok((
            fci.singlet.energies_lowest_spin_total_eh_star[0],
            fci.triplet.energies_lowest_spin_total_eh_star[0],
            fci.triplet.energies_spatial_total_eh_star[0],
            fci.triplet.ground_kinetic_mag_eh_star,
            basis.name,
        ))
    };

    let mut perp_pts = Vec::with_capacity(r_grid.len());
    let mut para_pts = Vec::with_capacity(r_grid.len());
    for &r in r_grid {
        perp_pts.push(eval_pair(r, 90.0)?);
        para_pts.push(eval_pair(r, 0.0)?);
    }

    let e_s_para: Vec<f64> = para_pts.iter().map(|p| p.0 * units.eh_star_mev).collect();
    let idx_s_para = e_s_para
        .iter()
        .enumerate()
        .min_by(|a, b| a.1.partial_cmp(b.1).unwrap())
        .unwrap()
        .0;
    let (re_s_para, emin_s_para) = refine_parabolic_min(r_grid, &e_s_para, idx_s_para);

    let e_s_perp: Vec<f64> = perp_pts.iter().map(|p| p.0 * units.eh_star_mev).collect();
    let idx_s_perp = e_s_perp
        .iter()
        .enumerate()
        .min_by(|a, b| a.1.partial_cmp(b.1).unwrap())
        .unwrap()
        .0;
    let (re_s_perp, emin_s_perp) = refine_parabolic_min(r_grid, &e_s_perp, idx_s_perp);

    let e_t_perp: Vec<f64> = perp_pts.iter().map(|p| p.1 * units.eh_star_mev).collect();
    let idx_t_perp = e_t_perp
        .iter()
        .enumerate()
        .min_by(|a, b| a.1.partial_cmp(b.1).unwrap())
        .unwrap()
        .0;
    let (re_t_cand, _) = refine_parabolic_min(r_grid, &e_t_perp, idx_t_perp);

    let exact_perp = eval_pair(re_t_cand, 90.0)?;
    let exact_para_at_ret = eval_pair(re_t_cand, 0.0)?;

    let de_t_mev = (two_donor_thresh - exact_perp.1) * units.eh_star_mev;
    let de_t_uev = de_t_mev * 1000.0;
    let de_t_k = de_t_mev * KELVIN_PER_MEV;
    let bound = idx_t_perp + 1 < r_grid.len() && de_t_uev > 1.0;
    let rot_barrier_mev = (exact_para_at_ret.1 - exact_perp.1) * units.eh_star_mev;
    let delta_kin_uev = (exact_perp.3 - two_donor_kin) * units.eh_star_mev * 1000.0;

    let diff_pol: Vec<f64> = perp_pts
        .iter()
        .map(|p| (p.1 - p.0) * units.eh_star_mev)
        .collect();
    let diff_orb: Vec<f64> = perp_pts
        .iter()
        .map(|p| (p.2 - p.0) * units.eh_star_mev)
        .collect();
    let r_cross_pol = find_s_to_t_crossing(r_grid, &diff_pol);
    let r_cross_orb = find_s_to_t_crossing(r_grid, &diff_orb);
    let global_diff_mev = exact_perp.1 * units.eh_star_mev - emin_s_para;
    let d_ts_at_re_mev = (exact_perp.1 - exact_perp.0) * units.eh_star_mev;
    let j0_at_re_mev = (exact_perp.2 - exact_perp.0) * units.eh_star_mev;
    let cc_tag = if cc.is_some() { "+CC" } else { "EMA" };

    Ok(FieldWellSummary {
        host: format!("{}:{:?}({})", sip.name, valley, cc_tag),
        basis: exact_perp.4,
        b_tesla,
        b_au_star: b_au,
        g_eff_star: g_eff,
        singlet_para_re_bohr_star: re_s_para,
        singlet_para_re_nm: re_s_para * units.a0_star_nm,
        singlet_para_de_mev: thresh_mev - emin_s_para,
        singlet_para_de_kelvin: (thresh_mev - emin_s_para) * KELVIN_PER_MEV,
        singlet_perp_re_bohr_star: re_s_perp,
        singlet_perp_re_nm: re_s_perp * units.a0_star_nm,
        singlet_perp_de_mev: thresh_mev - emin_s_perp,
        triplet_perp_bound: bound,
        triplet_perp_re_bohr_star: if bound { Some(re_t_cand) } else { None },
        triplet_perp_re_nm: if bound {
            Some(re_t_cand * units.a0_star_nm)
        } else {
            None
        },
        triplet_perp_de_uev: if bound { de_t_uev } else { 0.0 },
        triplet_perp_de_mev: if bound { de_t_mev } else { 0.0 },
        triplet_perp_de_mk: if bound { de_t_k * 1000.0 } else { 0.0 },
        triplet_perp_de_kelvin: if bound { de_t_k } else { 0.0 },
        triplet_perp_ratio_to_20mk: if bound {
            de_t_uev / DILUTION_20MK_UEV
        } else {
            0.0
        },
        triplet_delta_kinetic_uev: delta_kin_uev,
        triplet_rot_barrier_uev: if bound {
            rot_barrier_mev * 1000.0
        } else {
            0.0
        },
        triplet_rot_barrier_mev: if bound { rot_barrier_mev } else { 0.0 },
        triplet_rot_barrier_mk: if bound {
            rot_barrier_mev * KELVIN_PER_MEV * 1000.0
        } else {
            0.0
        },
        r_cross_perp_polarized_bohr_star: r_cross_pol,
        r_cross_perp_polarized_nm: r_cross_pol.map(|r| r * units.a0_star_nm),
        r_cross_perp_orbital_j0_bohr_star: r_cross_orb,
        r_cross_perp_orbital_j0_nm: r_cross_orb.map(|r| r * units.a0_star_nm),
        global_unclamped_triplet_ground: global_diff_mev < 0.0,
        global_min_t_minus_s_mev: global_diff_mev,
        clamped_at_triplet_re_is_ground: bound && d_ts_at_re_mev < 0.0,
        delta_e_ts_at_triplet_re_uev: d_ts_at_re_mev * 1000.0,
        j0_orbital_at_triplet_re_uev: j0_at_re_mev * 1000.0,
        j0_orbital_at_triplet_re_ghz: j0_at_re_mev * GHZ_PER_MEV,
    })
}

fn make_scaling_entry(host: &DonorHostParams) -> HostScalingEntry {
    let u: ScaledAtomicUnits = host.scaled_units();
    let g0 = host.effective_g_star_at_field(0.0);
    let ge0 = host.effective_g_eff_star_at_field(0.0);
    HostScalingEntry {
        host: host.name.clone(),
        m_eff_rel: host.m_eff_rel,
        m_long_rel: host.m_long_rel,
        gamma_aniso: u.gamma_aniso,
        eps_r: host.eps_r,
        g_star_zero_field: g0,
        g_eff_star_zero_field: ge0,
        a0_star_nm: u.a0_star_nm,
        eh_star_mev: u.eh_star_mev,
        rydberg_star_mev: u.rydberg_star_mev,
        b0_star_tesla: u.b0_star_tesla,
        b0_rydberg_tesla: u.b0_rydberg_tesla,
        b_for_0p18_b0_star_tesla: 0.18 * u.b0_star_tesla,
        b_for_1p00_b0_star_tesla: u.b0_star_tesla,
        b_for_2p25_b0_star_tesla: 2.25 * u.b0_star_tesla,
    }
}

fn main() -> Result<(), String> {
    fs::create_dir_all("results").map_err(|e| e.to_string())?;

    let vac_h = DonorHostParams {
        name: "Vacuum H2".to_string(),
        m_eff_rel: 1.0,
        m_long_rel: 1.0,
        eps_r: 1.0,
        g_star: 2.002_319_304,
        dms: None,
    };
    let gaas = DonorHostParams::si_gaas();
    let insb = DonorHostParams::insb();
    let cdte = DonorHostParams::cdte();
    let cdmnte = DonorHostParams::cdmnte(0.010, 1.50);
    let sip = DonorHostParams::sip_murdin_2013();

    println!("=== [1/6] Assembling Effective-Mass & Spin-Zeeman Scaling Atlas ===");
    let host_scaling_atlas = vec![
        make_scaling_entry(&vac_h),
        make_scaling_entry(&gaas),
        make_scaling_entry(&insb),
        make_scaling_entry(&cdte),
        make_scaling_entry(&cdmnte),
        make_scaling_entry(&sip),
    ];
    for h in &host_scaling_atlas {
        println!(
            "  {:32} | a0*={:7.3} nm | Eh*={:8.3} meV | B0*={:9.3} T | g_eff*(0)={:+.4}",
            h.host, h.a0_star_nm, h.eh_star_mev, h.b0_star_tesla, h.g_eff_star_zero_field
        );
    }
    let _ = (B0_TESLA, BOHR_TO_PM, HARTREE_TO_EV, GHZ_PER_MEV);

    // =========================================================================
    // 2. Universal Dimensionless Complex FCI Atlas (`un-aug-cc-pvtz` Cartesian)
    //    Mapped Exactly to Si:GaAs (0..45 T), InSb (0..1.14 T), CdTe & CdMnTe (0..45 T)
    // =========================================================================
    println!("\n=== [2/6] Computing Exact Complex FCI Curves (un-aug-cc-pvtz Cartesian) ===");
    let u_gaas = gaas.scaled_units();
    let u_cdte = cdte.scaled_units();
    let r_grid_iso = [
        0.60, 0.80, 1.00, 1.20, 1.40, 1.60, 1.75, 1.95, 2.20, 2.50, 2.90, 3.45, 4.20, 5.50,
    ];
    let b_au_master = [
        0.00,
        0.25,
        0.50,                        // GaAs 3.17 T, CdTe 10.41 T, InSb 0.080 T
        0.65,                        // InSb global S-T crossover region (~0.105 T)
        0.80,                        // InSb ~0.129 T
        1.00,                        // GaAs 6.34 T, CdTe 20.82 T, InSb 0.161 T
        1.50,                        // GaAs 9.51 T, CdTe 31.23 T, InSb 0.241 T
        1.85,                        // GaAs 11.73 T, CdTe 38.52 T
        45.0 / u_cdte.b0_star_tesla, // 2.1613 B0* -> exact 45.0 T in CdTe & CdMnTe!
        2.25,                        // Lange 2.25 B0* -> GaAs 14.27 T, InSb 0.362 T!
        14.30 / u_gaas.b0_star_tesla,// 2.2553 B0* -> exact 14.30 T in GaAs!
        3.1542,                      // exact 20.0 T in GaAs, 0.508 T in InSb
        4.7314,                      // exact 30.0 T in GaAs, 0.761 T in InSb
        5.5200,                      // exact 35.0 T in GaAs
        45.0 / u_gaas.b0_star_tesla, // 7.0971 B0* -> exact 45.0 T in GaAs, 1.142 T in InSb!
    ];

    let mut slices = Vec::with_capacity(b_au_master.len());
    for &b_au in &b_au_master {
        let sl = compute_dimensionless_b_slice("un-aug-cc-pvtz", b_au, &r_grid_iso)?;
        println!(
            "  Solved universal FCI slice b* = {:6.4} B0* (R_opt_T = {:.3} a0*)",
            sl.b_au, sl.refined_triplet_min.0
        );
        slices.push(sl);
    }

    let mut gaas_field_summaries = Vec::new();
    let mut gaas_full_pec_curves = Vec::new();
    for sl in &slices {
        // Skip 0.65, 0.80, 2.1613 in GaAs summary table if redundant, or include key GaAs fields:
        let keep_gaas = ![0.65_f64, 0.80_f64].iter().any(|&x| (sl.b_au - x).abs() < 1e-4);
        if keep_gaas {
            let keep_pec = [0.0, 1.0, 2.2553, 4.7314, 7.0971]
                .iter()
                .any(|&x| (sl.b_au - x).abs() < 0.02);
            let s = map_slice_to_host(
                sl,
                &gaas,
                if keep_pec {
                    Some(&mut gaas_full_pec_curves)
                } else {
                    None
                },
            );
            println!(
                "  GaAs B={:5.2} T ({:4.2} B0*) | T_perp bound={:5} Re={:6.2} nm De={:6.1} uev ({:5.2} K, {:5.1}x 20mK) | R_cross(90)={:?} nm",
                s.b_tesla,
                s.b_au_star,
                s.triplet_perp_bound,
                s.triplet_perp_re_nm.unwrap_or(0.0),
                s.triplet_perp_de_uev,
                s.triplet_perp_de_kelvin,
                s.triplet_perp_ratio_to_20mk,
                s.r_cross_perp_polarized_nm
            );
            gaas_field_summaries.push(s);
        }
    }

    // Basis compression check at 45 T (7.10 B0*) against anisotropic London-GTO basis:
    let re_45t = gaas_field_summaries
        .last()
        .and_then(|s| s.triplet_perp_re_bohr_star)
        .unwrap_or(1.18);
    let de_45t_unaug = gaas_field_summaries.last().unwrap().triplet_perp_de_uev;
    let gaas_45t_basis_check = {
        let b_au = 45.0 / u_gaas.b0_star_tesla;
        let mut field = MagneticField::along_z(b_au);
        field.g_spin = u_gaas.g_eff_star;
        let one = [Nucleus::new(1, [0.0, 0.0, 0.0])];
        let b1 = BasisSet::build_anisotropic_z(&one, b_au, 7, true, true, [0.0; 3]);
        let i1 = compute_molecular_integrals(&b1, &one, &field, 1e-13);
        let s1 = solve_one_electron_spectrum(&i1, None, &field, &u_gaas, true, 1e-8, 1);
        let two = [
            Nucleus::new(1, [-0.5 * re_45t, 0.0, 0.0]),
            Nucleus::new(1, [0.5 * re_45t, 0.0, 0.0]),
        ];
        let b2 = BasisSet::build_anisotropic_z(&two, b_au, 7, true, true, [0.0; 3]);
        let i2 = compute_molecular_integrals(&b2, &two, &field, 1e-13);
        let f2 = solve_two_electron_fci_spin_adapted(&i2, None, &field, &u_gaas, 1e-8, 1, 1)?;
        let de_aniso_uev = (2.0 * s1.energies_total_eh_star[0]
            - f2.triplet.energies_lowest_spin_total_eh_star[0])
            * u_gaas.eh_star_mev
            * 1000.0;
        let rel_pct = 100.0 * (de_aniso_uev - de_45t_unaug).abs() / de_aniso_uev.max(1e-9);
        println!(
            "  GaAs 45 T Basis Check (R={:.3} a0*): un-aug-cc-pvtz De={:.2} uev vs aniso-z De={:.2} uev (diff={:.2}%)",
            re_45t, de_45t_unaug, de_aniso_uev, rel_pct
        );
        BasisCompressionCheck {
            host: gaas.name.clone(),
            b_tesla: 45.0,
            b_au_star: b_au,
            r_bohr_star: re_45t,
            r_nm: re_45t * u_gaas.a0_star_nm,
            de_un_aug_cc_pvtz_uev: de_45t_unaug,
            de_aniso_london_z_uev: de_aniso_uev,
            relative_diff_percent: rel_pct,
        }
    };

    // Angle-resolved J(B, theta) & THz dipole spectroscopy on GaAs donor/dot pairs:
    println!("\n=== [3/6] Computing Angle-Resolved Exchange J(B, theta) & Far-IR/THz Transitions ===");
    let mut gaas_angle_and_thz_sweeps = Vec::new();
    for &(b_t, r_nm_target) in &[
        (6.3407_f64, 26.0_f64),
        (14.30_f64, 18.0_f64),
        (14.30_f64, 25.0_f64),
        (30.0_f64, 15.0_f64),
    ] {
        let r_bohr = r_nm_target / u_gaas.a0_star_nm;
        for &theta_deg in &[0.0_f64, 15.0, 30.0, 45.0, 60.0, 75.0, 90.0] {
            let obs = evaluate_isotropic_donor_pair(
                &gaas,
                "un-aug-cc-pvtz",
                AngularBasis::Cartesian,
                b_t,
                r_bohr,
                theta_deg,
                5,
                true,
            )?;
            gaas_angle_and_thz_sweeps.push(AngleSweepObservable {
                host: gaas.name.clone(),
                b_tesla: b_t,
                b_au_star: obs.b_au_star,
                r_nm: obs.r_nm,
                r_bohr_star: r_bohr,
                theta_deg,
                j0_orbital_uev: obs.j0_orbital_uev,
                j0_orbital_ghz: obs.j0_orbital_ghz,
                delta_e_ts_polarized_uev: obs.delta_e_ts_polarized_uev,
                delta_e_ts_polarized_ghz: obs.delta_e_ts_polarized_ghz,
                binding_triplet_uev: obs.binding_triplet_uev,
                singlet_lowest_thz: obs.singlet_thz_transitions.into_iter().next(),
                triplet_lowest_thz: obs.triplet_thz_transitions.into_iter().next(),
            });
        }
    }

    // =========================================================================
    // 4. InSb, CdTe, and Diluted-Magnetic Cd(0.99)Mn(0.01)Te Sweeps
    // =========================================================================
    println!("\n=== [4/6] Mapping Exact FCI Curves to InSb, CdTe, and Diluted-Magnetic CdMnTe ===");
    let insb_field_summaries: Vec<FieldWellSummary> = slices
        .iter()
        .map(|sl| {
            let s = map_slice_to_host(sl, &insb, None);
            println!(
                "  InSb B={:6.3} T ({:4.2} B0*) | global_T_ground={:5} (dE={:+6.3} meV) | De_T={:6.1} uev ({:5.1} mK)",
                s.b_tesla, s.b_au_star, s.global_unclamped_triplet_ground, s.global_min_t_minus_s_mev, s.triplet_perp_de_uev, s.triplet_perp_de_mk
            );
            s
        })
        .collect();

    let mut cdte_field_summaries = Vec::new();
    let mut cdmnte_field_summaries = Vec::new();
    for sl in slices.iter().filter(|sl| sl.b_au <= 2.26) {
        let s_pure = map_slice_to_host(sl, &cdte, None);
        let s_dms = map_slice_to_host(sl, &cdmnte, None);
        println!(
            "  CdTe vs CdMnTe B={:5.2} T ({:4.2} B0*) | De_T={:6.1} uev ({:4.2} K) | pure global_T={} vs DMS(g_eff*={:+.2}) global_T={}",
            s_pure.b_tesla,
            s_pure.b_au_star,
            s_pure.triplet_perp_de_uev,
            s_pure.triplet_perp_de_kelvin,
            s_pure.global_unclamped_triplet_ground,
            s_dms.g_eff_star,
            s_dms.global_unclamped_triplet_ground
        );
        cdte_field_summaries.push(s_pure);
        cdmnte_field_summaries.push(s_dms);
    }

    // =========================================================================
    // 5. STM-Placed Si:P Donor Pairs (Anisotropic Multi-Valley + Central-Cell + Koiller)
    // =========================================================================
    println!("\n=== [5/6] Computing STM-Placed Si:P Single-Donor & Two-Donor Multi-Valley Curves ===");
    let u_sip = sip.scaled_units();
    let cc_lyman = CentralCellPotential::calibrated_sip_a1(7, true);
    let mut sip_single_donor_benchmarks = Vec::new();
    for &(b_t, valley, use_cc) in &[
        (0.0, ValleyOrientation::Z001, false),
        (0.0, ValleyOrientation::Z001, true),
        (30.0, ValleyOrientation::Z001, false),
        (30.0, ValleyOrientation::X100, false),
        (45.0, ValleyOrientation::Z001, false),
    ] {
        let nuc = [Nucleus::new(1, [0.0, 0.0, 0.0])];
        let mut f = MagneticField::along_z(b_t / u_sip.b0_star_tesla);
        f.g_spin = u_sip.g_eff_star;
        let eta = valley.inverse_mass_weights(u_sip.gamma_aniso);
        let bas = build_sip_valley_basis(&nuc, &f, valley, u_sip.gamma_aniso, 7, true, true, true);
        let cc_opt = if use_cc { Some(cc_lyman) } else { None };
        let ints = compute_anisotropic_mass_1e_integrals(&bas, &nuc, &f, eta, cc_opt);
        let dip = compute_ao_dipole_matrices(&bas, [0.0; 3]);
        let spec = solve_one_electron_spectrum(&ints, Some(&dip), &f, &u_sip, true, 1e-9, 10);
        let gs_mev = spec.energies_spatial_eh_star[0] * u_sip.eh_star_mev;
        let exc_mev: Vec<f64> = spec.energies_spatial_eh_star[1..]
            .iter()
            .take(5)
            .map(|&e| e * u_sip.eh_star_mev)
            .collect();
        sip_single_donor_benchmarks.push(SiPSingleDonorBenchmark {
            b_tesla: b_t,
            valley: format!("{valley:?}"),
            central_cell: use_cc,
            ground_1s_mev: gs_mev,
            excited_levels_mev: exc_mev,
            lyman_transitions: spec.transitions_from_ground.into_iter().take(6).collect(),
        });
    }

    let r_grid_sip = [0.75, 1.05, 1.35, 1.70, 2.05, 2.45, 2.95, 3.60, 4.70];
    let mut sip_pair_summaries = Vec::new();
    for &b_t in &[0.0, 15.0, 32.819, 45.0, 65.638, 85.0, 100.0] {
        let s = summarize_sip_pair_at_field(&sip, ValleyOrientation::Z001, None, b_t, &r_grid_sip, 5)?;
        println!(
            "  Si:P Z001(EMA) B={:6.2} T ({:4.2} B0*) | bound={:5} Re={:5.2} nm De={:6.1} uev ({:5.2} K)",
            s.b_tesla,
            s.b_au_star,
            s.triplet_perp_bound,
            s.triplet_perp_re_nm.unwrap_or(0.0),
            s.triplet_perp_de_uev,
            s.triplet_perp_de_kelvin
        );
        sip_pair_summaries.push(s);
    }

    let cc_pair = CentralCellPotential::calibrated_sip_a1(5, false);
    for &(b_t, val, cc_opt) in &[
        (45.0, ValleyOrientation::Z001, Some(cc_pair)),
        (85.0, ValleyOrientation::Z001, Some(cc_pair)),
        (45.0, ValleyOrientation::Y010, None),
        (85.0, ValleyOrientation::Y010, None),
    ] {
        let s = summarize_sip_pair_at_field(&sip, val, cc_opt, b_t, &r_grid_sip, 5)?;
        println!(
            "  {:24} B={:6.2} T | bound={:5} Re={:5.2} nm De={:6.1} uev ({:5.2} K)",
            s.host,
            s.b_tesla,
            s.triplet_perp_bound,
            s.triplet_perp_re_nm.unwrap_or(0.0),
            s.triplet_perp_de_uev,
            s.triplet_perp_de_kelvin
        );
        sip_pair_summaries.push(s);
    }

    let mut sip_valley_and_cc_point_comparisons = Vec::new();
    for &b_t in &[32.819_f64, 45.0_f64, 85.0_f64] {
        for &(val, cc_opt, phi_deg) in &[
            (ValleyOrientation::Z001, None, 0.0),
            (ValleyOrientation::Z001, None, 45.0),
            (ValleyOrientation::Z001, Some(cc_pair), 0.0),
            (ValleyOrientation::X100, None, 0.0),
            (ValleyOrientation::Y010, None, 0.0),
        ] {
            let p = evaluate_sip_donor_pair(&sip, val, cc_opt, b_t, 2.0, 90.0, phi_deg, 5, 4, true)?;
            sip_valley_and_cc_point_comparisons.push(p);
        }
    }

    let mut sip_koiller_lattice_interference = Vec::new();
    for step in 8..=18 {
        let r_100 = (step as f64) * SI_LATTICE_A_NM;
        let wx = koiller_valley_interference_factor([r_100, 0.0, 0.0], ValleyOrientation::X100);
        let wy = koiller_valley_interference_factor([r_100, 0.0, 0.0], ValleyOrientation::Y010);
        let wz = koiller_valley_interference_factor([r_100, 0.0, 0.0], ValleyOrientation::Z001);
        sip_koiller_lattice_interference.push(SiPLatticeInterferencePoint {
            direction: "[100]".to_string(),
            step_index: step,
            r_nm: r_100,
            koiller_cos2_x100: wx,
            koiller_cos2_y010: wy,
            koiller_cos2_z001: wz,
            bulk_unstrained_6valley_weight: (wx + wy + wz) / 3.0,
            strained_sige_z001_weight: wz,
        });

        let step_110 = SI_LATTICE_A_NM / 2.0_f64.sqrt();
        let r_110 = (step as f64) * step_110;
        let d_xy = r_110 / 2.0_f64.sqrt();
        let wx2 = koiller_valley_interference_factor([d_xy, d_xy, 0.0], ValleyOrientation::X100);
        let wy2 = koiller_valley_interference_factor([d_xy, d_xy, 0.0], ValleyOrientation::Y010);
        let wz2 = koiller_valley_interference_factor([d_xy, d_xy, 0.0], ValleyOrientation::Z001);
        sip_koiller_lattice_interference.push(SiPLatticeInterferencePoint {
            direction: "[110]".to_string(),
            step_index: step,
            r_nm: r_110,
            koiller_cos2_x100: wx2,
            koiller_cos2_y010: wy2,
            koiller_cos2_z001: wz2,
            bulk_unstrained_6valley_weight: (wx2 + wy2 + wz2) / 3.0,
            strained_sige_z001_weight: wz2,
        });
    }

    // =========================================================================
    // 6. Ultracold 87Rb Rydberg-Pair Feasibility in Optical Tweezers (n = 35..60)
    // =========================================================================
    println!("\n=== [6/6] Computing Ultracold 87Rb Rydberg-Pair Scaling & Lifetime Budget ===");
    let mut rydberg_tweezer_feasibility = Vec::new();
    for &n in &[35_u32, 40, 45, 50, 55, 60] {
        let b_match_225 = (2.25 * B0_TESLA / (n as f64).powi(3)).clamp(0.5, 10.0);
        for &is_circ in &[false, true] {
            let rec = analyze_rydberg_pair(n, b_match_225, 86.909_180_5, is_circ);
            if !is_circ {
                println!(
                    "  87Rb n={:2} (low-l) at B={:5.2} T | B_n4={:5.3} T, B_IT={:5.2} T, B_n3={:5.2} T | R_eq={:5.3} um < R_LR={:5.3} um | tau_pair(300K)={:5.1} us, N_osc(300K)={:5.2}",
                    rec.n_principal,
                    rec.b_tesla,
                    rec.b_l_mixing_n4_tesla,
                    rec.b_inglis_teller_n3p5_tesla,
                    rec.b_kepler_cyclotron_n3_tesla,
                    rec.scaled_paramag_r_eq_um,
                    rec.leroy_autoionization_r_um,
                    rec.pair_lifetime_300k_us,
                    rec.coherent_oscillations_300k
                );
            }
            rydberg_tweezer_feasibility.push(rec);
        }
    }

    let out = LabAnaloguesStudyOutput {
        dilution_fridge_20mk_uev: DILUTION_20MK_UEV,
        host_scaling_atlas,
        gaas_field_summaries,
        gaas_full_pec_curves,
        gaas_45t_basis_check,
        gaas_angle_and_thz_sweeps,
        insb_field_summaries,
        cdte_field_summaries,
        cdmnte_field_summaries,
        sip_single_donor_benchmarks,
        sip_pair_summaries,
        sip_valley_and_cc_point_comparisons,
        sip_koiller_lattice_interference,
        rydberg_tweezer_feasibility,
    };

    let json = serde_json::to_string_pretty(&out).map_err(|e| e.to_string())?;
    fs::write("results/lab_analogues.json", json).map_err(|e| e.to_string())?;
    println!("\nWrote results/lab_analogues.json successfully.");
    Ok(())
}
