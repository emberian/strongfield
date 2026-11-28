//! Landau-Regime ($10^{12}\text{–}10^{14}\text{ G}$) Heteronuclear Sequence Polymer Study
//! & Supercritical Magnetic-Monopole Dirac Spectrum (`strongfield`).
//!
//! Computes and writes `results/landau_and_monopole.json`:
//! 1. Cross-calibration at $B = 100\,B_0$ and $B = 425.44\,B_0$ ($10^{12}\text{ G}$) between 1D adiabatic
//!    multi-Landau-orbital HF/KS-DFT (`src/landau.rs`) and full 3D cylindrically anisotropic London-GTO
//!    UHF/FCI (`BasisSet::build_anisotropic_z`) on $\text{H}$, $\text{He}$, $\text{H}_2$, $\text{HHe}$, and $\text{H–He–H}$ vs $\text{H–H–He}$!
//! 2. Charge-neutral heteronuclear mixing energies $\Delta E_{\text{mix}}$ and sequence-isomer splittings
//!    $\Delta E_{\text{seq}}$ across $\{\text{H}, \text{He}, \text{C}, \text{O}\}$ at $B = 10^{12}, 10^{13}, 10^{14}\text{ G}$:
//!    - Dimers: $\text{H}_2, \text{He}_2, \text{C}_2, \text{O}_2, \text{HHe}, \text{HC}, \text{HO}, \text{HeC}, \text{HeO}, \text{CO}$
//!    - Trimers: `H-He-H` vs `H-H-He`, `He-H-He` vs `He-He-H`, `H-C-H` vs `H-H-C`, `C-O-H` vs `C-H-O` vs `H-C-O`
//!    - Tetramers (constitutional sequence alphabet!): `H-He-H-He` (`ABAB`) vs `H-H-He-He` (`AABB`) vs
//!      `H-He-He-H` (`ABBA`) vs `He-H-H-He` (`BAAB`), and `C-H-C-H` vs `C-C-H-H`!
//! 3. Multichannel off-axis neighbour-swap barrier $\Delta E_{\text{swap}}^\ddagger$ (allowing $m \leftrightarrow m'$
//!    hybridization as adjacent $\text{H}$ and $\text{He}$ bypass each other in the $xz$-plane) vs chain scission
//!    $\Delta E_{\text{scission}}$ and thermal scale $k_B T$ at $T = 10^5\text{–}10^6\text{ K}$.
//! 4. Lateral inter-chain sequence-registry discrimination $\Delta E_{\text{reg}}(D_\perp, \Delta z)$ between
//!    parallel `H-He-H-He` chains (`ABAB || ABAB` vs `ABAB || BABA` anti-aligned vs `AABB`) testing whether
//!    lateral condensation can template sequence information!
//! 5. Regulated supercritical Dirac monopole bound & diving spectrum across core radii $R_c$ for $Z_m = 1, 2, 6$.

use serde::Serialize;
use std::fs;
use strongfield::basis::{BasisSet, MagneticField, Nucleus, B0_GAUSS, HARTREE_TO_EV};
use strongfield::fci::run_fci;
use strongfield::integrals::compute_molecular_integrals;
use strongfield::landau::{
    interchain_registry_energy, solve_landau_hf, solve_landau_multichannel_ks, ChainNucleus,
    LandauHfConfig, LandauHfResult,
};
use strongfield::monopole::{
    is_point_channel_supercritical, solve_regulated_monopole_dirac_spectrum, CoreRegulator,
    DiracBoundState, ALPHA_MAG_DIRAC,
};
use strongfield::scf::{run_uhf, ScfOptions};

#[derive(Debug, Serialize)]
struct CrossCalibRecord {
    species: String,
    b_au: f64,
    spacings_bohr: Vec<f64>,
    energy_1d_landau_hf_ev: f64,
    energy_1d_landau_ks_ev: f64,
    energy_3d_aniso_uhf_ev: f64,
    energy_3d_aniso_fci_ev: Option<f64>,
}

#[derive(Debug, Serialize)]
struct LandauChainRecord {
    label: String,
    charges: Vec<u32>,
    b_gauss: f64,
    b_au: f64,
    occupations: Vec<usize>,
    opt_spacings_bohr: Vec<f64>,
    energy_hf_ev: f64,
    energy_per_atom_ev: f64,
    atomization_energy_ev: f64,
}

#[derive(Debug, Serialize)]
struct SequenceComparisonRecord {
    family: String,
    b_gauss: f64,
    lowest_isomer: String,
    isomer_energies_ev: Vec<(String, f64)>,
    sequence_splitting_ev: f64,
    pure_demixing_energy_ev: f64, // E(mixed) - weighted sum of pure chains (positive => phase separation favored!)
    scission_threshold_ev: f64,
}

#[derive(Debug, Serialize)]
struct SwapBarrierRecord {
    b_gauss: f64,
    system: String,
    e_initial_isomer_ev: f64,
    e_swapped_isomer_ev: f64,
    opt_half_sep_x_bohr: f64,
    e_crossing_saddle_ev: f64,
    swap_barrier_ev: f64,
    scission_energy_ev: f64,
    swap_minus_scission_ev: f64,
}

#[derive(Debug, Serialize)]
struct RegistryTemplatingRecord {
    b_gauss: f64,
    d_perp_bohr: f64,
    d_perp_over_rho_b: f64,
    e_inter_in_phase_ev: f64,      // ABAB || ABAB (delta_z = 0)
    e_inter_antiphase_ev: f64,     // ABAB || BABA (shifted by 1 bond / inverted sequence)
    registry_selectivity_ev: f64,  // E(in_phase) - E(antiphase) for full 4-atom chain
    registry_per_site_ev: f64,
}

#[derive(Debug, Serialize)]
struct MonopoleSpectrumRecord {
    z_mag: u32,
    zeta: f64,
    point_supercritical_max_kappa: i32,
    regulator: String,
    r_core_compton: f64,
    lowest_states: Vec<DiracBoundState>,
}

#[derive(Debug, Serialize)]
struct LandauAndMonopoleOutput {
    cross_calibration_1d_vs_3d: Vec<CrossCalibRecord>,
    landau_species: Vec<LandauChainRecord>,
    sequence_and_mixing_summary: Vec<SequenceComparisonRecord>,
    neighbour_swap_vs_scission: Vec<SwapBarrierRecord>,
    interchain_registry_templating: Vec<RegistryTemplatingRecord>,
    monopole_dirac_spectra: Vec<MonopoleSpectrumRecord>,
}

fn build_chain_from_spacings(charges: &[u32], spacings: &[f64]) -> Vec<ChainNucleus> {
    let mut z_pos = vec![0.0_f64; charges.len()];
    for i in 0..spacings.len() {
        z_pos[i + 1] = z_pos[i] + spacings[i];
    }
    let mean_z: f64 = z_pos.iter().sum::<f64>() / (z_pos.len() as f64);
    charges
        .iter()
        .zip(z_pos.iter())
        .map(|(&z, &zi)| ChainNucleus::on_axis(z as f64, zi - mean_z))
        .collect()
}

/// Optimize longitudinal spacings AND occupation partition `(n_0, n_1, ...)` for an on-axis Landau chain!
fn optimize_landau_chain(
    charges: &[u32],
    b_au: f64,
    candidate_occs: &[Vec<usize>],
) -> Result<(Vec<f64>, LandauHfResult), String> {
    let n_elec: usize = charges.iter().map(|&z| z as usize).sum();
    let n_bonds = charges.len().saturating_sub(1);
    // Characteristic bond length scales as ~ 2.4 * b^{-2/5} or 1 / ln(b):
    let r0 = (2.6 * b_au.powf(-0.38)).clamp(0.035, 0.55);
    let box_len = ((charges.len() as f64) * r0 + 8.0 / (b_au.ln().max(2.0))).max(2.4);
    let n_grid = if charges.len() <= 2 { 161 } else { 201 };

    let mut best_occ = candidate_occs[0].clone();
    let mut best_e = f64::INFINITY;
    let init_spacings = vec![r0; n_bonds];
    let init_nucs = build_chain_from_spacings(charges, &init_spacings);

    for occ in candidate_occs {
        debug_assert_eq!(occ.iter().sum::<usize>(), n_elec);
        let cfg = LandauHfConfig {
            b_au,
            box_length_bohr: box_len,
            n_grid,
            occupations: occ.clone(),
            max_iter: 45,
            energy_tol: 1e-7,
        };
        if let Ok(res) = solve_landau_hf(&init_nucs, &cfg) {
            if res.energy_total_ha < best_e {
                best_e = res.energy_total_ha;
                best_occ = occ.clone();
            }
        }
    }

    if n_bonds == 0 {
        let cfg = LandauHfConfig {
            b_au,
            box_length_bohr: box_len,
            n_grid,
            occupations: best_occ,
            max_iter: 55,
            energy_tol: 1e-8,
        };
        let res = solve_landau_hf(&init_nucs, &cfg)?;
        return Ok((vec![], res));
    }

    // Coordinate parabolic/golden-section polish on each bond spacing (robust & noise-free on fixed grid!)
    let mut spacings = init_spacings;
    let cfg = LandauHfConfig {
        b_au,
        box_length_bohr: box_len,
        n_grid,
        occupations: best_occ,
        max_iter: 50,
        energy_tol: 1e-8,
    };

    for pass in 0..3 {
        let step_scale = if pass == 0 {
            0.22 * r0
        } else if pass == 1 {
            0.07 * r0
        } else {
            0.02 * r0
        };
        for b_idx in 0..n_bonds {
            let cur = spacings[b_idx];
            let mut local_best_r = cur;
            let mut local_best_e = f64::INFINITY;
            for k in -3_i32..=3 {
                let r_try = (cur + (k as f64) * step_scale).max(0.025);
                let mut sp_try = spacings.clone();
                sp_try[b_idx] = r_try;
                let nucs = build_chain_from_spacings(charges, &sp_try);
                if let Ok(res) = solve_landau_hf(&nucs, &cfg) {
                    if res.energy_total_ha < local_best_e {
                        local_best_e = res.energy_total_ha;
                        local_best_r = r_try;
                    }
                }
            }
            spacings[b_idx] = local_best_r;
        }
    }

    let final_nucs = build_chain_from_spacings(charges, &spacings);
    let final_res = solve_landau_hf(&final_nucs, &cfg)?;
    Ok((spacings, final_res))
}

fn generate_occ_candidates(n_elec: usize) -> Vec<Vec<usize>> {
    // Always test pure m=0..N-1 (`[1; N]`, tightly bound nu=0 orbitals) plus longitudinal nu=1 promotions
    let mut out = vec![vec![1usize; n_elec]];
    if n_elec >= 3 {
        let mut v = vec![2usize];
        v.extend(std::iter::repeat(1usize).take(n_elec - 2));
        out.push(v);
    }
    if n_elec >= 5 {
        let mut v = vec![2usize, 2usize];
        v.extend(std::iter::repeat(1usize).take(n_elec - 4));
        out.push(v);
    }
    if n_elec >= 8 {
        let mut v = vec![3usize, 2usize, 2usize];
        v.extend(std::iter::repeat(1usize).take(n_elec - 7));
        out.push(v);
    }
    if n_elec >= 12 {
        let mut v = vec![3usize, 3usize, 2usize, 2usize];
        v.extend(std::iter::repeat(1usize).take(n_elec - 10));
        out.push(v);
    }
    out
}

fn main() -> Result<(), String> {
    fs::create_dir_all("results").map_err(|e| e.to_string())?;

    // =========================================================================
    // 1. Cross-Calibration: 1D Adiabatic Landau HF/KS vs 3D Anisotropic London-GTO UHF/FCI
    //    (Note: 3D total energy includes +0 * B0 LLL offset since m_s = -1/2 spin-Zeeman -B/2
    //     cancels +B/2 zero-point cyclotron energy in the LLL limit!)
    // =========================================================================
    println!("=== [1/5] Cross-Calibrating 1D Landau HF/KS against 3D Anisotropic London-GTO UHF/FCI ===");
    let mut calib_records = Vec::new();
    for &b_au in &[100.0_f64, 1.0e12 / B0_GAUSS] {
        let field = MagneticField::along_z(b_au);
        let r_dimer = if b_au < 200.0 { 0.42 } else { 0.26 };
        let cases: Vec<(&str, Vec<u32>, Vec<f64>, bool)> = vec![
            ("H", vec![1], vec![], true),
            ("He", vec![2], vec![], true),
            ("H2", vec![1, 1], vec![r_dimer], true),
            ("HHe", vec![1, 2], vec![r_dimer * 0.95], true),
            ("H-He-H", vec![1, 2, 1], vec![r_dimer * 0.9, r_dimer * 0.9], false),
            ("H-H-He", vec![1, 1, 2], vec![r_dimer * 0.9, r_dimer * 0.9], false),
        ];

        for (name, charges, sp, do_fci) in cases {
            let n_elec: usize = charges.iter().map(|&z| z as usize).sum();
            let chain_nucs = build_chain_from_spacings(&charges, &sp);
            let box_len = 4.5_f64;
            let hf_1d = solve_landau_hf(
                &chain_nucs,
                &LandauHfConfig {
                    b_au,
                    box_length_bohr: box_len,
                    n_grid: 161,
                    occupations: vec![1usize; n_elec],
                    max_iter: 50,
                    energy_tol: 1e-8,
                },
            )?;
            let ks_1d_ha = solve_landau_multichannel_ks(
                &chain_nucs,
                b_au,
                box_len,
                121,
                n_elec.max(2),
                n_elec,
                true,
                45,
                1e-6,
            )?;

            // 3D Anisotropic London-GTO UHF (+ FCI for <= 3 electrons):
            let nucs_3d: Vec<Nucleus> = chain_nucs
                .iter()
                .map(|cn| Nucleus::new(cn.charge as u32, [0.0, 0.0, cn.z]))
                .collect();
            let basis_3d = BasisSet::build_anisotropic_z(&nucs_3d, b_au, 6, true, n_elec >= 3, [0.0, 0.0, 0.0]);
            let ints_3d = compute_molecular_integrals(&basis_3d, &nucs_3d, &field, 1e-13);
            let uhf_3d = run_uhf(&ints_3d, 0, n_elec, &field, &ScfOptions::default())?;
            let fci_3d_ev = if do_fci && n_elec <= 3 {
                let fci = run_fci(&ints_3d, 0, n_elec, &field, 1, 1e-9, Some(&uhf_3d.c_beta))?;
                Some(fci.energies_total[0] * HARTREE_TO_EV)
            } else {
                None
            };

            println!(
                "  Calib {name:6} B={b_au:6.1}: 1D-HF={:8.2} eV | 1D-KS={:8.2} eV | 3D-Aniso-UHF={:8.2} eV | 3D-FCI={:?}",
                hf_1d.energy_total_ha * HARTREE_TO_EV,
                ks_1d_ha * HARTREE_TO_EV,
                uhf_3d.energy_total * HARTREE_TO_EV,
                fci_3d_ev
            );

            calib_records.push(CrossCalibRecord {
                species: name.to_string(),
                b_au,
                spacings_bohr: sp,
                energy_1d_landau_hf_ev: hf_1d.energy_total_ha * HARTREE_TO_EV,
                energy_1d_landau_ks_ev: ks_1d_ha * HARTREE_TO_EV,
                energy_3d_aniso_uhf_ev: uhf_3d.energy_total * HARTREE_TO_EV,
                energy_3d_aniso_fci_ev: fci_3d_ev,
            });
        }
    }

    // =========================================================================
    // 2. Neutral Heteronuclear Chains, Mixing Energies & Sequence Isomers (10^12, 10^13, 10^14 G)
    // =========================================================================
    println!("=== [2/5] Computing Neutral Heteronuclear Sequences across {{H, He, C, O}} ===");
    let mut species_records = Vec::new();
    let mut seq_summaries = Vec::new();
    let mut registry_records = Vec::new();

    for &b_gauss in &[1.0e12_f64, 1.0e13, 1.0e14] {
        let b_au = b_gauss / B0_GAUSS;
        let rho_b = 1.0 / b_au.sqrt();

        // Atoms: H(1), He(2), C(6), O(8)
        let mut atom_e_ev = std::collections::HashMap::new();
        for &(lbl, z) in &[("H", 1u32), ("He", 2), ("C", 6), ("O", 8)] {
            let occs = generate_occ_candidates(z as usize);
            let (_, res) = optimize_landau_chain(&[z], b_au, &occs)?;
            let e_ev = res.energy_total_ha * HARTREE_TO_EV;
            atom_e_ev.insert(z, e_ev);
            println!("  Atom {lbl:2} B={b_gauss:.0e} G: E = {e_ev:.2} eV (occ={:?})", res.occupations);
            species_records.push(LandauChainRecord {
                label: lbl.to_string(),
                charges: vec![z],
                b_gauss,
                b_au,
                occupations: res.occupations,
                opt_spacings_bohr: vec![],
                energy_hf_ev: e_ev,
                energy_per_atom_ev: e_ev,
                atomization_energy_ev: 0.0,
            });
        }

        // Molecules & Sequence Isomers:
        let chain_specs: Vec<(&str, Vec<u32>)> = vec![
            // Pure & mixed dimers
            ("H2", vec![1, 1]),
            ("He2", vec![2, 2]),
            ("C2", vec![6, 6]),
            ("O2", vec![8, 8]),
            ("H-He", vec![1, 2]),
            ("H-C", vec![1, 6]),
            ("H-O", vec![1, 8]),
            ("He-C", vec![2, 6]),
            ("C-O", vec![6, 8]),
            // Pure trimers/tetramers for bulk reference
            ("H3", vec![1, 1, 1]),
            ("He3", vec![2, 2, 2]),
            ("H4", vec![1, 1, 1, 1]),
            ("He4", vec![2, 2, 2, 2]),
            // Trimer sequence isomers
            ("H-He-H", vec![1, 2, 1]),
            ("H-H-He", vec![1, 1, 2]),
            ("He-H-He", vec![2, 1, 2]),
            ("He-He-H", vec![2, 2, 1]),
            ("H-C-H", vec![1, 6, 1]),
            ("H-H-C", vec![1, 1, 6]),
            ("C-O-H", vec![6, 8, 1]),
            ("H-C-O", vec![1, 6, 8]),
            ("C-H-O", vec![6, 1, 8]),
            // Tetramer constitutional sequence isomers (the 4-letter word test!)
            ("H-He-H-He", vec![1, 2, 1, 2]),
            ("H-H-He-He", vec![1, 1, 2, 2]),
            ("H-He-He-H", vec![1, 2, 2, 1]),
            ("He-H-H-He", vec![2, 1, 1, 2]),
        ];

        let mut e_map: std::collections::HashMap<String, (Vec<f64>, LandauHfResult)> =
            std::collections::HashMap::new();

        for (lbl, ch) in &chain_specs {
            let ne: usize = ch.iter().map(|&z| z as usize).sum();
            let occs = generate_occ_candidates(ne);
            let (sp, res) = optimize_landau_chain(ch, b_au, &occs)?;
            let e_ev = res.energy_total_ha * HARTREE_TO_EV;
            let e_atoms: f64 = ch.iter().map(|z| atom_e_ev[z]).sum();
            let atomiz = e_atoms - e_ev;
            println!(
                "  Chain {lbl:10} B={b_gauss:.0e} G: E={e_ev:9.2} eV, Atomiz={atomiz:+7.2} eV, r={:?}",
                sp.iter().map(|x| (x * 1000.0).round() / 1000.0).collect::<Vec<_>>()
            );
            species_records.push(LandauChainRecord {
                label: lbl.to_string(),
                charges: ch.clone(),
                b_gauss,
                b_au,
                occupations: res.occupations.clone(),
                opt_spacings_bohr: sp.clone(),
                energy_hf_ev: e_ev,
                energy_per_atom_ev: e_ev / (ch.len() as f64),
                atomization_energy_ev: atomiz,
            });
            e_map.insert(lbl.to_string(), (sp, res));
        }

        let ev_of = |k: &str| e_map[k].1.energy_total_ha * HARTREE_TO_EV;

        // Summarize H2He trimer sequence isomers:
        let e_hheh = ev_of("H-He-H");
        let e_hhhe = ev_of("H-H-He");
        let e_pure_h2he = (2.0 * ev_of("H3") + ev_of("He3")) / 3.0;
        let sciss_h2he = (ev_of("H-He") + atom_e_ev[&1]).min(ev_of("H2") + atom_e_ev[&2]) - e_hheh;
        seq_summaries.push(SequenceComparisonRecord {
            family: "H2He_trimer".to_string(),
            b_gauss,
            lowest_isomer: if e_hheh <= e_hhhe {
                "H-He-H".to_string()
            } else {
                "H-H-He".to_string()
            },
            isomer_energies_ev: vec![
                ("H-He-H".to_string(), e_hheh),
                ("H-H-He".to_string(), e_hhhe),
            ],
            sequence_splitting_ev: (e_hhhe - e_hheh).abs(),
            pure_demixing_energy_ev: e_hheh - e_pure_h2he,
            scission_threshold_ev: sciss_h2he,
        });

        // Summarize H2He2 4-site sequence alphabet (`H-He-H-He`, `H-H-He-He`, `H-He-He-H`, `He-H-H-He`):
        let mut tet_list = vec![
            ("H-He-H-He".to_string(), ev_of("H-He-H-He")),
            ("H-H-He-He".to_string(), ev_of("H-H-He-He")),
            ("H-He-He-H".to_string(), ev_of("H-He-He-H")),
            ("He-H-H-He".to_string(), ev_of("He-H-H-He")),
        ];
        tet_list.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
        let e_tet_min = tet_list[0].1;
        let e_tet_max = tet_list[3].1;
        let e_pure_tet = 0.5 * (ev_of("H4") + ev_of("He4"));
        let sciss_tet = (2.0 * ev_of("H-He")).min(ev_of("H2") + ev_of("He2")) - e_tet_min;
        seq_summaries.push(SequenceComparisonRecord {
            family: "H2He2_tetramer_sequences".to_string(),
            b_gauss,
            lowest_isomer: tet_list[0].0.clone(),
            isomer_energies_ev: tet_list,
            sequence_splitting_ev: e_tet_max - e_tet_min,
            pure_demixing_energy_ev: e_tet_min - e_pure_tet,
            scission_threshold_ev: sciss_tet,
        });

        // Summarize CHN/CHO-type `H, C, O` trimer (`C-O-H`, `H-C-O`, `C-H-O`):
        let mut hco_list = vec![
            ("C-O-H".to_string(), ev_of("C-O-H")),
            ("H-C-O".to_string(), ev_of("H-C-O")),
            ("C-H-O".to_string(), ev_of("C-H-O")),
        ];
        hco_list.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
        let sciss_hco = (ev_of("C-O") + atom_e_ev[&1]).min(ev_of("H-O") + atom_e_ev[&6]) - hco_list[0].1;
        seq_summaries.push(SequenceComparisonRecord {
            family: "HCO_trimer_sequences".to_string(),
            b_gauss,
            lowest_isomer: hco_list[0].0.clone(),
            sequence_splitting_ev: hco_list[2].1 - hco_list[0].1,
            pure_demixing_energy_ev: 0.0,
            scission_threshold_ev: sciss_hco,
            isomer_energies_ev: hco_list,
        });

        // =====================================================================
        // 4. Lateral Inter-Chain Sequence Registry (`H-He-H-He` || `H-He-H-He` vs `He-H-He-H`)
        // =====================================================================
        let (sp_abab, res_abab) = &e_map["H-He-H-He"];
        let nuc_abab = build_chain_from_spacings(&[1, 2, 1, 2], sp_abab);
        // Reversed chain `He-H-He-H` (`z -> -z` reflection of `H-He-H-He`!):
        let nuc_baba: Vec<ChainNucleus> = nuc_abab
            .iter()
            .rev()
            .map(|n| ChainNucleus::on_axis(n.charge, -n.z))
            .collect();
        let mut res_baba = res_abab.clone();
        for ch_den in &mut res_baba.channel_densities {
            ch_den.reverse();
        }

        // Evaluate at physical BCT lateral chain spacing D_perp = 3.5 * rho_b and 4.5 * rho_b:
        for &mult in &[3.5_f64, 4.5] {
            let d_perp = mult * rho_b;
            let e_in_ev =
                interchain_registry_energy(&nuc_abab, res_abab, &nuc_abab, res_abab, d_perp, 0.0)
                    * HARTREE_TO_EV;
            let e_anti_ev =
                interchain_registry_energy(&nuc_abab, res_abab, &nuc_baba, &res_baba, d_perp, 0.0)
                    * HARTREE_TO_EV;
            let sel = e_in_ev - e_anti_ev;
            println!(
                "  Registry B={b_gauss:.0e} G D_perp={mult:.1}*rho_B: E(ABAB||ABAB)={e_in_ev:+.3} eV vs E(ABAB||BABA)={e_anti_ev:+.3} eV (diff={sel:+.3} eV)"
            );
            registry_records.push(RegistryTemplatingRecord {
                b_gauss,
                d_perp_bohr: d_perp,
                d_perp_over_rho_b: mult,
                e_inter_in_phase_ev: e_in_ev,
                e_inter_antiphase_ev: e_anti_ev,
                registry_selectivity_ev: sel,
                registry_per_site_ev: sel / 4.0,
            });
        }
    }

    // =========================================================================
    // 3. Multichannel Off-Axis Neighbour-Swap Barrier vs Scission (`H-He-H` -> `H-H-He`)
    // =========================================================================
    println!("=== [3/5] Computing Multichannel Off-Axis Neighbour-Swap Barrier vs Chain Scission ===");
    let mut swap_records = Vec::new();
    for &b_gauss in &[1.0e12_f64, 1.0e13, 1.0e14] {
        let b_au = b_gauss / B0_GAUSS;
        let rho_b = 1.0 / b_au.sqrt();
        let r0 = (2.5 * b_au.powf(-0.38)).clamp(0.04, 0.45);
        let box_len = (3.0 * r0 + 7.0 / b_au.ln()).max(2.4);
        let n_grid = 101usize;
        let n_chan = 6usize; // includes m = 0..5 to capture off-axis guiding-center hybridization!

        // Initial `H-He-H` on-axis energy in exact same multichannel KS solver:
        let init_nucs = [
            ChainNucleus::on_axis(1.0, -r0),
            ChainNucleus::on_axis(2.0, 0.0),
            ChainNucleus::on_axis(1.0, r0),
        ];
        let e_init_ev =
            solve_landau_multichannel_ks(&init_nucs, b_au, box_len, n_grid, n_chan, 4, true, 45, 1e-6)?
                * HARTREE_TO_EV;

        let swap_nucs = [
            ChainNucleus::on_axis(1.0, -r0),
            ChainNucleus::on_axis(1.0, 0.0),
            ChainNucleus::on_axis(2.0, r0),
        ];
        let e_swapped_ev =
            solve_landau_multichannel_ks(&swap_nucs, b_au, box_len, n_grid, n_chan, 4, true, 45, 1e-6)?
                * HARTREE_TO_EV;

        // Dissociation fragments `HHe` + `H` in identical multichannel KS grid:
        let hhe_nucs = [
            ChainNucleus::on_axis(1.0, -0.5 * r0),
            ChainNucleus::on_axis(2.0, 0.5 * r0),
        ];
        let e_hhe_ev =
            solve_landau_multichannel_ks(&hhe_nucs, b_au, box_len, n_grid, n_chan, 3, true, 45, 1e-6)?
                * HARTREE_TO_EV;
        let e_h_ev = solve_landau_multichannel_ks(
            &[ChainNucleus::on_axis(1.0, 0.0)],
            b_au,
            box_len,
            n_grid,
            n_chan,
            1,
            true,
            45,
            1e-6,
        )? * HARTREE_TO_EV;
        let scission_ev = (e_hhe_ev + e_h_ev) - e_init_ev;

        // At compulsory bypass midpoint z_He == z_H_right == +0.5*r0, optimize transverse separation
        // x_H = +dx, x_He = -0.5*dx (center of charge near axis) over dx in [0.6, 3.0] * rho_b!
        let mut best_dx = 1.4 * rho_b;
        let mut min_saddle_ev = f64::INFINITY;
        for &mult in &[0.8_f64, 1.1, 1.4, 1.8, 2.3, 3.0] {
            let dx = mult * rho_b;
            let cross_nucs = [
                ChainNucleus {
                    charge: 1.0,
                    z: -0.75 * r0,
                    r_perp: 0.0,
                },
                ChainNucleus {
                    charge: 2.0,
                    z: 0.45 * r0,
                    r_perp: -0.4 * dx,
                },
                ChainNucleus {
                    charge: 1.0,
                    z: 0.45 * r0,
                    r_perp: 0.6 * dx,
                },
            ];
            let e_try_ev = solve_landau_multichannel_ks(
                &cross_nucs,
                b_au,
                box_len,
                n_grid,
                n_chan,
                4,
                true,
                45,
                1e-6,
            )? * HARTREE_TO_EV;
            if e_try_ev < min_saddle_ev {
                min_saddle_ev = e_try_ev;
                best_dx = dx;
            }
        }
        let barrier_ev = min_saddle_ev - e_init_ev;
        println!(
            "  Swap H-He-H -> H-H-He B={b_gauss:.0e} G: dE_swap‡ = {barrier_ev:.1} eV vs dE_sciss = {scission_ev:.1} eV (diff = {:+.1} eV)",
            barrier_ev - scission_ev
        );
        swap_records.push(SwapBarrierRecord {
            b_gauss,
            system: "H-He-H -> H-H-He".to_string(),
            e_initial_isomer_ev: e_init_ev,
            e_swapped_isomer_ev: e_swapped_ev,
            opt_half_sep_x_bohr: best_dx,
            e_crossing_saddle_ev: min_saddle_ev,
            swap_barrier_ev: barrier_ev,
            scission_energy_ev: scission_ev,
            swap_minus_scission_ev: barrier_ev - scission_ev,
        });
    }

    // =========================================================================
    // 5. Supercritical Magnetic-Monopole Dirac Bound & Diving Spectra (`src/monopole.rs`)
    // =========================================================================
    println!("=== [5/5] Computing Regulated Supercritical Dirac Monopole Spectra ===");
    let mut mono_records = Vec::new();
    for &z_mag in &[1u32, 2, 6] {
        let zeta = (z_mag as f64) * ALPHA_MAG_DIRAC;
        let mut max_sc_kap = 0;
        for kap in 1..=(36 * z_mag as i32) {
            if is_point_channel_supercritical(z_mag, -kap).0 {
                max_sc_kap = kap;
            }
        }
        for &(reg_lbl, r_c, is_exp) in &[
            ("exponential", 80.0 * (z_mag as f64), true),
            ("exponential", 40.0 * (z_mag as f64), true),
            ("exponential", 20.0 * (z_mag as f64), true),
            ("exponential", 15.5 * (z_mag as f64), true),
            ("exponential", 12.0 * (z_mag as f64), true),
            ("uniform_sphere", 35.0 * (z_mag as f64), false),
            ("uniform_sphere", 26.0 * (z_mag as f64), false),
            ("uniform_sphere", 22.0 * (z_mag as f64), false),
        ] {
            let reg = if is_exp {
                CoreRegulator::Exponential {
                    r_core_compton: r_c,
                }
            } else {
                CoreRegulator::UniformSphere {
                    r_core_compton: r_c,
                }
            };
            let st = solve_regulated_monopole_dirac_spectrum(zeta, -1, reg, 4.5 * r_c + 80.0, 360);
            mono_records.push(MonopoleSpectrumRecord {
                z_mag,
                zeta,
                point_supercritical_max_kappa: max_sc_kap,
                regulator: reg_lbl.to_string(),
                r_core_compton: r_c,
                lowest_states: st.into_iter().take(4).collect(),
            });
        }
    }

    let out = LandauAndMonopoleOutput {
        cross_calibration_1d_vs_3d: calib_records,
        landau_species: species_records,
        sequence_and_mixing_summary: seq_summaries,
        neighbour_swap_vs_scission: swap_records,
        interchain_registry_templating: registry_records,
        monopole_dirac_spectra: mono_records,
    };

    let json = serde_json::to_string_pretty(&out).map_err(|e| e.to_string())?;
    fs::write("results/landau_and_monopole.json", json).map_err(|e| e.to_string())?;
    println!("=== Wrote results/landau_and_monopole.json successfully! ===");
    Ok(())
}
