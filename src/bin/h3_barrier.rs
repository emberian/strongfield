//! H + H2 -> H2 + H in a uniform magnetic field: reactants, saddles free in all nine
//! Cartesian coordinates, Berry-screened barrier dynamics, and the quartet surface.
//!
//! Everything is London-orbital FCI in the M_S = -1/2 sector (one alpha, two beta
//! electrons; spin-down is the low Zeeman branch) unless a sector is given. The field
//! is along +z and its strength is in units of B0. Each subcommand prints one JSON
//! object on a line starting with `JSON `.
//!
//!   reactants <basis> <b>
//!   saddle    <basis> <b> <theta_deg> <frozen|free|sym> [r_seed]
//!   dynamics  <basis> <saddle.json>
//!   spin      <basis> <saddle.json>
//!   sp        <basis> <b> <n_alpha> <n_beta> <x1> ... <x3N>

use serde_json::{json, Value};
use strongfield::basis::{AngularBasis, BasisSet, MagneticField, Nucleus};
use strongfield::fci::{run_fci_with, FciOptions};
use strongfield::fci_berry::fci_berry_curvature;
use strongfield::integrals::compute_molecular_integrals;
use strongfield::spin_crossing::{fci_spin_flip_coupling, so_spin_flip_mo_matrix};
use strongfield::stationary::{fd_hessian, find_stationary, StationaryOptions, StationaryPoint};
use strongfield::vibrations::solve_magnetic_qep;

const LINDEP: f64 = 1e-10;

fn nuclei_of(x: &[f64]) -> Vec<Nucleus> {
    x.chunks(3).map(|c| Nucleus::new(1, [c[0], c[1], c[2]])).collect()
}

fn fci_opts() -> FciOptions {
    FciOptions { residual_tol: 1e-7, max_iter: 400, max_subspace: 0 }
}

/// Lowest `n_roots` FCI energies of the sector at `x`; an unconverged root is an error.
fn energies(basis: &str, field: &MagneticField, na: usize, nb: usize, n_roots: usize, x: &[f64]) -> Result<Vec<f64>, String> {
    let nuc = nuclei_of(x);
    let bs = BasisSet::build(&nuc, basis, field, AngularBasis::Spherical)?;
    let ints = compute_molecular_integrals(&bs, &nuc, field, 1e-14);
    let fci = run_fci_with(&ints, na, nb, field, n_roots, LINDEP, None, &fci_opts())?;
    if fci.n_mo != ints.n_ao {
        return Err(format!("basis lost functions to linear dependence: n_mo={} n_ao={}", fci.n_mo, ints.n_ao));
    }
    if !fci.converged {
        return Err(format!("FCI not converged: residuals {:?}", fci.residual_norms));
    }
    Ok(fci.energies_total)
}

fn dist(x: &[f64], i: usize, j: usize) -> f64 {
    (0..3).map(|a| (x[3 * i + a] - x[3 * j + a]).powi(2)).sum::<f64>().sqrt()
}

/// r12, r23, bend angle at the middle atom (180 = collinear), angle of the end-to-end
/// axis to the field, angle of the plane normal to the field (only meaningful when bent).
fn h3_shape(x: &[f64]) -> Value {
    let v = |i: usize, j: usize| [x[3 * j] - x[3 * i], x[3 * j + 1] - x[3 * i + 1], x[3 * j + 2] - x[3 * i + 2]];
    let n = |a: [f64; 3]| (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    let (a, b, c) = (v(1, 0), v(1, 2), v(0, 2));
    let cosb = ((a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) / (n(a) * n(b))).clamp(-1.0, 1.0);
    let theta = (c[2].abs() / n(c)).clamp(0.0, 1.0).acos().to_degrees();
    json!({"r12": n(a), "r23": n(b), "r13": n(c), "bend_deg": cosb.acos().to_degrees(), "axis_to_field_deg": theta})
}

fn sp_json(sp: &StationaryPoint) -> Value {
    json!({
        "coords": sp.coords, "energy": sp.energy, "grad_max": sp.grad_max, "torque": sp.torque,
        "hess_eigs": sp.hess_eigs, "rot_fraction": sp.rot_fraction, "index": sp.index,
        "iterations": sp.iterations, "converged": sp.converged, "n_energy": sp.n_energy,
        "history": sp.history,
    })
}

fn search_opts(b: f64, freeze: bool, follow: Option<Vec<f64>>) -> StationaryOptions {
    StationaryOptions {
        fd_grad: 2e-3,
        fd_hess: 5e-3,
        grad_tol: 2e-5,
        max_iter: 80,
        trust: 0.12,
        hess_every: 4,
        field_dir: if b > 0.0 { Some([0.0, 0.0, 1.0]) } else { None },
        freeze_rotation: freeze,
        follow,
        translation_invariant: true,
    }
}

fn reactants(basis: &str, b: f64) -> Result<Value, String> {
    let field = MagneticField::along_z(b);
    let e_h = energies(basis, &field, 0, 1, 1, &[0.0, 0.0, 0.0])?[0];
    let mut h2 = Vec::new();
    let thetas: &[f64] = if b > 0.0 { &[0.0, 90.0] } else { &[0.0] };
    for &th in thetas {
        let (s, c) = (th.to_radians().sin(), th.to_radians().cos());
        let x0 = vec![-0.7 * s, 0.0, -0.7 * c, 0.7 * s, 0.0, 0.7 * c];
        let e = |x: &[f64]| energies(basis, &field, 1, 1, 1, x).map(|v| v[0]);
        let sp = find_stationary(&x0, &e, &search_opts(b, false, None))?;
        let trip = energies(basis, &field, 0, 2, 1, &sp.coords)?[0];
        let mut rec = sp_json(&sp);
        rec["theta_deg"] = json!(th);
        rec["r"] = json!(dist(&sp.coords, 0, 1));
        rec["triplet_down_energy_at_this_geometry"] = json!(trip);
        h2.push(rec);
    }
    let e_h2_min = h2.iter().map(|r| r["energy"].as_f64().unwrap()).fold(f64::INFINITY, f64::min);
    Ok(json!({"kind": "reactants", "basis": basis, "b": b, "e_h_down": e_h, "h2": h2,
              "e_reactants_doublet": e_h + e_h2_min, "e_three_h_down": 3.0 * e_h}))
}

fn saddle(basis: &str, b: f64, theta: f64, mode: &str, r_seed: f64) -> Result<Value, String> {
    let field = MagneticField::along_z(b);
    let (s, c) = (theta.to_radians().sin(), theta.to_radians().cos());
    let u = [s, 0.0, c];
    let mut x0 = vec![-r_seed * u[0], 0.0, -r_seed * u[2], 0.0, 0.0, 0.0, r_seed * u[0], 0.0, r_seed * u[2]];
    match mode {
        "sym" => {}
        "frozen" => {
            // Internal perturbation only: asymmetric stretch and a small in-plane bend.
            for a in 0..3 {
                x0[3 + a] += 0.03 * u[a];
            }
            x0[3] += 0.02 * c;
            x0[5] -= 0.02 * s;
        }
        "free" => {
            for a in 0..3 {
                x0[3 + a] += 0.03 * u[a];
            }
            x0[3] += 0.03 * c;
            x0[5] -= 0.03 * s;
            x0[4] += 0.03;
            x0[7] -= 0.04;
            x0[0] += 0.03 * c;
            x0[2] -= 0.03 * s;
        }
        _ => return Err(format!("unknown mode {mode}")),
    }
    let e = |x: &[f64]| energies(basis, &field, 1, 2, 1, x).map(|v| v[0]);
    // Follow the antisymmetric stretch: middle atom along the molecular axis.
    let follow = vec![0.0, 0.0, 0.0, u[0], u[1], u[2], 0.0, 0.0, 0.0];
    let mut opts = search_opts(b, mode == "frozen", Some(follow));
    let mut chain = Vec::new();
    let mut sp = find_stationary(&x0, &e, &opts)?;
    if mode == "free" {
        // A converged point with a second negative curvature along a reorientation is a
        // higher-order saddle: step off it along that mode and search again.
        for _ in 0..4 {
            let extra = (0..sp.hess_eigs.len()).find(|&k| sp.hess_eigs[k] < -2e-6 && sp.rot_fraction[k] > 0.5);
            let Some(k) = extra else { break };
            if !sp.converged {
                break;
            }
            let mut rec = sp_json(&sp);
            rec["shape"] = h3_shape(&sp.coords);
            chain.push(rec);
            let mut x1 = sp.coords.clone();
            for i in 0..x1.len() {
                x1[i] += 0.2 * sp.modes[(i, k)];
            }
            // Keep following the internal unstable mode found so far.
            let react = (0..sp.hess_eigs.len())
                .filter(|&j| sp.rot_fraction[j] < 0.5)
                .min_by(|&a, &b| sp.hess_eigs[a].partial_cmp(&sp.hess_eigs[b]).unwrap())
                .unwrap();
            opts.follow = Some(sp.modes.column(react).iter().copied().collect());
            sp = find_stationary(&x1, &e, &opts)?;
        }
    }
    let roots = energies(basis, &field, 1, 2, 2, &sp.coords)?;
    let quartet = energies(basis, &field, 0, 3, 1, &sp.coords)?[0];
    let mut rec = sp_json(&sp);
    rec["kind"] = json!("saddle");
    rec["basis"] = json!(basis);
    rec["b"] = json!(b);
    rec["theta_seed_deg"] = json!(theta);
    rec["mode"] = json!(mode);
    rec["shape"] = h3_shape(&sp.coords);
    rec["doublet_roots"] = json!(roots);
    rec["quartet_down_energy"] = json!(quartet);
    rec["higher_order_points_left_behind"] = json!(chain);
    Ok(rec)
}

fn dynamics(basis: &str, path: &str) -> Result<Value, String> {
    let (b, x) = read_point(path)?;
    let field = MagneticField::along_z(b);
    let nuc = nuclei_of(&x);
    let e = |y: &[f64]| energies(basis, &field, 1, 2, 1, y).map(|v| v[0]);
    let (e0, _g, hess) = fd_hessian(&x, 5e-3, &e, true)?;
    let dim = x.len();
    let mut out = json!({"kind": "dynamics", "basis": basis, "b": b, "coords": x, "energy": e0, "shape": h3_shape(&x)});
    let zero = nalgebra::DMatrix::<f64>::zeros(dim, dim);
    let (omega_el, steps) = if b > 0.0 {
        // Two step sizes: the difference is the finite-difference error of the curvature.
        let (o1, st) = fci_berry_curvature(&nuc, basis, AngularBasis::Spherical, &field, 1, 2, 5e-3, LINDEP, &fci_opts())?;
        let (o2, _) = fci_berry_curvature(&nuc, basis, AngularBasis::Spherical, &field, 1, 2, 1e-2, LINDEP, &fci_opts())?;
        let diff = (&o1 - &o2).iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        out["berry_step_difference_max"] = json!(diff);
        out["doublet_gap_at_point"] = json!(st.energies[1] - st.energies[0]);
        (o1, 2)
    } else {
        (zero.clone(), 0)
    };
    out["berry_evaluations"] = json!(steps);
    // Per-atom screening: Omega_el block (I,I) xy element against -Z B (full screening
    // of a proton by one co-moving electron would be -b).
    let blocks: Vec<Vec<f64>> = (0..3)
        .map(|i| (0..3).map(|j| omega_el[(3 * i, 3 * j + 1)]).collect())
        .collect();
    out["omega_el_xy_blocks"] = json!(blocks);
    let report = |label: &str, om: &nalgebra::DMatrix<f64>, with_nuclear: bool, out: &mut Value| {
        let f = if with_nuclear { field.clone() } else { MagneticField::along_z(0.0) };
        let m = solve_magnetic_qep(&nuc, &hess, om, &f, 3);
        out[label] = json!({
            "real_cm1": m.real_frequencies_cm1, "unstable_cm1": m.imaginary_frequencies_cm1,
            "bare_real_cm1": m.bare_hessian_real_cm1, "bare_unstable_cm1": m.bare_hessian_imag_cm1,
            "kappa": m.gyroscopic_kappa, "sum_rule_residual": m.sum_rule_residual, "zpve_ha": m.zpve_hartree,
        });
    };
    report("no_magnetic_force", &zero, false, &mut out);
    report("bare_nuclear_lorentz_only", &zero, true, &mut out);
    report("berry_screened", &omega_el, true, &mut out);
    Ok(out)
}

fn read_point(path: &str) -> Result<(f64, Vec<f64>), String> {
    let text = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    let line = text.lines().rev().find(|l| l.starts_with("JSON ")).ok_or("no JSON line")?;
    let rec: Value = serde_json::from_str(&line[5..]).map_err(|e| e.to_string())?;
    let b = rec["b"].as_f64().ok_or("no b")?;
    let x = rec["coords"].as_array().ok_or("no coords")?.iter().map(|v| v.as_f64().unwrap()).collect();
    Ok((b, x))
}

/// Doublet (M_S = -1/2) and quartet (M_S = -3/2) energies and their one-electron
/// Breit-Pauli spin-orbit coupling along a breathing path through the given point
/// (all coordinates scaled about the centroid).
fn spin(basis: &str, path: &str) -> Result<Value, String> {
    let (b, x) = read_point(path)?;
    let field = MagneticField::along_z(b);
    let n = x.len() / 3;
    let c: Vec<f64> = (0..3).map(|a| (0..n).map(|i| x[3 * i + a]).sum::<f64>() / n as f64).collect();
    let mut rows = Vec::new();
    for &s in &[0.9, 1.0, 1.1, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0] {
        let y: Vec<f64> = (0..x.len()).map(|k| c[k % 3] + s * (x[k] - c[k % 3])).collect();
        let nuc = nuclei_of(&y);
        let bs = BasisSet::build(&nuc, basis, &field, AngularBasis::Spherical)?;
        let ints = compute_molecular_integrals(&bs, &nuc, &field, 1e-14);
        let d = run_fci_with(&ints, 1, 2, &field, 1, LINDEP, None, &fci_opts())?;
        let q = run_fci_with(&ints, 0, 3, &field, 1, LINDEP, Some(&d.mo_coeffs), &fci_opts())?;
        let v = so_spin_flip_mo_matrix(&bs, &nuc, &field, &d.mo_coeffs);
        let coupling = fci_spin_flip_coupling(&d, &q, &v).norm();
        rows.push(json!({"scale": s, "e_doublet": d.energies_total[0], "e_quartet": q.energies_total[0],
                         "v_so_ha": coupling, "converged": d.converged && q.converged}));
    }
    Ok(json!({"kind": "spin", "basis": basis, "b": b, "coords": x, "path": rows}))
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let f = |i: usize| -> f64 { args[i].parse().expect("number") };
    let res = match args.get(1).map(|s| s.as_str()) {
        Some("reactants") => reactants(&args[2], f(3)),
        Some("saddle") => saddle(&args[2], f(3), f(4), &args[5], args.get(6).map(|s| s.parse().unwrap()).unwrap_or(1.757)),
        Some("dynamics") => dynamics(&args[2], &args[3]),
        Some("spin") => spin(&args[2], &args[3]),
        Some("sp") => {
            let x: Vec<f64> = args[6..].iter().map(|s| s.parse().expect("coordinate")).collect();
            let field = MagneticField::along_z(f(3));
            let (na, nb): (usize, usize) = (args[4].parse().unwrap(), args[5].parse().unwrap());
            energies(&args[2], &field, na, nb, 2, &x)
                .map(|e| json!({"kind": "sp", "basis": args[2], "b": f(3), "n_alpha": na, "n_beta": nb, "coords": x, "roots": e}))
        }
        _ => Err("usage: h3_barrier reactants|saddle|dynamics|sp ... (see the file header)".to_string()),
    };
    match res {
        Ok(v) => {
            println!("JSON {v}");
        }
        Err(e) => {
            eprintln!("ERROR {e}");
            std::process::exit(1);
        }
    }
}
