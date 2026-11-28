//! Reference points for the cross-check against independent open codes (see `xcheck/README.md`).
//!
//! One line per case, tagged `XC`, with whitespace-separated `key=value` fields so that
//! `xcheck/compare.py` can join them with the PySCF / HelFEM side by `(tag, basis)`.
//!
//! Optional argument: a comma-separated list of tag prefixes to run (default: everything),
//! e.g. `xcheck_points z0,par`.

use std::io::{self, Write};
use std::time::Instant;
use strongfield::basis::{AngularBasis, BasisSet, MagneticField, Nucleus};
use strongfield::fci::run_fci;
use strongfield::integrals::compute_molecular_integrals;
use strongfield::scf::{run_rhf, run_uhf, ScfOptions};

const LINDEP: f64 = 1e-12;
const SCHWARZ: f64 = 1e-15;

fn fl() {
    let _ = io::stdout().flush();
}

fn h_chain_z(zs: &[f64], shift: [f64; 3]) -> Vec<Nucleus> {
    zs.iter().map(|&z| Nucleus::new(1, [shift[0], shift[1], shift[2] + z])).collect()
}

fn h_chain_x(xs: &[f64]) -> Vec<Nucleus> {
    xs.iter().map(|&x| Nucleus::new(1, [x, 0.0, 0.0])).collect()
}

fn fci_case(tag: &str, bname: &str, nuclei: &[Nucleus], field: &MagneticField, na: usize, nb: usize, n_roots: usize) {
    let t0 = Instant::now();
    let basis = match BasisSet::build(nuclei, bname, field, AngularBasis::Spherical) {
        Ok(b) => b,
        Err(e) => {
            println!("XC tag={tag} basis={bname} ERROR={e:?}");
            return;
        }
    };
    let ints = compute_molecular_integrals(&basis, nuclei, field, SCHWARZ);
    match run_fci(&ints, na, nb, field, n_roots, LINDEP, None) {
        Ok(r) => {
            let roots: Vec<String> = r.energies_total.iter().map(|e| format!("{e:.10}")).collect();
            println!(
                "XC tag={tag} basis={bname} method=FCI na={na} nb={nb} n_ao={} n_mo={} n_det={} E={:.10} roots={} e_spin_zeeman={:.10} converged={} iterations={} wall_s={:.1}",
                ints.n_ao,
                r.n_mo,
                r.n_det,
                r.energies_total[0],
                roots.join(","),
                r.energy_spin_zeeman,
                r.converged,
                r.iterations,
                t0.elapsed().as_secs_f64()
            );
        }
        Err(e) => println!("XC tag={tag} basis={bname} ERROR={e:?}"),
    }
    fl();
}

fn hf_case(tag: &str, bname: &str, nuclei: &[Nucleus], field: &MagneticField, n_pairs: usize) {
    let basis = BasisSet::build(nuclei, bname, field, AngularBasis::Spherical).unwrap();
    let ints = compute_molecular_integrals(&basis, nuclei, field, SCHWARZ);
    let opts = ScfOptions { lindep_thresh: LINDEP, energy_tol: 1e-12, density_tol: 1e-10, ..ScfOptions::default() };
    match run_rhf(&ints, 2 * n_pairs, &opts) {
        Ok(r) => println!(
            "XC tag={tag} basis={bname} method=RHF n_ao={} n_mo={} E={:.10} converged={} iterations={}",
            ints.n_ao, r.n_mo, r.energy_total, r.converged, r.iterations
        ),
        Err(e) => println!("XC tag={tag} basis={bname} method=RHF ERROR={e:?}"),
    }
    match run_uhf(&ints, n_pairs, n_pairs, field, &opts) {
        Ok(r) => println!(
            "XC tag={tag} basis={bname} method=UHF n_ao={} n_mo={} E={:.10} converged={} iterations={}",
            ints.n_ao, r.n_mo, r.energy_total, r.converged, r.iterations
        ),
        Err(e) => println!("XC tag={tag} basis={bname} method=UHF ERROR={e:?}"),
    }
    fl();
}

fn main() {
    let filt: Vec<String> = std::env::args()
        .nth(1)
        .map(|s| s.split(',').map(|x| x.to_string()).collect())
        .unwrap_or_default();
    let want = |group: &str| filt.is_empty() || filt.iter().any(|f| f == group);
    let origin = [0.0, 0.0, 0.0];
    let r_h2 = 1.40;

    // ---- 1. zero field: H + H2 -> collinear H3 saddle --------------------------------------
    if want("z0") {
        let f0 = MagneticField::along_z(0.0);
        for bname in ["cc-pvdz", "aug-cc-pvdz", "cc-pvtz", "un-aug-cc-pvtz"] {
            fci_case("z0.H", bname, &h_chain_z(&[0.0], origin), &f0, 0, 1, 1);
            fci_case("z0.H2_1.400", bname, &h_chain_z(&[-0.5 * r_h2, 0.5 * r_h2], origin), &f0, 1, 1, 1);
            for r in [1.700, 1.757, 1.800] {
                let tag = format!("z0.H3_{r:.3}");
                fci_case(&tag, bname, &h_chain_z(&[-r, 0.0, r], origin), &f0, 1, 2, 1);
            }
        }
    }

    // ---- 2. finite field, every nucleus on the field axis through the gauge origin ---------
    if want("par") {
        for bname in ["cc-pvdz", "aug-cc-pvdz", "cc-pvtz", "un-aug-cc-pvtz"] {
            let big = bname == "un-aug-cc-pvtz";
            for b in [0.5, 1.0] {
                let f = MagneticField::along_z(b);
                fci_case(&format!("par.H.B{b:.2}"), bname, &h_chain_z(&[0.0], origin), &f, 0, 1, 3);
                let h2 = h_chain_z(&[-0.5 * r_h2, 0.5 * r_h2], origin);
                fci_case(&format!("par.H2s.B{b:.2}"), bname, &h2, &f, 1, 1, 3);
                fci_case(&format!("par.H2t.B{b:.2}"), bname, &h2, &f, 0, 2, 3);
            }
            for b in [0.2, 0.5, 1.0] {
                let f = MagneticField::along_z(b);
                let r = 1.757;
                fci_case(&format!("par.H3.B{b:.2}"), bname, &h_chain_z(&[-r, 0.0, r], origin), &f, 1, 2, if big { 1 } else { 3 });
            }
        }
    }

    // ---- 2b. same parallel cases displaced off the gauge origin: London phases are now active,
    //          and the energy must equal the on-axis (PySCF) value by gauge-origin invariance ----
    if want("parshift") {
        let shift = [0.7, -0.4, 0.3];
        for bname in ["cc-pvdz", "aug-cc-pvdz"] {
            for b in [0.5, 1.0] {
                let f = MagneticField::along_z(b);
                let h2 = h_chain_z(&[-0.5 * r_h2, 0.5 * r_h2], shift);
                fci_case(&format!("parshift.H2s.B{b:.2}"), bname, &h2, &f, 1, 1, 3);
                fci_case(&format!("parshift.H2t.B{b:.2}"), bname, &h2, &f, 0, 2, 3);
                let r = 1.757;
                fci_case(&format!("parshift.H3.B{b:.2}"), bname, &h_chain_z(&[-r, 0.0, r], shift), &f, 1, 2, 3);
            }
        }
    }

    // ---- 2c. field PERPENDICULAR to the molecule, common gauge origin (no London phases) ----
    //          Same Hamiltonian and same real-Gaussian basis as PySCF can build; complex Hermitian.
    if want("perpcgo") {
        for bname in ["cc-pvdz", "aug-cc-pvdz"] {
            for b in [0.5, 1.0] {
                let f = MagneticField::along_z(b).with_london(false);
                let h2 = h_chain_x(&[-0.5 * r_h2, 0.5 * r_h2]);
                fci_case(&format!("perpcgo.H2s.B{b:.2}"), bname, &h2, &f, 1, 1, 3);
                fci_case(&format!("perpcgo.H2t.B{b:.2}"), bname, &h2, &f, 0, 2, 3);
                let r = 1.757;
                fci_case(&format!("perpcgo.H3.B{b:.2}"), bname, &h_chain_x(&[-r, 0.0, r]), &f, 1, 2, 3);
            }
        }
        // Gauge origin off the molecule and field tilted: exercises every Cartesian component.
        let f = MagneticField::new([0.3, -0.2, 0.4]).with_gauge_origin([0.5, 0.25, -0.3]).with_london(false);
        let h2 = vec![Nucleus::new(1, [0.1, -0.6, 0.2]), Nucleus::new(1, [0.4, 0.5, -0.5])];
        for bname in ["cc-pvdz", "aug-cc-pvdz"] {
            fci_case("perpcgo.H2s.tilted", bname, &h2, &f, 1, 1, 3);
            fci_case("perpcgo.H2t.tilted", bname, &h2, &f, 0, 2, 3);
        }
    }

    // ---- 2d. the London-orbital values for the perpendicular cases (no same-basis reference:
    //          printed so the size of the common-gauge-origin basis error is on record) --------
    if want("perplondon") {
        for bname in ["cc-pvdz", "aug-cc-pvdz"] {
            for b in [0.5, 1.0] {
                let f = MagneticField::along_z(b);
                let h2 = h_chain_x(&[-0.5 * r_h2, 0.5 * r_h2]);
                fci_case(&format!("perplondon.H2s.B{b:.2}"), bname, &h2, &f, 1, 1, 3);
                fci_case(&format!("perplondon.H2t.B{b:.2}"), bname, &h2, &f, 0, 2, 3);
                let r = 1.757;
                fci_case(&format!("perplondon.H3.B{b:.2}"), bname, &h_chain_x(&[-r, 0.0, r]), &f, 1, 2, 3);
            }
        }
    }

    // ---- 2e. excited-root scan: the two cc-pVDZ H3 cases where the 3-root Davidson returns the
    //          4th eigenvalue as its 3rd (reference roots in results/xcheck/comparison.md) --------
    if want("rootscan") {
        let r = 1.757;
        for k in [3, 4, 6, 8] {
            let f = MagneticField::along_z(1.0);
            fci_case(&format!("rootscan.par.H3.B1.00.k{k}"), "cc-pvdz", &h_chain_z(&[-r, 0.0, r], origin), &f, 1, 2, k);
            let f = MagneticField::along_z(0.5).with_london(false);
            fci_case(&format!("rootscan.perpcgo.H3.B0.50.k{k}"), "cc-pvdz", &h_chain_x(&[-r, 0.0, r]), &f, 1, 2, k);
        }
    }

    // ---- 3. complete-basis-limit references (HelFEM): un-aug-cc-pVTZ basis-set error --------
    if want("cbs") {
        let bname = "un-aug-cc-pvtz";
        for b in [0.0, 0.5, 1.0, 2.25] {
            let f = MagneticField::along_z(b);
            fci_case(&format!("cbs.H.B{b:.2}"), bname, &h_chain_z(&[0.0], origin), &f, 0, 1, 3);
        }
        for b in [0.0, 1.0] {
            let f = MagneticField::along_z(b);
            let r = 1.752;
            fci_case(&format!("cbs.H2+.B{b:.2}"), bname, &h_chain_z(&[-0.5 * r, 0.5 * r], origin), &f, 0, 1, 3);
            hf_case(&format!("cbs.H2.B{b:.2}"), bname, &h_chain_z(&[-0.5 * r_h2, 0.5 * r_h2], origin), &f, 1);
            hf_case(&format!("cbs.He.B{b:.2}"), bname, &[Nucleus::new(2, origin)], &f, 1);
        }
    }
}
