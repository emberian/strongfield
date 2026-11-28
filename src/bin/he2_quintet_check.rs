//! Quintet He2 at B = 1 B0, perpendicular, against Austad et al. (2020) Table IV.
//! Prints several roots with their residuals at a list of bond lengths, so that the
//! published "interpolated between grid points" minimum can be compared with energies
//! computed at the grid points themselves.
use strongfield::basis::{AngularBasis, BasisSet, MagneticField, Nucleus};
use strongfield::fci::{run_fci_with, FciOptions};
use strongfield::integrals::compute_molecular_integrals;
use strongfield::scf::{run_uhf, ScfOptions};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n_roots: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(3);
    let rs: Vec<f64> = if args.len() > 2 {
        args[2..].iter().filter_map(|s| s.parse().ok()).collect()
    } else {
        vec![3.620]
    };
    let field = MagneticField::along_z(1.0);
    let opts = FciOptions { residual_tol: 1e-8, max_iter: 400, max_subspace: 0 };
    for r in rs {
        let he2 = vec![Nucleus::new(2, [-0.5 * r, 0.0, 0.0]), Nucleus::new(2, [0.5 * r, 0.0, 0.0])];
        let basis = BasisSet::build(&he2, "un-aug-cc-pvtz", &field, AngularBasis::Cartesian).unwrap();
        let ints = compute_molecular_integrals(&basis, &he2, &field, 1e-15);
        let uhf_opts = ScfOptions { lindep_thresh: 1e-13, energy_tol: 1e-12, density_tol: 1e-10, ..ScfOptions::default() };
        let uhf = run_uhf(&ints, 0, 4, &field, &uhf_opts).unwrap();
        let t = std::time::Instant::now();
        let fci = run_fci_with(&ints, 0, 4, &field, n_roots, 1e-13, Some(&uhf.c_beta), &opts).unwrap();
        println!(
            "R={r:.3} n_ao={} n_mo={} n_det={} UHF={:.8} conv={} it={} t={:.1}s",
            ints.n_ao, fci.n_mo, fci.n_det, uhf.energy_total, fci.converged, fci.iterations, t.elapsed().as_secs_f64()
        );
        for (k, e) in fci.energies_total.iter().enumerate() {
            println!("   root {k}: E={e:.9} residual={:.2e}", fci.residual_norms[k]);
        }
    }
}
