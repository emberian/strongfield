use std::io::{self, Write};
use std::time::Instant;
use strongfield::basis::{AngularBasis, BasisSet, MagneticField, Nucleus};
use strongfield::fci::run_fci;
use strongfield::integrals::compute_molecular_integrals;
use strongfield::scf::{canonical_orthogonalizer, run_uhf, ScfOptions};

fn fl() { let _ = io::stdout().flush(); }

fn main() {
    println!("=== [A] CLINCHING R=10.0 BOHR H2 HALF-ENERGY CHECK (LR2026 p.5: -0.499826) ==="); fl();
    for bname in ["un-cc-pvtz", "un-aug-cc-pvtz"] {
        let h2_10 = vec![Nucleus::new(1, [0.0, 0.0, -5.0]), Nucleus::new(1, [0.0, 0.0, 5.0])];
        let f0 = MagneticField::along_z(0.0);
        let b = BasisSet::build(&h2_10, bname, &f0, AngularBasis::Spherical).unwrap();
        let ints = compute_molecular_integrals(&b, &h2_10, &f0, 1e-15);
        let fci = run_fci(&ints, 1, 1, &f0, 1, 1e-13, None).unwrap();
        println!("  {bname:15}: E(H2, R=10) = {:.9} Eh => 0.5*E = {:.9} Eh (rounded 6d: {:.6})",
            fci.energies_total[0], 0.5 * fci.energies_total[0], 0.5 * fci.energies_total[0]); fl();
    }

    println!("=== [B] MEASURED WALL TIMES FOR DESIGN.MD (24 CORES, RELEASE) ==="); fl();
    {
        let h2 = vec![Nucleus::new(1, [-0.65, 0.0, 0.0]), Nucleus::new(1, [0.65, 0.0, 0.0])];
        let f1 = MagneticField::along_z(1.0);
        let t0 = Instant::now();
        let b = BasisSet::build(&h2, "un-aug-cc-pvtz", &f1, AngularBasis::Spherical).unwrap();
        let ints = compute_molecular_integrals(&b, &h2, &f1, 1e-14);
        let ti = t0.elapsed().as_secs_f64();
        let t1 = Instant::now();
        let fci = run_fci(&ints, 1, 1, &f1, 1, 1e-8, None).unwrap();
        let tf = t1.elapsed().as_secs_f64();
        println!("  H2 (un-aug-cc-pvtz Sph, n_ao={}): ints={ti:.3}s, FCI(1,1)={tf:.3}s (n_det={}, it={})", ints.n_ao, fci.n_det, fci.iterations); fl();

        let h3 = vec![Nucleus::new(1, [-1.7, 0.0, 0.0]), Nucleus::new(1, [0.0, 0.0, 0.0]), Nucleus::new(1, [1.7, 0.0, 0.0])];
        let t2 = Instant::now();
        let bh3 = BasisSet::build(&h3, "un-aug-cc-pvtz", &f1, AngularBasis::Spherical).unwrap();
        let ih3 = compute_molecular_integrals(&bh3, &h3, &f1, 1e-14);
        let ti3 = t2.elapsed().as_secs_f64();
        let t3 = Instant::now();
        let fci_d = run_fci(&ih3, 1, 2, &f1, 1, 1e-8, None).unwrap();
        let tfd = t3.elapsed().as_secs_f64();
        let t4 = Instant::now();
        let fci_q = run_fci(&ih3, 0, 3, &f1, 1, 1e-8, None).unwrap();
        let tfq = t4.elapsed().as_secs_f64();
        println!("  H3 (un-aug-cc-pvtz Sph, n_ao={}): ints={ti3:.3}s, FCI(1,2)={tfd:.3}s (n_det={}, conv={}, it={}), FCI(0,3)={tfq:.3}s (n_det={}, conv={}, it={})",
            ih3.n_ao, fci_d.n_det, fci_d.converged, fci_d.iterations, fci_q.n_det, fci_q.converged, fci_q.iterations); fl();
    }

    println!("=== [C] QUINTET He2 (B=1.0 B0, R=3.620 a0) ROTATION, GAUGE & MULTI-SEED ==="); fl();
    let r = 3.620;
    let configs: &[(&str, [f64; 3], [f64; 3], [f64; 3], [f64; 3])] = &[
        ("x-axis, G=0", [-0.5 * r, 0.0, 0.0], [0.5 * r, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 0.0]),
        ("y-axis, G=0", [0.0, -0.5 * r, 0.0], [0.0, 0.5 * r, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 0.0]),
        ("phi=37deg + shifted + G", [1.2 - 0.5 * r * 37.0_f64.to_radians().cos(), -0.7 - 0.5 * r * 37.0_f64.to_radians().sin(), 0.4],
                                    [1.2 + 0.5 * r * 37.0_f64.to_radians().cos(), -0.7 + 0.5 * r * 37.0_f64.to_radians().sin(), 0.4],
                                    [0.0, 0.0, 1.0], [2.3, -1.7, 0.8]),
        ("B along x, bond along z, G!=0", [0.3, -0.5, -0.5 * r], [0.3, -0.5, 0.5 * r], [1.0, 0.0, 0.0], [-1.1, 2.2, 0.9]),
    ];
    for (idx, &(label, a1, a2, bvec, gvec)) in configs.iter().enumerate() {
        let t0 = Instant::now();
        let he2 = vec![Nucleus::new(2, a1), Nucleus::new(2, a2)];
        let field = MagneticField::new(bvec).with_gauge_origin(gvec);
        let basis = BasisSet::build(&he2, "un-aug-cc-pvtz", &field, AngularBasis::Cartesian).unwrap();
        let ints = compute_molecular_integrals(&basis, &he2, &field, 1e-15);
        let t_int = t0.elapsed().as_secs_f64();
        let uhf_opts = ScfOptions { lindep_thresh: 1e-13, energy_tol: 1e-12, density_tol: 1e-10, ..ScfOptions::default() };
        let uhf = run_uhf(&ints, 0, 4, &field, &uhf_opts).unwrap();
        let t1 = Instant::now();
        let fci_uhf = run_fci(&ints, 0, 4, &field, 1, 1e-13, Some(&uhf.c_beta)).unwrap();
        let t_fci = t1.elapsed().as_secs_f64();
        println!("  He2 [{label:28}]: UHF={:.8} FCI(UHF)={:.8} (conv={}, it={}, n_det={}) [t_int={t_int:.2}s, t_fci={t_fci:.2}s] vs Austad -5.855142 (diff={:+.6})",
            uhf.energy_total, fci_uhf.energies_total[0], fci_uhf.converged, fci_uhf.iterations, fci_uhf.n_det, fci_uhf.energies_total[0] - (-5.855142)); fl();
        if idx == 0 {
            let x_raw = canonical_orthogonalizer(&ints.overlap, 1e-13);
            let fci_xraw = run_fci(&ints, 0, 4, &field, 1, 1e-13, Some(&x_raw)).unwrap();
            println!("    Seed [raw-X ]: {:.8} (conv={}, it={})", fci_xraw.energies_total[0], fci_xraw.converged, fci_xraw.iterations); fl();
            let ho = x_raw.adjoint() * &ints.h_core * &x_raw;
            let hh = (&ho + ho.adjoint()) * num_complex::Complex64::new(0.5, 0.0);
            let eig = hh.symmetric_eigen();
            let mut ord: Vec<usize> = (0..eig.eigenvalues.len()).collect();
            ord.sort_by(|&a, &b| eig.eigenvalues[a].partial_cmp(&eig.eigenvalues[b]).unwrap());
            let mut uo = nalgebra::DMatrix::zeros(ord.len(), ord.len());
            for (nc, &oc) in ord.iter().enumerate() { uo.set_column(nc, &eig.eigenvectors.column(oc)); }
            let x_core = &x_raw * uo;
            let fci_core = run_fci(&ints, 0, 4, &field, 1, 1e-13, Some(&x_core)).unwrap();
            println!("    Seed [core-H]: {:.8} (conv={}, it={})", fci_core.energies_total[0], fci_core.converged, fci_core.iterations); fl();
        }
    }
}
