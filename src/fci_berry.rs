//! Overlaps between FCI wavefunctions at different geometries, and the electronic Berry
//! curvature of an FCI state from them.
//!
//! Two London-orbital FCI states at different nuclear positions live in different,
//! mutually non-orthogonal one-particle bases. With `S = C1^dagger S_AO(1,2) C2` the
//! MO cross-overlap, a determinant pair overlaps as a product of an alpha minor and a
//! beta minor of `S`, so
//! `<Psi1|Psi2> = sum conj(c1[Ia,Ib]) Da[Ia,Ja] c2[Ja,Jb] Db[Ib,Jb]`,
//! which is two matrix products once the minors `Da`, `Db` are tabulated.
//!
//! The curvature uses the same convention as `vibrations::compute_scf_berry_curvature`:
//! `Omega_pq = -2 Im <d_p Psi | d_q Psi>`, entering the nuclear equation of motion as
//! `M R'' = -grad V + (Omega_nuc + Omega) R'`.

use crate::basis::{AngularBasis, BasisSet, MagneticField, Nucleus};
use crate::fci::{run_fci_with, FciOptions};
use crate::integrals::compute_molecular_integrals;
use crate::vibrations::cross_geometry_ao_overlap;
use nalgebra::DMatrix;
use num_complex::Complex64;
use rayon::prelude::*;

pub struct FciState {
    pub nuclei: Vec<Nucleus>,
    pub basis: BasisSet,
    pub mo: DMatrix<Complex64>,
    pub ci: Vec<Complex64>,
    pub det_alpha: Vec<u128>,
    pub det_beta: Vec<u128>,
    pub energies: Vec<f64>,
    pub residual: f64,
    pub converged: bool,
}

/// Solve FCI at `nuclei` and keep what an overlap with another geometry needs.
#[allow(clippy::too_many_arguments)]
pub fn fci_state(
    nuclei: &[Nucleus],
    basis_name: &str,
    angular: AngularBasis,
    field: &MagneticField,
    n_alpha: usize,
    n_beta: usize,
    n_roots: usize,
    lindep: f64,
    opts: &FciOptions,
) -> Result<FciState, String> {
    let basis = BasisSet::build(nuclei, basis_name, field, angular)?;
    let ints = compute_molecular_integrals(&basis, nuclei, field, 1e-14);
    let fci = run_fci_with(&ints, n_alpha, n_beta, field, n_roots, lindep, None, opts)?;
    Ok(FciState {
        nuclei: nuclei.to_vec(),
        basis,
        mo: fci.mo_coeffs,
        ci: fci.ground_ci,
        det_alpha: fci.det_alpha,
        det_beta: fci.det_beta,
        energies: fci.energies_total,
        residual: fci.residual_norms[0],
        converged: fci.converged,
    })
}

fn occupied(mask: u128) -> Vec<usize> {
    let mut m = mask;
    let mut out = Vec::new();
    while m != 0 {
        out.push(m.trailing_zeros() as usize);
        m &= m - 1;
    }
    out
}

/// `D[I, J] = det S[occ(I), occ(J)]` for every pair of strings.
fn minor_table(s: &DMatrix<Complex64>, bra: &[u128], ket: &[u128]) -> DMatrix<Complex64> {
    let occ_bra: Vec<Vec<usize>> = bra.iter().map(|&m| occupied(m)).collect();
    let occ_ket: Vec<Vec<usize>> = ket.iter().map(|&m| occupied(m)).collect();
    let n = occ_bra.first().map(|o| o.len()).unwrap_or(0);
    let (nb, nk) = (bra.len(), ket.len());
    let mut data = vec![Complex64::new(0.0, 0.0); nb * nk];
    data.par_chunks_mut(nk).enumerate().for_each(|(i, row)| {
        let oi = &occ_bra[i];
        for (j, out) in row.iter_mut().enumerate() {
            let oj = &occ_ket[j];
            *out = match n {
                0 => Complex64::new(1.0, 0.0),
                1 => s[(oi[0], oj[0])],
                2 => s[(oi[0], oj[0])] * s[(oi[1], oj[1])] - s[(oi[0], oj[1])] * s[(oi[1], oj[0])],
                3 => {
                    let a = |r: usize, c: usize| s[(oi[r], oj[c])];
                    a(0, 0) * (a(1, 1) * a(2, 2) - a(1, 2) * a(2, 1))
                        - a(0, 1) * (a(1, 0) * a(2, 2) - a(1, 2) * a(2, 0))
                        + a(0, 2) * (a(1, 0) * a(2, 1) - a(1, 1) * a(2, 0))
                }
                _ => DMatrix::from_fn(n, n, |r, c| s[(oi[r], oj[c])]).determinant(),
            };
        }
    });
    DMatrix::from_row_slice(nb, nk, &data)
}

/// `<Psi_1 | Psi_2>` for two FCI states of the same spin sector.
pub fn fci_overlap(s1: &FciState, s2: &FciState) -> Complex64 {
    let s_ao = cross_geometry_ao_overlap(&s1.basis, &s2.basis);
    let s_mo = s1.mo.adjoint() * s_ao * &s2.mo;
    let da = minor_table(&s_mo, &s1.det_alpha, &s2.det_alpha);
    let db = minor_table(&s_mo, &s1.det_beta, &s2.det_beta);
    let c1 = DMatrix::from_row_slice(s1.det_alpha.len(), s1.det_beta.len(), &s1.ci);
    let c2 = DMatrix::from_row_slice(s2.det_alpha.len(), s2.det_beta.len(), &s2.ci);
    // Z[Ia, Ib] = sum_{Ja,Jb} Da[Ia,Ja] c2[Ja,Jb] Db[Ib,Jb]
    let z = da * c2 * db.transpose();
    c1.iter().zip(z.iter()).fold(Complex64::new(0.0, 0.0), |acc, (a, b)| acc + a.conj() * b)
}

/// Electronic Berry curvature (3N x 3N, antisymmetric) of the lowest FCI state of the
/// sector, by central differences of phase-aligned overlaps with step `step` (bohr).
/// Also returns the reference state.
#[allow(clippy::too_many_arguments)]
pub fn fci_berry_curvature(
    nuclei: &[Nucleus],
    basis_name: &str,
    angular: AngularBasis,
    field: &MagneticField,
    n_alpha: usize,
    n_beta: usize,
    step: f64,
    lindep: f64,
    opts: &FciOptions,
) -> Result<(DMatrix<f64>, FciState), String> {
    let dim = 3 * nuclei.len();
    let reference = fci_state(nuclei, basis_name, angular, field, n_alpha, n_beta, 2, lindep, opts)?;
    let displaced: Vec<Result<(FciState, Complex64), String>> = (0..2 * dim)
        .into_par_iter()
        .map(|idx| {
            let coord = idx / 2;
            let sign = if idx % 2 == 0 { 1.0 } else { -1.0 };
            let mut nuc = nuclei.to_vec();
            nuc[coord / 3].position[coord % 3] += sign * step;
            let st = fci_state(&nuc, basis_name, angular, field, n_alpha, n_beta, 1, lindep, opts)?;
            let ov = fci_overlap(&reference, &st);
            // Phase that makes <ref | e^{-i lambda} Psi_d> real positive.
            let fix = ov.conj() / ov.norm().max(1e-300);
            Ok((st, fix))
        })
        .collect();
    let mut states = Vec::with_capacity(2 * dim);
    for d in displaced {
        states.push(d?);
    }
    let pairs: Vec<(usize, usize)> = (0..dim).flat_map(|p| ((p + 1)..dim).map(move |q| (p, q))).collect();
    let vals: Vec<f64> = pairs
        .par_iter()
        .map(|&(p, q)| {
            let ov = |a: usize, b: usize| {
                let (sa, fa) = &states[a];
                let (sb, fb) = &states[b];
                fa.conj() * fb * fci_overlap(sa, sb)
            };
            let (pp, pm) = (2 * p, 2 * p + 1);
            let (qp, qm) = (2 * q, 2 * q + 1);
            let mixed = (ov(pp, qp) - ov(pp, qm) - ov(pm, qp) + ov(pm, qm)) / (4.0 * step * step);
            -2.0 * mixed.im
        })
        .collect();
    let mut omega = DMatrix::<f64>::zeros(dim, dim);
    for (&(p, q), &v) in pairs.iter().zip(vals.iter()) {
        omega[(p, q)] = v;
        omega[(q, p)] = -v;
    }
    Ok((omega, reference))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vibrations::compute_scf_berry_curvature;

    fn h(p: [f64; 3]) -> Nucleus {
        Nucleus::new(1, p)
    }

    /// A state overlaps itself with 1, and the overlap between two geometries is the
    /// conjugate of the overlap taken the other way round.
    #[test]
    fn fci_overlap_is_normalized_and_hermitian() {
        let field = MagneticField::new([0.1, -0.2, 0.4]);
        let opts = FciOptions::default();
        let g1 = vec![h([0.0, 0.0, 0.0]), h([1.5, 0.2, 0.1]), h([0.4, 1.6, -0.3])];
        let mut g2 = g1.clone();
        g2[1].position[0] += 0.05;
        let a = fci_state(&g1, "6-31g", AngularBasis::Cartesian, &field, 1, 2, 1, 1e-10, &opts).unwrap();
        let b = fci_state(&g2, "6-31g", AngularBasis::Cartesian, &field, 1, 2, 1, 1e-10, &opts).unwrap();
        assert!((fci_overlap(&a, &a) - Complex64::new(1.0, 0.0)).norm() < 1e-9);
        let ab = fci_overlap(&a, &b);
        let ba = fci_overlap(&b, &a);
        assert!((ab - ba.conj()).norm() < 1e-10);
        assert!(ab.norm() < 1.0 && ab.norm() > 0.99);
    }

    /// For one electron FCI and UHF are the same wavefunction, so the FCI curvature
    /// must reproduce the single-determinant routine; and for a neutral atom the
    /// electronic curvature must cancel the bare nuclear Lorentz term exactly
    /// (Omega_xy = -B_z for H with B along z). A sign or a conjugation error in the
    /// string-minor contraction breaks both.
    #[test]
    fn one_electron_fci_curvature_equals_scf_curvature_and_screens_the_proton() {
        let field = MagneticField::new([0.0, 0.0, 0.5]);
        let opts = FciOptions::default();
        let atom = vec![h([0.3, -0.2, 0.1])];
        let (om, _) =
            fci_berry_curvature(&atom, "aug-cc-pvdz", AngularBasis::Spherical, &field, 0, 1, 5e-3, 1e-10, &opts)
                .unwrap();
        // London orbitals move rigidly with the nucleus, so the screening is exact.
        assert!((om[(0, 1)] + 0.5).abs() < 2e-5, "Omega_xy = {}", om[(0, 1)]);
        assert!(om[(0, 2)].abs() < 1e-6 && om[(1, 2)].abs() < 1e-6);

        let ion = vec![h([0.0, 0.0, 0.0]), h([1.4, 0.9, 0.5])];
        let (om_fci, _) =
            fci_berry_curvature(&ion, "6-31g", AngularBasis::Cartesian, &field, 0, 1, 5e-3, 1e-10, &opts).unwrap();
        let om_scf =
            compute_scf_berry_curvature(&ion, "6-31g", AngularBasis::Cartesian, &field, 0, 1, 5e-3).unwrap();
        let diff = (&om_fci - &om_scf).iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        assert!(diff < 5e-6, "FCI vs UHF one-electron curvature differ by {diff:e}");
        // Translational sum rule for H2+ (net charge +1): sum of electronic blocks = -[B]x.
        let mut sxy = 0.0;
        for i in 0..2 {
            for j in 0..2 {
                sxy += om_fci[(3 * i, 3 * j + 1)];
            }
        }
        assert!((sxy + 0.5).abs() < 5e-5, "sum rule xy = {sxy}");
    }
}
