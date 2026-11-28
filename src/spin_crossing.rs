//! Two-component spin-relaxation couplings between FCI states in different spin
//! manifolds (Delta M_S = +/-1), and Landau-Zener single-passage spin-flip
//! probabilities along minimum-energy crossing seams (strongfield::spin_crossing).
//!
//! Physics: in a strong magnetic field the spin-Zeeman term stabilizes high-spin
//! states, but the *rate* at which a collision complex crosses between the
//! M_S = -1/2 (doublet) and M_S = -3/2 (quartet) surfaces of H3 - or singlet
//! M_S = 0 vs. triplet M_S = -1 He2 - is governed by spin-nonconserving
//! interactions. The Breit-Pauli spin-spin dipole term conserves S_z and cannot
//! couple these manifolds; the leading coupling is the one-electron spin-orbit
//! term  H_SO = (alpha^2/2) sum_A Z_A r_A^{-3} l_A . s, whose l_- s_+ component
//! links determinants differing by a single beta->alpha spin flip.
//!
//! Exact AO angular-momentum and momentum matrix elements are evaluated by
//! analytical differentiation of the Cartesian Gaussian primitives:
//! d_mu omega = (angular lowering - 2 alpha_mu (x_mu - A_mu) - i k_mu) omega,
//! so <a|l_z|b> = -i(<x a|d_y b> - <y a|d_x b>) with all overlaps evaluated by
//! the existing London McMurchie-Davidson machinery (gauge phases kept). The
//! atom-centered r_A^{-3} weight is folded into an effective hydrogenic
//! spin-orbit parameter zeta_A = alpha^2 Z_A^4 / 24 Eh (the exact 2p hydrogenic
//! value; a documented effective two-spinor model).
//!
//! The interstate coupling V_SO = <Psi_A|H_SO|Psi_B> is summed over all
//! determinant pairs connected by a beta->alpha substitution with the same
//! string-sign convention as the FCI sigma-vector construction, and the
//! Landau-Zener probability P_LZ = 1 - exp(-2 pi |V_SO|^2 / (hbar v |dF|)) is
//! evaluated at thermal collision speeds along the seam slope difference
//! |dF| = |grad_s(E_A - E_B)|.

use crate::basis::{BasisSet, ContractedAo, Nucleus, PrimitiveLondonGto};
use crate::fci::FciResult;
use crate::integrals::{ao_overlap, prim_overlap};
use nalgebra::DMatrix;
use num_complex::Complex64;

/// Fine-structure constant alpha^{-1} (CODATA 2018).
pub const FINE_STRUCTURE: f64 = 137.035_999_084;

/// Effective one-electron spin-orbit parameter zeta(Z) = alpha^2 Z^4 / 24 in Hartree
/// (hydrogenic 2p value; leading-order effective two-spinor model).
pub fn zeta_eff_hartree(atomic_number: u32) -> f64 {
    let z = atomic_number as f64;
    z * z * z * z / (24.0 * FINE_STRUCTURE * FINE_STRUCTURE)
}

fn ao_derivative_poly(ao: &ContractedAo, axis: usize) -> ContractedAo {
    let mut prims: Vec<(f64, PrimitiveLondonGto)> = Vec::new();
    for &(coef, ref p) in &ao.primitives {
        if p.angular[axis] > 0 {
            let mut q = *p;
            q.angular[axis] -= 1;
            let l_old = q.angular[axis] + 1;
            q.norm = crate::basis::cartesian_gto_norm(q.exponents, q.angular);
            prims.push((coef * (l_old as f64) * p.norm / q.norm, q));
        }
        let a_mu = p.exponents[axis];
        let center = p.center[axis];
        let mut q = *p;
        q.angular[axis] += 1;
        q.norm = crate::basis::cartesian_gto_norm(q.exponents, q.angular);
        prims.push((coef * (-2.0 * a_mu) * p.norm / q.norm, q));
        prims.push((coef * (2.0 * a_mu * center), *p));
    }
    ContractedAo {
        atom_idx: ao.atom_idx,
        label: format!("d{}({})", axis, ao.label),
        primitives: prims,
    }
}

fn ao_deriv_overlap(a: &ContractedAo, b: &ContractedAo, axis: usize) -> Complex64 {
    let poly = ao_overlap(a, &ao_derivative_poly(b, axis));
    let mut phase = Complex64::new(0.0, 0.0);
    for &(cb, ref p) in &b.primitives {
        let mut s = Complex64::new(0.0, 0.0);
        for &(ca, ref pa) in &a.primitives {
            s += ca * prim_overlap(pa, p);
        }
        phase += cb * (-Complex64::i() * p.k_vec[axis]) * s;
    }
    poly + phase
}

fn ao_times_coord(ao: &ContractedAo, axis: usize) -> ContractedAo {
    let mut prims: Vec<(f64, PrimitiveLondonGto)> = Vec::new();
    for &(coef, ref p) in &ao.primitives {
        let mut q = *p;
        q.angular[axis] += 1;
        q.norm = crate::basis::cartesian_gto_norm(q.exponents, q.angular);
        prims.push((coef * p.norm / q.norm, q));
        prims.push((coef * p.center[axis], *p));
    }
    ContractedAo {
        atom_idx: ao.atom_idx,
        label: format!("x{}({})", axis, ao.label),
        primitives: prims,
    }
}

pub fn ao_angular_momentum_matrices(basis: &BasisSet) -> [DMatrix<Complex64>; 3] {
    let n = basis.len();
    let mut l = [
        DMatrix::<Complex64>::zeros(n, n),
        DMatrix::<Complex64>::zeros(n, n),
        DMatrix::<Complex64>::zeros(n, n),
    ];
    let xmul: Vec<[ContractedAo; 3]> = basis
        .aos
        .iter()
        .map(|ao| [ao_times_coord(ao, 0), ao_times_coord(ao, 1), ao_times_coord(ao, 2)])
        .collect();
    for gamma in 0..3 {
        let mu = (gamma + 1) % 3;
        let nu = (gamma + 2) % 3;
        for a in 0..n {
            for b in 0..n {
                l[gamma][(a, b)] = -Complex64::i()
                    * (ao_deriv_overlap(&xmul[a][mu], &basis.aos[b], nu)
                        - ao_deriv_overlap(&xmul[a][nu], &basis.aos[b], mu));
            }
        }
    }
    l
}

pub fn ao_momentum_matrices(basis: &BasisSet) -> [DMatrix<Complex64>; 3] {
    let n = basis.len();
    let mut p = [
        DMatrix::<Complex64>::zeros(n, n),
        DMatrix::<Complex64>::zeros(n, n),
        DMatrix::<Complex64>::zeros(n, n),
    ];
    for gamma in 0..3 {
        for a in 0..n {
            for b in 0..n {
                p[gamma][(a, b)] =
                    -Complex64::i() * ao_deriv_overlap(&basis.aos[a], &basis.aos[b], gamma);
            }
        }
    }
    p
}

pub fn ao_atom_centered_l(basis: &BasisSet, nuclei: &[Nucleus]) -> Vec<[DMatrix<Complex64>; 3]> {
    let l0 = ao_angular_momentum_matrices(basis);
    let p = ao_momentum_matrices(basis);
    nuclei
        .iter()
        .map(|nuc| {
            let [rx, ry, rz] = nuc.position;
            [
                &l0[0] - (&p[2] * Complex64::new(ry, 0.0) - &p[1] * Complex64::new(rz, 0.0)),
                &l0[1] - (&p[0] * Complex64::new(rz, 0.0) - &p[2] * Complex64::new(rx, 0.0)),
                &l0[2] - (&p[1] * Complex64::new(rx, 0.0) - &p[0] * Complex64::new(ry, 0.0)),
            ]
        })
        .collect()
}

pub fn so_spin_flip_mo_matrix(
    l_ao_per_atom: &[[DMatrix<Complex64>; 3]],
    nuclei: &[Nucleus],
    c_mo: &DMatrix<Complex64>,
) -> DMatrix<Complex64> {
    let n = c_mo.nrows();
    let mut w = DMatrix::<Complex64>::zeros(n, n);
    for (a_idx, la) in l_ao_per_atom.iter().enumerate() {
        let zeta = zeta_eff_hartree(nuclei[a_idx].atomic_number);
        w += (&la[0] - &la[1] * Complex64::i()) * Complex64::new(zeta * 0.5, 0.0);
    }
    c_mo.adjoint() * &w * c_mo
}

fn occ_orbitals(mask: u128) -> Vec<usize> {
    let mut v = Vec::new();
    let mut m = mask;
    while m != 0 {
        v.push(m.trailing_zeros() as usize);
        m &= m - 1;
    }
    v
}

fn string_parity(mask: u128, p: usize) -> f64 {
    if (mask & ((1u128 << p) - 1)).count_ones() % 2 == 0 {
        1.0
    } else {
        -1.0
    }
}

pub fn fci_spin_flip_coupling(
    state_a: &FciResult,
    state_b: &FciResult,
    v_flip: &DMatrix<Complex64>,
) -> Complex64 {
    use std::collections::HashMap;
    let nb_a = state_a.det_beta.len();
    let nb_b = state_b.det_beta.len();
    let mut index_a: HashMap<(u128, u128), usize> = HashMap::new();
    for (ia, &sa) in state_a.det_alpha.iter().enumerate() {
        for (ib, &sb) in state_a.det_beta.iter().enumerate() {
            index_a.insert((sa, sb), ia * nb_a + ib);
        }
    }
    let mut v_total = Complex64::new(0.0, 0.0);
    for (ja, &sa_b) in state_b.det_alpha.iter().enumerate() {
        for (jb, &sb_b) in state_b.det_beta.iter().enumerate() {
            let c_b = state_b.ground_ci[ja * nb_b + jb];
            if c_b.norm_sqr() < 1e-24 {
                continue;
            }
            for &q in &occ_orbitals(sb_b) {
                let sb_rem = sb_b ^ (1u128 << q);
                let sign_ann = string_parity(sb_b, q);
                for p in 0..v_flip.nrows().min(128) {
                    if (sa_b >> p) & 1 != 0 {
                        continue;
                    }
                    let sign_cre = string_parity(sa_b, p);
                    let key = (sa_b | (1u128 << p), sb_rem);
                    if let Some(&idx_a) = index_a.get(&key) {
                        v_total += state_a.ground_ci[idx_a].conj()
                            * (sign_ann * sign_cre * v_flip[(p, q)])
                            * c_b;
                    }
                }
            }
        }
    }
    v_total
}

pub fn landau_zener(v_so_ha: f64, rel_speed_au: f64, delta_f_ha_per_bohr: f64) -> (f64, f64) {
    let denom = rel_speed_au * delta_f_ha_per_bohr.abs();
    if denom <= 0.0 || v_so_ha <= 0.0 {
        return (0.0, 1.0);
    }
    let x = 2.0 * std::f64::consts::PI * v_so_ha * v_so_ha / denom;
    (1.0 - (-x).exp(), (-x).exp())
}

pub fn thermal_mean_rel_speed_au(temperature_k: f64, mu_rel_au: f64) -> f64 {
    let kt = crate::reactions::KB_HARTREE_PER_K * temperature_k;
    (8.0 * kt / (std::f64::consts::PI * mu_rel_au)).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::basis::{AngularBasis, MagneticField, Nucleus};

    #[test]
    fn test_angular_momentum_hermitian_and_s_zero() {
        let nuc = vec![Nucleus::new(1, [0.3, -0.2, 0.1])];
        let field = MagneticField::along_z(0.5);
        let basis =
            BasisSet::build(&nuc, "un-aug-cc-pvtz", &field, AngularBasis::Spherical).unwrap();
        let l = ao_angular_momentum_matrices(&basis);
        let n = basis.len();
        for g in 0..3 {
            for a in 0..n {
                for b in 0..n {
                    let d = (l[g][(a, b)] - l[g][(b, a)].conj()).norm();
                    assert!(d < 1e-10, "L_{} not Hermitian at ({},{}): {}", g, a, b, d);
                }
            }
        }
        assert!(l[2][(0, 0)].norm() < 1e-10);
    }

    #[test]
    fn test_landau_zener_limits() {
        assert_eq!(landau_zener(0.0, 1e-3, 0.01), (0.0, 1.0));
        let (p1, _) = landau_zener(0.1, 1e-4, 0.01);
        assert!(p1 > 0.999);
        let (p2, q2) = landau_zener(1e-6, 1e-2, 0.05);
        assert!(p2 < 1e-2 && q2 > 0.98);
    }
}
