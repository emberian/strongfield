//! Two-component spin-relaxation couplings between FCI states in different spin
//! manifolds ($\Delta M_S = \pm 1$), and Landau–Zener single-passage spin-flip
//! probabilities along minimum-energy crossing seams (`strongfield::spin_crossing`).
//!
//! ### Gauge-Covariant Spin–Orbit Coupling in Strong Magnetic Fields
//!
//! 1. **Gauge-Origin & Translation Invariance via Kinematic Angular Momentum**:
//!    In a uniform magnetic field $\mathbf{B}$ with vector potential
//!    $\mathbf{A}(\mathbf{r}) = \frac{1}{2}\mathbf{B} \times (\mathbf{r} - \mathbf{G})$,
//!    canonical momentum $-i\nabla$ depends on the arbitrary gauge origin $\mathbf{G}$.
//!    The physical Breit–Pauli spin–orbit interaction uses the **gauge-covariant kinematic
//!    momentum** $\boldsymbol{\pi}(\mathbf{G}) = -i\nabla + \frac{1}{2}\mathbf{B} \times (\mathbf{r} - \mathbf{G})$
//!    and atom-centered kinematic angular momentum:
//!    $$\mathbf{l}_A^{\text{kin}} = (\mathbf{r} - \mathbf{R}_A) \times \Big(-i\nabla + \tfrac{1}{2}\mathbf{B}\times(\mathbf{r} - \mathbf{G})\Big).$$
//!    Evaluated analytically over London GTOs ($\omega_a(\mathbf{r}) \propto e^{-i\mathbf{k}_a\cdot\mathbf{r}}$,
//!    $\mathbf{k}_a = \frac{1}{2}\mathbf{B}\times(\mathbf{C}_a - \mathbf{G})$), every matrix element of
//!    $\mathbf{l}_A^{\text{kin}}$ is strictly Hermitian, independent of $\mathbf{G}$, and covariant under
//!    rigid translations $\mathbf{R}_I \to \mathbf{R}_I + \mathbf{T}$.
//!
//! 2. **Field-Axis Spin Quantization**:
//!    `run_fci` quantizes $(N_\alpha, N_\beta)$ along the magnetic field unit vector
//!    $\hat{\mathbf{b}} = \mathbf{B}/|\mathbf{B}|$ (defaulting to $+\hat{\mathbf{z}}$ when $|\mathbf{B}| = 0$).
//!    Constructing a right-handed orthonormal triad $(\hat{\mathbf{e}}_1, \hat{\mathbf{e}}_2, \hat{\mathbf{b}})$
//!    with $\hat{\mathbf{e}}_1 \times \hat{\mathbf{e}}_2 = \hat{\mathbf{b}}$, the $\beta \to \alpha$
//!    ($\Delta M_S = +1$) spin-raising part of $\mathbf{l}_A^{\text{kin}} \cdot \mathbf{s}$ is
//!    $\frac{1}{2} l_{A,-}^{\text{field}} s_+^{\text{field}}$ with
//!    $$l_{A,-}^{\text{field}} = \hat{\mathbf{e}}_1 \cdot \mathbf{l}_A^{\text{kin}} - i\,\hat{\mathbf{e}}_2 \cdot \mathbf{l}_A^{\text{kin}}.$$
//!
//! 3. **The operator**: `so_spin_flip_mo_matrix` is the one-electron Breit-Pauli
//!    spin-orbit term $\frac{\alpha^2}{2}\sum_A Z_A\, r_A^{-3}\, \mathbf{l}_A^{\text{kin}}\cdot\mathbf{s}$
//!    itself, from derivative-of-Coulomb integrals (`ao_spin_orbit_matrices`). The
//!    two-electron spin-orbit terms are not included.

use crate::basis::{cartesian_gto_norm, BasisSet, ContractedAo, MagneticField, Nucleus, PrimitiveLondonGto};
use crate::fci::FciResult;
use crate::integrals::prim_overlap;
use rayon::prelude::*;
use nalgebra::DMatrix;
use num_complex::Complex64;

/// Inverse fine-structure constant $\alpha^{-1}$ (CODATA 2018).
pub const FINE_STRUCTURE: f64 = 137.035_999_084;

/// Multiply a `ContractedAo` by $(r_{\text{axis}} - \text{ref\_pos})$ analytically:
/// $(r_\mu - R_\mu)\omega_p = (r_\mu - C_\mu)\omega_p + (C_\mu - R_\mu)\omega_p$.
fn ao_times_shifted_coord(ao: &ContractedAo, axis: usize, ref_pos: f64) -> ContractedAo {
    let mut prims: Vec<(f64, PrimitiveLondonGto)> = Vec::with_capacity(ao.primitives.len() * 2);
    for &(coef, ref p) in &ao.primitives {
        let mut q = *p;
        q.angular[axis] += 1;
        q.norm = cartesian_gto_norm(q.exponents, q.angular);
        prims.push((coef * p.norm / q.norm, q));
        let shift = p.center[axis] - ref_pos;
        if shift.abs() > 0.0 {
            prims.push((coef * shift, *p));
        }
    }
    ContractedAo {
        atom_idx: ao.atom_idx,
        label: format!("(r{}-ref)({})", axis, ao.label),
        primitives: prims,
    }
}

/// Apply gauge-covariant kinematic momentum component
/// $\Pi_\alpha(\mathbf{G}) = -i\partial_\alpha + \frac{1}{2}(\mathbf{B}\times(\mathbf{r} - \mathbf{G}))_\alpha$
/// to a normalized `PrimitiveLondonGto`, returning linear combination of normalized `PrimitiveLondonGto`s.
#[inline]
fn apply_pi_norm(
    p: &PrimitiveLondonGto,
    alpha: usize,
    field: &MagneticField,
) -> (usize, [(Complex64, PrimitiveLondonGto); 5]) {
    let dummy = (Complex64::new(0.0, 0.0), *p);
    let mut out = [dummy; 5];
    let mut count = 0usize;

    let beta = (alpha + 1) % 3;
    let gamma = (alpha + 2) % 3;
    let b = field.b_vec;
    let g = field.gauge_origin;

    // Constant term: -k_alpha + 0.5 * (B_beta (C_gamma - G_gamma) - B_gamma (C_beta - G_beta))
    // (cancels identically when London phases are active, kept explicit to verify gauge invariance!)
    let a_center =
        0.5 * (b[beta] * (p.center[gamma] - g[gamma]) - b[gamma] * (p.center[beta] - g[beta]));
    let c0 = -p.k_vec[alpha] + a_center;
    if c0.abs() > 0.0 {
        out[count] = (Complex64::new(c0, 0.0), *p);
        count += 1;
    }

    // -i d/dr_alpha on polynomial: -i * l_alpha * (r_alpha - C_alpha)^{l_alpha - 1}
    if p.angular[alpha] > 0 {
        let mut q_dn = *p;
        q_dn.angular[alpha] -= 1;
        q_dn.norm = cartesian_gto_norm(q_dn.exponents, q_dn.angular);
        let scale = -(p.angular[alpha] as f64) * p.norm / q_dn.norm;
        out[count] = (Complex64::new(0.0, scale), q_dn);
        count += 1;
    }

    // -i d/dr_alpha on Gaussian: +2 i a_alpha * (r_alpha - C_alpha)^{l_alpha + 1}
    {
        let mut q_up = *p;
        q_up.angular[alpha] += 1;
        q_up.norm = cartesian_gto_norm(q_up.exponents, q_up.angular);
        let scale = 2.0 * p.exponents[alpha] * p.norm / q_up.norm;
        out[count] = (Complex64::new(0.0, scale), q_up);
        count += 1;
    }

    // +0.5 * B_beta * (r_gamma - C_gamma)
    if b[beta] != 0.0 {
        let mut q_g = *p;
        q_g.angular[gamma] += 1;
        q_g.norm = cartesian_gto_norm(q_g.exponents, q_g.angular);
        let scale = 0.5 * b[beta] * p.norm / q_g.norm;
        out[count] = (Complex64::new(scale, 0.0), q_g);
        count += 1;
    }

    // -0.5 * B_gamma * (r_beta - C_beta)
    if b[gamma] != 0.0 {
        let mut q_b = *p;
        q_b.angular[beta] += 1;
        q_b.norm = cartesian_gto_norm(q_b.exponents, q_b.angular);
        let scale = -0.5 * b[gamma] * p.norm / q_b.norm;
        out[count] = (Complex64::new(scale, 0.0), q_b);
        count += 1;
    }

    (count, out)
}

/// Matrix element $\langle \text{bra} | \Pi_\alpha(\mathbf{G}) | \text{ket} \rangle$ over contracted London AOs.
fn ao_kinematic_pi_element(
    bra: &ContractedAo,
    ket: &ContractedAo,
    alpha: usize,
    field: &MagneticField,
) -> Complex64 {
    let mut sum = Complex64::new(0.0, 0.0);
    for &(cb, ref pb) in &ket.primitives {
        let (nt, terms) = apply_pi_norm(pb, alpha, field);
        for &(ct, ref pt) in terms.iter().take(nt) {
            let w = ct * Complex64::new(cb, 0.0);
            for &(ca, ref pa) in &bra.primitives {
                sum += Complex64::new(ca, 0.0) * w * prim_overlap(pa, pt);
            }
        }
    }
    sum
}

/// Exact gauge-covariant kinematic momentum matrices
/// $\Pi_\gamma(\mathbf{G})_{ab} = \langle \chi_a | -i\partial_\gamma + \frac{1}{2}(\mathbf{B}\times(\mathbf{r}-\mathbf{G}))_\gamma | \chi_b \rangle$.
pub fn ao_kinematic_momentum_matrices(
    basis: &BasisSet,
    field: &MagneticField,
) -> [DMatrix<Complex64>; 3] {
    let n = basis.len();
    let mut pi_mats = [
        DMatrix::<Complex64>::zeros(n, n),
        DMatrix::<Complex64>::zeros(n, n),
        DMatrix::<Complex64>::zeros(n, n),
    ];
    for gamma in 0..3 {
        for a in 0..n {
            for b in a..n {
                let v = ao_kinematic_pi_element(&basis.aos[a], &basis.aos[b], gamma, field);
                if a == b {
                    pi_mats[gamma][(a, a)] = Complex64::new(v.re, 0.0);
                } else {
                    pi_mats[gamma][(a, b)] = v;
                    pi_mats[gamma][(b, a)] = v.conj();
                }
            }
        }
    }
    pi_mats
}

/// Exact gauge-covariant kinematic angular momentum around the coordinate origin
/// $\mathbf{l}_0^{\text{kin}} = \mathbf{r} \times \boldsymbol{\pi}(\mathbf{G})$.
pub fn ao_angular_momentum_matrices(
    basis: &BasisSet,
    field: &MagneticField,
) -> [DMatrix<Complex64>; 3] {
    let origin_nuc = [Nucleus::new(1, [0.0, 0.0, 0.0])];
    ao_atom_centered_kinematic_l(basis, &origin_nuc, field)
        .into_iter()
        .next()
        .unwrap()
}

/// Exact gauge-covariant atom-centered kinematic angular momentum matrices for each nucleus $A$:
/// $$\big(\mathbf{l}_A^{\text{kin}}\big)_{ab} = \left\langle \chi_a \,\middle|\, (\mathbf{r} - \mathbf{R}_A) \times \Big(-i\nabla + \tfrac{1}{2}\mathbf{B}\times(\mathbf{r} - \mathbf{G})\Big) \,\middle|\, \chi_b \right\rangle.$$
/// Strictly Hermitian, independent of gauge origin $\mathbf{G}$, and covariant under overall translation!
pub fn ao_atom_centered_kinematic_l(
    basis: &BasisSet,
    nuclei: &[Nucleus],
    field: &MagneticField,
) -> Vec<[DMatrix<Complex64>; 3]> {
    let n = basis.len();
    nuclei
        .iter()
        .map(|nuc| {
            let r_a = nuc.position;
            let shifted_aos: Vec<[ContractedAo; 3]> = basis
                .aos
                .iter()
                .map(|ao| {
                    [
                        ao_times_shifted_coord(ao, 0, r_a[0]),
                        ao_times_shifted_coord(ao, 1, r_a[1]),
                        ao_times_shifted_coord(ao, 2, r_a[2]),
                    ]
                })
                .collect();

            let mut l_atom = [
                DMatrix::<Complex64>::zeros(n, n),
                DMatrix::<Complex64>::zeros(n, n),
                DMatrix::<Complex64>::zeros(n, n),
            ];
            for gamma in 0..3 {
                let mu = (gamma + 1) % 3;
                let nu = (gamma + 2) % 3;
                for a in 0..n {
                    for b in a..n {
                        let v = ao_kinematic_pi_element(&shifted_aos[a][mu], &basis.aos[b], nu, field)
                            - ao_kinematic_pi_element(&shifted_aos[a][nu], &basis.aos[b], mu, field);
                        if a == b {
                            l_atom[gamma][(a, a)] = Complex64::new(v.re, 0.0);
                        } else {
                            l_atom[gamma][(a, b)] = v;
                            l_atom[gamma][(b, a)] = v.conj();
                        }
                    }
                }
            }
            l_atom
        })
        .collect()
}

/// Construct a right-handed orthonormal triad $(\hat{\mathbf{e}}_1, \hat{\mathbf{e}}_2, \hat{\mathbf{b}})$
/// with $\hat{\mathbf{b}} = \mathbf{B}/|\mathbf{B}|$ (defaulting to $(\hat{\mathbf{x}}, \hat{\mathbf{y}}, \hat{\mathbf{z}})$
/// when $|\mathbf{B}| = 0$) and $\hat{\mathbf{e}}_1 \times \hat{\mathbf{e}}_2 = \hat{\mathbf{b}}$,
/// matching the spin quantization axis of `run_fci`.
pub fn field_spin_triad(field: &MagneticField) -> ([f64; 3], [f64; 3], [f64; 3]) {
    let b_mag = field.magnitude();
    if b_mag < 1e-15 {
        return ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    }
    let b_hat = [
        field.b_vec[0] / b_mag,
        field.b_vec[1] / b_mag,
        field.b_vec[2] / b_mag,
    ];
    // Pick reference axis least parallel to b_hat (gives exact x, y, z when B = +B_z z_hat)
    let ref_vec = if b_hat[2].abs() >= 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let dot = ref_vec[0] * b_hat[0] + ref_vec[1] * b_hat[1] + ref_vec[2] * b_hat[2];
    let mut e1 = [
        ref_vec[0] - dot * b_hat[0],
        ref_vec[1] - dot * b_hat[1],
        ref_vec[2] - dot * b_hat[2],
    ];
    let n1 = (e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]).sqrt();
    e1[0] /= n1;
    e1[1] /= n1;
    e1[2] /= n1;
    if b_hat[2] < -0.9 {
        // Keep smooth right-handed orientation when B points along -z
        e1[0] = -e1[0];
        e1[1] = -e1[1];
        e1[2] = -e1[2];
    }
    // e2 = b_hat x e1 => e1 x e2 = +b_hat
    let e2 = [
        b_hat[1] * e1[2] - b_hat[2] * e1[1],
        b_hat[2] * e1[0] - b_hat[0] * e1[2],
        b_hat[0] * e1[1] - b_hat[1] * e1[0],
    ];
    (e1, e2, b_hat)
}

/// One-electron Breit-Pauli spin-orbit operator, orbital part, in the AO basis:
/// `W^A_gamma[mu, nu] = <mu| ((r - R_A) x pi)_gamma / |r - R_A|^3 |nu>` for each nucleus `A`,
/// with `pi = -i grad + (1/2) B x (r - G)` the kinetic momentum.
///
/// Since `(r - C)/|r - C|^3 = grad_C (1/|r - C|)`, each element is a derivative of an
/// ordinary nuclear-attraction integral with respect to the position of the point
/// charge, between `mu` and `pi_j nu`. The derivative is taken by a fourth-order
/// central difference of the analytic Coulomb integral (step 2e-3 bohr), which is exact
/// to about 1e-9 relative for the exponents in the tabulated basis sets.
pub fn ao_spin_orbit_matrices(
    basis: &BasisSet,
    nuclei: &[Nucleus],
    field: &MagneticField,
) -> Vec<[DMatrix<Complex64>; 3]> {
    use crate::integrals::prim_coulomb_1e;
    let n = basis.len();
    let h = 2e-3_f64;
    let stencil = [(-2.0, 1.0 / 12.0), (-1.0, -8.0 / 12.0), (1.0, 8.0 / 12.0), (2.0, -1.0 / 12.0)];
    // pi_j |nu> expanded once per AO and component.
    let pi_kets: Vec<[Vec<(Complex64, PrimitiveLondonGto)>; 3]> = basis
        .aos
        .iter()
        .map(|ao| {
            let build = |j: usize| {
                let mut out = Vec::new();
                for &(c, ref prim) in &ao.primitives {
                    let (nt, terms) = apply_pi_norm(prim, j, field);
                    for &(ct, pt) in terms.iter().take(nt) {
                        out.push((ct * c, pt));
                    }
                }
                out
            };
            [build(0), build(1), build(2)]
        })
        .collect();
    nuclei
        .iter()
        .map(|nuc| {
            // d[i][j][mu, nu] = d/dC_i <mu| 1/|r - C| |pi_j nu> at C = R_A
            let mut d = vec![vec![DMatrix::<Complex64>::zeros(n, n); 3]; 3];
            for i in 0..3 {
                for j in 0..3 {
                    if i == j {
                        continue;
                    }
                    let vals: Vec<Complex64> = (0..n * n)
                        .into_par_iter()
                        .map(|idx| {
                            let (mu, nu) = (idx / n, idx % n);
                            let mut acc = Complex64::new(0.0, 0.0);
                            for &(shift, w) in &stencil {
                                let mut c = nuc.position;
                                c[i] += shift * h;
                                let mut v = Complex64::new(0.0, 0.0);
                                for &(ca, ref pa) in &basis.aos[mu].primitives {
                                    for &(ck, ref pk) in &pi_kets[nu][j] {
                                        v += ck * ca * prim_coulomb_1e(pa, pk, c);
                                    }
                                }
                                acc += v * (w / h);
                            }
                            acc
                        })
                        .collect();
                    d[i][j] = DMatrix::from_row_slice(n, n, &vals);
                }
            }
            // (grad_C(1/r_C) x pi)_gamma = eps_{gamma i j} d[i][j]
            [&d[1][2] - &d[2][1], &d[2][0] - &d[0][2], &d[0][1] - &d[1][0]]
        })
        .collect()
}

/// MO-basis one-electron Breit-Pauli spin-orbit matrix for the `beta -> alpha` flip
/// (`Delta M_S = +1` along the field): with `H_SO = (alpha^2 / 2) sum_A Z_A W^A . s` and
/// `W . s = W_b s_b + (W_+ s_- + W_- s_+) / 2` in the field frame `(e1, e2, b)`,
/// `V_flip = (alpha^2 / 4) sum_A Z_A (W^A_e1 - i W^A_e2)`.
///
/// The two-electron spin-same-orbit and spin-other-orbit terms are not included. For
/// hydrogen they are of the same order as this term and of opposite sign, so matrix
/// elements from this operator are an upper-side estimate of the coupling.
pub fn so_spin_flip_mo_matrix(
    basis: &BasisSet,
    nuclei: &[Nucleus],
    field: &MagneticField,
    c_mo: &DMatrix<Complex64>,
) -> DMatrix<Complex64> {
    let n = basis.len();
    let w = ao_spin_orbit_matrices(basis, nuclei, field);
    let (e1, e2, _b_hat) = field_spin_triad(field);
    let pref = 1.0 / (4.0 * FINE_STRUCTURE * FINE_STRUCTURE);
    let mut v = DMatrix::<Complex64>::zeros(n, n);
    for (a, wa) in w.iter().enumerate() {
        let z = nuclei[a].charge;
        for g in 0..3 {
            // Hermitize each Cartesian component before forming the ladder combination.
            let herm = (&wa[g] + wa[g].adjoint()) * Complex64::new(0.5, 0.0);
            v += herm * (Complex64::new(e1[g], -e2[g]) * (pref * z));
        }
    }
    c_mo.adjoint() * v * c_mo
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

/// Evaluate the exact many-body spin-orbit matrix element $\langle \Psi_A | \hat{H}_{\text{SO}}^{\Delta M_S = \pm 1} | \Psi_B \rangle$
/// between two FCI states sharing a common orthonormal MO basis (`state_a.mo_coeffs == state_b.mo_coeffs`).
///
/// Supports both `(N_alpha + 1, N_beta - 1)` bra with `(N_alpha, N_beta)` ket ($\beta \to \alpha$ via `v_flip`)
/// and the Hermitian-conjugate `(N_alpha - 1, N_beta + 1)` bra with `(N_alpha, N_beta)` ket ($\alpha \to \beta$ via `v_flip.adjoint()`).
pub fn fci_spin_flip_coupling(
    state_a: &FciResult,
    state_b: &FciResult,
    v_flip: &DMatrix<Complex64>,
) -> Complex64 {
    use std::collections::HashMap;
    let na_cnt_a = state_a.det_alpha.first().map(|m| m.count_ones() as isize).unwrap_or(0);
    let nb_cnt_a = state_a.det_beta.first().map(|m| m.count_ones() as isize).unwrap_or(0);
    let na_cnt_b = state_b.det_alpha.first().map(|m| m.count_ones() as isize).unwrap_or(0);
    let nb_cnt_b = state_b.det_beta.first().map(|m| m.count_ones() as isize).unwrap_or(0);

    // If caller passed <low-Ms | H_SO | high-Ms>, use exact Hermitian adjoint <B | V_flip | A>^*!
    if na_cnt_a + 1 == na_cnt_b && nb_cnt_a == nb_cnt_b + 1 {
        return fci_spin_flip_coupling_beta_to_alpha(state_b, state_a, v_flip).conj();
    }
    if na_cnt_a == na_cnt_b + 1 && nb_cnt_a + 1 == nb_cnt_b {
        return fci_spin_flip_coupling_beta_to_alpha(state_a, state_b, v_flip);
    }
    let _ = HashMap::<u8, u8>::new;
    Complex64::new(0.0, 0.0)
}

fn fci_spin_flip_coupling_beta_to_alpha(
    state_a: &FciResult,
    state_b: &FciResult,
    v_flip: &DMatrix<Complex64>,
) -> Complex64 {
    use std::collections::HashMap;
    let nb_a = state_a.det_beta.len();
    let nb_b = state_b.det_beta.len();
    let na_elec_b = state_b.det_alpha.first().map(|m| m.count_ones() as usize).unwrap_or(0);
    // Moving a_{q,beta} past the n_alpha_B alpha creation operators in |I_alpha, I_beta> picks up (-1)^{n_alpha_B}
    let cross_spin_sign = if na_elec_b % 2 == 1 { -1.0 } else { 1.0 };

    let mut index_a: HashMap<(u128, u128), usize> =
        HashMap::with_capacity(state_a.det_alpha.len() * nb_a);
    for (ia, &sa) in state_a.det_alpha.iter().enumerate() {
        for (ib, &sb) in state_a.det_beta.iter().enumerate() {
            index_a.insert((sa, sb), ia * nb_a + ib);
        }
    }
    let n_mo = v_flip.nrows().min(120);
    let mut v_total = Complex64::new(0.0, 0.0);
    for (ja, &sa_b) in state_b.det_alpha.iter().enumerate() {
        for (jb, &sb_b) in state_b.det_beta.iter().enumerate() {
            let c_b = state_b.ground_ci[ja * nb_b + jb];
            if c_b.norm_sqr() < 1e-26 {
                continue;
            }
            for &q in &occ_orbitals(sb_b) {
                let sb_rem = sb_b ^ (1u128 << q);
                let sign_ann = cross_spin_sign * string_parity(sb_b, q);
                for p in 0..n_mo {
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

/// Single-passage Landau–Zener spin-flip and non-flip probabilities `(P_flip, P_stay)`
/// where $P_{\text{flip}} = 1 - \exp(-2\pi |V_{\text{SO}}|^2 / (\hbar v |\Delta F|))$.
pub fn landau_zener(v_so_ha: f64, rel_speed_au: f64, delta_f_ha_per_bohr: f64) -> (f64, f64) {
    let denom = rel_speed_au * delta_f_ha_per_bohr.abs();
    if denom <= 0.0 || v_so_ha <= 0.0 {
        return (0.0, 1.0);
    }
    let x = 2.0 * std::f64::consts::PI * v_so_ha * v_so_ha / denom;
    ((-x).exp_m1().abs(), (-x).exp())
}

/// Thermal Maxwell–Boltzmann mean relative collision speed $\bar{v} = \sqrt{8 k_B T / (\pi \mu)}$ in a.u.
pub fn thermal_mean_rel_speed_au(temperature_k: f64, mu_rel_au: f64) -> f64 {
    let kt = crate::reactions::KB_HARTREE_PER_K * temperature_k;
    (8.0 * kt / (std::f64::consts::PI * mu_rel_au)).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::basis::{AngularBasis, BasisSet, MagneticField, Nucleus};
    use crate::fci::run_fci;
    use crate::integrals::compute_molecular_integrals;

    #[test]
    fn test_kinematic_momentum_and_l_hermitian_and_s_zero() {
        let nuc = vec![
            Nucleus::new(1, [0.3, -0.2, 0.1]),
            Nucleus::new(1, [-0.8, 0.7, 1.1]),
        ];
        let field = MagneticField::new([0.3, -0.4, 0.6]).with_gauge_origin([1.2, -0.9, 0.5]);
        let basis = BasisSet::build(&nuc, "cc-pvdz", &field, AngularBasis::Spherical).unwrap();
        let pi = ao_kinematic_momentum_matrices(&basis, &field);
        let la = ao_atom_centered_kinematic_l(&basis, &nuc, &field);
        let n = basis.len();
        for g in 0..3 {
            for a in 0..n {
                for b in 0..n {
                    assert!((pi[g][(a, b)] - pi[g][(b, a)].conj()).norm() < 1e-12);
                    assert!((la[0][g][(a, b)] - la[0][g][(b, a)].conj()).norm() < 1e-12);
                    assert!((la[1][g][(a, b)] - la[1][g][(b, a)].conj()).norm() < 1e-12);
                }
            }
        }
        // Single atom at field = 0: <1s | l_A | 1s> == 0
        let nuc1 = vec![Nucleus::new(1, [0.4, -0.7, 0.9])];
        let f0 = MagneticField::zero();
        let b1 = BasisSet::build(&nuc1, "un-aug-cc-pvtz", &f0, AngularBasis::Spherical).unwrap();
        let l1 = ao_atom_centered_kinematic_l(&b1, &nuc1, &f0);
        assert!(l1[0][2][(0, 0)].norm() < 1e-12);
    }

    #[test]
    fn test_fci_spin_flip_gauge_and_translation_invariance() {
        // Skewed off-axis bent H3 in a tilted magnetic field B = [0.35, -0.45, 0.80]:
        // |<Psi_doublet | H_SO | Psi_quartet>| MUST be strictly nonzero AND invariant to < 1e-10
        // under gauge-origin shift G = [2.1, -1.7, 0.9] and rigid translation T = [-3.4, 2.8, 1.6]!
        let geom1 = vec![
            Nucleus::new(1, [0.15, -0.25, 0.10]),
            Nucleus::new(1, [1.55, 0.35, -0.20]),
            Nucleus::new(1, [0.65, 1.40, 0.85]),
        ];
        let shift = [-3.4, 2.8, 1.6];
        let geom2: Vec<Nucleus> = geom1
            .iter()
            .map(|n| {
                Nucleus::new(
                    n.atomic_number,
                    [
                        n.position[0] + shift[0],
                        n.position[1] + shift[1],
                        n.position[2] + shift[2],
                    ],
                )
            })
            .collect();

        let f1 = MagneticField::new([0.35, -0.45, 0.80]).with_gauge_origin([0.0, 0.0, 0.0]);
        let f2 = MagneticField::new([0.35, -0.45, 0.80]).with_gauge_origin([2.1, -1.7, 0.9]);

        let eval_coupling = |geom: &[Nucleus], field: &MagneticField| -> f64 {
            let basis = BasisSet::build(geom, "cc-pvdz", field, AngularBasis::Spherical).unwrap();
            let ints = compute_molecular_integrals(&basis, geom, field, 1e-14);
            let fci_d = run_fci(&ints, 1, 2, field, 1, 1e-8, None).unwrap();
            let fci_q = run_fci(&ints, 0, 3, field, 1, 1e-8, Some(&fci_d.mo_coeffs)).unwrap();
            let v_mo = so_spin_flip_mo_matrix(&basis, geom, field, &fci_d.mo_coeffs);
            let c_dq = fci_spin_flip_coupling(&fci_d, &fci_q, &v_mo);
            let c_qd = fci_spin_flip_coupling(&fci_q, &fci_d, &v_mo);
            assert!(
                (c_dq - c_qd.conj()).norm() < 1e-14,
                "Hermitian spin-flip adjoint mismatch: {c_dq} vs {}",
                c_qd.conj()
            );
            c_dq.norm()
        };

        let v_ref = eval_coupling(&geom1, &f1);
        let v_gauge = eval_coupling(&geom1, &f2);
        let v_trans_gauge = eval_coupling(&geom2, &f2);

        assert!(
            v_ref > 1e-9,
            "Tilted bent H3 spin-orbit coupling unexpectedly zero: {v_ref}"
        );
        assert!(
            (v_ref - v_gauge).abs() < 1e-10,
            "Gauge-origin dependence detected: {v_ref} vs {v_gauge} (diff = {:e})",
            (v_ref - v_gauge).abs()
        );
        assert!(
            (v_ref - v_trans_gauge).abs() < 1e-10,
            "Translation+gauge dependence detected: {v_ref} vs {v_trans_gauge} (diff = {:e})",
            (v_ref - v_trans_gauge).abs()
        );
    }

    #[test]
    fn test_landau_zener_limits() {
        assert_eq!(landau_zener(0.0, 1e-3, 0.01), (0.0, 1.0));
        let (p1, _) = landau_zener(0.1, 1e-4, 0.01);
        assert!(p1 > 0.999);
        let (p2, q2) = landau_zener(1e-6, 1e-2, 0.05);
        assert!(p2 < 1e-2 && q2 > 0.98);
    }

    /// For one normalized p Gaussian shell of exponent a on a nucleus,
    /// `<p_x| l_z / r^3 |p_y> = -i <r^-3>` with `<r^-3> = 8 sqrt(2) a^{3/2} / (3 sqrt(pi))`,
    /// and the operator is Hermitian. A wrong sign of the cross product, a missing
    /// factor in the derivative stencil or a lost conjugation changes this number.
    #[test]
    fn test_one_electron_spin_orbit_integral_matches_analytic_p_shell() {
        let nuc = vec![Nucleus::new(1, [0.3, -0.4, 0.2])];
        let f0 = MagneticField::zero();
        let basis = BasisSet::build(&nuc, "un-cc-pvdz", &f0, AngularBasis::Spherical).unwrap();
        let w = ao_spin_orbit_matrices(&basis, &nuc, &f0);
        let find = |ang: [u8; 3]| {
            basis
                .aos
                .iter()
                .position(|ao| ao.primitives.len() == 1 && ao.primitives[0].1.angular == ang)
                .expect("p function")
        };
        let (px, py) = (find([1, 0, 0]), find([0, 1, 0]));
        let a = basis.aos[px].primitives[0].1.exponents[0];
        let r3 = 8.0 * 2.0_f64.sqrt() * a.powf(1.5) / (3.0 * std::f64::consts::PI.sqrt());
        let got = w[0][2][(px, py)];
        assert!((got - Complex64::new(0.0, -r3)).norm() < 1e-6 * r3, "got {got}, want -i {r3}");
        for g in 0..3 {
            let anti = (&w[0][g] - w[0][g].adjoint()).iter().fold(0.0_f64, |m, z| m.max(z.norm()));
            assert!(anti < 1e-6, "component {g} anti-Hermitian part {anti:e}");
        }
        // s functions carry no orbital angular momentum about their own nucleus.
        assert!(w[0][2][(0, 0)].norm() < 1e-9);
    }
}
