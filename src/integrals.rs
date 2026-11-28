//! Non-perturbative molecular integrals over isotropic and cylindrically anisotropic
//! London atomic orbitals (GIAOs) in arbitrary magnetic fields and orientations.
//!
//! Isotropic primitives use the generalized McMurchie–Davidson scheme of Tellgren, Soncini,
//! and Helgaker (*J. Chem. Phys.* 129:154114, 2008) paired with overflow-free scaled complex
//! Boys evaluation (`crate::boys::boys_scaled_into`). Anisotropic primitives use exact 1D-factorized
//! bivariate Hermite recurrences integrated over the Coulomb Laplace transform $\xi \in [0, 1)$.

use crate::basis::{BasisSet, ContractedAo, MagneticField, Nucleus, PrimitiveLondonGto};
use crate::boys::boys_scaled_into;
use nalgebra::DMatrix;
use num_complex::Complex64;
use rayon::prelude::*;
use std::f64::consts::PI;

/// 16-point Gauss–Legendre positive nodes and weights on $[-1, 1]$ for anisotropic Laplace quadrature.
const GL16_X: [f64; 8] = [
    0.0950125098376374401853,
    0.2816035507792589132305,
    0.4580167776572273863424,
    0.6178762444026437484467,
    0.7554044083550030338951,
    0.8656312023878317438805,
    0.9445750230732325760780,
    0.9894009349916499325961,
];

const GL16_W: [f64; 8] = [
    0.1894506104550684962854,
    0.1826034150449235888668,
    0.1691565193950025381893,
    0.1495959888165767320815,
    0.1246289712555338720525,
    0.0951585116824927848099,
    0.0622535239386478928628,
    0.0271524594117540948518,
];

/// Complete 1-electron and 2-electron London integral set in AO basis.
#[derive(Debug, Clone)]
pub struct MolecularIntegrals {
    pub n_ao: usize,
    pub overlap: DMatrix<Complex64>,
    pub kinetic_mag: DMatrix<Complex64>,
    pub nuclear: DMatrix<Complex64>,
    /// Core spatial 1-electron Hamiltonian $\mathbf{h} = \mathbf{T}(\mathbf{B}, \mathbf{O}) + \mathbf{V}_{\text{nuc}}$
    /// (spin-Zeeman is applied per spin channel in RHF/UHF/GHF/FCI).
    pub h_core: DMatrix<Complex64>,
    /// Complex two-electron integrals in chemist's notation `(ab|cd) = \iint \phi_a^*(1)\phi_b(1) r_{12}^{-1} \phi_c^*(2)\phi_d(2)`,
    /// stored row-major with index `(((a * n + b) * n + c) * n + d)`.
    pub eri: Vec<Complex64>,
    pub e_nuc: f64,
    /// Exact complex Cauchy–Schwarz screening factors $Q_{ab} = \sqrt{\operatorname{Re}(ab|ba)}$.
    pub schwarz_q: Vec<f64>,
}

impl MolecularIntegrals {
    #[inline]
    pub fn eri_get(&self, a: usize, b: usize, c: usize, d: usize) -> Complex64 {
        let n = self.n_ao;
        self.eri[(((a * n + b) * n + c) * n) + d]
    }
}

/// Compute full 1e and 2e London AO integrals with 4-fold complex ERI symmetry,
/// exact $(ab|ba)$ Cauchy–Schwarz screening (`schwarz_thresh`, typically `1e-13`), and Rayon parallelism.
pub fn compute_molecular_integrals(
    basis: &BasisSet,
    nuclei: &[Nucleus],
    field: &MagneticField,
    schwarz_thresh: f64,
) -> MolecularIntegrals {
    let n = basis.len();
    let mut overlap = DMatrix::zeros(n, n);
    let mut kinetic_mag = DMatrix::zeros(n, n);
    let mut nuclear = DMatrix::zeros(n, n);

    // 1-electron Hermitian matrices (upper triangle + conjugate fill)
    let pairs_1e: Vec<(usize, usize)> = (0..n)
        .flat_map(|a| (a..n).map(move |b| (a, b)))
        .collect();

    let vals_1e: Vec<(usize, usize, Complex64, Complex64, Complex64)> = pairs_1e
        .par_iter()
        .map(|&(a, b)| {
            let s = ao_overlap(&basis.aos[a], &basis.aos[b]);
            let t = ao_kinetic_magnetic(&basis.aos[a], &basis.aos[b], field);
            let v = ao_nuclear(&basis.aos[a], &basis.aos[b], nuclei);
            (a, b, s, t, v)
        })
        .collect();

    for (a, b, s, t, v) in vals_1e {
        overlap[(a, b)] = s;
        kinetic_mag[(a, b)] = t;
        nuclear[(a, b)] = v;
        if a != b {
            overlap[(b, a)] = s.conj();
            kinetic_mag[(b, a)] = t.conj();
            nuclear[(b, a)] = v.conj();
        }
    }

    let h_core = &kinetic_mag + &nuclear;

    // Exact positive-definite Cauchy–Schwarz factors Q_{ab} = sqrt(Re(ab|ba))
    let mut schwarz_q = vec![0.0_f64; n * n];
    let diag_coul: Vec<(usize, usize, Complex64)> = pairs_1e
        .par_iter()
        .map(|&(a, b)| {
            let val = ao_eri(&basis.aos[a], &basis.aos[b], &basis.aos[b], &basis.aos[a]);
            (a, b, val)
        })
        .collect();

    for (a, b, val) in diag_coul {
        debug_assert!(
            val.im.abs() < 1e-10 && val.re >= -1e-12,
            "Non-positive (ab|ba) at ({a},{b}): {val}"
        );
        let q = val.re.max(0.0).sqrt();
        schwarz_q[a * n + b] = q;
        schwarz_q[b * n + a] = q;
    }

    // Enumerate canonical 4-fold symmetry-unique index quartets (a, b, c, d):
    // Symmetries of (ab|cd) = \iint \phi_a^*(1)\phi_b(1) r_{12}^{-1} \phi_c^*(2)\phi_d(2):
    //   1. Particle swap: (ab|cd) = (cd|ab)
    //   2. Complex conjugation: (ba|dc) = (ab|cd)^*
    //   3. Combined: (dc|ba) = (ab|cd)^*
    // Canonical representative minimizes the tuple among {(a,b,c,d), (c,d,a,b), (b,a,d,c), (d,c,b,a)}.
    let q_max = schwarz_q.iter().copied().fold(0.0_f64, f64::max);
    let mut unique_quartets = Vec::with_capacity((n * n * n * n) / 4 + n * n);
    for a in 0..n {
        for b in 0..n {
            let q_ab = schwarz_q[a * n + b];
            if q_ab * q_max < schwarz_thresh {
                continue;
            }
            for c in 0..n {
                for d in 0..n {
                    let cur = (a, b, c, d);
                    if cur <= (c, d, a, b) && cur <= (b, a, d, c) && cur <= (d, c, b, a) {
                        if q_ab * schwarz_q[c * n + d] >= schwarz_thresh {
                            unique_quartets.push((a as u16, b as u16, c as u16, d as u16));
                        }
                    }
                }
            }
        }
    }

    let computed_quartets: Vec<(u16, u16, u16, u16, Complex64)> = unique_quartets
        .par_iter()
        .map(|&(a, b, c, d)| {
            let val = ao_eri(
                &basis.aos[a as usize],
                &basis.aos[b as usize],
                &basis.aos[c as usize],
                &basis.aos[d as usize],
            );
            (a, b, c, d, val)
        })
        .collect();

    let mut eri = vec![Complex64::new(0.0, 0.0); n * n * n * n];
    for (a16, b16, c16, d16, val) in computed_quartets {
        let (a, b, c, d) = (a16 as usize, b16 as usize, c16 as usize, d16 as usize);
        let vc = val.conj();
        eri[(((a * n + b) * n + c) * n) + d] = val;
        eri[(((c * n + d) * n + a) * n) + b] = val;
        eri[(((b * n + a) * n + d) * n) + c] = vc;
        eri[(((d * n + c) * n + b) * n) + a] = vc;
    }

    MolecularIntegrals {
        n_ao: n,
        overlap,
        kinetic_mag,
        nuclear,
        h_core,
        eri,
        e_nuc: crate::basis::nuclear_repulsion(nuclei),
        schwarz_q,
    }
}

pub fn ao_overlap(ao_a: &ContractedAo, ao_b: &ContractedAo) -> Complex64 {
    let mut sum = Complex64::new(0.0, 0.0);
    for &(ca, ref pa) in &ao_a.primitives {
        for &(cb, ref pb) in &ao_b.primitives {
            sum += (ca * cb) * prim_overlap(pa, pb);
        }
    }
    sum
}

pub fn ao_kinetic_magnetic(
    ao_a: &ContractedAo,
    ao_b: &ContractedAo,
    field: &MagneticField,
) -> Complex64 {
    let mut sum = Complex64::new(0.0, 0.0);
    for &(ca, ref pa) in &ao_a.primitives {
        for &(cb, ref pb) in &ao_b.primitives {
            sum += (ca * cb) * prim_kinetic_magnetic(pa, pb, field);
        }
    }
    sum
}

pub fn ao_nuclear(ao_a: &ContractedAo, ao_b: &ContractedAo, nuclei: &[Nucleus]) -> Complex64 {
    let mut sum = Complex64::new(0.0, 0.0);
    for nuc in nuclei {
        if nuc.charge == 0.0 {
            continue;
        }
        let mut v_c = Complex64::new(0.0, 0.0);
        for &(ca, ref pa) in &ao_a.primitives {
            for &(cb, ref pb) in &ao_b.primitives {
                v_c += (ca * cb) * prim_coulomb_1e(pa, pb, nuc.position);
            }
        }
        sum -= nuc.charge * v_c;
    }
    sum
}

pub fn ao_eri(
    ao_a: &ContractedAo,
    ao_b: &ContractedAo,
    ao_c: &ContractedAo,
    ao_d: &ContractedAo,
) -> Complex64 {
    let mut sum = Complex64::new(0.0, 0.0);
    for &(ca, ref pa) in &ao_a.primitives {
        for &(cb, ref pb) in &ao_b.primitives {
            let cab = ca * cb;
            for &(cc, ref pc) in &ao_c.primitives {
                let cabc = cab * cc;
                for &(cd, ref pd) in &ao_d.primitives {
                    sum += (cabc * cd) * prim_eri(pa, pb, pc, pd);
                }
            }
        }
    }
    sum
}

// ============================================================================
// 1D McMurchie–Davidson expansion coefficients E_t^{la, lb}
// ============================================================================

/// Compute field-independent McMurchie–Davidson coefficients $E_t^{l_a, l_b}$ for $0 \le t \le l_a + l_b$.
/// Stack-allocated up to angular sum $L \le 15$.
#[inline]
pub fn hermite_e_1d(la: usize, lb: usize, a: f64, b: f64, xa: f64, xb: f64, out: &mut [f64; 16]) {
    let l_sum = la + lb;
    debug_assert!(l_sum < 16);
    for v in out.iter_mut().take(l_sum + 1) {
        *v = 0.0;
    }
    let p = a + b;
    let xp = (a * xa + b * xb) / p;
    let xpa = xp - xa;
    let xpb = xp - xb;
    let xab = xa - xb;
    let inv_2p = 0.5 / p;

    // Build table e[i][j][t] in small stack buffer (max la,lb <= 7)
    let mut cur = [0.0_f64; 16];
    let mut nxt = [0.0_f64; 16];
    cur[0] = (-a * b / p * xab * xab).exp();

    // Increment first index 0 -> la (with j = 0)
    for i in 0..la {
        for t in 0..=(i + 1) {
            let t_minus = if t > 0 { inv_2p * cur[t - 1] } else { 0.0 };
            let t_same = if t <= i { xpa * cur[t] } else { 0.0 };
            let t_plus = if t + 1 <= i {
                ((t + 1) as f64) * cur[t + 1]
            } else {
                0.0
            };
            nxt[t] = t_minus + t_same + t_plus;
        }
        cur[..=(i + 1)].copy_from_slice(&nxt[..=(i + 1)]);
    }

    // Increment second index 0 -> lb (with i = la fixed)
    for j in 0..lb {
        let top = la + j;
        for t in 0..=(top + 1) {
            let t_minus = if t > 0 { inv_2p * cur[t - 1] } else { 0.0 };
            let t_same = if t <= top { xpb * cur[t] } else { 0.0 };
            let t_plus = if t + 1 <= top {
                ((t + 1) as f64) * cur[t + 1]
            } else {
                0.0
            };
            nxt[t] = t_minus + t_same + t_plus;
        }
        cur[..=(top + 1)].copy_from_slice(&nxt[..=(top + 1)]);
    }

    out[..=l_sum].copy_from_slice(&cur[..=l_sum]);
}

// ============================================================================
// Primitive Overlap and Kinetic + Magnetic Integrals (Isotropic & Anisotropic)
// ============================================================================

/// Normalized overlap $\langle \omega_a | \omega_b \rangle$.
pub fn prim_overlap(a: &PrimitiveLondonGto, b: &PrimitiveLondonGto) -> Complex64 {
    (a.norm * b.norm) * prim_overlap_unnorm(a, b)
}

/// Unnormalized overlap $\int d\mathbf{r}\, \omega_{a,\text{unnorm}}^*(\mathbf{r}) \omega_{b,\text{unnorm}}(\mathbf{r})$.
pub fn prim_overlap_unnorm(a: &PrimitiveLondonGto, b: &PrimitiveLondonGto) -> Complex64 {
    let k1 = [
        b.k_vec[0] - a.k_vec[0],
        b.k_vec[1] - a.k_vec[1],
        b.k_vec[2] - a.k_vec[2],
    ];
    let mut prod = Complex64::new(1.0, 0.0);
    let mut e_buf = [0.0_f64; 16];

    for mu in 0..3 {
        let la = a.angular[mu] as usize;
        let lb = b.angular[mu] as usize;
        let amu = a.exponents[mu];
        let bmu = b.exponents[mu];
        let p = amu + bmu;
        let p_pos = (amu * a.center[mu] + bmu * b.center[mu]) / p;
        hermite_e_1d(la, lb, amu, bmu, a.center[mu], b.center[mu], &mut e_buf);

        let k = k1[mu];
        let mut poly = Complex64::new(0.0, 0.0);
        let mut neg_ik_pow = Complex64::new(1.0, 0.0);
        let neg_ik = Complex64::new(0.0, -k);
        for &et in e_buf.iter().take(la + lb + 1) {
            poly += et * neg_ik_pow;
            neg_ik_pow *= neg_ik;
        }
        let phase_damp = Complex64::new(-k * k / (4.0 * p), -k * p_pos).exp();
        prod *= (PI / p).sqrt() * phase_damp * poly;
    }
    prod
}

/// Exact kinetic + orbital-Zeeman + diamagnetic matrix element
/// $T_{ab}(\mathbf{B}, \mathbf{O}) = \frac{1}{2} \sum_{\alpha=0}^2 \langle \Pi_\alpha(\mathbf{O}) \omega_a | \Pi_\alpha(\mathbf{O}) \omega_b \rangle$,
/// where $\Pi_\alpha(\mathbf{O}) = -i\partial_\alpha + \frac{1}{2}(\mathbf{B}\times(\mathbf{r}-\mathbf{O}))_\alpha$.
pub fn prim_kinetic_magnetic(
    a: &PrimitiveLondonGto,
    b: &PrimitiveLondonGto,
    field: &MagneticField,
) -> Complex64 {
    let mut total = Complex64::new(0.0, 0.0);
    for alpha in 0..3 {
        let (na, terms_a) = apply_pi_unnorm(a, alpha, field);
        let (nb, terms_b) = apply_pi_unnorm(b, alpha, field);
        for (ca, pa) in terms_a.iter().take(na) {
            for (cb, pb) in terms_b.iter().take(nb) {
                total += ca.conj() * (*cb) * prim_overlap_unnorm(pa, pb);
            }
        }
    }
    0.5 * (a.norm * b.norm) * total
}

/// Apply $\Pi_\alpha(\mathbf{O}) = -i\partial_\alpha + \frac{1}{2}(\mathbf{B}\times(\mathbf{r}-\mathbf{O}))_\alpha$
/// to an unnormalized `PrimitiveLondonGto`, returning up to 5 shifted unnormalized primitives.
#[inline]
fn apply_pi_unnorm(
    g: &PrimitiveLondonGto,
    alpha: usize,
    field: &MagneticField,
) -> (usize, [(Complex64, PrimitiveLondonGto); 5]) {
    let dummy = (Complex64::new(0.0, 0.0), *g);
    let mut out = [dummy; 5];
    let mut count = 0usize;

    let beta = (alpha + 1) % 3;
    let gamma = (alpha + 2) % 3;
    let b = field.b_vec;
    let o = field.gauge_origin;

    // Constant term: -k_alpha + 0.5 * (B_beta (C_gamma - O_gamma) - B_gamma (C_beta - O_beta))
    // Kept explicit (not pre-cancelled) so varying O actively tests gauge-origin cancellation!
    let a_center = 0.5 * (b[beta] * (g.center[gamma] - o[gamma]) - b[gamma] * (g.center[beta] - o[beta]));
    let c0 = -g.k_vec[alpha] + a_center;
    if c0.abs() > 0.0 {
        out[count] = (Complex64::new(c0, 0.0), *g);
        count += 1;
    }

    // -i d/dr_alpha on polynomial: -i * l_alpha * (r_alpha - C_alpha)^{l_alpha - 1}
    if g.angular[alpha] > 0 {
        let mut p_dn = *g;
        p_dn.angular[alpha] -= 1;
        out[count] = (Complex64::new(0.0, -(g.angular[alpha] as f64)), p_dn);
        count += 1;
    }

    // -i d/dr_alpha on Gaussian: +2 i a_alpha * (r_alpha - C_alpha)^{l_alpha + 1}
    {
        let mut p_up = *g;
        p_up.angular[alpha] += 1;
        out[count] = (Complex64::new(0.0, 2.0 * g.exponents[alpha]), p_up);
        count += 1;
    }

    // +0.5 * B_beta * (r_gamma - C_gamma)
    if b[beta] != 0.0 {
        let mut p_g = *g;
        p_g.angular[gamma] += 1;
        out[count] = (Complex64::new(0.5 * b[beta], 0.0), p_g);
        count += 1;
    }

    // -0.5 * B_gamma * (r_beta - C_beta)
    if b[gamma] != 0.0 {
        let mut p_b = *g;
        p_b.angular[beta] += 1;
        out[count] = (Complex64::new(-0.5 * b[gamma], 0.0), p_b);
        count += 1;
    }

    (count, out)
}

// ============================================================================
// 1-Electron Coulomb Attraction <omega_a | 1/|r - C| | omega_b>
// ============================================================================

pub fn prim_coulomb_1e(
    a: &PrimitiveLondonGto,
    b: &PrimitiveLondonGto,
    c_pos: [f64; 3],
) -> Complex64 {
    if a.is_isotropic() && b.is_isotropic() {
        prim_coulomb_1e_iso(a, b, c_pos)
    } else {
        prim_coulomb_1e_aniso(a, b, c_pos)
    }
}

fn prim_coulomb_1e_iso(
    a: &PrimitiveLondonGto,
    b: &PrimitiveLondonGto,
    c_pos: [f64; 3],
) -> Complex64 {
    let alpha_a = a.exponents[0];
    let alpha_b = b.exponents[0];
    let p = alpha_a + alpha_b;
    let inv_2p = 0.5 / p;

    let mut p_pos = [0.0_f64; 3];
    let mut k1 = [0.0_f64; 3];
    let mut dpc = [Complex64::new(0.0, 0.0); 3];
    let mut z = Complex64::new(0.0, 0.0);
    let mut k1_sq = 0.0;
    let mut k1_dot_p = 0.0;

    for mu in 0..3 {
        p_pos[mu] = (alpha_a * a.center[mu] + alpha_b * b.center[mu]) / p;
        k1[mu] = b.k_vec[mu] - a.k_vec[mu];
        k1_sq += k1[mu] * k1[mu];
        k1_dot_p += k1[mu] * p_pos[mu];
        dpc[mu] = Complex64::new(p_pos[mu] - c_pos[mu], -k1[mu] * inv_2p);
        z += p * dpc[mu] * dpc[mu];
    }

    let tx = (a.angular[0] + b.angular[0]) as usize;
    let ty = (a.angular[1] + b.angular[1]) as usize;
    let tz = (a.angular[2] + b.angular[2]) as usize;
    let l_tot = tx + ty + tz;

    let mut f_vals = [Complex64::new(0.0, 0.0); 24];
    let shift = boys_scaled_into(l_tot, z, &mut f_vals[..=l_tot]);

    let prefac = (2.0 * PI / p)
        * (Complex64::new(-k1_sq / (4.0 * p), -k1_dot_p) - shift).exp();

    // Build Hermite Coulomb tensor R^n_{t, u, v} for 0 <= t <= tx, 0 <= u <= ty, 0 <= v <= tz
    let dim_x = tx + 1;
    let dim_y = ty + 1;
    let dim_z = tz + 1;
    let stride_t = dim_y * dim_z;
    let stride_u = dim_z;
    let vol = dim_x * dim_y * dim_z;

    let mut r_curr = vec![Complex64::new(0.0, 0.0); (l_tot + 1) * vol];
    let mut neg_2p_pow = 1.0_f64;
    for n in 0..=l_tot {
        r_curr[n * vol] = prefac * neg_2p_pow * f_vals[n];
        neg_2p_pow *= -2.0 * p;
    }

    // Recurse in t (x)
    let neg_ikx = Complex64::new(0.0, -k1[0]);
    for t in 0..tx {
        let max_n = l_tot - 1 - t;
        for n in 0..=max_n {
            let base_n = n * vol;
            let base_np1 = (n + 1) * vol;
            let mut val = neg_ikx * r_curr[base_n + t * stride_t]
                + dpc[0] * r_curr[base_np1 + t * stride_t];
            if t > 0 {
                val += (t as f64) * r_curr[base_np1 + (t - 1) * stride_t];
            }
            r_curr[base_n + (t + 1) * stride_t] = val;
        }
    }

    // Recurse in u (y)
    let neg_iky = Complex64::new(0.0, -k1[1]);
    for u in 0..ty {
        let max_n = ty + tz - 1 - u;
        for n in 0..=max_n {
            let base_n = n * vol;
            let base_np1 = (n + 1) * vol;
            for t in 0..=tx {
                let idx = t * stride_t + u * stride_u;
                let mut val = neg_iky * r_curr[base_n + idx] + dpc[1] * r_curr[base_np1 + idx];
                if u > 0 {
                    val += (u as f64) * r_curr[base_np1 + idx - stride_u];
                }
                r_curr[base_n + idx + stride_u] = val;
            }
        }
    }

    // Recurse in v (z)
    let neg_ikz = Complex64::new(0.0, -k1[2]);
    for v in 0..tz {
        let max_n = tz - 1 - v;
        for n in 0..=max_n {
            let base_n = n * vol;
            let base_np1 = (n + 1) * vol;
            for t in 0..=tx {
                for u in 0..=ty {
                    let idx = t * stride_t + u * stride_u + v;
                    let mut val =
                        neg_ikz * r_curr[base_n + idx] + dpc[2] * r_curr[base_np1 + idx];
                    if v > 0 {
                        val += (v as f64) * r_curr[base_np1 + idx - 1];
                    }
                    r_curr[base_n + idx + 1] = val;
                }
            }
        }
    }

    let mut ex = [0.0_f64; 16];
    let mut ey = [0.0_f64; 16];
    let mut ez = [0.0_f64; 16];
    hermite_e_1d(
        a.angular[0] as usize,
        b.angular[0] as usize,
        alpha_a,
        alpha_b,
        a.center[0],
        b.center[0],
        &mut ex,
    );
    hermite_e_1d(
        a.angular[1] as usize,
        b.angular[1] as usize,
        alpha_a,
        alpha_b,
        a.center[1],
        b.center[1],
        &mut ey,
    );
    hermite_e_1d(
        a.angular[2] as usize,
        b.angular[2] as usize,
        alpha_a,
        alpha_b,
        a.center[2],
        b.center[2],
        &mut ez,
    );

    let mut sum = Complex64::new(0.0, 0.0);
    for t in 0..=tx {
        for u in 0..=ty {
            let exy = ex[t] * ey[u];
            let base = t * stride_t + u * stride_u;
            for v in 0..=tz {
                sum += (exy * ez[v]) * r_curr[base + v];
            }
        }
    }

    (a.norm * b.norm) * sum
}

/// Exact 1D-factorized Laplace quadrature for anisotropic London 1-electron nuclear attraction.
pub fn prim_coulomb_1e_aniso(
    a: &PrimitiveLondonGto,
    b: &PrimitiveLondonGto,
    c_pos: [f64; 3],
) -> Complex64 {
    let mut p = [0.0_f64; 3];
    let mut p_pos = [0.0_f64; 3];
    let mut k1 = [0.0_f64; 3];
    let mut dpc = [Complex64::new(0.0, 0.0); 3];
    let mut e_tab = [[0.0_f64; 16]; 3];
    let mut l_sum = [0usize; 3];

    for mu in 0..3 {
        p[mu] = a.exponents[mu] + b.exponents[mu];
        p_pos[mu] = (a.exponents[mu] * a.center[mu] + b.exponents[mu] * b.center[mu]) / p[mu];
        k1[mu] = b.k_vec[mu] - a.k_vec[mu];
        dpc[mu] = Complex64::new(p_pos[mu] - c_pos[mu], -k1[mu] / (2.0 * p[mu]));
        l_sum[mu] = (a.angular[mu] + b.angular[mu]) as usize;
        hermite_e_1d(
            a.angular[mu] as usize,
            b.angular[mu] as usize,
            a.exponents[mu],
            b.exponents[mu],
            a.center[mu],
            b.center[mu],
            &mut e_tab[mu],
        );
    }

    // Substitute u = sqrt(p_ref) * xi / sqrt(1 - xi^2) on xi in [0, 1) with distance-scaled 16-pt GL panels
    let p_ref = (p[0] * p[1] * p[2]).cbrt();
    let sqrt_pref = p_ref.sqrt();
    let d_norm = (dpc[0].norm_sqr() + dpc[1].norm_sqr() + dpc[2].norm_sqr()).sqrt();
    let panels = (10 + (d_norm * sqrt_pref * 1.5).ceil() as usize).min(48);
    let h = 1.0 / (panels as f64);
    let half_h = 0.5 * h;
    let mut total = Complex64::new(0.0, 0.0);

    for pan in 0..panels {
        let mid = (pan as f64 + 0.5) * h;
        for g in 0..8 {
            let dxi = half_h * GL16_X[g];
            let w_xi = half_h * GL16_W[g];
            for &xi in &[mid - dxi, mid + dxi] {
                let one_m_xi2 = (1.0 - xi) * (1.0 + xi);
                let u2 = p_ref * xi * xi / one_m_xi2;
                let jac = sqrt_pref / (one_m_xi2 * one_m_xi2.sqrt());

                let mut prod_3d = Complex64::new(1.0, 0.0);
                for mu in 0..3 {
                    let p_mu = p[mu];
                    let gamma = p_mu * u2 / (p_mu + u2);
                    let exp_arg = Complex64::new(
                        -k1[mu] * k1[mu] / (4.0 * p_mu),
                        -k1[mu] * p_pos[mu],
                    ) - gamma * dpc[mu] * dpc[mu];
                    let base = (PI / (p_mu + u2)).sqrt() * exp_arg.exp();

                    let phi = Complex64::new(0.0, -k1[mu]) - 2.0 * gamma * dpc[mu];
                    let lmax = l_sum[mu];
                    let mut h_prev = Complex64::new(1.0, 0.0);
                    let mut poly = e_tab[mu][0] * h_prev;
                    if lmax >= 1 {
                        let mut h_cur = phi;
                        poly += e_tab[mu][1] * h_cur;
                        for t in 1..lmax {
                            let h_nxt = phi * h_cur - (2.0 * gamma * (t as f64)) * h_prev;
                            h_prev = h_cur;
                            h_cur = h_nxt;
                            poly += e_tab[mu][t + 1] * h_cur;
                        }
                    }
                    prod_3d *= base * poly;
                }
                total += (w_xi * jac) * prod_3d;
            }
        }
    }

    (2.0 / PI.sqrt()) * (a.norm * b.norm) * total
}

// ============================================================================
// 2-Electron Repulsion Integrals (omega_a^* omega_b | omega_c^* omega_d)
// ============================================================================

pub fn prim_eri(
    a: &PrimitiveLondonGto,
    b: &PrimitiveLondonGto,
    c: &PrimitiveLondonGto,
    d: &PrimitiveLondonGto,
) -> Complex64 {
    if a.is_isotropic() && b.is_isotropic() && c.is_isotropic() && d.is_isotropic() {
        prim_eri_iso(a, b, c, d)
    } else {
        prim_eri_aniso(a, b, c, d)
    }
}

fn prim_eri_iso(
    a: &PrimitiveLondonGto,
    b: &PrimitiveLondonGto,
    c: &PrimitiveLondonGto,
    d: &PrimitiveLondonGto,
) -> Complex64 {
    let aa = a.exponents[0];
    let bb = b.exponents[0];
    let cc = c.exponents[0];
    let dd = d.exponents[0];
    let p = aa + bb;
    let q = cc + dd;
    let alpha = p * q / (p + q);

    let mut p_pos = [0.0_f64; 3];
    let mut q_pos = [0.0_f64; 3];
    let mut k1 = [0.0_f64; 3];
    let mut k2 = [0.0_f64; 3];
    let mut dpq = [Complex64::new(0.0, 0.0); 3];
    let mut z = Complex64::new(0.0, 0.0);
    let mut k_damp = 0.0;
    let mut k_phase = 0.0;

    for mu in 0..3 {
        p_pos[mu] = (aa * a.center[mu] + bb * b.center[mu]) / p;
        q_pos[mu] = (cc * c.center[mu] + dd * d.center[mu]) / q;
        k1[mu] = b.k_vec[mu] - a.k_vec[mu];
        k2[mu] = d.k_vec[mu] - c.k_vec[mu];
        k_damp += k1[mu] * k1[mu] / (4.0 * p) + k2[mu] * k2[mu] / (4.0 * q);
        k_phase += k1[mu] * p_pos[mu] + k2[mu] * q_pos[mu];
        let k12_mu = k1[mu] / (2.0 * p) - k2[mu] / (2.0 * q);
        dpq[mu] = Complex64::new(p_pos[mu] - q_pos[mu], -k12_mu);
        z += alpha * dpq[mu] * dpq[mu];
    }

    let tx = (a.angular[0] + b.angular[0]) as usize;
    let ty = (a.angular[1] + b.angular[1]) as usize;
    let tz = (a.angular[2] + b.angular[2]) as usize;
    let taux = (c.angular[0] + d.angular[0]) as usize;
    let tauy = (c.angular[1] + d.angular[1]) as usize;
    let tauz = (c.angular[2] + d.angular[2]) as usize;
    let l_tot = tx + ty + tz + taux + tauy + tauz;

    let mut f_vals = [Complex64::new(0.0, 0.0); 32];
    let shift = boys_scaled_into(l_tot, z, &mut f_vals[..=l_tot]);

    let prefac = (2.0 * PI.powf(2.5) / (p * q * (p + q).sqrt()))
        * (Complex64::new(-k_damp, -k_phase) - shift).exp();

    // Fast ssss path (most common primitive quartet in Dunning sets!)
    let mut ex_ab = [0.0_f64; 16];
    let mut ey_ab = [0.0_f64; 16];
    let mut ez_ab = [0.0_f64; 16];
    let mut ex_cd = [0.0_f64; 16];
    let mut ey_cd = [0.0_f64; 16];
    let mut ez_cd = [0.0_f64; 16];

    hermite_e_1d(a.angular[0] as usize, b.angular[0] as usize, aa, bb, a.center[0], b.center[0], &mut ex_ab);
    hermite_e_1d(a.angular[1] as usize, b.angular[1] as usize, aa, bb, a.center[1], b.center[1], &mut ey_ab);
    hermite_e_1d(a.angular[2] as usize, b.angular[2] as usize, aa, bb, a.center[2], b.center[2], &mut ez_ab);
    hermite_e_1d(c.angular[0] as usize, d.angular[0] as usize, cc, dd, c.center[0], d.center[0], &mut ex_cd);
    hermite_e_1d(c.angular[1] as usize, d.angular[1] as usize, cc, dd, c.center[1], d.center[1], &mut ey_cd);
    hermite_e_1d(c.angular[2] as usize, d.angular[2] as usize, cc, dd, c.center[2], d.center[2], &mut ez_cd);

    let norm_abcd = a.norm * b.norm * c.norm * d.norm;
    if l_tot == 0 {
        let e0 = ex_ab[0] * ey_ab[0] * ez_ab[0] * ex_cd[0] * ey_cd[0] * ez_cd[0];
        return (norm_abcd * e0) * prefac * f_vals[0];
    }

    // General Tellgren–Soncini–Helgaker (2008) Eq. (16) 6-index Hermite tensor R^n_{t,u,v,tau,nu,phi}:
    let dx1 = tx + 1;
    let dx2 = taux + 1;
    let dy1 = ty + 1;
    let dy2 = tauy + 1;
    let dz1 = tz + 1;
    let dz2 = tauz + 1;

    let sx = dx1 * dx2;
    let sy = dy1 * dy2;
    let sz = dz1 * dz2;
    let vol = sx * sy * sz;

    let idx6 = |t: usize, tau: usize, u: usize, nu: usize, v: usize, phi: usize| -> usize {
        (((t * dx2 + tau) * sy + (u * dy2 + nu)) * sz) + (v * dz2 + phi)
    };

    let mut r_tab = vec![Complex64::new(0.0, 0.0); (l_tot + 1) * vol];
    let mut neg_2a_pow = 1.0_f64;
    for n in 0..=l_tot {
        r_tab[n * vol] = prefac * neg_2a_pow * f_vals[n];
        neg_2a_pow *= -2.0 * alpha;
    }

    let rem_yz = ty + tauy + tz + tauz;
    let rem_z = tz + tauz;

    // 1. Build x-block (t, tau) at u=nu=v=phi=0
    let neg_ik1x = Complex64::new(0.0, -k1[0]);
    let neg_ik2x = Complex64::new(0.0, -k2[0]);
    for t in 0..tx {
        let max_n = l_tot - 1 - t;
        for n in 0..=max_n {
            let bn = n * vol;
            let bnp1 = (n + 1) * vol;
            let c0 = idx6(t, 0, 0, 0, 0, 0);
            let mut val = neg_ik1x * r_tab[bn + c0] + dpq[0] * r_tab[bnp1 + c0];
            if t > 0 {
                val += (t as f64) * r_tab[bnp1 + idx6(t - 1, 0, 0, 0, 0, 0)];
            }
            r_tab[bn + idx6(t + 1, 0, 0, 0, 0, 0)] = val;
        }
    }
    for tau in 0..taux {
        for t in 0..=tx {
            let max_n = rem_yz + tx + taux - 1 - t - tau;
            for n in 0..=max_n {
                let bn = n * vol;
                let bnp1 = (n + 1) * vol;
                let c0 = idx6(t, tau, 0, 0, 0, 0);
                let mut val = neg_ik2x * r_tab[bn + c0] - dpq[0] * r_tab[bnp1 + c0];
                if t > 0 {
                    val -= (t as f64) * r_tab[bnp1 + idx6(t - 1, tau, 0, 0, 0, 0)];
                }
                if tau > 0 {
                    val += (tau as f64) * r_tab[bnp1 + idx6(t, tau - 1, 0, 0, 0, 0)];
                }
                r_tab[bn + idx6(t, tau + 1, 0, 0, 0, 0)] = val;
            }
        }
    }

    // 2. Build y-block (u, nu) for all (t, tau), at v=phi=0
    let neg_ik1y = Complex64::new(0.0, -k1[1]);
    let neg_ik2y = Complex64::new(0.0, -k2[1]);
    for u in 0..ty {
        let max_n = rem_yz - 1 - u;
        for n in 0..=max_n {
            let bn = n * vol;
            let bnp1 = (n + 1) * vol;
            for ix in 0..sx {
                let c0 = (ix * sy + u * dy2) * sz;
                let mut val = neg_ik1y * r_tab[bn + c0] + dpq[1] * r_tab[bnp1 + c0];
                if u > 0 {
                    val += (u as f64) * r_tab[bnp1 + (ix * sy + (u - 1) * dy2) * sz];
                }
                r_tab[bn + (ix * sy + (u + 1) * dy2) * sz] = val;
            }
        }
    }
    for nu in 0..tauy {
        for u in 0..=ty {
            let max_n = rem_z + ty + tauy - 1 - u - nu;
            for n in 0..=max_n {
                let bn = n * vol;
                let bnp1 = (n + 1) * vol;
                for ix in 0..sx {
                    let c0 = (ix * sy + (u * dy2 + nu)) * sz;
                    let mut val = neg_ik2y * r_tab[bn + c0] - dpq[1] * r_tab[bnp1 + c0];
                    if u > 0 {
                        val -= (u as f64) * r_tab[bnp1 + (ix * sy + ((u - 1) * dy2 + nu)) * sz];
                    }
                    if nu > 0 {
                        val += (nu as f64) * r_tab[bnp1 + (ix * sy + (u * dy2 + nu - 1)) * sz];
                    }
                    r_tab[bn + (ix * sy + (u * dy2 + nu + 1)) * sz] = val;
                }
            }
        }
    }

    // 3. Build z-block (v, phi) for all (ix, iy)
    let neg_ik1z = Complex64::new(0.0, -k1[2]);
    let neg_ik2z = Complex64::new(0.0, -k2[2]);
    let sxy = sx * sy;
    for v in 0..tz {
        let max_n = rem_z - 1 - v;
        for n in 0..=max_n {
            let bn = n * vol;
            let bnp1 = (n + 1) * vol;
            for ixy in 0..sxy {
                let c0 = ixy * sz + v * dz2;
                let mut val = neg_ik1z * r_tab[bn + c0] + dpq[2] * r_tab[bnp1 + c0];
                if v > 0 {
                    val += (v as f64) * r_tab[bnp1 + ixy * sz + (v - 1) * dz2];
                }
                r_tab[bn + ixy * sz + (v + 1) * dz2] = val;
            }
        }
    }
    for phi in 0..tauz {
        for v in 0..=tz {
            let max_n = tz + tauz - 1 - v - phi;
            for n in 0..=max_n {
                let bn = n * vol;
                let bnp1 = (n + 1) * vol;
                for ixy in 0..sxy {
                    let c0 = ixy * sz + v * dz2 + phi;
                    let mut val = neg_ik2z * r_tab[bn + c0] - dpq[2] * r_tab[bnp1 + c0];
                    if v > 0 {
                        val -= (v as f64) * r_tab[bnp1 + ixy * sz + (v - 1) * dz2 + phi];
                    }
                    if phi > 0 {
                        val += (phi as f64) * r_tab[bnp1 + ixy * sz + v * dz2 + phi - 1];
                    }
                    r_tab[bn + ixy * sz + v * dz2 + phi + 1] = val;
                }
            }
        }
    }

    // Contract n = 0 slice with E^{ab}_{tuv} * E^{cd}_{tau nu phi}
    let mut sum = Complex64::new(0.0, 0.0);
    for t in 0..=tx {
        for tau in 0..=taux {
            let wx = ex_ab[t] * ex_cd[tau];
            if wx == 0.0 {
                continue;
            }
            for u in 0..=ty {
                for nu in 0..=tauy {
                    let wxy = wx * ey_ab[u] * ey_cd[nu];
                    if wxy == 0.0 {
                        continue;
                    }
                    let base = ((t * dx2 + tau) * sy + (u * dy2 + nu)) * sz;
                    for v in 0..=tz {
                        for phi in 0..=tauz {
                            let w = wxy * ez_ab[v] * ez_cd[phi];
                            sum += w * r_tab[base + v * dz2 + phi];
                        }
                    }
                }
            }
        }
    }

    norm_abcd * sum
}

/// Exact 1D-factorized Laplace quadrature for anisotropic London 2-electron repulsion integrals.
pub fn prim_eri_aniso(
    a: &PrimitiveLondonGto,
    b: &PrimitiveLondonGto,
    c: &PrimitiveLondonGto,
    d: &PrimitiveLondonGto,
) -> Complex64 {
    let mut p = [0.0_f64; 3];
    let mut q = [0.0_f64; 3];
    let mut p_pos = [0.0_f64; 3];
    let mut q_pos = [0.0_f64; 3];
    let mut k1 = [0.0_f64; 3];
    let mut k2 = [0.0_f64; 3];
    let mut dpq = [Complex64::new(0.0, 0.0); 3];
    let mut e_ab = [[0.0_f64; 16]; 3];
    let mut e_cd = [[0.0_f64; 16]; 3];
    let mut l_ab = [0usize; 3];
    let mut l_cd = [0usize; 3];

    for mu in 0..3 {
        p[mu] = a.exponents[mu] + b.exponents[mu];
        q[mu] = c.exponents[mu] + d.exponents[mu];
        p_pos[mu] = (a.exponents[mu] * a.center[mu] + b.exponents[mu] * b.center[mu]) / p[mu];
        q_pos[mu] = (c.exponents[mu] * c.center[mu] + d.exponents[mu] * d.center[mu]) / q[mu];
        k1[mu] = b.k_vec[mu] - a.k_vec[mu];
        k2[mu] = d.k_vec[mu] - c.k_vec[mu];
        let k12 = k1[mu] / (2.0 * p[mu]) - k2[mu] / (2.0 * q[mu]);
        dpq[mu] = Complex64::new(p_pos[mu] - q_pos[mu], -k12);
        l_ab[mu] = (a.angular[mu] + b.angular[mu]) as usize;
        l_cd[mu] = (c.angular[mu] + d.angular[mu]) as usize;
        hermite_e_1d(
            a.angular[mu] as usize,
            b.angular[mu] as usize,
            a.exponents[mu],
            b.exponents[mu],
            a.center[mu],
            b.center[mu],
            &mut e_ab[mu],
        );
        hermite_e_1d(
            c.angular[mu] as usize,
            d.angular[mu] as usize,
            c.exponents[mu],
            d.exponents[mu],
            c.center[mu],
            d.center[mu],
            &mut e_cd[mu],
        );
    }

    let alpha_x = p[0] * q[0] / (p[0] + q[0]);
    let alpha_y = p[1] * q[1] / (p[1] + q[1]);
    let alpha_z = p[2] * q[2] / (p[2] + q[2]);
    let alpha_ref = (alpha_x * alpha_y * alpha_z).cbrt();
    let sqrt_aref = alpha_ref.sqrt();
    let dpq_norm = (dpq[0].norm_sqr() + dpq[1].norm_sqr() + dpq[2].norm_sqr()).sqrt();

    let panels = (10 + (dpq_norm * sqrt_aref * 1.5).ceil() as usize).min(48);
    let h = 1.0 / (panels as f64);
    let half_h = 0.5 * h;
    let mut total = Complex64::new(0.0, 0.0);
    let mut h_mat = [[Complex64::new(0.0, 0.0); 9]; 9];

    for pan in 0..panels {
        let mid = (pan as f64 + 0.5) * h;
        for g in 0..8 {
            let dxi = half_h * GL16_X[g];
            let w_xi = half_h * GL16_W[g];
            for &xi in &[mid - dxi, mid + dxi] {
                let one_m_xi2 = (1.0 - xi) * (1.0 + xi);
                let u2 = alpha_ref * xi * xi / one_m_xi2;
                let jac = sqrt_aref / (one_m_xi2 * one_m_xi2.sqrt());

                let mut prod_3d = Complex64::new(1.0, 0.0);
                for mu in 0..3 {
                    let p_mu = p[mu];
                    let q_mu = q[mu];
                    let denom = p_mu * q_mu + (p_mu + q_mu) * u2;
                    let gamma = p_mu * q_mu * u2 / denom;
                    let exp_arg = Complex64::new(
                        -k1[mu] * k1[mu] / (4.0 * p_mu) - k2[mu] * k2[mu] / (4.0 * q_mu),
                        -(k1[mu] * p_pos[mu] + k2[mu] * q_pos[mu]),
                    ) - gamma * dpq[mu] * dpq[mu];
                    let base = (PI / denom.sqrt()) * exp_arg.exp();

                    let tmax = l_ab[mu];
                    let taumax = l_cd[mu];
                    let phi_p = Complex64::new(0.0, -k1[mu]) - 2.0 * gamma * dpq[mu];
                    let phi_q = Complex64::new(0.0, -k2[mu]) + 2.0 * gamma * dpq[mu];

                    h_mat[0][0] = Complex64::new(1.0, 0.0);
                    for t in 0..tmax {
                        let mut v = phi_p * h_mat[t][0];
                        if t > 0 {
                            v -= (2.0 * gamma * (t as f64)) * h_mat[t - 1][0];
                        }
                        h_mat[t + 1][0] = v;
                    }
                    for tau in 0..taumax {
                        for t in 0..=tmax {
                            let mut v = phi_q * h_mat[t][tau];
                            if t > 0 {
                                v += (2.0 * gamma * (t as f64)) * h_mat[t - 1][tau];
                            }
                            if tau > 0 {
                                v -= (2.0 * gamma * (tau as f64)) * h_mat[t][tau - 1];
                            }
                            h_mat[t][tau + 1] = v;
                        }
                    }

                    let mut poly = Complex64::new(0.0, 0.0);
                    for t in 0..=tmax {
                        for tau in 0..=taumax {
                            poly += (e_ab[mu][t] * e_cd[mu][tau]) * h_mat[t][tau];
                        }
                    }
                    prod_3d *= base * poly;
                }
                total += (w_xi * jac) * prod_3d;
            }
        }
    }

    (2.0 / PI.sqrt()) * (a.norm * b.norm * c.norm * d.norm) * total
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::basis::{AngularBasis, BasisSet, MagneticField, Nucleus, PrimitiveLondonGto};

    #[test]
    fn test_isotropic_vs_anisotropic_agreement_arbitrary_field_and_angular() {
        // Anisotropic Laplace quadrature evaluated at alpha_perp == alpha_para MUST match
        // analytical McMurchie–Davidson to ~1e-14 across s, p, d orbitals in tilted magnetic fields!
        let field = MagneticField::new([0.7, -1.1, 1.8]).with_gauge_origin([0.4, -0.9, 1.3]);
        let g_a = PrimitiveLondonGto::isotropic([0.2, -0.5, 0.8], 0.9, [1, 1, 0], &field);
        let g_b = PrimitiveLondonGto::isotropic([-0.7, 0.4, -0.3], 1.4, [0, 1, 1], &field);
        let g_c = PrimitiveLondonGto::isotropic([0.5, 0.6, -0.9], 0.65, [2, 0, 0], &field);
        let g_d = PrimitiveLondonGto::isotropic([-0.2, -0.8, 0.4], 1.15, [0, 0, 1], &field);

        let v_iso = prim_coulomb_1e_iso(&g_a, &g_b, [0.1, 0.2, -0.4]);
        let v_ani = prim_coulomb_1e_aniso(&g_a, &g_b, [0.1, 0.2, -0.4]);
        assert!(
            (v_iso - v_ani).norm() < 1e-13,
            "1e Coulomb iso={v_iso} vs aniso={v_ani}, diff={:e}",
            (v_iso - v_ani).norm()
        );

        let eri_iso = prim_eri_iso(&g_a, &g_b, &g_c, &g_d);
        let eri_ani = prim_eri_aniso(&g_a, &g_b, &g_c, &g_d);
        assert!(
            (eri_iso - eri_ani).norm() < 1e-13,
            "2e ERI iso={eri_iso} vs aniso={eri_ani}, diff={:e}",
            (eri_iso - eri_ani).norm()
        );
    }

    #[test]
    fn test_exact_1s_kinetic_zeeman_and_2p_minus_1_orbital_zeeman() {
        let bz = 1.75;
        let field = MagneticField::along_z(bz).with_gauge_origin([2.3, -1.7, 0.9]);
        let alpha = 1.3;
        let s = PrimitiveLondonGto::isotropic([0.0, 0.0, 0.0], alpha, [0, 0, 0], &field);
        // Exact <1s| 0.5 (-i grad + 0.5 B x r)^2 |1s> = 1.5*alpha + B_z^2 / (16*alpha)
        // independent of gauge_origin [2.3, -1.7, 0.9]!
        let t_s = prim_kinetic_magnetic(&s, &s, &field);
        let exact_s = 1.5 * alpha + bz * bz / (16.0 * alpha);
        assert!((t_s.re - exact_s).abs() < 1e-14 && t_s.im.abs() < 1e-14);

        // Check 2p_{-1} = (px - i py) / sqrt(2) vs 2p_{+1} = (px + i py) / sqrt(2):
        // Difference <2p_{+1}|T|2p_{+1}> - <2p_{-1}|T|2p_{-1}> must equal +B_z (since 0.5*B_z*(+1 - (-1)) = B_z)!
        let px = PrimitiveLondonGto::isotropic([0.5, -0.4, 0.2], alpha, [1, 0, 0], &field);
        let py = PrimitiveLondonGto::isotropic([0.5, -0.4, 0.2], alpha, [0, 1, 0], &field);
        let t_xx = prim_kinetic_magnetic(&px, &px, &field);
        let t_yy = prim_kinetic_magnetic(&py, &py, &field);
        let t_xy = prim_kinetic_magnetic(&px, &py, &field);
        // <px +- i py | T | px +- i py> / 2 = 0.5*(T_xx + T_yy +- 2 Im(T_xy) ... wait:
        // ket_+ = (px + i py)/sqrt(2) => 0.5*(<px|T|px> + <py|T|py> + i <px|T|py> - i <py|T|px>)
        //       = 0.5*(T_xx + T_yy - 2 Im(T_xy))
        let i_u = Complex64::new(0.0, 1.0);
        let e_plus = 0.5 * (t_xx + t_yy + i_u * t_xy - i_u * t_xy.conj());
        let e_minus = 0.5 * (t_xx + t_yy - i_u * t_xy + i_u * t_xy.conj());
        assert!(
            (e_plus.re - e_minus.re - bz).abs() < 1e-13,
            "Orbital Zeeman splitting got {} vs B_z={bz}",
            e_plus.re - e_minus.re
        );
        assert!(e_minus.re < e_plus.re);
    }

    #[test]
    fn test_gauge_origin_matrix_element_invariance_and_hermiticity() {
        // Every individual London AO matrix element S_ab, T_ab, V_ab, (ab|cd) must be
        // strictly invariant under shifting gauge_origin O -> O' (because each London AO
        // carries the exact r-dependent gauge factor exp(+i/2 (B x O) . r))!
        let nuclei = vec![
            Nucleus::new(1, [-0.4, 0.3, -0.7]),
            Nucleus::new(2, [0.9, -0.6, 0.5]),
        ];
        let f1 = MagneticField::new([0.6, -0.9, 1.4]).with_gauge_origin([0.0, 0.0, 0.0]);
        let f2 = MagneticField::new([0.6, -0.9, 1.4]).with_gauge_origin([4.7, -3.2, 2.1]);

        let b1 = BasisSet::build(&nuclei, "cc-pvdz", &f1, AngularBasis::Cartesian).unwrap();
        let b2 = BasisSet::build(&nuclei, "cc-pvdz", &f2, AngularBasis::Cartesian).unwrap();

        let int1 = compute_molecular_integrals(&b1, &nuclei, &f1, 1e-15);
        let int2 = compute_molecular_integrals(&b2, &nuclei, &f2, 1e-15);

        for i in 0..int1.n_ao {
            for j in 0..int1.n_ao {
                assert!((int1.overlap[(i, j)] - int1.overlap[(j, i)].conj()).norm() < 1e-14);
                assert!((int1.h_core[(i, j)] - int1.h_core[(j, i)].conj()).norm() < 1e-13);
                assert!(
                    (int1.h_core[(i, j)] - int2.h_core[(i, j)]).norm() < 1e-12,
                    "Gauge-origin mismatch in h_core({i},{j}): {} vs {}",
                    int1.h_core[(i, j)],
                    int2.h_core[(i, j)]
                );
            }
        }
        for idx in 0..int1.eri.len() {
            assert!(
                (int1.eri[idx] - int2.eri[idx]).norm() < 1e-12,
                "Gauge-origin mismatch in ERI[{idx}]"
            );
        }
    }
}
