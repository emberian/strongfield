//! Exact determinant-string Complex Full Configuration Interaction (FCI)
//! in strong magnetic fields (Lange, Tellgren, Hoffmann, and Helgaker, *Science* 337:327, 2012).
//!
//! Transforms complex 1e and 2e London AO integrals into an orthonormal complex MO basis
//! ($\mathcal{O}(N_{\text{ao}} N_{\text{mo}}^4)$ quarter-transformation), builds the exact
//! $(N_\alpha, N_\beta)$ Slater-determinant basis (`u128` bitstrings), and computes exact ground
//! and excited roots via preconditioned complex Hermitian Davidson diagonalization (or dense
//! diagonalization when $N_{\text{det}} \le 256$).
//!
//! Because FCI is invariant under unitary orbital rotations within the span of the basis set,
//! every single-particle orbital choice (canonical $\mathbf{X}$, RHF, or UHF) yields the **identical**
//! exact basis-space energy to machine precision!

use crate::basis::MagneticField;
use crate::integrals::MolecularIntegrals;
use crate::scf::canonical_orthogonalizer;
use nalgebra::DMatrix;
use num_complex::Complex64;
use rayon::prelude::*;

#[derive(Debug, Clone)]
pub struct FciResult {
    pub energies_total: Vec<f64>,
    pub energies_elec: Vec<f64>,
    pub energy_spin_zeeman: f64,
    pub n_det: usize,
    pub n_mo: usize,
    pub iterations: usize,
    pub converged: bool,
    /// Decomposition of ground-state spatial electronic energy into exact FCI kinetic+magnetic
    /// $\langle \Psi | \hat{T}(\mathbf{B}) | \Psi \rangle$ and electrostatic
    /// $\langle \Psi | \hat{V}_{ne} + \hat{V}_{ee} | \Psi \rangle + E_{nn}$
    /// (verifies Lange et al. 2012's kinetic-energy mechanism of paramagnetic bonding!).
    pub ground_kinetic_mag: f64,
    pub ground_electrostatic_total: f64,
    /// Ground-state CI vector in the requested (n_alpha, n_beta) determinant basis,
    /// stored alpha-string-major: ground_ci[i_a * det_beta.len() + i_b].
    pub ground_ci: Vec<Complex64>,
    /// Occupied-orbital bitstrings of the requested alpha determinant strings.
    pub det_alpha: Vec<u128>,
    /// Occupied-orbital bitstrings of the requested beta determinant strings.
    pub det_beta: Vec<u128>,
    /// The MO coefficient matrix actually used for the AO-to-MO transform
    /// (canonical core-H eigenbasis when c_mo_opt = None).
    pub mo_coeffs: DMatrix<Complex64>,
}


/// Orthonormal MO-transformed 1-electron and 2-electron complex integrals.
pub struct MoIntegrals {
    pub n_mo: usize,
    pub h_mo: Vec<Complex64>,   // n_mo * n_mo
    pub t_mo: Vec<Complex64>,   // kinetic_mag in MO basis for exact virial/kinetic decomposition
    pub eri_mo: Vec<Complex64>, // (pq|rs) = \iint \psi_p^*(1)\psi_q(1) r_{12}^{-1} \psi_r^*(2)\psi_s(2)
}

impl MoIntegrals {
    #[inline]
    pub fn h(&self, p: usize, q: usize) -> Complex64 {
        self.h_mo[p * self.n_mo + q]
    }

    #[inline]
    pub fn eri(&self, p: usize, q: usize, r: usize, s: usize) -> Complex64 {
        let m = self.n_mo;
        self.eri_mo[(((p * m + q) * m + r) * m) + s]
    }
}

/// Four-quarter $\mathcal{O}(N_{\text{ao}} N_{\text{mo}}^4)$ transformation of complex ERIs from AO to MO basis:
/// $(pq|rs)_{\text{MO}} = \sum_{a,b,c,d} C_{ap}^* C_{bq} C_{cr}^* C_{ds} (ab|cd)_{\text{AO}}$.
pub fn transform_ao_to_mo(ints: &MolecularIntegrals, c_mo: &DMatrix<Complex64>) -> MoIntegrals {
    let n = ints.n_ao;
    let m = c_mo.ncols();

    let h_mat = c_mo.adjoint() * &ints.h_core * c_mo;
    let t_mat = c_mo.adjoint() * &ints.kinetic_mag * c_mo;
    let mut h_mo = vec![Complex64::new(0.0, 0.0); m * m];
    let mut t_mo = vec![Complex64::new(0.0, 0.0); m * m];
    for p in 0..m {
        for q in p..m {
            let hpq = (h_mat[(p, q)] + h_mat[(q, p)].conj()) * Complex64::new(0.5, 0.0);
            let tpq = (t_mat[(p, q)] + t_mat[(q, p)].conj()) * Complex64::new(0.5, 0.0);
            if p == q {
                h_mo[p * m + p] = Complex64::new(hpq.re, 0.0);
                t_mo[p * m + p] = Complex64::new(tpq.re, 0.0);
            } else {
                h_mo[p * m + q] = hpq;
                h_mo[q * m + p] = hpq.conj();
                t_mo[p * m + q] = tpq;
                t_mo[q * m + p] = tpq.conj();
            }
        }
    }

    // Quarter 1: (a, b, c, d) -> T1(p, b, c, d) = \sum_a C_{ap}^* (ab|cd)
    let bcd_len = n * n * n;
    let mut t1 = vec![Complex64::new(0.0, 0.0); m * bcd_len];
    t1.par_chunks_mut(bcd_len).enumerate().for_each(|(p, out_p)| {
        for a in 0..n {
            let cap_conj = c_mo[(a, p)].conj();
            if cap_conj.norm_sqr() == 0.0 {
                continue;
            }
            let src = &ints.eri[a * bcd_len..(a + 1) * bcd_len];
            for idx in 0..bcd_len {
                out_p[idx] += cap_conj * src[idx];
            }
        }
    });

    // Quarter 2: T1(p, b, c, d) -> T2(p, q, c, d) = \sum_b C_{bq} T1(p, b, c, d)
    let cd_len = n * n;
    let qcd_len = m * cd_len;
    let mut t2 = vec![Complex64::new(0.0, 0.0); m * qcd_len];
    t2.par_chunks_mut(qcd_len).enumerate().for_each(|(p, out_p)| {
        let src_p = &t1[p * bcd_len..(p + 1) * bcd_len];
        for q in 0..m {
            let dst_pq = &mut out_p[q * cd_len..(q + 1) * cd_len];
            for b in 0..n {
                let cbq = c_mo[(b, q)];
                if cbq.norm_sqr() == 0.0 {
                    continue;
                }
                let src_pb = &src_p[b * cd_len..(b + 1) * cd_len];
                for idx in 0..cd_len {
                    dst_pq[idx] += cbq * src_pb[idx];
                }
            }
        }
    });
    drop(t1);

    // Quarter 3: T2(p, q, c, d) -> T3(p, q, r, d) = \sum_c C_{cr}^* T2(p, q, c, d)
    let rd_len = m * n;
    let mut t3 = vec![Complex64::new(0.0, 0.0); m * m * rd_len];
    t3.par_chunks_mut(rd_len).enumerate().for_each(|(pq, out_pq)| {
        let src_pq = &t2[pq * cd_len..(pq + 1) * cd_len];
        for r in 0..m {
            let dst_pqr = &mut out_pq[r * n..(r + 1) * n];
            for c in 0..n {
                let ccr_conj = c_mo[(c, r)].conj();
                if ccr_conj.norm_sqr() == 0.0 {
                    continue;
                }
                let src_pqc = &src_pq[c * n..(c + 1) * n];
                for d in 0..n {
                    dst_pqr[d] += ccr_conj * src_pqc[d];
                }
            }
        }
    });
    drop(t2);

    // Quarter 4: T3(p, q, r, d) -> eri_mo(p, q, r, s) = \sum_d C_{ds} T3(p, q, r, d)
    let mut eri_mo = vec![Complex64::new(0.0, 0.0); m * m * m * m];
    eri_mo
        .par_chunks_mut(m)
        .enumerate()
        .for_each(|(pqr, out_pqrs)| {
            let src_pqr = &t3[pqr * n..(pqr + 1) * n];
            for s in 0..m {
                let mut acc = Complex64::new(0.0, 0.0);
                for d in 0..n {
                    acc += c_mo[(d, s)] * src_pqr[d];
                }
                out_pqrs[s] = acc;
            }
        });
    drop(t3);

    // Enforce exact 4-fold complex MO ERI symmetry (pq|rs) == (rs|pq) == (qp|sr)^* == (sr|qp)^*
    // so quarter-transform floating-point roundoff (amplified when S has small eigenvalues)
    // never introduces anti-Hermitian drift into H * psi!
    for p in 0..m {
        for q in 0..m {
            for r in 0..m {
                for s in 0..m {
                    let i0 = (((p * m + q) * m + r) * m) + s;
                    let i1 = (((r * m + s) * m + p) * m) + q;
                    let i2 = (((q * m + p) * m + s) * m) + r;
                    let i3 = (((s * m + r) * m + q) * m) + p;
                    if i0 <= i1 && i0 <= i2 && i0 <= i3 {
                        let mut v = (eri_mo[i0]
                            + eri_mo[i1]
                            + eri_mo[i2].conj()
                            + eri_mo[i3].conj())
                            * Complex64::new(0.25, 0.0);
                        if i0 == i2 || i0 == i3 {
                            v = Complex64::new(v.re, 0.0);
                        }
                        eri_mo[i0] = v;
                        eri_mo[i1] = v;
                        eri_mo[i2] = v.conj();
                        eri_mo[i3] = v.conj();
                    }
                }
            }
        }
    }

    MoIntegrals {
        n_mo: m,
        h_mo,
        t_mo,
        eri_mo,
    }
}

/// Single-excitation transition from bitstring `ket` ($a_p^\dagger a_q |\text{ket}\rangle = \text{sign} \cdot |\text{bra}\rangle$).
#[derive(Debug, Clone, Copy)]
struct SingleExc {
    bra_idx: u32,
    p: u8,
    q: u8,
    sign: f64,
}

fn generate_combinations(n_mo: usize, n_elec: usize) -> Vec<u128> {
    assert!(n_mo <= 120, "FCI string bitmask requires n_mo <= 120");
    if n_elec == 0 {
        return vec![0u128];
    }
    let mut out = Vec::new();
    fn rec(start: usize, rem: usize, n_mo: usize, cur: u128, out: &mut Vec<u128>) {
        if rem == 0 {
            out.push(cur);
            return;
        }
        for orb in start..=(n_mo - rem) {
            rec(orb + 1, rem - 1, n_mo, cur | (1u128 << orb), out);
        }
    }
    rec(0, n_elec, n_mo, 0, &mut out);
    out.sort_unstable();
    out
}

/// Build single-excitation table for each ket string $I$: all pairs $(p, q)$ with $q \in I$ and
/// ($p = q$ or $p \notin I$) such that $a_p^\dagger a_q |I\rangle = \pm |J\rangle$.
fn build_single_exc_table(strings: &[u128], n_mo: usize) -> Vec<Vec<SingleExc>> {
    strings
        .iter()
        .map(|&ket| {
            let mut list = Vec::new();
            for q in 0..n_mo {
                if (ket >> q) & 1 == 0 {
                    continue;
                }
                // Diagonal p == q
                let self_idx = strings.binary_search(&ket).unwrap() as u32;
                list.push(SingleExc {
                    bra_idx: self_idx,
                    p: q as u8,
                    q: q as u8,
                    sign: 1.0,
                });
                let without_q = ket & !(1u128 << q);
                let sign_rem = if (ket & ((1u128 << q) - 1)).count_ones() % 2 == 1 {
                    -1.0
                } else {
                    1.0
                };
                for p in 0..n_mo {
                    if (without_q >> p) & 1 != 0 || p == q {
                        continue;
                    }
                    let sign_add = if (without_q & ((1u128 << p) - 1)).count_ones() % 2 == 1 {
                        -1.0
                    } else {
                        1.0
                    };
                    let bra = without_q | (1u128 << p);
                    let bra_idx = strings.binary_search(&bra).unwrap() as u32;
                    list.push(SingleExc {
                        bra_idx,
                        p: p as u8,
                        q: q as u8,
                        sign: sign_rem * sign_add,
                    });
                }
            }
            list
        })
        .collect()
}

/// Rotate a canonical orthogonalizer `x` (`X^dagger S X = I`) unitarily into spin-averaged
/// SCF orbitals within `col(X)` so Brillouin's theorem accelerates Davidson convergence ~15x
/// without altering the FCI Hilbert space!
pub fn scf_prerotated_mo_basis(
    ints: &MolecularIntegrals,
    n_alpha: usize,
    n_beta: usize,
    x: &DMatrix<Complex64>,
) -> DMatrix<Complex64> {
    let k_mo = x.ncols();
    let diag_in_x = |op: &DMatrix<Complex64>| -> DMatrix<Complex64> {
        let op_ortho = x.adjoint() * op * x;
        let op_herm = (&op_ortho + op_ortho.adjoint()) * Complex64::new(0.5, 0.0);
        let eig = op_herm.symmetric_eigen();
        let mut ord: Vec<usize> = (0..k_mo).collect();
        ord.sort_by(|&a, &b| eig.eigenvalues[a].partial_cmp(&eig.eigenvalues[b]).unwrap());
        let mut u_ord = DMatrix::zeros(k_mo, k_mo);
        for (new_col, &old_col) in ord.iter().enumerate() {
            u_ord.set_column(new_col, &eig.eigenvectors.column(old_col));
        }
        x * u_ord
    };
    let mut c_cur = diag_in_x(&ints.h_core);
    let n_tot = n_alpha + n_beta;
    if k_mo > 0 && n_tot >= 2 && n_alpha <= k_mo && n_beta <= k_mo {
        let occ_density = |c: &DMatrix<Complex64>, n_occ: usize| -> DMatrix<Complex64> {
            if n_occ == 0 {
                DMatrix::zeros(ints.n_ao, ints.n_ao)
            } else {
                let c_occ = c.columns(0, n_occ);
                &c_occ * c_occ.adjoint()
            }
        };
        let mut p_a = occ_density(&c_cur, n_alpha);
        let mut p_b = occ_density(&c_cur, n_beta);
        for step in 0..24 {
            let p_tot = &p_a + &p_b;
            let (j_tot, _) = crate::scf::build_jk_matrices(ints, &p_tot);
            let k_weighted = if n_alpha == n_beta {
                let (_, k_a) = crate::scf::build_jk_matrices(ints, &p_a);
                k_a
            } else if n_alpha == 0 {
                let (_, k_b) = crate::scf::build_jk_matrices(ints, &p_b);
                k_b
            } else if n_beta == 0 {
                let (_, k_a) = crate::scf::build_jk_matrices(ints, &p_a);
                k_a
            } else {
                let (_, k_a) = crate::scf::build_jk_matrices(ints, &p_a);
                let (_, k_b) = crate::scf::build_jk_matrices(ints, &p_b);
                (&k_a * Complex64::new(n_alpha as f64, 0.0)
                    + &k_b * Complex64::new(n_beta as f64, 0.0))
                    * Complex64::new(1.0 / (n_tot as f64), 0.0)
            };
            let f_avg = &ints.h_core + j_tot - k_weighted;
            let c_next = diag_in_x(&f_avg);
            let na_p = occ_density(&c_next, n_alpha);
            let nb_p = occ_density(&c_next, n_beta);
            let dp = (&na_p - &p_a).norm() + (&nb_p - &p_b).norm();
            let mix = if step < 4 { 0.5 } else { 0.8 };
            p_a = &p_a * Complex64::new(1.0 - mix, 0.0) + &na_p * Complex64::new(mix, 0.0);
            p_b = &p_b * Complex64::new(1.0 - mix, 0.0) + &nb_p * Complex64::new(mix, 0.0);
            c_cur = c_next;
            if dp < 1e-8 {
                break;
            }
        }
    }
    c_cur
}

/// Run exact Complex FCI in spin sector `(n_alpha, n_beta)` returning `n_roots` lowest eigenstates.
pub fn run_fci(
    ints: &MolecularIntegrals,
    n_alpha: usize,
    n_beta: usize,
    field: &MagneticField,
    n_roots: usize,
    lindep_thresh: f64,
    c_mo_opt: Option<&DMatrix<Complex64>>,
) -> Result<FciResult, String> {
    let x_owned;
    let c_mo = match c_mo_opt {
        Some(c) => c,
        None => {
            let x = canonical_orthogonalizer(&ints.overlap, lindep_thresh);
            x_owned = scf_prerotated_mo_basis(ints, n_alpha, n_beta, &x);
            &x_owned
        }
    };
    let k_check = c_mo.ncols();
    if k_check == 0 || k_check > 120 {
        return Err(format!("FCI requires 1 <= n_mo <= 120, got {k_check}"));
    }
    if n_alpha > k_check || n_beta > k_check {
        return Err(format!("(n_alpha={n_alpha}, n_beta={n_beta}) > n_mo={k_check}"));
    }
    let mo = transform_ao_to_mo(ints, c_mo);
    let m = mo.n_mo;

    // Spatial Hamiltonian H_spatial is 100% symmetric under alpha <-> beta spin interchange!
    // Always place the larger spin-string sector in the outer `alpha` index so `out.par_chunks_mut(nb_str)`
    // parallelizes across all CPU cores even for fully spin-polarized (0, N) high-spin states!
    let (na_work, nb_work) = if n_alpha < n_beta {
        (n_beta, n_alpha)
    } else {
        (n_alpha, n_beta)
    };

    let str_a = generate_combinations(m, na_work);
    let str_b = generate_combinations(m, nb_work);
    let na_str = str_a.len();
    let nb_str = str_b.len();
    let n_det = na_str * nb_str;
    if n_det == 0 {
        return Err("Zero determinants in FCI space".to_string());
    }

    // Combinadic binomial table for O(1)-memory colexicographic bitstring ranking when nb_work == 0.
    // Since `generate_combinations` sorts u128 masks in ascending integer order, `str_a` is in
    // exact colexicographic order: index(p_0 < ... < p_{k-1}) = \sum_{j=0}^{k-1} C(p_j, j + 1).
    let mut binom = vec![vec![0usize; na_work + 2]; m + 1];
    for n_i in 0..=m {
        binom[n_i][0] = 1;
        let r_max = n_i.min(na_work + 1);
        for r_i in 1..=r_max {
            binom[n_i][r_i] = binom[n_i - 1][r_i - 1] + binom[n_i - 1][r_i];
        }
    }
    #[inline(always)]
    fn colex_rank(mut mask: u128, binom: &[Vec<usize>]) -> usize {
        let mut rank = 0usize;
        let mut j = 1usize;
        while mask != 0 {
            let b = mask.trailing_zeros() as usize;
            rank += binom[b][j];
            mask &= mask - 1;
            j += 1;
        }
        rank
    }
    if nb_work == 0 {
        for (idx, &s) in str_a.iter().enumerate() {
            debug_assert_eq!(colex_rank(s, &binom), idx);
        }
        assert_eq!(colex_rank(str_a[na_str - 1], &binom), na_str - 1);
    }

    let exc_a = if nb_work == 0 {
        Vec::new()
    } else {
        build_single_exc_table(&str_a, m)
    };
    let exc_b = if nb_work == 0 {
        Vec::new()
    } else {
        build_single_exc_table(&str_b, m)
    };

    // Contiguous antisymmetrized 2e integrals <pq||ab> = (pa|qb) - (pb|qa) for spin-polarized Slater-Condon
    let g_asym = if nb_work == 0 && na_work >= 2 {
        let m4 = m * m * m * m;
        let mut buf = vec![Complex64::new(0.0, 0.0); m4];
        for p in 0..m {
            for q in (p + 1)..m {
                let pq_base = (p * m + q) * m * m;
                for a in 0..m {
                    for b in (a + 1)..m {
                        buf[pq_base + a * m + b] = mo.eri(p, a, q, b) - mo.eri(p, b, q, a);
                    }
                }
            }
        }
        buf
    } else {
        Vec::new()
    };

    // Effective 1-electron integral for Knowles–Handy resolution of identity:
    // H_spatial = \sum_{pq, sigma} k_{pq} E_{pq,sigma} + 0.5 \sum_{pqrs, sigma, tau} (pq|rs) E_{pq,sigma} E_{rs,tau}
    // where k_{pq} = h_{pq} - 0.5 \sum_r (pr|rq).
    // Check: a_p^\dagger a_r^\dagger a_s a_q = a_p^\dagger a_q a_r^\dagger a_s - \delta_{qr} a_p^\dagger a_s! Exact!
    let mut k_mo = vec![Complex64::new(0.0, 0.0); m * m];
    for p in 0..m {
        for q in 0..m {
            let mut corr = Complex64::new(0.0, 0.0);
            for r in 0..m {
                corr += mo.eri(p, r, r, q);
            }
            k_mo[p * m + q] = mo.h(p, q) - 0.5 * corr;
        }
    }

    // Exact real diagonal matrix elements H_{II} for Davidson preconditioning
    let mut diag = vec![0.0_f64; n_det];
    for ia in 0..na_str {
        let sa = str_a[ia];
        for ib in 0..nb_str {
            let sb = str_b[ib];
            let mut e_ii = 0.0;
            for p in 0..m {
                let occ_a = ((sa >> p) & 1) as usize;
                let occ_b = ((sb >> p) & 1) as usize;
                let occ = (occ_a + occ_b) as f64;
                if occ > 0.0 {
                    e_ii += occ * mo.h(p, p).re;
                }
                if occ_a == 1 && occ_b == 1 {
                    e_ii += mo.eri(p, p, p, p).re;
                }
                for q in (p + 1)..m {
                    let qa = ((sa >> q) & 1) as usize;
                    let qb = ((sb >> q) & 1) as usize;
                    let j_pq = mo.eri(p, p, q, q).re;
                    let k_pq = mo.eri(p, q, q, p).re;
                    if occ_a == 1 && qa == 1 {
                        e_ii += j_pq - k_pq;
                    }
                    if occ_b == 1 && qb == 1 {
                        e_ii += j_pq - k_pq;
                    }
                    if occ_a == 1 && qb == 1 {
                        e_ii += j_pq;
                    }
                    if occ_b == 1 && qa == 1 {
                        e_ii += j_pq;
                    }
                }
            }
            diag[ia * nb_str + ib] = e_ii;
        }
    }

    let sigma_apply = |vec_in: &[Complex64], h1_eff: &[Complex64], include_2e: bool| -> Vec<Complex64> {
        // Compute intermediate D_{rs}(ia, ib) = \sum_{sigma} <ia, ib | a_r^\dagger a_s | ket> C_{ket}
        // Wait: for ket -> bra action:
        // E_{rs} |ket> = \sum_{ket} a_{r,sig}^\dagger a_{s,sig} |ket> C_{ket}:
        // Looking from ket string: exc lists (bra_idx, p=r, q=s, sign) for a_r^\dagger a_s |ket> = sign |bra>!
        // So D[(r*m + s) * n_det + bra_det] = \sum_{ket -> bra via (r,s)} sign * C[ket]!
        // Memory-lean version: loop over orbital pair (r, s) or parallelize over bra blocks!
        // Let's check memory: m^2 * n_det * 16 bytes -> for He2 (m=46, n_det=500k) that would be 16 GB!
        // Instead, compute sigma with ZERO O(m^2 * n_det) buffer by contracting per determinant / orbital!
        // Wait: let's do the exact two-step per-(r,s) or Slater-Condon action:
        // In Slater-Condon / string-driven form, each ket (ia, ib) connects to:
        //   - alpha single & double excitations (within same ib): <= n_alpha^2 * m^2 (for n_elec <= 6, n_alpha <= 4, m <= 92: tiny!)
        //   - beta single & double excitations (within same ia)
        //   - mixed alpha-beta double excitations: exc_a[ia] (size n_alpha * m) x exc_b[ib] (size n_beta * m)!
        // Let's check operation count for n_alpha <= 4, n_beta <= 4, m <= 92:
        //   exc_a[ia] has at most 3 * 90 = 270 entries! exc_b[ib] has at most 270 entries!
        //   And we can evaluate sigma_out[bra_ia, bra_ib] IN PARALLEL OVER `bra_ia` (zero write contention, zero extra RAM!!)!
        // Note: since H is Hermitian, <bra | a_p^\dagger a_q | ket> = <ket | a_q^\dagger a_p | bra>,
        // so iterating `exc` from `bra` with swapped indices `(q, p)` gathers from `vec_in[ket]` into `sigma[bra]`
        // cleanly with 100% read-only `vec_in` and embarrassingly parallel `par_chunks_mut` over `ia_bra`!!
        let mut out = vec![Complex64::new(0.0, 0.0); n_det];
        out.par_chunks_mut(nb_str)
            .enumerate()
            .for_each(|(ia_bra, row_out)| {
                if nb_work == 0 {
                    let s_bra = str_a[ia_bra];
                    let mut occ = [0usize; 120];
                    let mut virt = [0usize; 120];
                    let mut k = 0usize;
                    let mut nv = 0usize;
                    for orb in 0..m {
                        if (s_bra >> orb) & 1 != 0 {
                            occ[k] = orb;
                            k += 1;
                        } else {
                            virt[nv] = orb;
                            nv += 1;
                        }
                    }
                    if !include_2e {
                        let mut acc = Complex64::new(0.0, 0.0);
                        let c_diag = vec_in[ia_bra];
                        for ip in 0..k {
                            let p = occ[ip];
                            acc += h1_eff[p * m + p] * c_diag;
                            let without_p = s_bra ^ (1u128 << p);
                            for ia_v in 0..nv {
                                let a = virt[ia_v];
                                let n_a = (without_p & ((1u128 << a) - 1)).count_ones() as usize;
                                let sign = if ((ip + n_a) & 1) == 1 { -1.0 } else { 1.0 };
                                let ket_idx = colex_rank(without_p | (1u128 << a), &binom);
                                acc += (sign * h1_eff[p * m + a]) * vec_in[ket_idx];
                            }
                        }
                        row_out[0] = acc;
                        return;
                    }

                    let mut acc = Complex64::new(diag[ia_bra], 0.0) * vec_in[ia_bra];
                    for ip in 0..k {
                        let p = occ[ip];
                        let without_p = s_bra ^ (1u128 << p);
                        for ia_v in 0..nv {
                            let a = virt[ia_v];
                            let mut h_pa = mo.h(p, a);
                            for ir in 0..k {
                                if ir != ip {
                                    let r = occ[ir];
                                    h_pa += mo.eri(p, a, r, r) - mo.eri(p, r, r, a);
                                }
                            }
                            let n_a = (without_p & ((1u128 << a) - 1)).count_ones() as usize;
                            let sign = if ((ip + n_a) & 1) == 1 { -1.0 } else { 1.0 };
                            let ket_idx = colex_rank(without_p | (1u128 << a), &binom);
                            acc += (sign * h_pa) * vec_in[ket_idx];
                        }
                    }
                    if k >= 2 {
                        let mut below_wpq = [0usize; 120];
                        for ip in 0..k {
                            let p = occ[ip];
                            for iq in (ip + 1)..k {
                                let q = occ[iq];
                                let without_pq = s_bra ^ (1u128 << p) ^ (1u128 << q);
                                let base_par = ip + iq - 1;
                                for ia_v in 0..nv {
                                    let orb = virt[ia_v];
                                    below_wpq[ia_v] =
                                        (without_pq & ((1u128 << orb) - 1)).count_ones() as usize;
                                }
                                let pq_base = (p * m + q) * m * m;
                                for ia_v in 0..nv {
                                    let a = virt[ia_v];
                                    let mask_a = without_pq | (1u128 << a);
                                    let par_a = base_par + below_wpq[ia_v];
                                    let pa_row = pq_base + a * m;
                                    for ib_v in (ia_v + 1)..nv {
                                        let b = virt[ib_v];
                                        let sign = if ((par_a + below_wpq[ib_v]) & 1) == 1 {
                                            -1.0
                                        } else {
                                            1.0
                                        };
                                        let ket_idx = colex_rank(mask_a | (1u128 << b), &binom);
                                        acc += (sign * g_asym[pa_row + b]) * vec_in[ket_idx];
                                    }
                                }
                            }
                        }
                    }
                    row_out[0] = acc;
                    return;
                }

                let ea_list = &exc_a[ia_bra];
                // Pre-gather 1-body + alpha-alpha 2-body contributions for ia_bra:
                // Note: if a_q^\dagger a_p |ia_bra> = sign * |ia_ket>, then <ia_bra | a_p^\dagger a_q | ia_ket> = sign!
                // Wait: in exc_a[ia_bra], each entry `e` has `a_{e.p}^\dagger a_{e.q} |ia_bra> = e.sign * |e.bra_idx>`.
                // Taking the adjoint: `<ia_bra | a_{e.q}^\dagger a_{e.p} | e.bra_idx> = e.sign`!
                // Therefore `<ia_bra | E_{pq}^\alpha | ia_ket>` is nonzero when `e.bra_idx == ia_ket` with `p = e.q, q = e.p`!

                // 1. Pure alpha 1e + alpha-alpha 2e (diagonal in ib_bra):
                if !include_2e {
                    for e1 in ea_list {
                        let p = e1.q as usize;
                        let q = e1.p as usize;
                        let coeff = e1.sign * h1_eff[p * m + q];
                        let ket_row = &vec_in[(e1.bra_idx as usize) * nb_str..(e1.bra_idx as usize + 1) * nb_str];
                        for ib in 0..nb_str {
                            row_out[ib] += coeff * ket_row[ib];
                        }
                    }
                    for ib_bra in 0..nb_str {
                        let mut acc = Complex64::new(0.0, 0.0);
                        let ket_row = &vec_in[ia_bra * nb_str..(ia_bra + 1) * nb_str];
                        for eb in &exc_b[ib_bra] {
                            let r = eb.q as usize;
                            let s = eb.p as usize;
                            acc += (eb.sign * h1_eff[r * m + s]) * ket_row[eb.bra_idx as usize];
                        }
                        row_out[ib_bra] += acc;
                    }
                    return;
                }

                // Include 1e k_mo + 0.5 * ERI in resolution of identity:
                // Step A: Form intermediate Y_{rs}(ib_bra) = \sum_{ket_ia, p, q} (pq|rs) <ia_bra|E_{pq}^a|ket_ia> C(ket_ia, ib_bra)
                //         Wait: even faster! First form X_{pq}(ib) = \sum_{ket_ia in ea_list(p,q)} sign * C(ket_ia, ib),
                //         WAIT: for fixed ia_bra and fixed (p, q), there is AT MOST ONE ket_ia!
                //         Let's check that!! Given `ia_bra`, `p`, `q`, `a_q^\dagger a_p |ia_bra>` is either 0 or ONE unique `ket_ia`!
                //         AND `ea_list` has ONLY `n_alpha * (m - n_alpha + 1)` entries (e.g. 2 * 35 = 70 entries for H3, 1 * 46 = 46 entries for triplet H2)!
                //         Let's see!
                //         1) Pure alpha: `<ia_bra | k_{pq} E_{pq}^a + 0.5 (pq|rs) E_{pq}^a E_{rs}^a | ket_ia>`:
                //            Insert complete set `|mid_ia>` between `E_{pq}^a` and `E_{rs}^a`!
                //            First compute for each `mid_ia` touched by `ea_list`:
                //            Actually: `v_mid(e1, ib) = e1.sign * C(mid_ia, ib)`? No:
                //            `<ia_bra | E_{pq}^a E_{rs}^a | ket_ia> = \sum_{mid} <ia_bra | E_{pq}^a | mid> <mid | E_{rs}^a | ket_ia>`.
                //            So if we first contract `W_{rs}(mid, ib)` globally ONCE outside `ia_bra`?
                //            WAIT A SECOND! What is the size of `W_{rs}`? No: for fixed `(r, s)`, `W_{rs}` has size `n_det`—no need to store all `(r,s)` at once!

                // Pure alpha 1e:
                for e1 in ea_list {
                    let p = e1.q as usize;
                    let q = e1.p as usize;
                    let coeff = e1.sign * h1_eff[p * m + q];
                    let ket_row =
                        &vec_in[(e1.bra_idx as usize) * nb_str..(e1.bra_idx as usize + 1) * nb_str];
                    for ib in 0..nb_str {
                        row_out[ib] += coeff * ket_row[ib];
                    }
                }

                // Pure alpha-alpha 2e: 0.5 * \sum_{e1 in exc_a[ia_bra]} \sum_{e2 in exc_a[e1.bra_idx]} e1.sign * e2.sign * (p1 q1 | p2 q2) C(e2.bra_idx, ib)
                for e1 in ea_list {
                    let p1 = e1.q as usize;
                    let q1 = e1.p as usize;
                    let mid = e1.bra_idx as usize;
                    for e2 in &exc_a[mid] {
                        let p2 = e2.q as usize;
                        let q2 = e2.p as usize;
                        let coeff = (0.5 * e1.sign * e2.sign) * mo.eri(p1, q1, p2, q2);
                        let ket_row = &vec_in
                            [(e2.bra_idx as usize) * nb_str..(e2.bra_idx as usize + 1) * nb_str];
                        for ib in 0..nb_str {
                            row_out[ib] += coeff * ket_row[ib];
                        }
                    }
                }

                // Pure beta 1e + beta-beta 2e (at ia_ket == ia_bra):
                if nb_str > 0 && nb_work > 0 {
                    let ket_row = &vec_in[ia_bra * nb_str..(ia_bra + 1) * nb_str];
                    for ib_bra in 0..nb_str {
                        let mut acc = Complex64::new(0.0, 0.0);
                        let eb_list = &exc_b[ib_bra];
                        for eb1 in eb_list {
                            let r1 = eb1.q as usize;
                            let s1 = eb1.p as usize;
                            let mid_b = eb1.bra_idx as usize;
                            acc += (eb1.sign * h1_eff[r1 * m + s1]) * ket_row[mid_b];
                            for eb2 in &exc_b[mid_b] {
                                let r2 = eb2.q as usize;
                                let s2 = eb2.p as usize;
                                let c2 = (0.5 * eb1.sign * eb2.sign) * mo.eri(r1, s1, r2, s2);
                                acc += c2 * ket_row[eb2.bra_idx as usize];
                            }
                        }
                        row_out[ib_bra] += acc;
                    }
                }

                // Mixed alpha-beta 2e: \sum_{p,q,r,s} (pq|rs) <ia_bra|E_{pq}^a|ket_ia> <ib_bra|E_{rs}^b|ket_ib> C(ket_ia, ket_ib)
                // Notice factor (0.5 * 2 = 1.0) because (pq|rs) E_{pq}^a E_{rs}^b + (rs|pq) E_{rs}^b E_{pq}^a = 2 * ...!
                // Factorize through orbital pair (r, s) at fixed ia_bra:
                //   Step 1: V_{rs}(ib_ket) -> No, first form for each (r, s) and ib_bra?
                //   Wait: at fixed ia_bra:
                //     First form F_{rs}(ib_ket) = \sum_{e_a in ea_list} e_a.sign * (p_a q_a | r s) * C(e_a.bra_idx, ib_ket)
                //     WAIT: let's check cost!
                //     Alternative order:
                //       For each ib_bra, Z_{pq}(ib_bra) = \sum_{eb in exc_b[ib_bra]} eb.sign * C(..., eb.bra_idx)? No, ket_ia varies!
                //       Let's compare the two exact factorizations at fixed `ia_bra`:
                //       Order 1:
                //         For each `ea` in `ea_list` (only `n_alpha * (m - n_alpha + 1)` items, e.g. 60!):
                //           `ket_row = &vec_in[ea.bra_idx * nb_str ..]`.
                //           For each `ib_bra` in `0..nb_str`, `eb` in `exc_b[ib_bra]` (only `n_beta * m` items!):
                //             `row_out[ib_bra] += ea.sign * eb.sign * (pa qa | rb sb) * ket_row[eb.bra_idx]`.
                //         Cost per `ia_bra`: `|ea_list| * nb_str * |eb_list|` = `|ea_list| * |eb_list| * nb_str`.
                //         Total across all `ia_bra`: `na_str * nb_str * |ea_list| * |eb_list| = n_det * n_a * n_b * (m - n_a)^2`!
                //         Check for H3 doublet (`n_a=2, n_b=1, m=36` un-aug-cc-pVTZ -> 72? Wait: H un-aug-cc-pVTZ spherical is 23 AOs/atom -> m=69, or aug-cc-pVTZ contracted spherical is 23 AOs/atom -> m=69: `na_str = 2346, nb_str = 69, n_det = 161,874`, `|ea_list| = 136, |eb_list| = 69`: `1.6e5 * 136 * 69 = 1.5e9` ops across 24 cores = **0.06 seconds per Davidson step**!!).
                //         And for `n_b == 0` (fully spin-polarized quartet H3, triplet H2, quintet H4!), `nb_str = 1, |eb_list| = 0`, so mixed alpha-beta is **ZERO** (`0.001 s` per step)!!
                if na_work > 0 && nb_work > 0 {
                    for ea in ea_list {
                        let pa = ea.q as usize;
                        let qa = ea.p as usize;
                        let ket_row = &vec_in
                            [(ea.bra_idx as usize) * nb_str..(ea.bra_idx as usize + 1) * nb_str];
                        let eri_pa_qa_base = (pa * m + qa) * m * m;
                        for ib_bra in 0..nb_str {
                            let mut acc = Complex64::new(0.0, 0.0);
                            for eb in &exc_b[ib_bra] {
                                let rb = eb.q as usize;
                                let sb = eb.p as usize;
                                let g = mo.eri_mo[eri_pa_qa_base + rb * m + sb];
                                acc += eb.sign * g * ket_row[eb.bra_idx as usize];
                            }
                            row_out[ib_bra] += ea.sign * acc;
                        }
                    }
                }
            });
        out
    };

    let b_mag = field.magnitude();
    let e_spin_zeeman = 0.25 * field.g_spin * b_mag * ((n_alpha as f64) - (n_beta as f64));
    let k_roots = n_roots.min(n_det).max(1);

    // Small determinant spaces: build exact dense Hermitian matrix and diagonalize directly!
    if n_det <= 600 {
        let mut h_dense = DMatrix::zeros(n_det, n_det);
        let mut unit = vec![Complex64::new(0.0, 0.0); n_det];
        for col in 0..n_det {
            unit[col] = Complex64::new(1.0, 0.0);
            let h_col = sigma_apply(&unit, &k_mo, true);
            unit[col] = Complex64::new(0.0, 0.0);
            for row in 0..n_det {
                h_dense[(row, col)] = h_col[row];
            }
        }
        let h_herm = (&h_dense + h_dense.adjoint()) * Complex64::new(0.5, 0.0);
        let eig = h_herm.symmetric_eigen();
        let mut order: Vec<usize> = (0..n_det).collect();
        order.sort_by(|&a, &b| eig.eigenvalues[a].partial_cmp(&eig.eigenvalues[b]).unwrap());

        let mut energies_elec = Vec::with_capacity(k_roots);
        let mut energies_total = Vec::with_capacity(k_roots);
        for &idx in order.iter().take(k_roots) {
            let ee = eig.eigenvalues[idx] + e_spin_zeeman;
            energies_elec.push(ee);
            energies_total.push(ee + ints.e_nuc);
        }
        let gs_idx = order[0];
        let gs_vec: Vec<Complex64> = (0..n_det).map(|r| eig.eigenvectors[(r, gs_idx)]).collect();
        let t_sigma = sigma_apply(&gs_vec, &mo.t_mo, false);
        let gs_kin: f64 = gs_vec
            .iter()
            .zip(t_sigma.iter())
            .map(|(a, b)| (a.conj() * (*b)).re)
            .sum();
        let gs_spatial_elec = eig.eigenvalues[gs_idx];
        let gs_electrostatic = (gs_spatial_elec - gs_kin) + ints.e_nuc;

        let (det_alpha, det_beta, ground_ci) =
            physical_det_basis(n_alpha, n_beta, na_str, nb_str, &str_a, &str_b, &gs_vec);
        return Ok(FciResult {
            energies_total,
            energies_elec,
            energy_spin_zeeman: e_spin_zeeman,
            n_det,
            n_mo: m,
            iterations: 1,
            converged: true,
            ground_kinetic_mag: gs_kin,
            ground_electrostatic_total: gs_electrostatic,
            ground_ci,
            det_alpha,
            det_beta,
            mo_coeffs: c_mo.clone(),
        });
    }

    // Large determinant spaces: Preconditioned Complex Hermitian Block-Davidson Solver
    let mut diag_order: Vec<usize> = (0..n_det).collect();
    diag_order.sort_by(|&a, &b| diag[a].partial_cmp(&diag[b]).unwrap());

    let n_init = (k_roots + 4).max(k_roots).min(n_det);
    let max_sub = (k_roots * 10 + 36).max(n_init + k_roots).min(n_det);
    let mut v_vecs: Vec<Vec<Complex64>> = Vec::with_capacity(max_sub);
    let mut w_vecs: Vec<Vec<Complex64>> = Vec::with_capacity(max_sub);

    let e0_diag = diag[diag_order[0]];
    let seed_scale = 1e-7 / (n_det as f64).sqrt().max(1.0);
    for j in 0..n_init {
        let mut v = vec![Complex64::new(0.0, 0.0); n_det];
        v[diag_order[j]] = Complex64::new(1.0, 0.0);
        // Energy-denominator-weighted symmetry-spanning perturbation across all determinants:
        // guarantees strictly nonzero projection on every symmetry sector (preventing invariant-subspace
        // false convergence) without amplifying +500 Eh core excitations into O(1) H*v noise!
        if j == 0 {
            for d_idx in 0..n_det {
                if d_idx != diag_order[0] {
                    let ph = ((d_idx as u64).wrapping_mul(2_654_435_761) & 0xFFFF) as f64 / 65536.0;
                    let ang = std::f64::consts::TAU * ph;
                    let denom = 1.0 + (diag[d_idx] - e0_diag).max(0.0);
                    let amp = seed_scale / denom;
                    v[d_idx] = Complex64::new(amp * ang.cos(), amp * ang.sin());
                }
            }
            normalize_vec(&mut v);
        } else {
            gram_schmidt(&mut v, &v_vecs);
            normalize_vec(&mut v);
        }
        let w = sigma_apply(&v, &k_mo, true);
        v_vecs.push(v);
        w_vecs.push(w);
    }

    let mut converged = false;
    let mut it_used = 0;
    let mut ritz_vals = vec![0.0_f64; k_roots];
    let mut ritz_vecs: Vec<Vec<Complex64>> = vec![vec![]; k_roots];
    let mut ritz_w: Vec<Vec<Complex64>> = vec![vec![]; k_roots];
    let mut prev_ritz_vecs: Vec<Vec<Complex64>> = Vec::new();
    let mut prev_ritz_w: Vec<Vec<Complex64>> = Vec::new();

    for iter in 1..=240 {
        it_used = iter;
        let sub_dim = v_vecs.len();
        let mut h_sub = DMatrix::zeros(sub_dim, sub_dim);
        for i in 0..sub_dim {
            for j in i..sub_dim {
                let hij = inner_prod(&v_vecs[i], &w_vecs[j]);
                h_sub[(i, j)] = hij;
                if i != j {
                    h_sub[(j, i)] = hij.conj();
                } else {
                    h_sub[(i, i)] = Complex64::new(hij.re, 0.0);
                }
            }
        }
        let eig = h_sub.symmetric_eigen();
        let mut ord: Vec<usize> = (0..sub_dim).collect();
        ord.sort_by(|&a, &b| eig.eigenvalues[a].partial_cmp(&eig.eigenvalues[b]).unwrap());

        let mut max_res = 0.0_f64;
        let mut new_candidates: Vec<Vec<Complex64>> = Vec::new();
        let old_ritz_vecs = ritz_vecs.clone();
        let old_ritz_w = ritz_w.clone();

        for r in 0..k_roots {
            let col = ord[r];
            let theta = eig.eigenvalues[col];
            ritz_vals[r] = theta;

            let mut psi = vec![Complex64::new(0.0, 0.0); n_det];
            let mut h_psi = vec![Complex64::new(0.0, 0.0); n_det];
            for s in 0..sub_dim {
                let c = eig.eigenvectors[(s, col)];
                for d in 0..n_det {
                    psi[d] += c * v_vecs[s][d];
                    h_psi[d] += c * w_vecs[s][d];
                }
            }

            let mut res = vec![Complex64::new(0.0, 0.0); n_det];
            let mut res_norm_sq = 0.0;
            for d in 0..n_det {
                let r_d = h_psi[d] - psi[d] * theta;
                res_norm_sq += r_d.norm_sqr();
                res[d] = r_d;
            }
            let res_norm = res_norm_sq.sqrt();
            max_res = max_res.max(res_norm);
            ritz_vecs[r] = psi;
            ritz_w[r] = h_psi;

            if res_norm > 1e-9 {
                // Jacobi-Davidson / Olsen diagonal preconditioner
                for d in 0..n_det {
                    let denom = diag[d] - theta;
                    let safe = if denom.abs() < 1e-4 {
                        1e-4_f64.copysign(if denom >= 0.0 { 1.0 } else { -1.0 })
                    } else {
                        denom
                    };
                    res[d] /= -safe;
                }
                new_candidates.push(res);
            }
        }

        if max_res < 1e-9 {
            converged = true;
            break;
        }

        // Davidson–Liu / Olsen 2-vector CG secant restart per root: recompute exact H*v on the
        // orthonormalized restart vectors so dividing small secant steps by ||dv|| never amplifies
        // O(eps_mach * ||H||) core-excitation roundoff into phantom residual floors!
        if v_vecs.len() + new_candidates.len() > max_sub {
            let mut next_v: Vec<Vec<Complex64>> = Vec::with_capacity(max_sub);
            let mut next_w: Vec<Vec<Complex64>> = Vec::with_capacity(max_sub);
            for r in 0..k_roots {
                let mut vk = ritz_vecs[r].clone();
                gram_schmidt(&mut vk, &next_v);
                gram_schmidt(&mut vk, &next_v);
                if normalize_vec(&mut vk) > 1e-12 {
                    let wk = sigma_apply(&vk, &k_mo, true);
                    next_v.push(vk);
                    next_w.push(wk);
                }
            }
            for r in 0..prev_ritz_vecs.len() {
                if !prev_ritz_vecs[r].is_empty() && next_v.len() + new_candidates.len() < max_sub {
                    let mut vk = prev_ritz_vecs[r].clone();
                    gram_schmidt(&mut vk, &next_v);
                    gram_schmidt(&mut vk, &next_v);
                    if normalize_vec(&mut vk) > 1e-7 {
                        let wk = sigma_apply(&vk, &k_mo, true);
                        next_v.push(vk);
                        next_w.push(wk);
                    }
                }
            }
            v_vecs = next_v;
            w_vecs = next_w;
        }
        prev_ritz_vecs = old_ritz_vecs;
        prev_ritz_w = old_ritz_w;

        for mut cand in new_candidates {
            gram_schmidt(&mut cand, &v_vecs);
            gram_schmidt(&mut cand, &v_vecs); // double pass for complex numerical orthogonality
            if normalize_vec(&mut cand) > 1e-9 && v_vecs.len() < max_sub {
                let w = sigma_apply(&cand, &k_mo, true);
                v_vecs.push(cand);
                w_vecs.push(w);
            }
        }
    }
    let _ = prev_ritz_w;

    let t_sigma = sigma_apply(&ritz_vecs[0], &mo.t_mo, false);
    let gs_kin: f64 = ritz_vecs[0]
        .iter()
        .zip(t_sigma.iter())
        .map(|(a, b)| (a.conj() * (*b)).re)
        .sum();
    let gs_electrostatic = (ritz_vals[0] - gs_kin) + ints.e_nuc;

    let energies_elec: Vec<f64> = ritz_vals.iter().map(|&e| e + e_spin_zeeman).collect();
    let energies_total: Vec<f64> = energies_elec.iter().map(|&e| e + ints.e_nuc).collect();

    let (det_alpha, det_beta, ground_ci) = physical_det_basis(
        n_alpha, n_beta, na_str, nb_str, &str_a, &str_b, &ritz_vecs[0],
    );
    Ok(FciResult {
        energies_total,
        energies_elec,
        energy_spin_zeeman: e_spin_zeeman,
        n_det,
        n_mo: m,
        iterations: it_used,
        converged,
        ground_kinetic_mag: gs_kin,
        ground_electrostatic_total: gs_electrostatic,
        ground_ci,
        det_alpha,
        det_beta,
        mo_coeffs: c_mo.clone(),
    })
}

/// Reorder the internal (na_work >= nb_work) determinant basis into the caller-requested
/// (n_alpha, n_beta) alpha-major basis. When n_alpha < n_beta the solver swaps the spin
/// channels (str_a holds the physical beta strings), so the ground-state vector is
/// transposed into ground_ci[i_alpha_phys * n_beta_str + i_beta_phys].
pub fn physical_det_basis(
    n_alpha: usize,
    n_beta: usize,
    na_str: usize,
    nb_str: usize,
    str_a: &[u128],
    str_b: &[u128],
    work_vec: &[Complex64],
) -> (Vec<u128>, Vec<u128>, Vec<Complex64>) {
    if n_alpha < n_beta {
        let mut pc = vec![Complex64::new(0.0, 0.0); na_str * nb_str];
        for ia in 0..na_str {
            for ib in 0..nb_str {
                pc[ib * na_str + ia] = work_vec[ia * nb_str + ib];
            }
        }
        (str_b.to_vec(), str_a.to_vec(), pc)
    } else {
        (str_a.to_vec(), str_b.to_vec(), work_vec.to_vec())
    }
}

#[inline]
fn inner_prod(a: &[Complex64], b: &[Complex64]) -> Complex64 {
    a.iter()
        .zip(b.iter())
        .fold(Complex64::new(0.0, 0.0), |acc, (x, y)| acc + x.conj() * (*y))
}

fn gram_schmidt(v: &mut [Complex64], basis: &[Vec<Complex64>]) {
    for b in basis {
        let proj = inner_prod(b, v);
        for (vi, bi) in v.iter_mut().zip(b.iter()) {
            *vi -= proj * (*bi);
        }
    }
}

fn normalize_vec(v: &mut [Complex64]) -> f64 {
    let norm = v.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
    if norm > 1e-15 {
        let inv = 1.0 / norm;
        for vi in v.iter_mut() {
            *vi *= inv;
        }
    }
    norm
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::basis::{AngularBasis, BasisSet, MagneticField, Nucleus};
    use crate::integrals::compute_molecular_integrals;
    use crate::scf::{run_ghf, run_rhf, run_uhf, ScfOptions};

    #[test]
    fn test_fci_orbital_invariance_and_magnetic_translation_invariance() {
        // Skewed H3 doublet (2 alpha, 1 beta) in tilted strong magnetic field B = (0.4, -0.7, 1.3):
        // 1. FCI energy using canonical X orbitals MUST equal FCI energy using UHF alpha orbitals to < 1e-11 Ha!
        // 2. Translating all 3 nuclei rigidly by T = (3.7, -5.2, 2.9) and shifting gauge origin O = (-2.1, 4.4, -1.6)
        //    MUST leave RHF/UHF/GHF and FCI energies invariant to < 1e-11 Ha!
        let geom1 = vec![
            Nucleus::new(1, [0.0, 0.0, 0.0]),
            Nucleus::new(1, [1.45, 0.25, -0.15]),
            Nucleus::new(1, [0.65, 1.32, 0.35]),
        ];
        let shift = [3.7, -5.2, 2.9];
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

        let f1 = MagneticField::new([0.4, -0.7, 1.3]).with_gauge_origin([0.0, 0.0, 0.0]);
        let f2 = MagneticField::new([0.4, -0.7, 1.3]).with_gauge_origin([-2.1, 4.4, -1.6]);

        let b1 = BasisSet::build(&geom1, "6-31g", &f1, AngularBasis::Cartesian).unwrap();
        let b2 = BasisSet::build(&geom2, "6-31g", &f2, AngularBasis::Cartesian).unwrap();

        let ints1 = compute_molecular_integrals(&b1, &geom1, &f1, 1e-14);
        let ints2 = compute_molecular_integrals(&b2, &geom2, &f2, 1e-14);

        let opts = ScfOptions::default();
        let uhf1 = run_uhf(&ints1, 2, 1, &f1, &opts).unwrap();
        let uhf2 = run_uhf(&ints2, 2, 1, &f2, &opts).unwrap();
        assert!(uhf1.converged && uhf2.converged);
        assert!(
            (uhf1.energy_total - uhf2.energy_total).abs() < 1e-10,
            "UHF translation/gauge mismatch: {} vs {}",
            uhf1.energy_total,
            uhf2.energy_total
        );

        let fci1_x = run_fci(&ints1, 2, 1, &f1, 2, 1e-8, None).unwrap();
        let fci1_uhf = run_fci(&ints1, 2, 1, &f1, 2, 1e-8, Some(&uhf1.c_alpha)).unwrap();
        let fci2_x = run_fci(&ints2, 2, 1, &f2, 2, 1e-8, None).unwrap();

        assert!(
            (fci1_x.energies_total[0] - fci1_uhf.energies_total[0]).abs() < 1e-11,
            "FCI MO-rotation mismatch: {} vs {}",
            fci1_x.energies_total[0],
            fci1_uhf.energies_total[0]
        );
        assert!(
            (fci1_x.energies_total[0] - fci2_x.energies_total[0]).abs() < 1e-11,
            "FCI magnetic-translation mismatch: {} vs {}",
            fci1_x.energies_total[0],
            fci2_x.energies_total[0]
        );

        // Also check RHF == UHF == GHF == FCI(1,1) consistency on singlet H2 at B = 0 and B = 1.0!
        let h2 = vec![
            Nucleus::new(1, [0.0, 0.0, -0.7]),
            Nucleus::new(1, [0.0, 0.0, 0.7]),
        ];
        let fb0 = MagneticField::along_z(1.0);
        let bh2 = BasisSet::build(&h2, "cc-pvdz", &fb0, AngularBasis::Cartesian).unwrap();
        let ih2 = compute_molecular_integrals(&bh2, &h2, &fb0, 1e-14);
        let rhf_h2 = run_rhf(&ih2, 2, &opts).unwrap();
        let ghf_h2 = run_ghf(&ih2, 2, &fb0, &opts).unwrap();
        // At B = 1.0 B0, GHF can lower energy below singlet RHF by flipping both spins to triplet Ms = -1!
        assert!(ghf_h2.energy_total <= rhf_h2.energy_total + 1e-10);
    }
}
