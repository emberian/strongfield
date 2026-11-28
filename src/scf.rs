//! Complex-orbital Self-Consistent Field (RHF, UHF, and two-component GHF) solvers
//! in arbitrarily strong uniform magnetic fields.
//!
//! Includes canonical Löwdin orthogonalization (handling near-linear-dependence in
//! uncontracted augmented basis sets), Pulay DIIS in the orthonormalized complex AO basis,
//! multi-seed symmetry-breaking initial guesses to avoid landing on excited orbital-Zeeman
//! saddle points across field-induced state crossings, and spin-Zeeman energy $\frac{g_s}{2}\mathbf{B}\cdot\langle\mathbf{S}\rangle$.

use crate::basis::MagneticField;
use crate::integrals::MolecularIntegrals;
use nalgebra::DMatrix;
use num_complex::Complex64;
use serde::{Deserialize, Serialize};
use std::collections::VecDeque;

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct ScfOptions {
    pub max_iter: usize,
    pub energy_tol: f64,
    pub density_tol: f64,
    pub lindep_thresh: f64,
    pub level_shift: f64,
    pub damping: f64,
    pub use_diis: bool,
}

impl Default for ScfOptions {
    fn default() -> Self {
        Self {
            max_iter: 160,
            energy_tol: 1e-11,
            density_tol: 1e-9,
            lindep_thresh: 1e-8,
            level_shift: 0.0,
            damping: 0.15,
            use_diis: true,
        }
    }
}

#[derive(Debug, Clone)]
pub struct RHFResult {
    pub energy_total: f64,
    pub energy_elec: f64,
    pub energy_1e: f64,
    pub energy_2e: f64,
    pub converged: bool,
    pub iterations: usize,
    pub n_mo: usize,
    pub orbital_energies: Vec<f64>,
    pub c_mo: DMatrix<Complex64>,
    pub density: DMatrix<Complex64>,
}

#[derive(Debug, Clone)]
pub struct UHFResult {
    pub energy_total: f64,
    pub energy_elec: f64,
    pub energy_spin_zeeman: f64,
    pub converged: bool,
    pub iterations: usize,
    pub n_alpha: usize,
    pub n_beta: usize,
    pub n_mo: usize,
    pub eps_alpha: Vec<f64>,
    pub eps_beta: Vec<f64>,
    pub c_alpha: DMatrix<Complex64>,
    pub c_beta: DMatrix<Complex64>,
    pub p_alpha: DMatrix<Complex64>,
    pub p_beta: DMatrix<Complex64>,
    /// Expectation value of total canonical orbital angular momentum $\langle L_z \rangle$ around center of charge
    /// (diagnostic for $\Sigma / \Pi / \Delta$ character).
    pub spin_s2_approx: f64,
}

#[derive(Debug, Clone)]
pub struct GHFResult {
    pub energy_total: f64,
    pub energy_elec: f64,
    pub converged: bool,
    pub iterations: usize,
    pub n_elec: usize,
    pub n_spinor: usize,
    pub eps: Vec<f64>,
    pub c_spinor: DMatrix<Complex64>, // (2 * n_ao) x n_spinor
    pub spin_expectation: [f64; 3],   // [<Sx>, <Sy>, <Sz>]
}

/// Canonical Löwdin orthogonalizer $\mathbf{X} \in \mathbb{C}^{N_{\text{ao}} \times N_{\text{mo}}}$
/// satisfying $\mathbf{X}^\dagger \mathbf{S} \mathbf{X} = \mathbf{I}_{N_{\text{mo}}}$, discarding
/// overlap eigenvalues below `thresh`.
pub fn canonical_orthogonalizer(s: &DMatrix<Complex64>, thresh: f64) -> DMatrix<Complex64> {
    let eig = s.clone().symmetric_eigen();
    let mut kept = Vec::new();
    for (k, &val) in eig.eigenvalues.iter().enumerate() {
        if val > thresh {
            kept.push((k, val));
        }
    }
    // Sort descending by eigenvalue for deterministic MO dimension
    kept.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());
    let n_ao = s.nrows();
    let n_mo = kept.len();
    let mut x = DMatrix::zeros(n_ao, n_mo);
    for (col_idx, &(eig_idx, val)) in kept.iter().enumerate() {
        let scale = Complex64::new(1.0 / val.sqrt(), 0.0);
        for row in 0..n_ao {
            x[(row, col_idx)] = eig.eigenvectors[(row, eig_idx)] * scale;
        }
    }
    x
}

/// Complex Pulay DIIS accelerator in the orthonormalized basis.
struct ComplexDiis {
    max_vecs: usize,
    focks: VecDeque<DMatrix<Complex64>>,
    errors: VecDeque<DMatrix<Complex64>>,
}

impl ComplexDiis {
    fn new(max_vecs: usize) -> Self {
        Self {
            max_vecs,
            focks: VecDeque::with_capacity(max_vecs + 1),
            errors: VecDeque::with_capacity(max_vecs + 1),
        }
    }

    fn push_and_extrapolate(
        &mut self,
        fock_ao: &DMatrix<Complex64>,
        err_orth: DMatrix<Complex64>,
    ) -> (DMatrix<Complex64>, f64) {
        let err_norm = err_orth
            .iter()
            .map(|z| z.norm_sqr())
            .sum::<f64>()
            .sqrt();
        self.focks.push_back(fock_ao.clone());
        self.errors.push_back(err_orth);
        if self.focks.len() > self.max_vecs {
            self.focks.pop_front();
            self.errors.pop_front();
        }
        let m = self.focks.len();
        if m < 2 || err_norm > 0.5 {
            return (fock_ao.clone(), err_norm);
        }

        // Solve real symmetric linear system:
        // [ Re(<e_i, e_j>)  -1 ] [ c ] = [ 0 ]
        // [     -1^T         0 ] [ l ]   [-1 ]
        // since coefficients c_j are real weights summing to 1 so extrapolated Fock stays Hermitian!
        let mut b_mat = nalgebra::DMatrix::<f64>::zeros(m + 1, m + 1);
        let mut rhs = nalgebra::DVector::<f64>::zeros(m + 1);
        for i in 0..m {
            for j in i..m {
                let mut dot_re = 0.0;
                for (a, b) in self.errors[i].iter().zip(self.errors[j].iter()) {
                    dot_re += (a.conj() * (*b)).re;
                }
                b_mat[(i, j)] = dot_re;
                b_mat[(j, i)] = dot_re;
            }
            b_mat[(i, m)] = -1.0;
            b_mat[(m, i)] = -1.0;
        }
        rhs[m] = -1.0;

        if let Some(sol) = b_mat.lu().solve(&rhs) {
            let mut f_extrap = DMatrix::zeros(fock_ao.nrows(), fock_ao.ncols());
            for j in 0..m {
                let cj = sol[j];
                if !cj.is_finite() {
                    return (fock_ao.clone(), err_norm);
                }
                f_extrap += &self.focks[j] * Complex64::new(cj, 0.0);
            }
            // Enforce exact Hermiticity
            let f_herm = (&f_extrap + f_extrap.adjoint()) * Complex64::new(0.5, 0.0);
            (f_herm, err_norm)
        } else {
            (fock_ao.clone(), err_norm)
        }
    }
}

/// Joint two-spin Complex Pulay DIIS accelerator for UHF, solving a single coupled weight vector
/// $c_j$ over $\operatorname{Re}(\langle \mathbf{e}_i^\alpha, \mathbf{e}_j^\alpha \rangle + \langle \mathbf{e}_i^\beta, \mathbf{e}_j^\beta \rangle)$
/// so the coupled $\mathbf{J}(\mathbf{P}^\alpha + \mathbf{P}^\beta)$ response stays synchronized.
pub(crate) struct CoupledUhfDiis {
    max_vecs: usize,
    focks_a: VecDeque<DMatrix<Complex64>>,
    focks_b: VecDeque<DMatrix<Complex64>>,
    errs_a: VecDeque<DMatrix<Complex64>>,
    errs_b: VecDeque<DMatrix<Complex64>>,
}

impl CoupledUhfDiis {
    pub(crate) fn new(max_vecs: usize) -> Self {
        Self {
            max_vecs,
            focks_a: VecDeque::with_capacity(max_vecs + 1),
            focks_b: VecDeque::with_capacity(max_vecs + 1),
            errs_a: VecDeque::with_capacity(max_vecs + 1),
            errs_b: VecDeque::with_capacity(max_vecs + 1),
        }
    }

    pub(crate) fn push_and_extrapolate(
        &mut self,
        fa: &DMatrix<Complex64>,
        fb: &DMatrix<Complex64>,
        ea: DMatrix<Complex64>,
        eb: DMatrix<Complex64>,
    ) -> (DMatrix<Complex64>, DMatrix<Complex64>, f64) {
        let err_norm = (ea.iter().map(|z| z.norm_sqr()).sum::<f64>()
            + eb.iter().map(|z| z.norm_sqr()).sum::<f64>())
        .sqrt();
        self.focks_a.push_back(fa.clone());
        self.focks_b.push_back(fb.clone());
        self.errs_a.push_back(ea);
        self.errs_b.push_back(eb);
        if self.focks_a.len() > self.max_vecs {
            self.focks_a.pop_front();
            self.focks_b.pop_front();
            self.errs_a.pop_front();
            self.errs_b.pop_front();
        }
        let m = self.focks_a.len();
        if m < 2 || err_norm > 0.8 {
            return (fa.clone(), fb.clone(), err_norm);
        }

        let mut b_mat = nalgebra::DMatrix::<f64>::zeros(m + 1, m + 1);
        let mut rhs = nalgebra::DVector::<f64>::zeros(m + 1);
        for i in 0..m {
            for j in i..m {
                let mut dot_re = 0.0;
                for (x, y) in self.errs_a[i].iter().zip(self.errs_a[j].iter()) {
                    dot_re += (x.conj() * (*y)).re;
                }
                for (x, y) in self.errs_b[i].iter().zip(self.errs_b[j].iter()) {
                    dot_re += (x.conj() * (*y)).re;
                }
                b_mat[(i, j)] = dot_re;
                b_mat[(j, i)] = dot_re;
            }
            b_mat[(i, m)] = -1.0;
            b_mat[(m, i)] = -1.0;
        }
        rhs[m] = -1.0;

        if let Some(sol) = b_mat.lu().solve(&rhs) {
            let mut fa_ex = DMatrix::zeros(fa.nrows(), fa.ncols());
            let mut fb_ex = DMatrix::zeros(fb.nrows(), fb.ncols());
            for j in 0..m {
                let cj = sol[j];
                if !cj.is_finite() {
                    return (fa.clone(), fb.clone(), err_norm);
                }
                let wc = Complex64::new(cj, 0.0);
                fa_ex += &self.focks_a[j] * wc;
                fb_ex += &self.focks_b[j] * wc;
            }
            let fa_h = (&fa_ex + fa_ex.adjoint()) * Complex64::new(0.5, 0.0);
            let fb_h = (&fb_ex + fb_ex.adjoint()) * Complex64::new(0.5, 0.0);
            (fa_h, fb_h, err_norm)
        } else {
            (fa.clone(), fb.clone(), err_norm)
        }
    }
}

/// Diagonalize Hermitian Fock matrix $\mathbf{F}$ in metric $\mathbf{S}$ via canonical orthogonalizer $\mathbf{X}$,
/// returning `(eigenvalues_ascending, C_mo)`.
fn solve_generalized_fock(
    fock: &DMatrix<Complex64>,
    x_orth: &DMatrix<Complex64>,
) -> (Vec<f64>, DMatrix<Complex64>) {
    let f_prime = x_orth.adjoint() * fock * x_orth;
    let f_herm = (&f_prime + f_prime.adjoint()) * Complex64::new(0.5, 0.0);
    let eig = f_herm.symmetric_eigen();
    let n_mo = x_orth.ncols();
    let mut order: Vec<usize> = (0..n_mo).collect();
    order.sort_by(|&a, &b| eig.eigenvalues[a].partial_cmp(&eig.eigenvalues[b]).unwrap());

    let mut eps = Vec::with_capacity(n_mo);
    let mut u_sorted = DMatrix::zeros(n_mo, n_mo);
    for (new_col, &old_col) in order.iter().enumerate() {
        eps.push(eig.eigenvalues[old_col]);
        for r in 0..n_mo {
            u_sorted[(r, new_col)] = eig.eigenvectors[(r, old_col)];
        }
    }
    let c_mo = x_orth * u_sorted;
    (eps, c_mo)
}

fn build_density(c_mo: &DMatrix<Complex64>, n_occ: usize, occ_weight: f64) -> DMatrix<Complex64> {
    let n_ao = c_mo.nrows();
    if n_occ == 0 {
        return DMatrix::zeros(n_ao, n_ao);
    }
    let c_occ = c_mo.columns(0, n_occ);
    // P_{ab} = weight * \sum_{i=0}^{n_occ-1} C_{ai} C_{bi}^*  => C_occ * C_occ^dagger
    // Check expectation Tr[P h] = \sum_{a,b} P_{ab} h_{ba} = weight * \sum_i (C^\dagger h C)_{ii}!
    (c_occ * c_occ.adjoint()) * Complex64::new(occ_weight, 0.0)
}

/// Build Coulomb $\mathbf{J}(\mathbf{P})$ and Exchange $\mathbf{K}(\mathbf{P})$ matrices for density $\mathbf{P}$:
///With $P_{\gamma\delta} = \sum_i C_{\gamma i} C_{\delta i}^*$:
///  $J_{\mu\nu} = \sum_{\lambda\sigma} (\mu\nu|\lambda\sigma) P_{\sigma\lambda}$
///  $K_{\mu\nu} = \sum_{\lambda\sigma} (\mu\lambda|\sigma\nu) P_{\lambda\sigma}$
/// Check: $\sum_{\mu\nu} P_{\nu\mu} J_{\mu\nu} = \sum_{i,j} (ii|jj) \in \mathbb{R}$,
///        $\sum_{\mu\nu} P_{\nu\mu} K_{\mu\nu} = \sum_{i,j} (ij|ji) \in \mathbb{R}$!
pub fn build_jk_matrices(
    ints: &MolecularIntegrals,
    p: &DMatrix<Complex64>,
) -> (DMatrix<Complex64>, DMatrix<Complex64>) {
    let n = ints.n_ao;
    let mut j_mat = DMatrix::zeros(n, n);
    let mut k_mat = DMatrix::zeros(n, n);

    for mu in 0..n {
        for nu in 0..n {
            let mut j_acc = Complex64::new(0.0, 0.0);
            let mut k_acc = Complex64::new(0.0, 0.0);
            let mu_base = mu * n;
            for lam in 0..n {
                let mu_nu_lam = ((mu_base + nu) * n + lam) * n;
                let mu_lam_base = (mu_base + lam) * n;
                for sig in 0..n {
                    let p_sig_lam = p[(sig, lam)];
                    let p_lam_sig = p[(lam, sig)];
                    j_acc += ints.eri[mu_nu_lam + sig] * p_sig_lam;
                    k_acc += ints.eri[(mu_lam_base + sig) * n + nu] * p_lam_sig;
                }
            }
            j_mat[(mu, nu)] = j_acc;
            k_mat[(mu, nu)] = k_acc;
        }
    }
    (j_mat, k_mat)
}

/// Trace $\operatorname{Tr}(\mathbf{P} \mathbf{A}) = \sum_{\mu,\nu} P_{\mu\nu} A_{\nu\mu}$.
#[inline]
pub fn trace_prod_re(p: &DMatrix<Complex64>, a: &DMatrix<Complex64>) -> f64 {
    let n = p.nrows();
    let mut sum = 0.0;
    for mu in 0..n {
        for nu in 0..n {
            sum += (p[(mu, nu)] * a[(nu, mu)]).re;
        }
    }
    sum
}

/// Closed-shell Complex Restricted Hartree–Fock ($N_\alpha = N_\beta = N/2$, $M_s = 0$).
pub fn run_rhf(
    ints: &MolecularIntegrals,
    n_electrons: usize,
    opts: &ScfOptions,
) -> Result<RHFResult, String> {
    if n_electrons % 2 != 0 {
        return Err(format!("RHF requires even electron count, got {n_electrons}"));
    }
    let n_occ = n_electrons / 2;
    let x_orth = canonical_orthogonalizer(&ints.overlap, opts.lindep_thresh);
    let n_mo = x_orth.ncols();
    if n_occ > n_mo {
        return Err(format!("n_occ={n_occ} exceeds n_mo={n_mo}"));
    }

    let (mut eps, mut c_mo) = solve_generalized_fock(&ints.h_core, &x_orth);
    let mut p_den = build_density(&c_mo, n_occ, 2.0);
    let mut e_prev = 0.0_f64;
    let mut diis = ComplexDiis::new(8);
    let mut converged = false;
    let mut it_used = 0;

    for iter in 1..=opts.max_iter {
        it_used = iter;
        let (j_mat, k_mat) = build_jk_matrices(ints, &p_den);
        let g_mat = &j_mat - &k_mat * Complex64::new(0.5, 0.0);
        let fock = &ints.h_core + &g_mat;

        let e_1e = trace_prod_re(&p_den, &ints.h_core);
        let e_2e = 0.5 * trace_prod_re(&p_den, &g_mat);
        let e_elec = e_1e + e_2e;

        let err_ao = &fock * &p_den * &ints.overlap - &ints.overlap * &p_den * &fock;
        let err_orth = x_orth.adjoint() * err_ao * &x_orth;
        let (f_eff, err_norm) = if opts.use_diis {
            diis.push_and_extrapolate(&fock, err_orth)
        } else {
            let en = err_orth.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
            (fock.clone(), en)
        };

        let (new_eps, new_c) = solve_generalized_fock(&f_eff, &x_orth);
        let new_p = build_density(&new_c, n_occ, 2.0);
        let dp = (&new_p - &p_den)
            .iter()
            .map(|z| z.norm_sqr())
            .sum::<f64>()
            .sqrt();

        eps = new_eps;
        c_mo = new_c;

        if iter > 1 && (e_elec - e_prev).abs() < opts.energy_tol && dp < opts.density_tol && err_norm < opts.density_tol * 10.0 {
            p_den = new_p;
            converged = true;
            break;
        }

        if iter <= 3 && opts.damping > 0.0 {
            let w = opts.damping;
            p_den = &new_p * Complex64::new(1.0 - w, 0.0) + &p_den * Complex64::new(w, 0.0);
        } else {
            p_den = new_p;
        }
        e_prev = e_elec;
    }

    let (j_mat, k_mat) = build_jk_matrices(ints, &p_den);
    let g_mat = &j_mat - &k_mat * Complex64::new(0.5, 0.0);
    let e_1e = trace_prod_re(&p_den, &ints.h_core);
    let e_2e = 0.5 * trace_prod_re(&p_den, &g_mat);
    let e_elec = e_1e + e_2e;

    Ok(RHFResult {
        energy_total: e_elec + ints.e_nuc,
        energy_elec: e_elec,
        energy_1e: e_1e,
        energy_2e: e_2e,
        converged,
        iterations: it_used,
        n_mo,
        orbital_energies: eps,
        c_mo,
        density: p_den,
    })
}

/// Unrestricted Complex Hartree–Fock in fixed spin sector $(N_\alpha, N_\beta)$
/// ($M_s = \frac{1}{2}(N_\alpha - N_\beta)$, spin-Zeeman shift $+\frac{1}{2} g_s |\mathbf{B}| (N_\alpha - N_\beta)$).
///
/// Runs multiple symmetry-broken complex initial guesses (core $h$, complex phase-perturbed $m_l = \pm 1$
/// seeds) and returns the variational global minimum to avoid getting trapped on $m_l = 0$ saddle points
/// when $2p_{-1}$ or $3d_{-2}$ crosses below $\sigma$ orbitals!
pub fn run_uhf(
    ints: &MolecularIntegrals,
    n_alpha: usize,
    n_beta: usize,
    field: &MagneticField,
    opts: &ScfOptions,
) -> Result<UHFResult, String> {
    run_uhf_seeded(ints, n_alpha, n_beta, field, opts, None)
}

pub fn run_uhf_seeded(
    ints: &MolecularIntegrals,
    n_alpha: usize,
    n_beta: usize,
    field: &MagneticField,
    opts: &ScfOptions,
    warm_density: Option<(&DMatrix<Complex64>, &DMatrix<Complex64>)>,
) -> Result<UHFResult, String> {
    let x_orth = canonical_orthogonalizer(&ints.overlap, opts.lindep_thresh);
    let n_mo = x_orth.ncols();
    if n_alpha > n_mo || n_beta > n_mo {
        return Err(format!(
            "Requested (n_alpha={n_alpha}, n_beta={n_beta}) exceeds n_mo={n_mo}"
        ));
    }

    let mut seeds: Vec<(DMatrix<Complex64>, DMatrix<Complex64>)> = Vec::new();
    if let Some((pa, pb)) = warm_density {
        seeds.push((pa.clone(), pb.clone()));
    }

    // Seed 0: Diagonalize h_core directly
    let (_, c0) = solve_generalized_fock(&ints.h_core, &x_orth);
    seeds.push((
        build_density(&c0, n_alpha, 1.0),
        build_density(&c0, n_beta, 1.0),
    ));

    // Seed 1 & 2: Break cylindrical / reflection / real-orbital symmetry in orthonormal MO space
    // so degenerate p_x/p_y or homo/lumo pairs can relax into complex m = -1, -2 current-carrying MOs!
    let n_ao = ints.n_ao;
    if n_mo >= 2 {
        for &(re_p, im_p) in &[(0.08, -0.11), (-0.09, 0.13)] {
            let mut h_pert = ints.h_core.clone();
            for i in 0..n_ao {
                let phase = ((i * 7 + 3) as f64) * 0.37;
                h_pert[(i, i)] += Complex64::new(0.02 * phase.cos(), 0.0);
                for j in (i + 1)..n_ao {
                    let c = Complex64::new(
                        re_p * ((i + j + 1) as f64).sin(),
                        im_p * ((i * 3 + j + 2) as f64).cos(),
                    );
                    h_pert[(i, j)] += c;
                    h_pert[(j, i)] += c.conj();
                }
            }
            let (_, ca) = solve_generalized_fock(&h_pert, &x_orth);
            let h_pert_b = ints.h_core.clone() - (&h_pert - &ints.h_core);
            let (_, cb) = solve_generalized_fock(&h_pert_b, &x_orth);
            seeds.push((
                build_density(&ca, n_alpha, 1.0),
                build_density(&cb, n_beta, 1.0),
            ));
        }
    }

    let mut best: Option<UHFResult> = None;
    for (pa0, pb0) in seeds {
        let res = run_uhf_single(ints, n_alpha, n_beta, field, opts, &x_orth, pa0, pb0);
        match &best {
            None => best = Some(res),
            Some(cur) => {
                if (res.converged && !cur.converged)
                    || (res.converged == cur.converged && res.energy_total < cur.energy_total - 1e-9)
                {
                    best = Some(res);
                }
            }
        }
    }
    Ok(best.unwrap())
}

#[allow(clippy::too_many_arguments)]
fn run_uhf_single(
    ints: &MolecularIntegrals,
    n_alpha: usize,
    n_beta: usize,
    field: &MagneticField,
    opts: &ScfOptions,
    x_orth: &DMatrix<Complex64>,
    mut p_a: DMatrix<Complex64>,
    mut p_b: DMatrix<Complex64>,
) -> UHFResult {
    // Spin-Zeeman term: (g_s / 2) B . s_i = +/- (g_s / 4) |B| per alpha/beta electron,
    // giving total E_SZ = (g_s / 2) |B| M_s = 0.25 * g_spin * |B| * (N_alpha - N_beta).
    let b_mag = field.magnitude();
    let zeeman_shift_alpha = 0.25 * field.g_spin * b_mag;
    let zeeman_shift_beta = -0.25 * field.g_spin * b_mag;
    let e_spin_zeeman = 0.25 * field.g_spin * b_mag * ((n_alpha as f64) - (n_beta as f64));

    let mut diis = CoupledUhfDiis::new(10);
    let mut eps_a = Vec::new();
    let mut eps_b = Vec::new();
    let mut c_a = DMatrix::zeros(ints.n_ao, x_orth.ncols());
    let mut c_b = DMatrix::zeros(ints.n_ao, x_orth.ncols());
    let mut e_prev = 0.0_f64;
    let mut converged = false;
    let mut it_used = 0;

    for iter in 1..=opts.max_iter {
        it_used = iter;
        let (ja, ka) = build_jk_matrices(ints, &p_a);
        let (jb, kb) = build_jk_matrices(ints, &p_b);
        let j_tot = &ja + &jb;

        let fa_spatial = &ints.h_core + &j_tot - &ka;
        let fb_spatial = &ints.h_core + &j_tot - &kb;
        let fa = &fa_spatial + &ints.overlap * Complex64::new(zeeman_shift_alpha, 0.0);
        let fb = &fb_spatial + &ints.overlap * Complex64::new(zeeman_shift_beta, 0.0);

        let e_elec_spatial = 0.5
            * (trace_prod_re(&p_a, &(&ints.h_core + &fa_spatial))
                + trace_prod_re(&p_b, &(&ints.h_core + &fb_spatial)));
        let e_elec = e_elec_spatial + e_spin_zeeman;

        let err_a_ao = &fa * &p_a * &ints.overlap - &ints.overlap * &p_a * &fa;
        let err_b_ao = &fb * &p_b * &ints.overlap - &ints.overlap * &p_b * &fb;
        let err_a_orth = x_orth.adjoint() * err_a_ao * x_orth;
        let err_b_orth = x_orth.adjoint() * err_b_ao * x_orth;

        let (fa_eff, fb_eff, err_norm) = if opts.use_diis && iter > 3 {
            diis.push_and_extrapolate(&fa, &fb, err_a_orth, err_b_orth)
        } else {
            let en = (err_a_orth.iter().map(|z| z.norm_sqr()).sum::<f64>()
                + err_b_orth.iter().map(|z| z.norm_sqr()).sum::<f64>())
            .sqrt();
            (fa.clone(), fb.clone(), en)
        };

        let (na_eps, na_c) = solve_generalized_fock(&fa_eff, x_orth);
        let (nb_eps, nb_c) = solve_generalized_fock(&fb_eff, x_orth);
        let new_pa = build_density(&na_c, n_alpha, 1.0);
        let new_pb = build_density(&nb_c, n_beta, 1.0);

        let dp = ((&new_pa - &p_a).iter().map(|z| z.norm_sqr()).sum::<f64>()
            + (&new_pb - &p_b).iter().map(|z| z.norm_sqr()).sum::<f64>())
        .sqrt();

        eps_a = na_eps;
        eps_b = nb_eps;
        c_a = na_c;
        c_b = nb_c;

        if iter > 1
            && (e_elec - e_prev).abs() < opts.energy_tol
            && dp < opts.density_tol
            && err_norm < opts.density_tol * 20.0
        {
            p_a = new_pa;
            p_b = new_pb;
            converged = true;
            break;
        }

        // Only damp during pre-DIIS warmup (iter <= 3); post-DIIS density damping breaks DIIS linearity!
        if iter <= 3 && opts.damping > 0.0 {
            let w = opts.damping;
            p_a = &new_pa * Complex64::new(1.0 - w, 0.0) + &p_a * Complex64::new(w, 0.0);
            p_b = &new_pb * Complex64::new(1.0 - w, 0.0) + &p_b * Complex64::new(w, 0.0);
        } else {
            p_a = new_pa;
            p_b = new_pb;
        }
        e_prev = e_elec;
    }

    let (ja, ka) = build_jk_matrices(ints, &p_a);
    let (jb, kb) = build_jk_matrices(ints, &p_b);
    let j_tot = &ja + &jb;
    let fa_spatial = &ints.h_core + &j_tot - &ka;
    let fb_spatial = &ints.h_core + &j_tot - &kb;
    let e_elec_spatial = 0.5
        * (trace_prod_re(&p_a, &(&ints.h_core + &fa_spatial))
            + trace_prod_re(&p_b, &(&ints.h_core + &fb_spatial)));
    let e_elec = e_elec_spatial + e_spin_zeeman;

    // UHF <S^2> diagnostic: S_exact(S_exact + 1) + N_min - \sum_{i in occ_a, j in occ_b} |<phi_i^a | phi_j^b>|^2
    let ms = 0.5 * ((n_alpha as f64) - (n_beta as f64));
    let s_exact = ms.abs();
    let mut overlap_ab_sq = 0.0;
    if n_alpha > 0 && n_beta > 0 {
        let s_ab = c_a.columns(0, n_alpha).adjoint() * &ints.overlap * c_b.columns(0, n_beta);
        overlap_ab_sq = s_ab.iter().map(|z| z.norm_sqr()).sum::<f64>();
    }
    let s2 = s_exact * (s_exact + 1.0) + (n_alpha.min(n_beta) as f64) - overlap_ab_sq;

    UHFResult {
        energy_total: e_elec + ints.e_nuc,
        energy_elec: e_elec,
        energy_spin_zeeman: e_spin_zeeman,
        converged,
        iterations: it_used,
        n_alpha,
        n_beta,
        n_mo: x_orth.ncols(),
        eps_alpha: eps_a,
        eps_beta: eps_b,
        c_alpha: c_a,
        c_beta: c_b,
        p_alpha: p_a,
        p_beta: p_b,
        spin_s2_approx: s2,
    }
}

/// Two-component non-collinear Complex Generalized Hartree–Fock (GHF) for arbitrary $\mathbf{B}$
/// vector orientation and spin-phase transitions (Sun et al., *JCTC* 15:348, 2019).
pub fn run_ghf(
    ints: &MolecularIntegrals,
    n_electrons: usize,
    field: &MagneticField,
    opts: &ScfOptions,
) -> Result<GHFResult, String> {
    let n = ints.n_ao;
    let x1 = canonical_orthogonalizer(&ints.overlap, opts.lindep_thresh);
    let m1 = x1.ncols();
    let n_spinor = 2 * m1;
    if n_electrons > n_spinor {
        return Err(format!("n_electrons={n_electrons} exceeds n_spinor={n_spinor}"));
    }

    // Build 2N x 2N overlap S2 and orthogonalizer X2 = diag(X1, X1)
    let mut s2 = DMatrix::zeros(2 * n, 2 * n);
    s2.view_mut((0, 0), (n, n)).copy_from(&ints.overlap);
    s2.view_mut((n, n), (n, n)).copy_from(&ints.overlap);

    let mut x2 = DMatrix::zeros(2 * n, n_spinor);
    x2.view_mut((0, 0), (n, m1)).copy_from(&x1);
    x2.view_mut((n, m1), (n, m1)).copy_from(&x1);

    // Build 2N x 2N one-electron Hamiltonian H_1e^(2c) = I_2 (x) h_core + (g_s / 4) (B . sigma) (x) S
    let [bx, by, bz] = field.b_vec;
    let g4 = 0.25 * field.g_spin;
    let mut h2 = DMatrix::zeros(2 * n, 2 * n);
    let h_aa = &ints.h_core + &ints.overlap * Complex64::new(g4 * bz, 0.0);
    let h_bb = &ints.h_core + &ints.overlap * Complex64::new(-g4 * bz, 0.0);
    let h_ab = &ints.overlap * Complex64::new(g4 * bx, -g4 * by);
    let h_ba = &ints.overlap * Complex64::new(g4 * bx, g4 * by);
    h2.view_mut((0, 0), (n, n)).copy_from(&h_aa);
    h2.view_mut((n, n), (n, n)).copy_from(&h_bb);
    h2.view_mut((0, n), (n, n)).copy_from(&h_ab);
    h2.view_mut((n, 0), (n, n)).copy_from(&h_ba);

    // Seed with slightly spin-canting perturbation so non-collinear phases can emerge
    let mut h_seed = h2.clone();
    for i in 0..n {
        let c = Complex64::new(0.015 * ((i + 1) as f64).cos(), -0.015 * ((i + 2) as f64).sin());
        h_seed[(i, n + i)] += c;
        h_seed[(n + i, i)] += c.conj();
    }

    let (mut eps, mut c_sp) = solve_generalized_fock(&h_seed, &x2);
    let mut p2 = build_density(&c_sp, n_electrons, 1.0);
    let mut diis = ComplexDiis::new(8);
    let mut e_prev = 0.0_f64;
    let mut converged = false;
    let mut it_used = 0;

    for iter in 1..=opts.max_iter {
        it_used = iter;
        let p_aa = p2.view((0, 0), (n, n)).into_owned();
        let p_bb = p2.view((n, n), (n, n)).into_owned();
        let p_ab = p2.view((0, n), (n, n)).into_owned();
        let p_ba = p2.view((n, 0), (n, n)).into_owned();

        let (j_aa, k_aa) = build_jk_matrices(ints, &p_aa);
        let (j_bb, k_bb) = build_jk_matrices(ints, &p_bb);
        let (_, k_ab) = build_jk_matrices(ints, &p_ab);
        let (_, k_ba) = build_jk_matrices(ints, &p_ba);
        let j_tot = &j_aa + &j_bb;

        let mut g2 = DMatrix::zeros(2 * n, 2 * n);
        g2.view_mut((0, 0), (n, n)).copy_from(&(&j_tot - &k_aa));
        g2.view_mut((n, n), (n, n)).copy_from(&(&j_tot - &k_bb));
        g2.view_mut((0, n), (n, n)).copy_from(&(-&k_ab));
        g2.view_mut((n, 0), (n, n)).copy_from(&(-&k_ba));

        let f2 = &h2 + &g2;
        let e_elec = trace_prod_re(&p2, &h2) + 0.5 * trace_prod_re(&p2, &g2);

        let err_ao = &f2 * &p2 * &s2 - &s2 * &p2 * &f2;
        let err_orth = x2.adjoint() * err_ao * &x2;
        let raw_err_norm = err_orth.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
        let (f_eff, err_norm) = if opts.use_diis {
            diis.push_and_extrapolate(&f2, err_orth)
        } else {
            (f2.clone(), raw_err_norm)
        };

        let (new_eps, new_c) = solve_generalized_fock(&f_eff, &x2);
        let new_p = build_density(&new_c, n_electrons, 1.0);
        let dp = (&new_p - &p2)
            .iter()
            .map(|z| z.norm_sqr())
            .sum::<f64>()
            .sqrt();

        eps = new_eps;
        c_sp = new_c;

        if iter > 1
            && (e_elec - e_prev).abs() < opts.energy_tol
            && dp < opts.density_tol
            && err_norm < opts.density_tol * 20.0
        {
            converged = true;
            break;
        }
        if iter <= 3 && opts.damping > 0.0 {
            let w = opts.damping;
            p2 = &new_p * Complex64::new(1.0 - w, 0.0) + &p2 * Complex64::new(w, 0.0);
        } else {
            p2 = new_p;
        }
        e_prev = e_elec;
    }

    // Evaluate final energy and spin expectations consistently on the returned spinor density p_final
    let p_final = build_density(&c_sp, n_electrons, 1.0);
    let p_aa = p_final.view((0, 0), (n, n)).into_owned();
    let p_bb = p_final.view((n, n), (n, n)).into_owned();
    let p_ab = p_final.view((0, n), (n, n)).into_owned();
    let p_ba = p_final.view((n, 0), (n, n)).into_owned();
    let (j_aa, k_aa) = build_jk_matrices(ints, &p_aa);
    let (j_bb, k_bb) = build_jk_matrices(ints, &p_bb);
    let (_, k_ab) = build_jk_matrices(ints, &p_ab);
    let (_, k_ba) = build_jk_matrices(ints, &p_ba);
    let j_tot = &j_aa + &j_bb;
    let mut g_final = DMatrix::zeros(2 * n, 2 * n);
    g_final.view_mut((0, 0), (n, n)).copy_from(&(&j_tot - &k_aa));
    g_final.view_mut((n, n), (n, n)).copy_from(&(&j_tot - &k_bb));
    g_final.view_mut((0, n), (n, n)).copy_from(&(-&k_ab));
    g_final.view_mut((n, 0), (n, n)).copy_from(&(-&k_ba));
    let e_final_elec = trace_prod_re(&p_final, &h2) + 0.5 * trace_prod_re(&p_final, &g_final);

    let sz = 0.5 * (trace_prod_re(&p_aa, &ints.overlap) - trace_prod_re(&p_bb, &ints.overlap));
    // <Sx> = 0.5 Tr[(P_ab + P_ba) S], <Sy> = 0.5 Im Tr[(P_ba - P_ab) S]
    let mut tr_ab = Complex64::new(0.0, 0.0);
    let mut tr_ba = Complex64::new(0.0, 0.0);
    for mu in 0..n {
        for nu in 0..n {
            tr_ab += p_ab[(mu, nu)] * ints.overlap[(nu, mu)];
            tr_ba += p_ba[(mu, nu)] * ints.overlap[(nu, mu)];
        }
    }
    let sx = 0.5 * (tr_ab + tr_ba).re;
    let sy = 0.5 * (Complex64::new(0.0, 1.0) * (tr_ab - tr_ba)).re;

    Ok(GHFResult {
        energy_total: e_final_elec + ints.e_nuc,
        energy_elec: e_final_elec,
        converged,
        iterations: it_used,
        n_elec: n_electrons,
        n_spinor,
        eps,
        c_spinor: c_sp,
        spin_expectation: [sx, sy, sz],
    })
}
