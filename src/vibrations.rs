//! Electronic Berry curvature $\boldsymbol{\Omega}^{\text{int}}$, screened Lorentz forces,
//! and generalized vibrational normal modes / transition-state barrier frequencies in strong
//! magnetic fields (Culpitt et al., *J. Chem. Phys.* 155:024104, 2021; Tellgren et al.,
//! *J. Chem. Phys.* 158:124124, 2023 / arXiv:2212.10246).
//!
//! Solves the $3N_{\text{nuc}}$-dimensional Quadratic Eigenvalue Problem (QEP):
//! $$\left(\mathbf{H} - i\omega\boldsymbol{\Omega} - \omega^2 \mathbf{M}\right)\hat{\boldsymbol{\eta}} = \mathbf{0}$$
//! around both **local minima** (all real $\pm\omega_k$, capturing Berry-split librations and
//! exact cancellation of spurious center-of-mass cyclotron modes for neutral species) and
//! **first-order reaction saddle points** (where one pair of eigenvalues becomes purely imaginary
//! $\omega^\ddagger = \pm i \nu^\ddagger$, yielding the Kramers/gyroscopically screened barrier-crossing
//! frequency $\nu^\ddagger(\mathbf{B}) \le \nu_0^\ddagger(\mathbf{B})$ and quantum Wigner/Bell tunneling factor!).

use crate::basis::{AngularBasis, BasisSet, MagneticField, Nucleus};
use crate::integrals::{ao_overlap, compute_molecular_integrals};
use crate::scf::{run_rhf, run_uhf, ScfOptions};
use nalgebra::DMatrix;
use num_complex::Complex64;

/// Hartree atomic frequency unit to $\text{cm}^{-1}$ ($E_h / (h c)$ in $\text{cm}^{-1}$, CODATA 2018).
pub const AU_FREQ_TO_CM1: f64 = 219_474.631_363_20;

#[derive(Debug, Clone)]
pub struct MagneticNormalModes {
    /// Positive real vibrational/librational frequencies in $\text{cm}^{-1}$ (sorted ascending, including 3 translational zeros).
    pub real_frequencies_cm1: Vec<f64>,
    /// Imaginary barrier-crossing frequencies $|\operatorname{Im}(\omega)|$ in $\text{cm}^{-1}$ (empty at a local minimum;
    /// length 1 at a first-order transition state!).
    pub imaginary_frequencies_cm1: Vec<f64>,
    /// Unscreened Hessian-only positive frequencies $\sqrt{\lambda_k(\tilde{\mathbf{H}})}$ in $\text{cm}^{-1}$ (for $\boldsymbol{\Omega} = \mathbf{0}$ comparison).
    pub bare_hessian_real_cm1: Vec<f64>,
    /// Unscreened Hessian-only imaginary barrier frequencies in $\text{cm}^{-1}$.
    pub bare_hessian_imag_cm1: Vec<f64>,
    /// Zero-point vibrational energy $\frac{1}{2}\sum_{k \in \text{vib}} \hbar \omega_k$ in Hartree (excluding 3 translational modes).
    pub zpve_hartree: f64,
    /// Gyroscopic Grote–Hynes / Kramers transmission prefactor $\kappa_{\text{gyro}} = \nu^\ddagger(\boldsymbol{\Omega}) / \nu^\ddagger(\mathbf{0}) \le 1$
    /// (`1.0` if no imaginary mode).
    pub gyroscopic_kappa: f64,
    /// Frobenius error of the magnetic-translational sum rule
    /// $\left\| \sum_{I,J} \boldsymbol{\Omega}_{IJ} - Q_{\text{net}} [\mathbf{B}]_\times \right\|_F$.
    pub sum_rule_residual: f64,
    /// Full $3N \times 3N$ total curvature matrix $\boldsymbol{\Omega} = \boldsymbol{\Omega}^{\text{nuc}} + \boldsymbol{\Omega}^{\text{int}}$.
    pub omega_total: DMatrix<f64>,
    /// Full $3N \times 3N$ Cartesian Born–Oppenheimer Hessian $\mathbf{H}$.
    pub hessian: DMatrix<f64>,
}

/// Cross-geometry London AO overlap matrix $S^{(12)}_{\mu\nu} = \langle \phi_\mu(\mathbf{R}_1) | \phi_\nu(\mathbf{R}_2) \rangle$,
/// retaining the distinct nuclear centers AND distinct London wavevectors $\mathbf{k}_A(\mathbf{R}_1)$ vs $\mathbf{k}_B(\mathbf{R}_2)$!
pub fn cross_geometry_ao_overlap(b1: &BasisSet, b2: &BasisSet) -> DMatrix<Complex64> {
    let n1 = b1.len();
    let n2 = b2.len();
    let mut s12 = DMatrix::zeros(n1, n2);
    for i in 0..n1 {
        for j in 0..n2 {
            s12[(i, j)] = ao_overlap(&b1.aos[i], &b2.aos[j]);
        }
    }
    s12
}

/// Complex overlap $\langle \Phi_1 | \Phi_2 \rangle$ between two UHF/RHF single Slater determinants
/// at geometries $\mathbf{R}_1, \mathbf{R}_2$:
/// $\langle \Phi_1 | \Phi_2 \rangle = \det(\mathbf{C}_{1\alpha,\text{occ}}^\dagger \mathbf{S}_{12} \mathbf{C}_{2\alpha,\text{occ}})
///   \cdot \det(\mathbf{C}_{1\beta,\text{occ}}^\dagger \mathbf{S}_{12} \mathbf{C}_{2\beta,\text{occ}})$.
pub fn slater_det_overlap(
    c1a: &DMatrix<Complex64>,
    c1b: &DMatrix<Complex64>,
    c2a: &DMatrix<Complex64>,
    c2b: &DMatrix<Complex64>,
    n_alpha: usize,
    n_beta: usize,
    s12: &DMatrix<Complex64>,
) -> Complex64 {
    let det_a = if n_alpha > 0 {
        let m_a = c1a.columns(0, n_alpha).adjoint() * s12 * c2a.columns(0, n_alpha);
        m_a.determinant()
    } else {
        Complex64::new(1.0, 0.0)
    };
    let det_b = if n_beta > 0 {
        let m_b = c1b.columns(0, n_beta).adjoint() * s12 * c2b.columns(0, n_beta);
        m_b.determinant()
    } else {
        Complex64::new(1.0, 0.0)
    };
    det_a * det_b
}

/// Compute UHF/RHF electronic Berry curvature $\boldsymbol{\Omega}^{\text{int}}$ ($3N \times 3N$)
/// via Culpitt et al. (2021) Eqs. (79)–(84) phase-parallel-transported 4-point finite differences,
/// seeded from the reference density so orbital branches never flip!
pub fn compute_scf_berry_curvature(
    nuclei: &[Nucleus],
    basis_name: &str,
    angular: AngularBasis,
    field: &MagneticField,
    n_alpha: usize,
    n_beta: usize,
    step_bohr: f64,
) -> Result<DMatrix<f64>, String> {
    let n_nuc = nuclei.len();
    let dim = 3 * n_nuc;
    let opts = ScfOptions {
        energy_tol: 1e-12,
        density_tol: 1e-10,
        ..ScfOptions::default()
    };

    let b0 = BasisSet::build(nuclei, basis_name, field, angular)?;
    let ints0 = compute_molecular_integrals(&b0, nuclei, field, 1e-14);
    let closed_shell = n_alpha == n_beta;

    let (c0a, c0b, p0a, p0b) = if closed_shell {
        let rhf = run_rhf(&ints0, n_alpha + n_beta, &opts)?;
        let half_p = &rhf.density * Complex64::new(0.5, 0.0);
        (rhf.c_mo.clone(), rhf.c_mo, half_p.clone(), half_p)
    } else {
        let uhf = run_uhf(&ints0, n_alpha, n_beta, field, &opts)?;
        (uhf.c_alpha, uhf.c_beta, uhf.p_alpha, uhf.p_beta)
    };

    // Compute phase-aligned displaced states |tilde_Phi(+/- delta_{I,alpha})> for all 3N coordinates
    struct DisplacedState {
        basis: BasisSet,
        ca: DMatrix<Complex64>,
        cb: DMatrix<Complex64>,
        phase_fix: Complex64, // exp(-i lambda) applied to ket
    }

    let mut plus_states = Vec::with_capacity(dim);
    let mut minus_states = Vec::with_capacity(dim);

    for coord in 0..dim {
        let atom = coord / 3;
        let axis = coord % 3;
        for &sign in &[1.0_f64, -1.0_f64] {
            let mut disp_nuc = nuclei.to_vec();
            disp_nuc[atom].position[axis] += sign * step_bohr;
            let bd = BasisSet::build(&disp_nuc, basis_name, field, angular)?;
            let intsd = compute_molecular_integrals(&bd, &disp_nuc, field, 1e-14);
            let (ca, cb) = if closed_shell {
                let rhf = run_rhf(&intsd, n_alpha + n_beta, &opts)?;
                (rhf.c_mo.clone(), rhf.c_mo)
            } else {
                let uhf =
                    crate::scf::run_uhf_seeded(&intsd, n_alpha, n_beta, field, &opts, Some((&p0a, &p0b)))?;
                (uhf.c_alpha, uhf.c_beta)
            };
            let s0d = cross_geometry_ao_overlap(&b0, &bd);
            let ov = slater_det_overlap(&c0a, &c0b, &ca, &cb, n_alpha, n_beta, &s0d);
            let norm = ov.norm().max(1e-30);
            // exp(-i lambda) = ov^* / |ov| so <Phi_0 | exp(-i lambda) Phi_d> = |ov| > 0 real!
            let phase_fix = ov.conj() / norm;
            let st = DisplacedState {
                basis: bd,
                ca,
                cb,
                phase_fix,
            };
            if sign > 0.0 {
                plus_states.push(st);
            } else {
                minus_states.push(st);
            }
        }
    }

    let mut omega_int = DMatrix::<f64>::zeros(dim, dim);
    let denom = 4.0 * step_bohr * step_bohr;

    for p in 0..dim {
        for q in (p + 1)..dim {
            let calc_pair = |s1: &DisplacedState, s2: &DisplacedState| -> Complex64 {
                let s12 = cross_geometry_ao_overlap(&s1.basis, &s2.basis);
                let raw = slater_det_overlap(&s1.ca, &s1.cb, &s2.ca, &s2.cb, n_alpha, n_beta, &s12);
                s1.phase_fix.conj() * s2.phase_fix * raw
            };
            let spp = calc_pair(&plus_states[p], &plus_states[q]);
            let spm = calc_pair(&plus_states[p], &minus_states[q]);
            let smp = calc_pair(&minus_states[p], &plus_states[q]);
            let smm = calc_pair(&minus_states[p], &minus_states[q]);

            let grad_ov = (spp - spm - smp + smm) / denom;
            let val = -2.0 * grad_ov.im;
            omega_int[(p, q)] = val;
            omega_int[(q, p)] = -val;
        }
    }

    Ok(omega_int)
}

/// Build bare nuclear Lorentz tensor $\Omega^{\text{nuc}}_{I\alpha, J\beta} = Z_I \delta_{IJ} \sum_\gamma \epsilon_{\alpha\beta\gamma} B_\gamma$.
pub fn bare_nuclear_lorentz_tensor(nuclei: &[Nucleus], field: &MagneticField) -> DMatrix<f64> {
    let n = nuclei.len();
    let mut mat = DMatrix::<f64>::zeros(3 * n, 3 * n);
    let [bx, by, bz] = field.b_vec;
    for (i, nuc) in nuclei.iter().enumerate() {
        let z = nuc.charge;
        let b0 = 3 * i;
        // epsilon_{xyz} = +1: (0,1)->+bz, (0,2)->-by, (1,2)->+bx
        mat[(b0, b0 + 1)] = z * bz;
        mat[(b0 + 1, b0)] = -z * bz;
        mat[(b0, b0 + 2)] = -z * by;
        mat[(b0 + 2, b0)] = z * by;
        mat[(b0 + 1, b0 + 2)] = z * bx;
        mat[(b0 + 2, b0 + 1)] = -z * bx;
    }
    mat
}

/// Solve the generalized magnetic normal-mode Quadratic Eigenvalue Problem
/// $(\mathbf{H} - i\omega\boldsymbol{\Omega} - \omega^2\mathbf{M})\hat{\boldsymbol{\eta}} = \mathbf{0}$
/// at a minimum or transition state!
pub fn solve_magnetic_qep(
    nuclei: &[Nucleus],
    hessian: &DMatrix<f64>,
    omega_int: &DMatrix<f64>,
    field: &MagneticField,
    n_electrons: usize,
) -> MagneticNormalModes {
    let n_nuc = nuclei.len();
    let dim = 3 * n_nuc;
    let omega_nuc = bare_nuclear_lorentz_tensor(nuclei, field);
    let omega_total = &omega_nuc + omega_int;

    // Check magnetic-translational sum rule: \sum_{I,J} Omega_{IJ} == Q_net * [B]_x
    let mut sum_blk = [[0.0_f64; 3]; 3];
    for i in 0..n_nuc {
        for j in 0..n_nuc {
            for a in 0..3 {
                for b in 0..3 {
                    sum_blk[a][b] += omega_total[(3 * i + a, 3 * j + b)];
                }
            }
        }
    }
    let q_net: f64 = nuclei.iter().map(|n| n.charge).sum::<f64>() - (n_electrons as f64);
    let [bx, by, bz] = field.b_vec;
    let target_blk = [
        [0.0, q_net * bz, -q_net * by],
        [-q_net * bz, 0.0, q_net * bx],
        [q_net * by, -q_net * bx, 0.0],
    ];
    let mut sr_sq = 0.0;
    for a in 0..3 {
        for b in 0..3 {
            let d = sum_blk[a][b] - target_blk[a][b];
            sr_sq += d * d;
        }
    }
    let sum_rule_residual = sr_sq.sqrt();

    // Enforce exact magnetic-translation acoustic sum rule on Cartesian Hessian:
    // Because E({R_I + a}; B) == E({R_I}; B) holds identically in London basis sets,
    // rigid translations (t_x, t_y, t_z) are exact nullvectors of the analytical Hessian H!
    // Projecting out residual finite-difference translational noise prevents sub-cm^-1
    // translational zeros from flipping slightly imaginary.
    let mut h_sym = DMatrix::<f64>::zeros(dim, dim);
    for p in 0..dim {
        for q in 0..dim {
            h_sym[(p, q)] = 0.5 * (hessian[(p, q)] + hessian[(q, p)]);
        }
    }
    let inv_n = 1.0 / (n_nuc as f64);
    let mut p_trans_perp = DMatrix::<f64>::identity(dim, dim);
    for i in 0..n_nuc {
        for j in 0..n_nuc {
            for a in 0..3 {
                p_trans_perp[(3 * i + a, 3 * j + a)] -= inv_n;
            }
        }
    }
    let h_clean = &p_trans_perp * &h_sym * &p_trans_perp;

    // Mass-weight H_clean and Omega:
    let mut inv_sqrt_m = vec![0.0_f64; dim];
    for (i, nuc) in nuclei.iter().enumerate() {
        let w = 1.0 / nuc.mass_au.sqrt();
        inv_sqrt_m[3 * i] = w;
        inv_sqrt_m[3 * i + 1] = w;
        inv_sqrt_m[3 * i + 2] = w;
    }

    let mut h_tilde = DMatrix::<f64>::zeros(dim, dim);
    let mut om_tilde = DMatrix::<f64>::zeros(dim, dim);
    for p in 0..dim {
        for q in 0..dim {
            let s = inv_sqrt_m[p] * inv_sqrt_m[q];
            h_tilde[(p, q)] = h_clean[(p, q)] * s;
            om_tilde[(p, q)] = 0.5 * (omega_total[(p, q)] - omega_total[(q, p)]) * s;
        }
    }

    // 1. Bare Hessian reference frequencies (Omega = 0):
    let eig_bare = h_tilde.clone().symmetric_eigen();
    let mut bare_real = Vec::new();
    let mut bare_imag = Vec::new();
    for &lam in eig_bare.eigenvalues.iter() {
        if lam >= -1e-11 {
            bare_real.push(lam.max(0.0).sqrt() * AU_FREQ_TO_CM1);
        } else {
            bare_imag.push((-lam).sqrt() * AU_FREQ_TO_CM1);
        }
    }
    bare_real.sort_by(|a, b| a.partial_cmp(b).unwrap());
    bare_imag.sort_by(|a, b| b.partial_cmp(a).unwrap());

    // 2. Full 6N x 6N real state-space linearization (Tellgren 2022):
    //   A * [zeta; xi] = lambda * [zeta; xi], where lambda = i * omega!
    //   A = [   0     I     ]
    //       [ -H_t   Om_t   ]
    //   - Oscillatory real mode +/- omega > 0  <=>  lambda = +/- i * omega (purely imaginary conjugate pair!)
    //   - Unstable barrier mode omega = +/- i nu (nu > 0) <=> lambda = +/- nu (real opposite-sign pair!)
    let mut a_state = DMatrix::<f64>::zeros(2 * dim, 2 * dim);
    for p in 0..dim {
        a_state[(p, dim + p)] = 1.0;
        for q in 0..dim {
            a_state[(dim + p, q)] = -h_tilde[(p, q)];
            a_state[(dim + p, dim + q)] = om_tilde[(p, q)];
        }
    }

    let schur = a_state.schur();
    let eigs = schur.complex_eigenvalues();

    // Collect positive-branch eigenvalues:
    // - Purely/mostly imaginary (|Re(lambda)| < 1e-6 + 1e-3 |Im(lambda)|): real frequency omega = Im(lambda) >= 0
    // - Real unstable pair (Re(lambda) > 1e-6 and |Im(lambda)| < 0.1 * Re(lambda)): barrier nu = Re(lambda) > 0
    let mut pos_imag_lambdas: Vec<f64> = Vec::new();
    let mut pos_real_lambdas: Vec<f64> = Vec::new();
    let mut zero_count = 0usize;

    let zero_cut_au = 1.0 / AU_FREQ_TO_CM1; // < 1.0 cm^-1 numerical translational zero floor
    for z in eigs.iter() {
        if z.norm() < zero_cut_au {
            zero_count += 1;
        } else if z.im.abs() >= z.re.abs() {
            if z.im > 0.0 {
                pos_imag_lambdas.push(z.im);
            }
        } else if z.re > 0.0 {
            pos_real_lambdas.push(z.re);
        }
    }

    let paired_zeros = zero_count / 2;
    let mut real_frequencies_cm1: Vec<f64> = vec![0.0; paired_zeros];
    for &om in &pos_imag_lambdas {
        real_frequencies_cm1.push(om * AU_FREQ_TO_CM1);
    }
    real_frequencies_cm1.sort_by(|a, b| a.partial_cmp(b).unwrap());

    let mut imaginary_frequencies_cm1: Vec<f64> =
        pos_real_lambdas.iter().map(|&nu| nu * AU_FREQ_TO_CM1).collect();
    imaginary_frequencies_cm1.sort_by(|a, b| b.partial_cmp(a).unwrap());

    // ZPVE sums 0.5 * omega_k over the (3N - 3 - n_imag) positive non-translational modes!
    let n_trans = 3usize.min(real_frequencies_cm1.len());
    let zpve_cm1: f64 = real_frequencies_cm1
        .iter()
        .skip(n_trans)
        .map(|&w| 0.5 * w)
        .sum();
    let zpve_hartree = zpve_cm1 / AU_FREQ_TO_CM1;

    let gyroscopic_kappa = if !imaginary_frequencies_cm1.is_empty() && !bare_imag.is_empty() {
        imaginary_frequencies_cm1[0] / bare_imag[0]
    } else {
        1.0
    };

    MagneticNormalModes {
        real_frequencies_cm1,
        imaginary_frequencies_cm1,
        bare_hessian_real_cm1: bare_real,
        bare_hessian_imag_cm1: bare_imag,
        zpve_hartree,
        gyroscopic_kappa,
        sum_rule_residual,
        omega_total,
        hessian: hessian.clone(),
    }
}

/// Compute central-difference Cartesian Born–Oppenheimer Hessian $\mathbf{H}$ ($3N \times 3N$)
/// from an arbitrary energy evaluator `eval_energy(&[Nucleus]) -> Result<f64, String>`.
///
/// Exploits exact magnetic-translational invariance $E(\{\mathbf{R}_I + \mathbf{a}\}; \mathbf{B}) = E(\{\mathbf{R}_I\}; \mathbf{B})$
/// of London-orbital energies to displace only the first $N - 1$ nuclei (`3*(N-1)` coordinates)
/// and reconstruct the $N$-th nucleus blocks via $H_{N\alpha, J\beta} = -\sum_{I=1}^{N-1} H_{I\alpha, J\beta}$
/// (cutting diatomic Hessian evaluations from 73 to 19 and triatomic from 169 to 73 with exact sum rules!).
pub fn numerical_hessian<F>(
    nuclei: &[Nucleus],
    step_bohr: f64,
    mut eval_energy: F,
) -> Result<DMatrix<f64>, String>
where
    F: FnMut(&[Nucleus]) -> Result<f64, String>,
{
    let n_nuc = nuclei.len();
    let dim = 3 * n_nuc;
    if n_nuc <= 1 {
        return Ok(DMatrix::<f64>::zeros(dim, dim));
    }
    let active_dim = 3 * (n_nuc - 1);
    let e0 = eval_energy(nuclei)?;
    let mut hess = DMatrix::<f64>::zeros(dim, dim);
    let h2 = step_bohr * step_bohr;

    for p in 0..active_dim {
        let mut gp = nuclei.to_vec();
        gp[p / 3].position[p % 3] += step_bohr;
        let ep = eval_energy(&gp)?;

        let mut gm = nuclei.to_vec();
        gm[p / 3].position[p % 3] -= step_bohr;
        let em = eval_energy(&gm)?;

        hess[(p, p)] = (ep - 2.0 * e0 + em) / h2;
    }

    for p in 0..active_dim {
        for q in (p + 1)..active_dim {
            let mut gpp = nuclei.to_vec();
            gpp[p / 3].position[p % 3] += step_bohr;
            gpp[q / 3].position[q % 3] += step_bohr;

            let mut gpm = nuclei.to_vec();
            gpm[p / 3].position[p % 3] += step_bohr;
            gpm[q / 3].position[q % 3] -= step_bohr;

            let mut gmp = nuclei.to_vec();
            gmp[p / 3].position[p % 3] -= step_bohr;
            gmp[q / 3].position[q % 3] += step_bohr;

            let mut gmm = nuclei.to_vec();
            gmm[p / 3].position[p % 3] -= step_bohr;
            gmm[q / 3].position[q % 3] -= step_bohr;

            let val = (eval_energy(&gpp)? - eval_energy(&gpm)? - eval_energy(&gmp)?
                + eval_energy(&gmm)?)
                / (4.0 * h2);
            hess[(p, q)] = val;
            hess[(q, p)] = val;
        }
    }

    // Reconstruct last nucleus I = n_nuc - 1 via exact translational invariance:
    let last = n_nuc - 1;
    for a in 0..3 {
        for j in 0..(n_nuc - 1) {
            for b in 0..3 {
                let mut s = 0.0;
                for i in 0..(n_nuc - 1) {
                    s -= hess[(3 * i + a, 3 * j + b)];
                }
                hess[(3 * last + a, 3 * j + b)] = s;
                hess[(3 * j + b, 3 * last + a)] = s;
            }
        }
    }
    for a in 0..3 {
        for b in 0..3 {
            let mut s = 0.0;
            for j in 0..(n_nuc - 1) {
                s -= hess[(3 * last + a, 3 * j + b)];
            }
            hess[(3 * last + a, 3 * last + b)] = s;
        }
    }

    Ok(hess)
}
