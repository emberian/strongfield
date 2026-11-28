//! Stationary-point geometry optimization, reaction transition-state location,
//! and Berry-screened Magnetic Transition State Theory (`strongfield::reactions`).
//!
//! ### Rate Theory in a Uniform Magnetic Field with Electronic Berry Curvature
//! Around a first-order Born–Oppenheimer saddle point $\mathbf{R}^\ddagger$ ($\nabla V(\mathbf{R}^\ddagger) = \mathbf{0}$,
//! mass-weighted Hessian $\tilde{\mathbf{H}}^\ddagger = \mathbf{M}^{-1/2}\mathbf{H}^\ddagger\mathbf{M}^{-1/2}$ having Morse index 1
//! with bare imaginary frequency $\omega_b > 0$), nuclear motion obeys the Lorentz–Berry dynamics
//! $$\mathbf{M}\ddot{\mathbf{R}} = -\nabla V(\mathbf{R}) + \boldsymbol{\Omega}(\mathbf{R})\dot{\mathbf{R}}.$$
//! Linearizing in canonical coordinates $\mathbf{p} = \mathbf{M}\dot{\mathbf{x}} - \frac{1}{2}\boldsymbol{\Omega}\mathbf{x}$ yields two
//! distinct classical fluxes and a unique quantum harmonic-tunneling rate:
//! 1. **Configuration-space dividing plane ($k_{\text{plane}}$)**: Shifting $\boldsymbol{\pi} = \mathbf{p} + \frac{1}{2}\boldsymbol{\Omega}\mathbf{x}$
//!    has unit Jacobian (Bohr–van Leeuwen invariance), so the instantaneous one-way flux through the
//!    Hessian-eigenvector plane is independent of $\boldsymbol{\Omega}$.
//! 2. **Symplectic no-recrossing phase-space dividing surface ($k_{\text{nr}}$)**: In canonical normal modes
//!    of the Quadratic Eigenvalue Problem $(s^2\mathbf{M} - s\boldsymbol{\Omega} + \mathbf{H}^\ddagger)\mathbf{u} = \mathbf{0}$,
//!    there is a unique positive real unstable growth rate $\lambda^\ddagger(\boldsymbol{\Omega}) \le \omega_b$ and
//!    $n - 1$ real oscillatory saddle frequencies $\omega_j^\ddagger(\boldsymbol{\Omega})$. For linear
//!    dynamics that preserve the Boltzmann distribution, the Kramers-Langer argument gives the rate
//!    as the unstable growth rate times an equilibrium factor, so the transmission coefficient
//!    through the configuration-space plane is
//!    $$\kappa_{\text{mag}}(\mathbf{B}) = \frac{k^{\text{cl}}}{k_{\text{plane}}} = \frac{\lambda^\ddagger(\boldsymbol{\Omega})}{\omega_b}.$$
//!    This file does not derive that; `flux_transmission_mc` measures it with reactive-flux
//!    trajectories and `test_traj_kappa_matches_qep_quadratic` checks the two agree on a quadratic
//!    saddle. The inequality $\lambda^\ddagger \le \omega_b$ is observed in every case run, not proved here.
//! 3. **Quantum harmonic + parabolic barrier tunneling ($k_{\text{quantum}}$)**: Uses quantum vibrational/librational
//!    partition functions $q(\omega) = [2\sinh(\beta\hbar\omega/2)]^{-1}$ from the QEP eigenvalues together with the
//!    Bell / Hill–Wheeler factor $(\beta\hbar\lambda^\ddagger/2)/\sin(\beta\hbar\lambda^\ddagger/2)$ (or Wigner
//!    $1 + (\beta\hbar\lambda^\ddagger)^2 / 24$ near/below crossover $T_c = \hbar\lambda^\ddagger / (2\pi k_B)$).

use crate::basis::Nucleus;
use crate::vibrations::{MagneticNormalModes, AU_FREQ_TO_CM1};
use nalgebra::{DMatrix, DVector};
use serde::{Deserialize, Serialize};

/// Boltzmann constant in Hartree per Kelvin ($k_B / E_h$, CODATA 2018).
pub const KB_HARTREE_PER_K: f64 = 3.166_811_563e-6;
/// Atomic unit of time $\hbar / E_h$ in seconds.
pub const AU_TIME_SECONDS: f64 = 2.418_884_326_585_7e-17;
/// Bohr$^3$ to $\text{cm}^3$ conversion ($a_0^3$ in $\text{cm}^3$).
pub const BOHR3_TO_CM3: f64 = 1.481_847_114_7e-25;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OptResult {
    pub parameters: Vec<f64>,
    pub nuclei: Vec<Nucleus>,
    pub energy_ha: f64,
    pub grad_max_abs: f64,
    pub iterations: usize,
    pub converged: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SaddleResult {
    pub parameters: Vec<f64>,
    pub nuclei: Vec<Nucleus>,
    pub energy_ha: f64,
    pub grad_max_abs: f64,
    pub reduced_hessian_eigenvalues: Vec<f64>,
    pub morse_index_reduced: usize,
    pub iterations: usize,
    pub converged: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BimolecularMagneticTst {
    pub temperature_k: f64,
    /// Static Born–Oppenheimer barrier $\Delta V^\ddagger = E^\ddagger - (E_A + E_B)$ in Hartree.
    pub delta_v_ha: f64,
    /// Zero-point-corrected barrier $\Delta E_0^\ddagger = \Delta V^\ddagger + \text{ZPVE}^\ddagger - (\text{ZPVE}_A + \text{ZPVE}_B)$ in Hartree.
    pub delta_e0_ha: f64,
    /// Gyroscopic Berry–Lorentz transmission factor $\kappa_{\text{mag}} = \lambda^\ddagger(\boldsymbol{\Omega}) / \omega_b(\mathbf{0}) \le 1$.
    pub kappa_mag: f64,
    /// Wigner tunneling factor $1 + (\beta\hbar\lambda^\ddagger)^2 / 24$.
    pub kappa_wigner: f64,
    /// Bell / Hill–Wheeler parabolic tunneling factor $x / \sin x$ ($x = \beta\hbar\lambda^\ddagger / 2$, None if $T \le T_c$).
    pub kappa_bell: Option<f64>,
    /// Parabolic crossover temperature $T_c = \hbar\lambda^\ddagger / (2\pi k_B)$ in Kelvin.
    pub crossover_temp_k: f64,
    /// Bimolecular quantum TST rate constant (with Wigner tunneling & QEP normal modes) in $\text{cm}^3\,\text{molecule}^{-1}\,\text{s}^{-1}$.
    pub rate_wigner_cm3_s: f64,
    /// Classical configuration-plane TST rate (ignoring gyroscopic recrossing & ZPVE) in $\text{cm}^3\,\text{molecule}^{-1}\,\text{s}^{-1}$.
    pub rate_classical_plane_cm3_s: f64,
    /// Classical symplectic no-recrossing rate ($\kappa_{\text{mag}} \times k_{\text{plane}}$) in $\text{cm}^3\,\text{molecule}^{-1}\,\text{s}^{-1}$.
    pub rate_classical_norecross_cm3_s: f64,
}

/// Central-difference gradient in reduced internal/symmetry parameter space `x -> nuclei(x)`.
pub fn reduced_gradient<G, E>(
    x: &[f64],
    step: f64,
    build_geom: &G,
    eval_energy: &mut E,
) -> Result<Vec<f64>, String>
where
    G: Fn(&[f64]) -> Vec<Nucleus>,
    E: FnMut(&[Nucleus]) -> Result<f64, String>,
{
    let d = x.len();
    let mut grad = vec![0.0_f64; d];
    for i in 0..d {
        let mut xp = x.to_vec();
        xp[i] += step;
        let ep = eval_energy(&build_geom(&xp))?;

        let mut xm = x.to_vec();
        xm[i] -= step;
        let em = eval_energy(&build_geom(&xm))?;

        grad[i] = (ep - em) / (2.0 * step);
    }
    Ok(grad)
}

/// Central-difference Hessian in reduced parameter space `x -> nuclei(x)`.
pub fn reduced_hessian<G, E>(
    x: &[f64],
    step: f64,
    build_geom: &G,
    eval_energy: &mut E,
) -> Result<(f64, Vec<f64>, DMatrix<f64>), String>
where
    G: Fn(&[f64]) -> Vec<Nucleus>,
    E: FnMut(&[Nucleus]) -> Result<f64, String>,
{
    let d = x.len();
    let e0 = eval_energy(&build_geom(x))?;
    let mut grad = vec![0.0_f64; d];
    let mut hess = DMatrix::<f64>::zeros(d, d);
    let h2 = step * step;

    for i in 0..d {
        let mut xp = x.to_vec();
        xp[i] += step;
        let ep = eval_energy(&build_geom(&xp))?;

        let mut xm = x.to_vec();
        xm[i] -= step;
        let em = eval_energy(&build_geom(&xm))?;

        grad[i] = (ep - em) / (2.0 * step);
        hess[(i, i)] = (ep - 2.0 * e0 + em) / h2;
    }

    for i in 0..d {
        for j in (i + 1)..d {
            let mut xpp = x.to_vec();
            xpp[i] += step;
            xpp[j] += step;
            let mut xpm = x.to_vec();
            xpm[i] += step;
            xpm[j] -= step;
            let mut xmp = x.to_vec();
            xmp[i] -= step;
            xmp[j] += step;
            let mut xmm = x.to_vec();
            xmm[i] -= step;
            xmm[j] -= step;

            let v = (eval_energy(&build_geom(&xpp))?
                - eval_energy(&build_geom(&xpm))?
                - eval_energy(&build_geom(&xmp))?
                + eval_energy(&build_geom(&xmm))?)
                / (4.0 * h2);
            hess[(i, j)] = v;
            hess[(j, i)] = v;
        }
    }

    Ok((e0, grad, hess))
}

/// Minimize Born–Oppenheimer energy $E(\mathbf{x})$ via BFGS with Armijo backtracking line search.
pub fn optimize_minimum_bfgs<G, E>(
    x_init: &[f64],
    bounds: Option<&[(f64, f64)]>,
    fd_step: f64,
    grad_tol: f64,
    max_iter: usize,
    build_geom: G,
    mut eval_energy: E,
) -> Result<OptResult, String>
where
    G: Fn(&[f64]) -> Vec<Nucleus>,
    E: FnMut(&[Nucleus]) -> Result<f64, String>,
{
    let d = x_init.len();
    let mut x = x_init.to_vec();
    let clamp_vec = |v: &mut [f64]| {
        if let Some(bds) = bounds {
            for (vi, &(lo, hi)) in v.iter_mut().zip(bds.iter()) {
                *vi = vi.clamp(lo, hi);
            }
        }
    };
    clamp_vec(&mut x);

    let mut e = eval_energy(&build_geom(&x))?;
    let mut g = DVector::from_vec(reduced_gradient(&x, fd_step, &build_geom, &mut eval_energy)?);
    let mut inv_h = DMatrix::<f64>::identity(d, d);
    let mut converged = false;
    let mut it_used = 0;

    for iter in 1..=max_iter {
        it_used = iter;
        let g_max = g.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        if g_max < grad_tol {
            converged = true;
            break;
        }

        let mut p = -&inv_h * &g;
        if p.dot(&g) >= 0.0 {
            inv_h = DMatrix::<f64>::identity(d, d);
            p = -&g;
        }
        let p_norm = p.norm();
        if p_norm > 0.25 {
            p *= 0.25 / p_norm;
        }

        // Backtracking line search
        let mut alpha = 1.0_f64;
        let c1_dg = 1e-4 * p.dot(&g);
        let mut accepted = false;
        let mut x_next = x.clone();
        let mut e_next = e;

        for _ in 0..12 {
            for i in 0..d {
                x_next[i] = x[i] + alpha * p[i];
            }
            clamp_vec(&mut x_next);
            let e_try = eval_energy(&build_geom(&x_next))?;
            if e_try <= e + alpha * c1_dg || alpha < 1e-4 {
                e_next = e_try;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }

        let g_next =
            DVector::from_vec(reduced_gradient(&x_next, fd_step, &build_geom, &mut eval_energy)?);
        let s = DVector::from_iterator(d, (0..d).map(|i| x_next[i] - x[i]));
        let y = &g_next - &g;
        let sy = s.dot(&y);
        if sy > 1e-12 * s.norm() * y.norm() {
            let rho = 1.0 / sy;
            let id = DMatrix::<f64>::identity(d, d);
            let left = &id - rho * (&s * y.transpose());
            let right = &id - rho * (&y * s.transpose());
            inv_h = left * &inv_h * right + rho * (&s * s.transpose());
        }

        x = x_next;
        e = e_next;
        g = g_next;
    }

    let g_max = g.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    if g_max < grad_tol {
        converged = true;
    }
    let nuclei = build_geom(&x);
    Ok(OptResult {
        parameters: x,
        nuclei,
        energy_ha: e,
        grad_max_abs: g_max,
        iterations: it_used,
        converged,
    })
}

/// Locate a first-order reaction saddle point (Morse index 1 in parameter space `x`) using
/// Baker's Rational-Function / Partitioned Eigenvector-Following (`P-RFO`) Newton solver with
/// exact Hessian refreshes and Bofill symmetric-rank-one/PSB Hessian updates!
pub fn locate_saddle_eigenvector_following<G, E>(
    x_init: &[f64],
    fd_step: f64,
    grad_tol: f64,
    max_iter: usize,
    trust_radius: f64,
    build_geom: G,
    mut eval_energy: E,
) -> Result<SaddleResult, String>
where
    G: Fn(&[f64]) -> Vec<Nucleus>,
    E: FnMut(&[Nucleus]) -> Result<f64, String>,
{
    let d = x_init.len();
    if d == 0 {
        return Err("Saddle search requires at least 1 coordinate".to_string());
    }
    let mut x = x_init.to_vec();
    let (mut e, g_vec, mut hess) = reduced_hessian(&x, fd_step, &build_geom, &mut eval_energy)?;
    let mut g = DVector::from_vec(g_vec);
    let mut converged = false;
    let mut it_used = 0;

    for iter in 1..=max_iter {
        it_used = iter;
        let g_max = g.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        if g_max < grad_tol {
            converged = true;
            break;
        }

        let eig = hess.clone().symmetric_eigen();
        let mut ord: Vec<usize> = (0..d).collect();
        ord.sort_by(|&a, &b| eig.eigenvalues[a].partial_cmp(&eig.eigenvalues[b]).unwrap());

        // Mode 0 (lowest eigenvalue, targeted uphill): P-RFO shift lambda_max > max(0, b_0)
        // Modes 1..d (targeted downhill): P-RFO shift lambda_min < min(0, b_1)
        let mut step_vec = DVector::<f64>::zeros(d);

        let c0 = ord[0];
        let b0 = eig.eigenvalues[c0];
        let v0 = eig.eigenvectors.column(c0);
        let f0 = v0.dot(&g);
        // Solve 2x2 RFO for uphill mode: [[b0, f0], [f0, 0]] -> larger root lambda_p = 0.5*(b0 + sqrt(b0^2 + 4 f0^2)) > 0
        let lam_p = 0.5 * (b0 + (b0 * b0 + 4.0 * f0 * f0).sqrt()).max(1e-6);
        // Step along v0: -f0 / (b0 - lam_p) -> since b0 - lam_p < 0, step is +f0 / |b0 - lam_p| (UPHILL!)
        let dq0 = -f0 / (b0 - lam_p);
        step_vec += v0 * dq0;

        if d > 1 {
            // Downhill RFO shift across modes 1..d:
            let mut f_perp = Vec::with_capacity(d - 1);
            let mut b_perp = Vec::with_capacity(d - 1);
            for &ck in &ord[1..] {
                b_perp.push(eig.eigenvalues[ck]);
                f_perp.push(eig.eigenvectors.column(ck).dot(&g));
            }
            // Build (d)x(d) augmented RFO matrix for minimization subspace:
            let m_sub = d - 1;
            let mut rfo_min = DMatrix::<f64>::zeros(m_sub + 1, m_sub + 1);
            for k in 0..m_sub {
                rfo_min[(k, k)] = b_perp[k];
                rfo_min[(k, m_sub)] = f_perp[k];
                rfo_min[(m_sub, k)] = f_perp[k];
            }
            let rfo_eig = rfo_min.symmetric_eigen();
            let lam_n = rfo_eig
                .eigenvalues
                .iter()
                .copied()
                .fold(f64::INFINITY, f64::min)
                .min(0.0);
            for (k, &ck) in ord[1..].iter().enumerate() {
                let denom = (b_perp[k] - lam_n).max(1e-5);
                let dqk = -f_perp[k] / denom;
                step_vec += eig.eigenvectors.column(ck) * dqk;
            }
        }

        let sn = step_vec.norm();
        if sn > trust_radius {
            step_vec *= trust_radius / sn;
        }

        let mut x_next = x.clone();
        for i in 0..d {
            x_next[i] += step_vec[i];
        }

        // Refresh exact Hessian every 3 iterations (since d <= 6 for triatomic/tetra-atomic saddles,
        // or use Bofill update in between for quadratic convergence!)
        if iter % 3 == 0 || d <= 3 {
            let (e_new, g_new, h_new) =
                reduced_hessian(&x_next, fd_step, &build_geom, &mut eval_energy)?;
            e = e_new;
            g = DVector::from_vec(g_new);
            hess = h_new;
        } else {
            e = eval_energy(&build_geom(&x_next))?;
            let g_new = DVector::from_vec(reduced_gradient(
                &x_next,
                fd_step,
                &build_geom,
                &mut eval_energy,
            )?);
            let dx = &step_vec;
            let dg = &g_new - &g;
            let xi = &dg - &hess * dx;
            let dx2 = dx.norm_squared();
            let xi2 = xi.norm_squared();
            if dx2 > 1e-18 && xi2 > 1e-24 {
                let dx_xi = dx.dot(&xi);
                let phi = (dx_xi * dx_xi) / (dx2 * xi2); // Bofill weight in [0, 1]
                let h_sr1 = if dx_xi.abs() > 1e-12 * dx.norm() * xi.norm() {
                    (&xi * xi.transpose()) / dx_xi
                } else {
                    DMatrix::zeros(d, d)
                };
                let h_psb = (&xi * dx.transpose() + dx * xi.transpose()) / dx2
                    - (dx_xi / (dx2 * dx2)) * (dx * dx.transpose());
                hess += phi * h_sr1 + (1.0 - phi) * h_psb;
            }
            g = g_new;
        }
        x = x_next;
    }

    // Final exact Hessian check at converged stationary point
    let (e_fin, g_fin, h_fin) = reduced_hessian(&x, fd_step, &build_geom, &mut eval_energy)?;
    let g_max = g_fin.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    if g_max < grad_tol {
        converged = true;
    }
    let eig_fin = h_fin.symmetric_eigen();
    let mut evals: Vec<f64> = eig_fin.eigenvalues.iter().copied().collect();
    evals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let morse_idx = evals.iter().filter(|&&v| v < -1e-6).count();

    Ok(SaddleResult {
        nuclei: build_geom(&x),
        parameters: x,
        energy_ha: e_fin.min(e),
        grad_max_abs: g_max,
        reduced_hessian_eigenvalues: evals,
        morse_index_reduced: morse_idx,
        iterations: it_used,
        converged,
    })
}

/// Climbing-Image Nudged Elastic Band (`CI-NEB`) connecting reactant `x_react` to product `x_prod`
/// in parameter space, returning the full relaxed minimum-energy path and climbing-image saddle candidate!
pub fn climbing_image_neb<G, E>(
    x_react: &[f64],
    x_prod: &[f64],
    n_images: usize,
    spring_k: f64,
    fd_step: f64,
    max_iter: usize,
    build_geom: G,
    mut eval_energy: E,
) -> Result<(Vec<Vec<f64>>, Vec<f64>, usize), String>
where
    G: Fn(&[f64]) -> Vec<Nucleus>,
    E: FnMut(&[Nucleus]) -> Result<f64, String>,
{
    assert!(n_images >= 5, "CI-NEB requires at least 5 images");
    let d = x_react.len();
    let mut path: Vec<Vec<f64>> = (0..n_images)
        .map(|k| {
            let t = (k as f64) / ((n_images - 1) as f64);
            (0..d)
                .map(|i| (1.0 - t) * x_react[i] + t * x_prod[i])
                .collect()
        })
        .collect();

    let mut energies = vec![0.0_f64; n_images];
    energies[0] = eval_energy(&build_geom(&path[0]))?;
    energies[n_images - 1] = eval_energy(&build_geom(&path[n_images - 1]))?;

    let mut vel = vec![vec![0.0_f64; d]; n_images];
    let dt = 0.12_f64;

    for iter in 1..=max_iter {
        for k in 1..(n_images - 1) {
            energies[k] = eval_energy(&build_geom(&path[k]))?;
        }
        let mut i_max = 1usize;
        for k in 2..(n_images - 1) {
            if energies[k] > energies[i_max] {
                i_max = k;
            }
        }

        let mut max_f = 0.0_f64;
        for k in 1..(n_images - 1) {
            let grad = reduced_gradient(&path[k], fd_step, &build_geom, &mut eval_energy)?;
            // Henkelman–Jonsson upwind tangent tau:
            let mut tau = vec![0.0_f64; d];
            let e_prev = energies[k - 1];
            let e_cur = energies[k];
            let e_next = energies[k + 1];
            if e_next > e_cur && e_cur > e_prev {
                for i in 0..d {
                    tau[i] = path[k + 1][i] - path[k][i];
                }
            } else if e_prev > e_cur && e_cur > e_next {
                for i in 0..d {
                    tau[i] = path[k][i] - path[k - 1][i];
                }
            } else {
                let de_max = (e_next - e_cur).abs().max((e_prev - e_cur).abs());
                let de_min = (e_next - e_cur).abs().min((e_prev - e_cur).abs());
                let (w_plus, w_minus) = if e_next > e_prev {
                    (de_max, de_min)
                } else {
                    (de_min, de_max)
                };
                for i in 0..d {
                    tau[i] =
                        w_plus * (path[k + 1][i] - path[k][i]) + w_minus * (path[k][i] - path[k - 1][i]);
                }
            }
            let tn = tau.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-15);
            for v in &mut tau {
                *v /= tn;
            }

            let g_dot_tau: f64 = grad.iter().zip(tau.iter()).map(|(a, b)| a * b).sum();
            let mut force = vec![0.0_f64; d];

            if iter > 5 && k == i_max {
                // Climbing image: invert force along tangent, zero spring force!
                for i in 0..d {
                    force[i] = -grad[i] + 2.0 * g_dot_tau * tau[i];
                }
            } else {
                let d_plus = (0..d)
                    .map(|i| (path[k + 1][i] - path[k][i]).powi(2))
                    .sum::<f64>()
                    .sqrt();
                let d_minus = (0..d)
                    .map(|i| (path[k][i] - path[k - 1][i]).powi(2))
                    .sum::<f64>()
                    .sqrt();
                let f_spring = spring_k * (d_plus - d_minus);
                for i in 0..d {
                    force[i] = -(grad[i] - g_dot_tau * tau[i]) + f_spring * tau[i];
                }
            }

            // Quick-min velocity damping projection
            let fn_sq: f64 = force.iter().map(|v| v * v).sum();
            max_f = max_f.max(fn_sq.sqrt());
            let v_dot_f: f64 = vel[k].iter().zip(force.iter()).map(|(a, b)| a * b).sum();
            for i in 0..d {
                let v_proj = if v_dot_f > 0.0 && fn_sq > 1e-30 {
                    (v_dot_f / fn_sq) * force[i]
                } else {
                    0.0
                };
                vel[k][i] = v_proj + dt * force[i];
                let step = (dt * vel[k][i]).clamp(-0.08, 0.08);
                path[k][i] += step;
            }
        }
        if max_f < 5e-4 {
            break;
        }
    }

    for k in 1..(n_images - 1) {
        energies[k] = eval_energy(&build_geom(&path[k]))?;
    }
    let mut i_max = 1usize;
    for k in 2..(n_images - 1) {
        if energies[k] > energies[i_max] {
            i_max = k;
        }
    }
    Ok((path, energies, i_max))
}

/// Compute bimolecular Magnetic Transition State Theory rate constants for $A + B \to X^\ddagger \to \text{products}$
/// from exact QEP normal modes (`MagneticNormalModes`) at reactant diatomic `modes_diatom` (plus atom `mass_atom_au`)
/// and transition state `modes_ts`!
///
/// Accounts explicitly for:
/// - Relative translational partition function per unit volume $(2\pi \mu k_B T / h^2)^{3/2}$ (exact for neutral pairs
///   by magnetic-translational sum rule cancellation of center-of-mass Lorentz force).
/// - Replacement of free rotations by exact field-induced **2D librational normal modes** in strong fields (with
///   smooth hindered-rotor cap $q_{\text{lib}} \le q_{\text{free rot}}$ at $B \to 0$ so the zero-field limit is continuous!).
/// - Electronic spin degeneracy ratio $g_{\text{ts}} / (g_A g_B)$ (`1.0` when all spin sublevels are Zeeman-split by $\Delta E_Z \gg k_B T$,
///   or exact Boltzmann-weighted spin partition sum at low $B$).
/// - Gyroscopic Berry–Lorentz factor $\kappa_{\text{mag}} = \lambda^\ddagger(\boldsymbol{\Omega}) / \omega_b(\mathbf{0}) \le 1$ and
///   Wigner / Bell quantum tunneling factors!
#[allow(clippy::too_many_arguments)]
pub fn compute_atom_diatom_magnetic_tst(
    temperature_k: f64,
    e_atom_ha: f64,
    mass_atom_au: f64,
    e_diatom_ha: f64,
    nuclei_diatom: &[Nucleus],
    modes_diatom: &MagneticNormalModes,
    symmetry_sigma_diatom: f64,
    e_ts_ha: f64,
    nuclei_ts: &[Nucleus],
    modes_ts: &MagneticNormalModes,
    symmetry_sigma_ts: f64,
    spin_degeneracy_ratio: f64,
) -> BimolecularMagneticTst {
    let kt_ha = KB_HARTREE_PER_K * temperature_k;
    let beta = 1.0 / kt_ha;
    let delta_v_ha = e_ts_ha - (e_atom_ha + e_diatom_ha);
    let delta_e0_ha = delta_v_ha + modes_ts.zpve_hartree - modes_diatom.zpve_hartree;

    let m_diatom: f64 = nuclei_diatom.iter().map(|n| n.mass_au).sum();
    let m_ts: f64 = nuclei_ts.iter().map(|n| n.mass_au).sum();
    let mu_rel = (mass_atom_au * m_diatom) / (mass_atom_au + m_ts.max(mass_atom_au + m_diatom) * 0.0 + (mass_atom_au + m_diatom));

    // Translational partition function ratio (q_trans^TS / V) / ((q_trans^atom / V)(q_trans^diatom / V))
    // = (2 pi mu_rel k_B T / h^2)^{-3/2} in Bohr^3 (recall h = 2*pi in atomic units \hbar = 1!):
    let two_pi = std::f64::consts::TAU;
    let lambda_th_sq = two_pi / (mu_rel * kt_ha); // h^2 / (2 pi mu kT) = (2 pi)^2 / (2 pi mu kT) = 2 pi / (mu kT)
    let vol_rel_bohr3 = lambda_th_sq.powf(1.5);

    // Free linear-rotor partition function cap q_rot^free = 2 I k_B T / sigma (in \hbar = 1 units)
    // so that as B -> 0 (where librational frequencies -> 0), q_lib smoothly caps at the exact 2D S^2 rotor!
    let moment_of_inertia_linear = |nucs: &[Nucleus]| -> f64 {
        let mtot: f64 = nucs.iter().map(|n| n.mass_au).sum();
        let mut com = [0.0_f64; 3];
        for n in nucs {
            for a in 0..3 {
                com[a] += n.mass_au * n.position[a] / mtot;
            }
        }
        // Largest principal moment of inertia (perpendicular to molecular axis)
        let mut itensor = DMatrix::<f64>::zeros(3, 3);
        for n in nucs {
            let rx = n.position[0] - com[0];
            let ry = n.position[1] - com[1];
            let rz = n.position[2] - com[2];
            let r2 = rx * rx + ry * ry + rz * rz;
            let coords = [rx, ry, rz];
            for a in 0..3 {
                itensor[(a, a)] += n.mass_au * (r2 - coords[a] * coords[a]);
                for b in 0..3 {
                    if a != b {
                        itensor[(a, b)] -= n.mass_au * coords[a] * coords[b];
                    }
                }
            }
        }
        let eigs = itensor.symmetric_eigen();
        eigs.eigenvalues.iter().copied().fold(0.0_f64, f64::max)
    };

    // Quantum harmonic oscillator partition function WITH ZPVE included: q_ho(w) = 1 / (2 sinh(beta w / 2))
    let q_ho_with_zpve = |w_cm1: f64| -> f64 {
        let w_au = (w_cm1 / AU_FREQ_TO_CM1).max(1e-8);
        let u = 0.5 * beta * w_au;
        if u > 40.0 {
            (-u).exp()
        } else {
            1.0 / (2.0 * u.sinh())
        }
    };

    // Diatomic internal partition function (2 librations + 1 stretch):
    let i_diat = moment_of_inertia_linear(nuclei_diatom);
    let q_rot_free_diat = (2.0 * i_diat * kt_ha / symmetry_sigma_diatom).max(1e-6);
    let diat_non_trans: Vec<f64> = modes_diatom.real_frequencies_cm1.iter().skip(3).copied().collect();
    // First 2 non-translational modes are the 2 librations, last is the stretch!
    let q_lib_diat_raw = if diat_non_trans.len() >= 2 && diat_non_trans[0] > 5.0 && diat_non_trans[1] > 5.0 {
        (q_ho_with_zpve(diat_non_trans[0]) * q_ho_with_zpve(diat_non_trans[1])) / symmetry_sigma_diatom
    } else {
        q_rot_free_diat
    };
    // Pade/Pitzer-Gwinn hindered-rotor interpolation: 1 / (1/q_lib + 1/q_free) -> exact at both B -> 0 and large B!
    let q_orient_diat = if diat_non_trans.len() >= 2 && diat_non_trans[0] > 5.0 {
        1.0 / (1.0 / q_lib_diat_raw + 1.0 / q_rot_free_diat)
    } else {
        q_rot_free_diat
    };
    let q_vib_diat = diat_non_trans
        .iter()
        .skip(2)
        .fold(1.0_f64, |acc, &w| acc * q_ho_with_zpve(w));
    let q_int_diat = q_orient_diat * q_vib_diat;

    // Transition-state internal partition function (5 stable modes at collinear index-1 TS: 2 librations + 2 bends + 1 sym stretch):
    let i_ts = moment_of_inertia_linear(nuclei_ts);
    let q_rot_free_ts = (2.0 * i_ts * kt_ha / symmetry_sigma_ts).max(1e-6);
    let ts_non_trans: Vec<f64> = modes_ts.real_frequencies_cm1.iter().skip(3).copied().collect();
    let q_lib_ts_raw = if ts_non_trans.len() >= 2 && ts_non_trans[0] > 5.0 && ts_non_trans[1] > 5.0 {
        (q_ho_with_zpve(ts_non_trans[0]) * q_ho_with_zpve(ts_non_trans[1])) / symmetry_sigma_ts
    } else {
        q_rot_free_ts
    };
    let q_orient_ts = if ts_non_trans.len() >= 2 && ts_non_trans[0] > 5.0 {
        1.0 / (1.0 / q_lib_ts_raw + 1.0 / q_rot_free_ts)
    } else {
        q_rot_free_ts
    };
    let q_vib_ts = ts_non_trans
        .iter()
        .skip(2)
        .fold(1.0_f64, |acc, &w| acc * q_ho_with_zpve(w));
    let q_int_ts = q_orient_ts * q_vib_ts;

    // Unstable barrier frequency lambda^ddagger (from QEP) vs bare omega_b (from Hessian):
    let lambda_cm1 = modes_ts.imaginary_frequencies_cm1.first().copied().unwrap_or(0.0);
    let lambda_au = lambda_cm1 / AU_FREQ_TO_CM1;
    let kappa_mag = modes_ts.gyroscopic_kappa;

    let x_par = 0.5 * beta * lambda_au;
    let kappa_wigner = 1.0 + (x_par * x_par) / 6.0; // (beta * hbar * lambda)^2 / 24 == (2 * x_par)^2 / 24 = x_par^2 / 6
    let crossover_temp_k = if lambda_au > 0.0 {
        lambda_au / (two_pi * KB_HARTREE_PER_K)
    } else {
        0.0
    };
    let kappa_bell = if x_par > 1e-6 && x_par < std::f64::consts::PI * 0.98 {
        Some(x_par / x_par.sin())
    } else if x_par <= 1e-6 {
        Some(1.0)
    } else {
        None
    };

    // Prefactor k_B T / h in s^-1: in atomic units (\hbar = 1, h = 2 pi), (k_B T / (2 pi)) / AU_TIME_SECONDS!
    let kbt_over_h_sec = (kt_ha / two_pi) / AU_TIME_SECONDS;
    let boltz_v = (-beta * delta_v_ha).exp();

    // Note: q_ho_with_zpve ALREADY carries exp(-beta * ZPVE), so multiplying by exp(-beta * delta_v_ha)
    // automatically produces the exact exp(-beta * delta_e0_ha) activation factor without double-counting!
    let k_quantum_no_tun_cm3_s = kbt_over_h_sec
        * (vol_rel_bohr3 * BOHR3_TO_CM3)
        * spin_degeneracy_ratio
        * (q_int_ts / q_int_diat)
        * boltz_v;

    let rate_wigner_cm3_s = k_quantum_no_tun_cm3_s * kappa_wigner;

    // Classical symplectic no-recrossing vs configuration-plane comparison:
    let q_cl_mode = |w_cm1: f64| -> f64 {
        let w_au = (w_cm1 / AU_FREQ_TO_CM3_GUARD).max(1e-8);
        1.0 / (beta * w_au)
    };
    const AU_FREQ_TO_CM3_GUARD: f64 = AU_FREQ_TO_CM1;
    let q_cl_diat = if diat_non_trans.len() >= 2 && diat_non_trans[0] > 5.0 {
        let ql = (q_cl_mode(diat_non_trans[0]) * q_cl_mode(diat_non_trans[1])) / symmetry_sigma_diatom;
        1.0 / (1.0 / ql + 1.0 / q_rot_free_diat)
    } else {
        q_rot_free_diat
    } * diat_non_trans.iter().skip(2).fold(1.0, |a, &w| a * q_cl_mode(w));

    let q_cl_ts = if ts_non_trans.len() >= 2 && ts_non_trans[0] > 5.0 {
        let ql = (q_cl_mode(ts_non_trans[0]) * q_cl_mode(ts_non_trans[1])) / symmetry_sigma_ts;
        1.0 / (1.0 / ql + 1.0 / q_rot_free_ts)
    } else {
        q_rot_free_ts
    } * ts_non_trans.iter().skip(2).fold(1.0, |a, &w| a * q_cl_mode(w));

    let rate_classical_norecross_cm3_s = kbt_over_h_sec
        * (vol_rel_bohr3 * BOHR3_TO_CM3)
        * spin_degeneracy_ratio
        * (q_cl_ts / q_cl_diat)
        * boltz_v;
    let rate_classical_plane_cm3_s = if kappa_mag > 1e-12 {
        rate_classical_norecross_cm3_s / kappa_mag
    } else {
        rate_classical_norecross_cm3_s
    };

    BimolecularMagneticTst {
        temperature_k,
        delta_v_ha,
        delta_e0_ha,
        kappa_mag,
        kappa_wigner,
        kappa_bell,
        crossover_temp_k,
        rate_wigner_cm3_s,
        rate_classical_plane_cm3_s,
        rate_classical_norecross_cm3_s,
    }
}

// ============================================================================
// Full translation-free 6D Jacobi parametrization of a triatomic saddle
// ============================================================================

/// Map 6 translation-free Jacobi parameters `x = [r_a, th_a, ph_a, w, th_w, ph_w]`
/// to Cartesian nuclei for a homonuclear triatomic (COM pinned at the origin):
/// `d = R2 - R1 = r_a u(th_a, ph_a)`, `w = R3 - (R1 + R2)/2 = w u(th_w, ph_w)`,
/// `R1 = -d/2 - w/3`, `R2 = d/2 - w/3`, `R3 = 2w/3`.
/// All three rotational dof relative to B are retained (rotation is NOT a zero mode
/// at B > 0), so this covers the full 6D internal+orientational saddle space.
pub fn triatomic_jacobi_geometry(x: &[f64], atomic_number: u32) -> Vec<Nucleus> {
    let u = |th: f64, ph: f64| [th.sin() * ph.cos(), th.sin() * ph.sin(), th.cos()];
    let ua = u(x[1], x[2]);
    let uw = u(x[4], x[5]);
    let d = [ua[0] * x[0], ua[1] * x[0], ua[2] * x[0]];
    let w = [uw[0] * x[3], uw[1] * x[3], uw[2] * x[3]];
    let p1 = [
        -0.5 * d[0] - w[0] / 3.0,
        -0.5 * d[1] - w[1] / 3.0,
        -0.5 * d[2] - w[2] / 3.0,
    ];
    let p2 = [
        0.5 * d[0] - w[0] / 3.0,
        0.5 * d[1] - w[1] / 3.0,
        0.5 * d[2] - w[2] / 3.0,
    ];
    let p3 = [2.0 * w[0] / 3.0, 2.0 * w[1] / 3.0, 2.0 * w[2] / 3.0];
    vec![
        Nucleus::new(atomic_number, p1),
        Nucleus::new(atomic_number, p2),
        Nucleus::new(atomic_number, p3),
    ]
}

/// Invert `triatomic_jacobi_geometry`: recover the 6 Jacobi parameters from nuclei.
pub fn nuclei_to_jacobi(nuclei: &[Nucleus]) -> [f64; 6] {
    let to_sph = |v: [f64; 3]| {
        let r = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        let th = if r > 1e-14 { (v[2] / r).acos() } else { 0.0 };
        let ph = if v[0] * v[0] + v[1] * v[1] > 1e-20 {
            v[1].atan2(v[0])
        } else {
            0.0
        };
        [r, th, ph]
    };
    let d = [
        nuclei[1].position[0] - nuclei[0].position[0],
        nuclei[1].position[1] - nuclei[0].position[1],
        nuclei[1].position[2] - nuclei[0].position[2],
    ];
    let w = [
        nuclei[2].position[0] - 0.5 * (nuclei[0].position[0] + nuclei[1].position[0]),
        nuclei[2].position[1] - 0.5 * (nuclei[0].position[1] + nuclei[1].position[1]),
        nuclei[2].position[2] - 0.5 * (nuclei[0].position[2] + nuclei[1].position[2]),
    ];
    let sa = to_sph(d);
    let sw = to_sph(w);
    [sa[0], sa[1], sa[2], sw[0], sw[1], sw[2]]
}

/// Build a collinear-or-bent Jacobi seed for the H + H2 saddle search: `r12` bond of
/// the attacked diatom (atoms 1-2), `r23` separation R2..R3, molecular axis tilted
/// `theta_axis_deg` from B (z), and a genuine out-of-plane bend `bend_deg` of the
/// R2-R3 bond so P-RFO is not trapped in the collinear subspace.
pub fn jacobi_seed_hhh(r12: f64, r23: f64, theta_axis_deg: f64, bend_deg: f64) -> [f64; 6] {
    let th = theta_axis_deg.to_radians();
    let ga = bend_deg.to_radians();
    let u = [th.sin(), 0.0, th.cos()];
    let s_dir = [u[0] * ga.cos(), ga.sin(), u[2] * ga.cos()];
    let s = [s_dir[0] * r23, s_dir[1] * r23, s_dir[2] * r23];
    let w = [0.5 * r12 * u[0] + s[0], s[1], 0.5 * r12 * u[2] + s[2]];
    let w_len = (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt();
    let th_w = (w[2] / w_len).acos();
    let ph_w = w[1].atan2(w[0]);
    [r12, th, 0.0, w_len, th_w, ph_w]
}

pub fn qep_unstable_growth_rate(
    hessian: &DMatrix<f64>,
    omega: &DMatrix<f64>,
    masses: &[f64],
) -> f64 {
    let dim = masses.len();
    let mut h_t = DMatrix::<f64>::zeros(dim, dim);
    let mut o_t = DMatrix::<f64>::zeros(dim, dim);
    for p in 0..dim {
        for q in 0..dim {
            let s = 1.0 / (masses[p] * masses[q]).sqrt();
            h_t[(p, q)] = 0.5 * (hessian[(p, q)] + hessian[(q, p)]) * s;
            o_t[(p, q)] = 0.5 * (omega[(p, q)] - omega[(q, p)]) * s;
        }
    }
    let mut a_state = DMatrix::<f64>::zeros(2 * dim, 2 * dim);
    for p in 0..dim {
        a_state[(p, dim + p)] = 1.0;
        for q in 0..dim {
            a_state[(dim + p, q)] = -h_t[(p, q)];
            a_state[(dim + p, dim + q)] = o_t[(p, q)];
        }
    }
    let eigs = a_state.schur().complex_eigenvalues();
    let mut lam = 0.0_f64;
    for z in eigs.iter() {
        if z.re > lam && z.im.abs() < 0.05 * z.re.abs().max(1e-12) {
            lam = z.re;
        }
    }
    lam
}

/// Configuration for Monte-Carlo dividing-plane flux trajectories under
/// `M q'' = -grad V + Omega q'` (all in mass-weighted coordinates).
#[derive(Debug, Clone)]
pub struct FluxTrajectoryConfig {
    pub n_trajectories: usize,
    pub temperature_k: f64,
    pub dt: f64,
    pub max_time: f64,
    /// Trajectory is committed to a well once |s| (reaction coord projection) exceeds this.
    pub commit_dist: f64,
    pub seed: u64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FluxTrajectoryResult {
    pub n_trajectories: usize,
    pub n_product: usize,
    pub n_reactant: usize,
    pub n_unfinished: usize,
    /// Measured transmission coefficient through the dividing plane.
    pub kappa_traj: f64,
    /// Binomial standard error of kappa_traj.
    pub kappa_stderr: f64,
    /// QEP unstable growth rate lambda_ddagger (a.u.).
    pub lambda_qep: f64,
    /// Bare Hessian barrier frequency omega_b (a.u.).
    pub omega_b: f64,
    /// Predicted gyroscopic transmission factor lambda_ddagger / omega_b.
    pub kappa_predicted: f64,
}

/// Deterministic xorshift64 RNG + Box-Muller Gaussian sampler (no external deps).
struct XorShift64(u64);

impl XorShift64 {
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn uniform(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn gaussian(&mut self) -> f64 {
        let u1 = self.uniform().max(1e-300);
        let u2 = self.uniform();
        (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
    }
}

pub fn flux_transmission_mc<F>(
    h_mw: &DMatrix<f64>,
    om_mw: &DMatrix<f64>,
    force: F,
    cfg: &FluxTrajectoryConfig,
) -> Result<FluxTrajectoryResult, String>
where
    F: Fn(&[f64]) -> Vec<f64>,
{
    let dim = h_mw.nrows();
    let eig = h_mw.clone().symmetric_eigen();
    let mut ord: Vec<usize> = (0..dim).collect();
    ord.sort_by(|&a, &b| eig.eigenvalues[a].partial_cmp(&eig.eigenvalues[b]).unwrap());
    let lam_min = eig.eigenvalues[ord[0]];
    if lam_min >= -1e-12 {
        return Err("no unstable mode in Hessian".to_string());
    }
    let omega_b = (-lam_min).sqrt();
    let u_vec: Vec<f64> = eig.eigenvectors.column(ord[0]).iter().copied().collect();
    let bound: Vec<(f64, Vec<f64>)> = ord[1..]
        .iter()
        .map(|&c| {
            (
                eig.eigenvalues[c].max(1e-12),
                eig.eigenvectors.column(c).iter().copied().collect(),
            )
        })
        .collect();
    let masses1 = vec![1.0_f64; dim];
    let lambda_qep = qep_unstable_growth_rate(h_mw, om_mw, &masses1);
    let kappa_pred = if omega_b > 0.0 {
        (lambda_qep / omega_b).min(1.0)
    } else {
        1.0
    };

    // Cayley rotation C = (I - dt Om / 2)^{-1} (I + dt Om / 2): exactly orthogonal
    // for skew om_mw -> symplectic Boris-type map.
    let half = om_mw * (cfg.dt * 0.5);
    let id = DMatrix::<f64>::identity(dim, dim);
    let cayley = (&id - &half)
        .lu()
        .solve(&(&id + &half))
        .ok_or("Cayley solve failed")?;
    let kt = KB_HARTREE_PER_K * cfg.temperature_k;
    let mut rng = XorShift64(cfg.seed | 1);
    let n_steps = (cfg.max_time / cfg.dt).ceil() as usize;
    // Fate of one trajectory: +1 product side, -1 reactant side, 0 undecided.
    let propagate = |y0: &[f64], v0: &[f64]| -> i8 {
        let mut y = y0.to_vec();
        let mut v = v0.to_vec();
        for _st in 0..n_steps {
            let f1 = force(&y);
            for k in 0..dim {
                v[k] += 0.5 * cfg.dt * f1[k];
            }
            let vv = &cayley * nalgebra::DVector::from_vec(v.clone());
            for k in 0..dim {
                v[k] = vv[k];
                y[k] += cfg.dt * v[k];
            }
            let f2 = force(&y);
            for k in 0..dim {
                v[k] += 0.5 * cfg.dt * f2[k];
            }
            let s: f64 = (0..dim).map(|k| u_vec[k] * y[k]).sum();
            if s > cfg.commit_dist {
                return 1;
            }
            if s < -cfg.commit_dist {
                return -1;
            }
        }
        0
    };
    // Reactive-flux transmission coefficient. A magnetic force breaks time-reversal
    // symmetry, so the forward-flux ensemble alone is not enough: with |v_s| drawn from
    // the flux-weighted distribution for both signs,
    //   kappa = P(product | v_s > 0) - P(product | v_s < 0).
    // The second term removes trajectories that end as products but did not come from
    // the reactant side.
    let mut n_product = 0usize;
    let mut n_reactant = 0usize;
    let mut n_unfinished = 0usize;
    let mut sum = 0.0_f64;
    let mut sum_sq = 0.0_f64;
    for _traj in 0..cfg.n_trajectories {
        let mut y = vec![0.0_f64; dim];
        let mut v = vec![0.0_f64; dim];
        for (lam_i, ev) in &bound {
            let sigma_y = (kt / lam_i).sqrt();
            let gy = rng.gaussian() * sigma_y;
            let gv = rng.gaussian() * kt.sqrt();
            for k in 0..dim {
                y[k] += gy * ev[k];
                v[k] += gv * ev[k];
            }
        }
        let v_s = (-2.0 * kt * (1.0 - rng.uniform()).ln()).sqrt();
        let v_plus: Vec<f64> = (0..dim).map(|k| v[k] + v_s * u_vec[k]).collect();
        let v_minus: Vec<f64> = (0..dim).map(|k| v[k] - v_s * u_vec[k]).collect();
        let fate_plus = propagate(&y, &v_plus);
        let fate_minus = propagate(&y, &v_minus);
        match fate_plus {
            1 => n_product += 1,
            -1 => n_reactant += 1,
            _ => n_unfinished += 1,
        }
        if fate_minus == 0 {
            n_unfinished += 1;
        }
        let contrib = (fate_plus == 1) as i32 as f64 - (fate_minus == 1) as i32 as f64;
        sum += contrib;
        sum_sq += contrib * contrib;
    }
    let n = cfg.n_trajectories.max(1) as f64;
    let kappa = sum / n;
    let stderr = ((sum_sq / n - kappa * kappa).max(0.0) / n).sqrt();
    Ok(FluxTrajectoryResult {
        n_trajectories: cfg.n_trajectories,
        n_product,
        n_reactant,
        n_unfinished,
        kappa_traj: kappa,
        kappa_stderr: stderr,
        lambda_qep,
        omega_b,
        kappa_predicted: kappa_pred,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Exact 2D quadratic saddle V = -0.5 w_b^2 s^2 + 0.5 w_t^2 t^2 with uniform
    /// skew Omega = [[0, -g], [g, 0]]: the Monte-Carlo dividing-plane transmission
    /// coefficient must equal lambda_ddagger(Omega) / omega_b within ~4 sigma.
    #[test]
    fn test_traj_kappa_matches_qep_quadratic() {
        let omega_b = 1.0;
        let gamma = 1.0;
        let mut h = DMatrix::<f64>::zeros(2, 2);
        h[(0, 0)] = -omega_b * omega_b;
        h[(1, 1)] = 1.0;
        let mut om = DMatrix::<f64>::zeros(2, 2);
        om[(0, 1)] = -gamma;
        om[(1, 0)] = gamma;
        let s2 = (-gamma * gamma + (gamma.powi(4) + 4.0).sqrt()) / 2.0;
        let lam_exact = s2.sqrt();
        let masses = vec![1.0, 1.0];
        let lam_num = qep_unstable_growth_rate(&h, &om, &masses);
        assert!((lam_num - lam_exact).abs() < 1e-8, "{lam_num} vs {lam_exact}");
        let kappa_pred = lam_exact / omega_b;
        let h2 = h.clone();
        let cfg = FluxTrajectoryConfig {
            n_trajectories: 8000,
            temperature_k: 300.0,
            dt: 0.02,
            max_time: 60.0,
            commit_dist: 6.0,
            seed: 0x5EED_CAFE,
        };
        let res = flux_transmission_mc(&h, &om, move |y| {
            (-&h2 * DVector::from_vec(y.to_vec())).as_slice().to_vec()
        }, &cfg)
        .unwrap();
        let tol = 4.0 * res.kappa_stderr + 0.005;
        assert!(
            (res.kappa_traj - kappa_pred).abs() < tol,
            "kappa_traj {} +- {} vs lambda/omega_b {}",
            res.kappa_traj,
            res.kappa_stderr,
            kappa_pred
        );
    }

    /// Anharmonic 2D Eckart barrier V(s,t) = D / cosh^2(s/a) + 0.5 w_t^2 t^2 with the
    /// same uniform Omega: the trajectory kappa should remain within ~15% of
    /// lambda_ddagger/omega_b (the anharmonic deviation is measured, not assumed zero).
    #[test]
    fn test_traj_eckart_anharmonic() {
        let d_barr: f64 = 0.02; // ~52 kJ/mol
        let omega_b: f64 = 0.02;
        let a = (2.0 * d_barr / (omega_b * omega_b)).sqrt(); // curvature match
        let wt2 = 0.04;
        let gamma = 0.01;
        let mut h = DMatrix::<f64>::zeros(2, 2);
        h[(0, 0)] = -omega_b * omega_b;
        h[(1, 1)] = wt2;
        let mut om = DMatrix::<f64>::zeros(2, 2);
        om[(0, 1)] = -gamma;
        om[(1, 0)] = gamma;
        let masses = vec![1.0, 1.0];
        let lam = qep_unstable_growth_rate(&h, &om, &masses);
        let kappa_pred = lam / omega_b;
        // V = D / cosh^2(s/a);  -dV/ds = 2D sinh(s/a) / (a cosh^3(s/a))
        let force = move |y: &[f64]| {
            let x = y[0] / a;
            let sh = x.sinh();
            let ch = x.cosh();
            vec![2.0 * d_barr * sh / (a * ch * ch * ch), -wt2 * y[1]]
        };
        let cfg = FluxTrajectoryConfig {
            n_trajectories: 4000,
            temperature_k: 300.0,
            dt: 0.5,
            max_time: 4000.0,
            commit_dist: 4.0 * a,
            seed: 0xABCD_1234,
        };
        let res = flux_transmission_mc(&h, &om, force, &cfg).unwrap();
        assert!(
            (res.kappa_traj - kappa_pred).abs() < 0.15,
            "anharmonic kappa_traj={} vs harmonic-plane prediction {}",
            res.kappa_traj,
            kappa_pred
        );
    }
}
