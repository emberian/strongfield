//! Complex-argument Boys function $F_n(z) = \int_0^1 t^{2n} e^{-z t^2}\,dt$
//! with overflow-free exponential scaling across the entire complex plane $\mathbb{C}$.
//!
//! ### Why exponential scaling matters in strong magnetic fields
//! In McMurchie–Davidson / Obara–Saika evaluation of two-electron repulsion integrals over
//! London atomic orbitals (Tellgren, Soncini, and Helgaker, *J. Chem. Phys.* 129:154114, 2008),
//! the Hermite Coulomb integral carries a real Gaussian damping prefactor
//! $\exp(-k_1^2 / (4p) - k_2^2 / (4q))$ multiplied by $F_n(z)$ at complex argument
//! $$z = \alpha (\mathbf{P} - \mathbf{Q} - i \mathbf{K}_{12})^2, \qquad
//!   \mathbf{K}_{12} = \frac{\mathbf{k}_1}{2p} - \frac{\mathbf{k}_2}{2q}, \qquad
//!   \alpha = \frac{pq}{p+q}.$$
//! When $B \gtrsim B_0$ and $|\mathbf{K}_{12}| > |\mathbf{P} - \mathbf{Q}|$, $\operatorname{Re}(z) < 0$,
//! so $|F_n(z)| \sim e^{-\operatorname{Re}(z)}$ grows exponentially while the prefactor decays
//! exponentially. Evaluating them separately overflows/underflows `f64` to `0.0 * Inf = NaN`
//! even though the combined real exponent satisfies the exact algebraic bound
//! $$-\frac{k_1^2}{4p} - \frac{k_2^2}{4q} - \operatorname{Re}(z)
//!   = -\alpha |\mathbf{P} - \mathbf{Q}|^2 - \frac{|\mathbf{k}_1 + \mathbf{k}_2|^2}{4(p+q)} \le 0.$$
//!
//! `boys_scaled_vec` therefore returns `(shift, vals)` where `vals[n] = exp(shift) * F_n(z)`:
//! - For $\operatorname{Re}(z) \ge 0$: `shift = 0`, `vals[n] = F_n(z)` ($|F_n(z)| \le \frac{1}{2n+1} \le 1$).
//! - For $\operatorname{Re}(z) < 0$: `shift = z` (so $e^{-z}$ is absorbed into the outer exponent),
//!   and `vals[n] = e^{z} F_n(z) = \int_0^1 t^{2n} e^{z(1 - t^2)}\,dt`, whose integrand has
//!   magnitude $t^{2n} e^{\operatorname{Re}(z)(1 - t^2)} \le 1$ everywhere on $[0, 1]$.

use num_complex::Complex64;
use std::f64::consts::PI;

/// 16-point Gauss–Legendre nodes on $[-1, 1]$ (non-negative half; symmetric about 0).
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

/// 16-point Gauss–Legendre weights on $[-1, 1]$ corresponding to `GL16_X`.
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

/// Result of scaled complex Boys evaluation: $F_n(z) = e^{-\text{shift}} \cdot \text{vals}[n]$.
#[derive(Debug, Clone)]
pub struct ScaledBoys {
    /// Complex shift absorbed out of $F_n(z)$: `0` when $\operatorname{Re}(z) \ge 0$, `z` when $\operatorname{Re}(z) < 0$.
    pub shift: Complex64,
    /// Scaled values $\tilde{F}_n(z) = e^{\text{shift}} F_n(z)$ for $n = 0, \dots, n_{\max}$.
    pub vals: Vec<Complex64>,
}

/// Evaluate unscaled $F_n(z)$ for $n = 0, \dots, n_{\max}$ (valid when $-\operatorname{Re}(z) \lesssim 700$).
pub fn boys_complex_vec(n_max: usize, z: Complex64) -> Vec<Complex64> {
    let sb = boys_scaled_vec(n_max, z);
    if sb.shift == Complex64::new(0.0, 0.0) {
        sb.vals
    } else {
        let factor = (-sb.shift).exp();
        sb.vals.into_iter().map(|v| v * factor).collect()
    }
}

/// Evaluate overflow-safe scaled Boys function $\tilde{F}_n(z) = e^{\text{shift}} F_n(z)$
/// for $0 \le n \le n_{\max}$ anywhere in $\mathbb{C}$.
pub fn boys_scaled_vec(n_max: usize, z: Complex64) -> ScaledBoys {
    let mut vals = vec![Complex64::new(0.0, 0.0); n_max + 1];
    let shift = boys_scaled_into(n_max, z, &mut vals);
    ScaledBoys { shift, vals }
}

/// Zero-allocation inner routine writing $\tilde{F}_n(z)$ into `out[0..=n_max]` and returning `shift`.
pub fn boys_scaled_into(n_max: usize, z: Complex64, out: &mut [Complex64]) -> Complex64 {
    assert!(out.len() > n_max);
    let abs_z = z.norm();

    // Case 1: Near origin |z| <= 2.5 (any phase). Direct power series + downward recursion
    // has condition number < 5 and costs ~22 fma steps.
    if abs_z <= 2.5 {
        if z.re >= 0.0 {
            let f_top = boys_series_direct(n_max, z);
            out[n_max] = f_top;
            let exp_neg_z = (-z).exp();
            for n in (1..=n_max).rev() {
                out[n - 1] = (2.0 * z * out[n] + exp_neg_z) / ((2 * n - 1) as f64);
            }
            return Complex64::new(0.0, 0.0);
        } else {
            // Return e^z * F_n(z) with shift = z so the contract Re(z) < 0 => shift = z is uniform.
            let exp_z = z.exp();
            let f_top = boys_series_direct(n_max, z) * exp_z;
            out[n_max] = f_top;
            for n in (1..=n_max).rev() {
                // e^z F_{n-1}(z) = (2z (e^z F_n(z)) + 1) / (2n - 1)
                out[n - 1] = (2.0 * z * out[n] + 1.0) / ((2 * n - 1) as f64);
            }
            return z;
        }
    }

    // Case 2: Right half-plane Re(z) >= 0.
    if z.re >= 0.0 {
        if abs_z >= 30.0 && abs_z > (2 * n_max + 10) as f64 {
            // Asymptotic + Lentz continued fraction for erfc(sqrt(z)):
            // F_0(z) = sqrt(pi)/(2 sqrt(z)) - exp(-z)/(2 sqrt(z)) * CF(sqrt(z))
            // Upward recursion F_{n+1}(z) = ((2n+1) F_n(z) - exp(-z)) / (2z)
            // is forward-stable whenever |2z| > 2n + 1 and Re(z) >= 0.
            let sqrt_z = z.sqrt(); // principal branch has Re(sqrt_z) >= |sqrt_z|/sqrt(2) > 0
            let cf = erfc_scaled_cf(sqrt_z);
            let exp_neg_z = (-z).exp();
            let f0 = 0.5 * (PI.sqrt() - exp_neg_z * cf) / sqrt_z;
            out[0] = f0;
            let two_z = 2.0 * z;
            for n in 0..n_max {
                out[n + 1] = (((2 * n + 1) as f64) * out[n] - exp_neg_z) / two_z;
            }
            return Complex64::new(0.0, 0.0);
        } else {
            // Intermediate Re(z) >= 0 (2.5 < |z| < max(30, 2*n_max+10)):
            // Adaptive multi-panel 16-pt Gauss–Legendre on [0, 1] resolving quadratic phase,
            // linear oscillation |Im(z)|, and high-order t^{2n} localization near t = 1.
            let p_quad = ((abs_z / 2.0).sqrt().ceil() as usize).max(6);
            let p_osc = ((z.im.abs() / 2.5).ceil() as usize) + (n_max / 8);
            let panels = p_quad.max(p_osc).min(512);
            gl_integrate_right_half(n_max, z, panels, out);
            return Complex64::new(0.0, 0.0);
        }
    }

    // Case 3: Left half-plane Re(z) < 0 (strong magnetic fields / large |K_12|).
    // Compute tilde_F_n(z) = e^z F_n(z) with shift = z.
    if abs_z >= 36.0 && abs_z > (2 * n_max + 10) as f64 {
        let w = (-z).sqrt(); // principal branch: Re(w) > 0
        let s = if w.im >= 0.0 {
            Complex64::new(w.im, -w.re) // -i * w
        } else {
            Complex64::new(-w.im, w.re) // +i * w
        };
        // Guard against Hermite-denominator poles of the finite Lentz continued fraction
        // near the imaginary s-axis (which corresponds to the negative real z-axis!).
        if s.re >= 3.0 {
            let cf = erfc_scaled_cf(s);
            let exp_z = if z.re > -700.0 {
                z.exp()
            } else {
                Complex64::new(0.0, 0.0)
            };
            out[0] = (PI.sqrt() * exp_z - cf) / (2.0 * s);
            let two_z = 2.0 * z;
            for n in 0..n_max {
                out[n + 1] = (((2 * n + 1) as f64) * out[n] - 1.0) / two_z;
            }
            return z;
        } else if z.re <= -44.0 {
            // Deep negative-real sector (|exp(z)| <= exp(-44) < 8e-20, |2z| >= 88):
            // Pole-free endpoint Laplace asymptotic series tilde_F_0(z) = -(1/(2z)) \sum_{k>=0} (2k-1)!! / (-2z)^k!
            let neg_two_z = -2.0 * z;
            let mut sum = Complex64::new(1.0, 0.0);
            let mut term = Complex64::new(1.0, 0.0);
            for k in 1..=26 {
                let next_term = term * (((2 * k - 1) as f64) / neg_two_z);
                // Stop at superasymptotic minimum if terms ever start growing
                if next_term.norm_sqr() > term.norm_sqr() {
                    break;
                }
                term = next_term;
                sum += term;
                if term.norm_sqr() <= 1e-34 * sum.norm_sqr() {
                    break;
                }
            }
            out[0] = sum / neg_two_z;
            let two_z = 2.0 * z;
            for n in 0..n_max {
                out[n + 1] = (((2 * n + 1) as f64) * out[n] - 1.0) / two_z;
            }
            return z;
        }
    }

    // Moderate left half-plane (or negative-real sector -44 < Re(z) < 0 with s.re < 3.0):
    // Since Re(z) < 0 and 1 - t^2 >= 0, |exp(z*(1 - t^2))| <= 1 everywhere on [0, 1].
    gl_integrate_left_half_scaled(n_max, z, out);
    z
}

/// Convergent series $F_n(z) = \sum_{k=0}^\infty \frac{(-z)^k}{k!(2n + 2k + 1)}$ for $|z| \le 2.5$.
#[inline]
fn boys_series_direct(n: usize, z: Complex64) -> Complex64 {
    let mut sum = Complex64::new(1.0 / ((2 * n + 1) as f64), 0.0);
    let mut term = Complex64::new(1.0, 0.0);
    let neg_z = -z;
    for k in 1..60 {
        term *= neg_z / (k as f64);
        let contrib = term / ((2 * n + 2 * k + 1) as f64);
        sum += contrib;
        if contrib.norm_sqr() <= 1e-34 * sum.norm_sqr() {
            break;
        }
    }
    sum
}

/// Modified Lentz continued fraction for $\sqrt{\pi} e^{w^2} \operatorname{erfc}(w)
/// = \cfrac{1}{w + \cfrac{1/2}{w + \cfrac{1}{w + \cfrac{3/2}{w + \cdots}}}}$
/// valid for $\operatorname{Re}(w) > 0, |w| \ge 5$ (i.e. $\operatorname{Re}(z) \ge 0, |z| \ge 25$).
#[inline]
fn erfc_scaled_cf(w: Complex64) -> Complex64 {
    let tiny = Complex64::new(1e-30, 0.0);
    let mut f = w;
    if f.norm_sqr() < 1e-60 {
        f = tiny;
    }
    let mut c = f;
    let mut d = Complex64::new(0.0, 0.0);
    for m in 1..80 {
        let a_m = 0.5 * (m as f64);
        d = w + a_m * d;
        if d.norm_sqr() < 1e-60 {
            d = tiny;
        }
        c = w + a_m / c;
        if c.norm_sqr() < 1e-60 {
            c = tiny;
        }
        d = Complex64::new(1.0, 0.0) / d;
        let delta = c * d;
        f *= delta;
        if (delta - Complex64::new(1.0, 0.0)).norm_sqr() < 1e-32 {
            break;
        }
    }
    Complex64::new(1.0, 0.0) / f
}

/// Composite 16-point Gauss–Legendre integration of $F_n(z) = \int_0^1 t^{2n} e^{-z t^2}\,dt$
/// for $\operatorname{Re}(z) \ge 0$.
fn gl_integrate_right_half(n_max: usize, z: Complex64, panels: usize, out: &mut [Complex64]) {
    for v in out.iter_mut().take(n_max + 1) {
        *v = Complex64::new(0.0, 0.0);
    }
    let h = 1.0 / (panels as f64);
    let half_h = 0.5 * h;
    for p in 0..panels {
        let mid = (p as f64 + 0.5) * h;
        for g in 0..8 {
            let dx = half_h * GL16_X[g];
            let weight = half_h * GL16_W[g];
            for &t in &[mid - dx, mid + dx] {
                let t2 = t * t;
                let w_exp = (-z * t2).exp() * weight;
                let mut t2n = 1.0_f64;
                for val in out.iter_mut().take(n_max + 1) {
                    *val += w_exp * t2n;
                    t2n *= t2;
                }
            }
        }
    }
}

/// Graded composite 16-point Gauss–Legendre integration of
/// $\tilde{F}_n(z) = e^z F_n(z) = \int_0^1 t^{2n} e^{z(1 - t^2)}\,dt$ for $\operatorname{Re}(z) < 0$.
///
/// Uses geometrically graded boundary-layer panels near $t = 1$ so even extreme strong-field
/// arguments ($z = -10^5 + 10^4 i$) resolve the $1 - t \sim 1/|z|$ boundary layer to $< 10^{-15}$.
fn gl_integrate_left_half_scaled(n_max: usize, z: Complex64, out: &mut [Complex64]) {
    for v in out.iter_mut().take(n_max + 1) {
        *v = Complex64::new(0.0, 0.0);
    }
    // Outside 1 - t^2 > 42 / |Re(z)|, |exp(z(1 - t^2))| < exp(-42) < 6e-19.
    let neg_re = (-z.re).max(1e-12);
    let u_cut = (42.0 / neg_re).min(1.0); // u = 1 - t^2 in [0, u_cut], so t in [t_min, 1]
    let t_min = (1.0 - u_cut).max(0.0).sqrt();

    // Subdivide [t_min, 1.0] into panels sized for decay |Re(z)|, oscillation |Im(z)|, and order n_max.
    let span = (1.0 - t_min).max(1e-15);
    let eff_freq = z.norm() * span * 2.0 + 0.5 * (n_max as f64) * span;
    let panels = (((eff_freq / 2.5).ceil() as usize).max(8)).min(512);
    let h = span / (panels as f64);
    let half_h = 0.5 * h;

    for p in 0..panels {
        let mid = t_min + (p as f64 + 0.5) * h;
        for g in 0..8 {
            let dx = half_h * GL16_X[g];
            let weight = half_h * GL16_W[g];
            for &t in &[mid - dx, mid + dx] {
                // Compute 1 - t^2 = (1 - t)*(1 + t) accurately near t = 1 without cancellation!
                let one_minus_t = 1.0 - t;
                let one_minus_t2 = one_minus_t * (1.0 + t);
                let w_exp = (z * one_minus_t2).exp() * weight;
                let t2 = t * t;
                let mut t2n = 1.0_f64;
                for val in out.iter_mut().take(n_max + 1) {
                    *val += w_exp * t2n;
                    t2n *= t2;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// High-resolution 128-panel Gauss-Legendre reference for testing all code paths.
    fn boys_ref_quad(n: usize, z: Complex64) -> Complex64 {
        let panels = 128;
        let h = 1.0 / (panels as f64);
        let half_h = 0.5 * h;
        let mut acc = Complex64::new(0.0, 0.0);
        for p in 0..panels {
            let mid = (p as f64 + 0.5) * h;
            for g in 0..8 {
                let dx = half_h * GL16_X[g];
                let w = half_h * GL16_W[g];
                for &t in &[mid - dx, mid + dx] {
                    acc += w * t.powi((2 * n) as i32) * (-z * t * t).exp();
                }
            }
        }
        acc
    }

    #[test]
    fn test_boys_at_zero_and_small() {
        let f0 = boys_complex_vec(8, Complex64::new(0.0, 0.0));
        for (n, val) in f0.iter().enumerate() {
            let exact = 1.0 / ((2 * n + 1) as f64);
            assert!((val.re - exact).abs() < 1e-15);
            assert!(val.im.abs() < 1e-15);
        }

        for &z in &[
            Complex64::new(1e-7, -3e-7),
            Complex64::new(0.8, 1.4),
            Complex64::new(-1.9, 0.7),
            Complex64::new(2.499, -0.1),
            Complex64::new(2.501, -0.1),
        ] {
            let vals = boys_complex_vec(8, z);
            for n in 0..=8 {
                let r = boys_ref_quad(n, z);
                let err = (vals[n] - r).norm() / r.norm().max(1.0);
                assert!(err < 1e-14, "n={n}, z={z}, got={}, ref={r}, err={err:e}", vals[n]);
            }
        }
    }

    #[test]
    fn test_boys_all_quadrants_and_seams() {
        let test_points = [
            Complex64::new(11.0, 0.0),
            Complex64::new(29.99, 5.0),
            Complex64::new(30.01, 5.0),
            Complex64::new(45.0, -35.0),
            Complex64::new(0.0, 22.0),
            Complex64::new(-0.01, 22.0),
            Complex64::new(-12.5, 8.3),
            Complex64::new(-35.0, 0.0),
            Complex64::new(-36.686_612_696_144_79, 0.0),
            Complex64::new(-45.0, 0.0),
            Complex64::new(-40.0, -25.0),
        ];
        for &z in &test_points {
            let vals = boys_complex_vec(10, z);
            for n in 0..=10 {
                let r = boys_ref_quad(n, z);
                let rel_err = (vals[n] - r).norm() / r.norm();
                assert!(
                    rel_err < 1e-13,
                    "Mismatch at n={n}, z={z}: got={}, ref={r}, rel_err={rel_err:e}",
                    vals[n]
                );
            }
        }
    }

    #[test]
    fn test_extreme_negative_real_no_overflow() {
        // At z = -2000 + 300i, unscaled exp(-z) = exp(2000) overflows IEEE-754 f64,
        // whereas boys_scaled_vec stays O(1/(2|z|)) with zero NaN/Inf!
        let z = Complex64::new(-2000.0, 300.0);
        let sb = boys_scaled_vec(6, z);
        assert_eq!(sb.shift, z);
        for (n, v) in sb.vals.iter().enumerate() {
            assert!(v.re.is_finite() && v.im.is_finite(), "Non-finite at n={n}: {v}");
            // Asymptotic check: e^z F_n(z) = -1/(2z) - (2n-1)/(4 z^2) + O(z^-3) as Re(z) -> -inf
            let asymp = -Complex64::new(1.0, 0.0) / (2.0 * z)
                - Complex64::new((2 * n) as f64 - 1.0, 0.0) / (4.0 * z * z);
            let rel = (*v - asymp).norm() / asymp.norm();
            assert!(rel < 5e-5, "Asymptotic mismatch at n={n}: got={v}, asymp={asymp}, rel={rel:e}");
        }
    }
}
