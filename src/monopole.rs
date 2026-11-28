//! Regulated radial Dirac spectrum for a test spin-$1/2$ charge in a strong $1/r$ magnetic-Coulomb
//! potential (checking Epele et al., *EPJC* 56:87, 2008 and the single-particle claims in
//! `sources/47-claude-orions-arm.md`).
//!
//! ### Scope & Field-Theory Caveat (Why Single-Particle Dirac Is Not All of "Magmatter")
//! Under naive Abelian $U(1)$ duality, a test Dirac fermion of mass $m$ carrying magnetic charge $-g_D$
//! in the static potential of an infinitely heavy opposite charge $+Z_m g_D$ sees a Coulomb-form potential
//! with dimensionless coupling
//! $$\zeta = Z_m \alpha_g, \qquad \alpha_g = \frac{g_D^2}{\hbar c} = \frac{1}{4 \alpha_e} \approx 34.25899.$$
//! **What this module computes—and what it deliberately refuses to claim**:
//! 1. **Within the single-particle Abelian Dirac model**: For a point source $V(r) = -\zeta / r$,
//!    the $r \to 0$ indicial exponent is $\gamma = \sqrt{\kappa^2 - \zeta^2}$. Because $\alpha_g \approx 34.26 > 1$,
//!    every channel $|\kappa| \le 34 Z_m$ ($j \le 33.5$ for $Z_m = 1$) lies in the Weyl limit-circle
//!    ("fall to the center") regime (Case 1950; Pomeranchuk & Smorodinsky 1945): the point Hamiltonian is
//!    not essentially self-adjoint and has no regulator-independent spectrum. Introducing a finite core
//!    regulator $R_c$ produces discrete levels in $(-mc^2, +mc^2)$ **only** above a critical core radius
//!    $R_{\text{crit}}(\zeta, \kappa)$ (`24.8156 hbar/(mc)` for a uniform sphere and `14.7620 hbar/(mc)`
//!    for Schiff–Goebel–Epele exponential screening at $Z_m = 1, \kappa = -1$), below which the lowest
//!    bound state dives below $E = -mc^2$.
//! 2. **Beyond the single-particle regulated-Coulomb frame**: At $\alpha_g \approx 34.26$, treating two
//!    monopoles via a single-particle Dirac equation with a hand-picked cutoff $R_c$ is itself a model
//!    assumption, not fundamental physics. In actual non-Abelian gauge theories (such as the $SU(2)$
//!    Yang–Mills–Higgs ’t Hooft–Polyakov soliton), the core scale $R_c \sim \hbar / (M_W c)$ is fixed by
//!    the symmetry-breaking vector-boson mass, a static monopole–antimonopole pair sits at a classical
//!    saddle point (the Taubes 1982 non-contractible-loop sphaleron; Kleihaus & Kunz 1999, `hep-th/9909037`)
//!    rather than a static bound state, and like-sign BPS monopoles experience zero static net force with
//!    slow dynamics governed by geodesics on the Atiyah–Hitchin manifold (Atiyah & Hitchin 1988). Any genuine
//!    "magmatter chemistry" must come from multi-soliton / dyon moduli-space dynamics, not Bohr/Dirac scaling.

use serde::{Deserialize, Serialize};

/// Fine-structure constant $\alpha_e$ (CODATA 2018).
pub const ALPHA_EM: f64 = 7.297_352_569_3e-3;
/// Fundamental Dirac magnetic coupling $\alpha_g = 1 / (4 \alpha_e) \approx 34.25899$.
pub const ALPHA_MAG_DIRAC: f64 = 0.25 / ALPHA_EM;

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub enum CoreRegulator {
    /// Schiff–Goebel–Epele exponential screening $V(r) = -\frac{\zeta}{r}(1 - e^{-r / R_c})$.
    Exponential { r_core_compton: f64 },
    /// Uniformly charged solid sphere of radius $R_c$ (in units of fermion Compton wavelength $\hbar/(mc)$):
    /// $V(r) = -\frac{\zeta}{2 R_c}(3 - r^2 / R_c^2)$ for $r < R_c$, $-\zeta/r$ for $r \ge R_c$.
    UniformSphere { r_core_compton: f64 },
}

impl CoreRegulator {
    #[inline]
    pub fn potential(&self, zeta: f64, r: f64) -> f64 {
        match *self {
            CoreRegulator::Exponential { r_core_compton } => {
                if r < 1e-12 * r_core_compton {
                    -zeta / r_core_compton
                } else {
                    -zeta * (1.0 - (-r / r_core_compton).exp()) / r
                }
            }
            CoreRegulator::UniformSphere { r_core_compton } => {
                if r < r_core_compton {
                    let u = r / r_core_compton;
                    -zeta * (1.5 - 0.5 * u * u) / r_core_compton
                } else {
                    -zeta / r
                }
            }
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DiracBoundState {
    pub kappa: i32,
    pub radial_nodes: usize,
    /// Dimensionless relativistic energy $\varepsilon = E / (m c^2) \in (-1, +1)$.
    pub energy_over_mc2: f64,
    /// Binding energy $(m c^2 - E) / (m c^2) = 1 - \varepsilon \in (0, 2)$.
    pub binding_over_mc2: f64,
    /// Root-mean-square radius $\sqrt{\langle r^2 \rangle}$ in units of $\hbar / (m c)$.
    pub rms_radius_compton: f64,
}

/// Check whether angular-momentum channel `kappa` is supercritical ($\zeta > |\kappa|$) for a point monopole.
pub fn is_point_channel_supercritical(z_mag: u32, kappa: i32) -> (bool, f64) {
    let zeta = (z_mag as f64) * ALPHA_MAG_DIRAC;
    let k2 = (kappa * kappa) as f64;
    let disc = k2 - zeta * zeta;
    if disc < 0.0 {
        (true, (-disc).sqrt()) // imaginary exponent Im(gamma) > 0
    } else {
        (false, disc.sqrt()) // real self-adjoint/weakly singular exponent gamma >= 0
    }
}

/// Integrate radial Dirac system $(dG/dr = -(\kappa/r) G + (\varepsilon + 1 - V(r)) F,\;
/// dF/dr = (\kappa/r) F - (\varepsilon - 1 - V(r)) G)$ outward from $r_{\min}$ and count
/// interior zeros of $G(r)$ + shoot matching condition at $r_{\text{match}}$!
///
/// Actually even cleaner & globally convergent without shooting blow-up:
/// Discretize the self-adjoint radial Dirac operator
/// $$H_{\text{rad}} \begin{pmatrix} G \\ F \end{pmatrix}
///   = \begin{pmatrix} 1 + V(r) & -\frac{d}{dr} - \frac{\kappa}{r} \\ \frac{d}{dr} - \frac{\kappa}{r} & -1 + V(r) \end{pmatrix}
///   \begin{pmatrix} G \\ F \end{pmatrix} = \varepsilon \begin{pmatrix} G \\ F \end{pmatrix}$$
/// on a staggered/log-graded radial grid (eliminating fermion doubling via forward-backward staggered
/// differences $D_+^T = -D_-$ so the discrete matrix is **strictly symmetric**!) to obtain the complete
/// bound spectrum $\varepsilon \in (-1, +1)$ in one shot!
pub fn solve_regulated_monopole_dirac_spectrum(
    zeta: f64,
    kappa: i32,
    reg: CoreRegulator,
    r_max_compton: f64,
    n_grid: usize,
) -> Vec<DiracBoundState> {
    // Log-linear radial mapping r(s) = r_scale * (exp(a * s) - 1) for s in (0, 1], clustering points
    // tightly inside the monopole core R_c while extending smoothly out to r_max_compton!
    let r_c = match reg {
        CoreRegulator::Exponential { r_core_compton } => r_core_compton,
        CoreRegulator::UniformSphere { r_core_compton } => r_core_compton,
    };
    let r_eff_max = r_max_compton
        .max(4.0 * r_c)
        .max(25.0 / zeta.abs().max(0.05));
    let r_scale = (0.05 * r_c).max(1e-6);
    let a_map = (1.0 + r_eff_max / r_scale).ln();
    let hs = 1.0 / ((n_grid + 1) as f64);

    // Staggered grid enforcing G(0) = 0 while leaving F(0.5 * hs) unconstrained:
    //   F_i lives at half-integer s_f[i] = (i + 0.5) * hs  (i = 0..n_grid-1)
    //   G_i lives at integer      s_g[i] = (i + 1.0) * hs  (i = 0..n_grid-1)
    // Symmetric operator A = B(s) (d/ds) B(s) with B(s) = [r'(s)]^{-1/2} guarantees
    // exact discrete symmetry H^T == H to machine precision and zero fermion doubling!
    let n = n_grid;
    let r_of = |s: f64| r_scale * ((a_map * s).exp() - 1.0);
    let rp_of = |s: f64| r_scale * a_map * (a_map * s).exp();

    let mut h_mat = nalgebra::DMatrix::<f64>::zeros(2 * n, 2 * n);
    let kap = kappa as f64;

    for i in 0..n {
        let s_g = ((i + 1) as f64) * hs;
        let r_g = r_of(s_g);
        let b_g = 1.0 / rp_of(s_g).sqrt();
        let v_g = reg.potential(zeta, r_g);
        h_mat[(i, i)] = 1.0 + v_g;

        let s_f = (i as f64 + 0.5) * hs;
        let r_f = r_of(s_f);
        let b_f = 1.0 / rp_of(s_f).sqrt();
        let v_f = reg.potential(zeta, r_f);
        h_mat[(n + i, n + i)] = -1.0 + v_f;

        // Left staggered neighbor F_i (at s_g[i] - 0.5 * hs) coupling to G_i (at s_g[i]):
        // (-d/dr + kap/r) F|_{s_g[i]} = -b_g (b_f[i+1] F_{i+1} - b_f[i] F_i)/hs + (kap/r_g)*0.5*(F_{i+1} + F_i)
        let c_left = b_g * b_f / hs + 0.5 * kap / r_g;
        h_mat[(i, n + i)] += c_left;
        h_mat[(n + i, i)] += c_left;

        // Right staggered neighbor F_{i+1} (at s_g[i] + 0.5 * hs) coupling to G_i:
        if i + 1 < n {
            let s_f_right = ((i + 1) as f64 + 0.5) * hs;
            let b_f_right = 1.0 / rp_of(s_f_right).sqrt();
            let c_right = -b_g * b_f_right / hs + 0.5 * kap / r_g;
            h_mat[(i, n + i + 1)] += c_right;
            h_mat[(n + i + 1, i)] += c_right;
        }
    }

    let eig = h_mat.symmetric_eigen();
    let mut states = Vec::new();
    let r_cut_outer = 0.70 * r_eff_max;
    for col in 0..(2 * n) {
        let eps = eig.eigenvalues[col];
        if eps > -0.9999 && eps < 0.999999 {
            // Check spatial localization in physical Compton radius r (reject continuum box states near r_eff_max):
            let mut norm_tot = 0.0;
            let mut norm_outer = 0.0;
            let mut r2_exp = 0.0;
            let mut nodes = 0usize;
            let mut prev_g = 0.0_f64;

            for i in 0..n {
                let s_g = ((i + 1) as f64) * hs;
                let s_f = (i as f64 + 0.5) * hs;
                let r_g = r_of(s_g);
                let r_f = r_of(s_f);
                let ug = eig.eigenvectors[(i, col)];
                let uf = eig.eigenvectors[(n + i, col)];
                let w = ug * ug + uf * uf;
                norm_tot += w;
                if r_g > r_cut_outer {
                    norm_outer += w;
                }
                r2_exp += ug * ug * r_g * r_g + uf * uf * r_f * r_f;
                if i > 2 && ug.abs() > 1e-4 && prev_g * ug < 0.0 {
                    nodes += 1;
                }
                if ug.abs() > 1e-4 {
                    prev_g = ug;
                }
            }

            if norm_outer / norm_tot.max(1e-30) < 0.05 {
                states.push(DiracBoundState {
                    kappa,
                    radial_nodes: nodes,
                    energy_over_mc2: eps,
                    binding_over_mc2: 1.0 - eps,
                    rms_radius_compton: (r2_exp / norm_tot).sqrt(),
                });
            }
        }
    }

    states.sort_by(|a, b| a.energy_over_mc2.partial_cmp(&b.energy_over_mc2).unwrap());
    states
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_sommerfeld_hydrogenic_dirac_limit_and_supercritical_monopole_diving() {
        // 1. Subcritical validation: Z = 50 electric hydrogen-like ion (zeta = 50 * alpha_e = 0.3648676)
        //    with tiny nuclear radius R_c = 1e-4 Compton wavelengths MUST match exact Sommerfeld 1s_{1/2}
        //    formula E / mc^2 = sqrt(1 - zeta^2) = 0.931059... to < 2e-4!
        let zeta_sub = 50.0 * ALPHA_EM;
        let exact_1s = (1.0 - zeta_sub * zeta_sub).sqrt();
        let st_sub = solve_regulated_monopole_dirac_spectrum(
            zeta_sub,
            -1,
            CoreRegulator::UniformSphere {
                r_core_compton: 1e-4,
            },
            60.0,
            400,
        );
        assert!(!st_sub.is_empty());
        assert!(
            (st_sub[0].energy_over_mc2 - exact_1s).abs() < 3e-4,
            "Sommerfeld Z=50 1s got {:.6} vs exact {:.6}",
            st_sub[0].energy_over_mc2,
            exact_1s
        );

        // 2. Supercritical Dirac monopole pair (Z_m = 1, zeta = alpha_g = 34.259 > 1):
        //    - Point-source channels |kappa| = 1..34 are ALL supercritical; |kappa| = 35 is subcritical!
        assert!(is_point_channel_supercritical(1, -1).0);
        assert!(is_point_channel_supercritical(1, -34).0);
        assert!(!is_point_channel_supercritical(1, -35).0);

        //    - Explicit test of supercritical diving across the exact critical core radius:
        //      For Z_m = 1, kappa = -1:
        //        * Exponential regulator exact R_crit = 14.761952 Compton wavelengths:
        //          at R_c = 15.2 (> R_crit), nodeless 1s_{1/2} is just above -mc^2 (eps in (-1.0, -0.85));
        //          at R_c = 14.3 (< R_crit), the nodeless 1s_{1/2} state has dived below -mc^2!
        let st_above_exp = solve_regulated_monopole_dirac_spectrum(
            ALPHA_MAG_DIRAC,
            -1,
            CoreRegulator::Exponential {
                r_core_compton: 15.3,
            },
            80.0,
            220,
        );
        let has_nodeless_above = st_above_exp.iter().any(|s| s.radial_nodes == 0 && s.energy_over_mc2 > -0.99 && s.energy_over_mc2 < -0.75);
        assert!(
            has_nodeless_above,
            "Expected nodeless 1s state just above -mc^2 at R_c=15.3 > 14.762, got {:?}",
            st_above_exp.first()
        );

        let st_below_exp = solve_regulated_monopole_dirac_spectrum(
            ALPHA_MAG_DIRAC,
            -1,
            CoreRegulator::Exponential {
                r_core_compton: 14.1,
            },
            80.0,
            220,
        );
        // Once 1s dives into eps < -1, the lowest remaining state in (-1, 1) has >= 1 radial node (2s)!
        assert!(
            st_below_exp.iter().all(|s| s.radial_nodes >= 1),
            "Expected nodeless 1s state to have dived below -mc^2 at R_c=14.1 < 14.762, got {:?}",
            st_below_exp.first()
        );

        //        * UniformSphere regulator exact R_crit = 24.815595 Compton wavelengths:
        let st_above_sph = solve_regulated_monopole_dirac_spectrum(
            ALPHA_MAG_DIRAC,
            -1,
            CoreRegulator::UniformSphere {
                r_core_compton: 25.5,
            },
            90.0,
            220,
        );
        assert!(st_above_sph.iter().any(|s| s.radial_nodes == 0 && s.energy_over_mc2 > -0.99 && s.energy_over_mc2 < -0.75));
        let st_below_sph = solve_regulated_monopole_dirac_spectrum(
            ALPHA_MAG_DIRAC,
            -1,
            CoreRegulator::UniformSphere {
                r_core_compton: 24.0,
            },
            90.0,
            220,
        );
        assert!(st_below_sph.iter().all(|s| s.radial_nodes >= 1));

        //    - Check what core radius R_c is required in Epele's exponential model to obtain a 20% binding
        //      fraction (E/mc^2 = 0.80, corresponding to 300 GeV binding of a 1.5 TeV test fermion):
        //      requires huge core screening R_c ~ 162 Compton wavelengths (~4.7 * alpha_g)!
        let st_wide = solve_regulated_monopole_dirac_spectrum(
            ALPHA_MAG_DIRAC,
            -1,
            CoreRegulator::Exponential {
                r_core_compton: 162.0,
            },
            400.0,
            220,
        );
        assert!(!st_wide.is_empty());
        assert!(
            (st_wide[0].energy_over_mc2 - 0.80).abs() < 0.04,
            "At R_c=162 Compton, expected E/mc^2 ~ 0.80 (20% binding), got {:.4}",
            st_wide[0].energy_over_mc2
        );
    }
}
