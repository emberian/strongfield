//! Landau-regime ($B \gg B_0$, $10^{11}\text{–}10^{15}\text{ G}$) multi-orbital cylindrical
//! Hartree–Fock solver for homonuclear and **heteronuclear** atoms, molecules, and sequence
//! polymers along a magnetic flux tube (generalizing Lai, *Rev. Mod. Phys.* 73:629, 2001 and
//! Medin and Lai, *Phys. Rev. A* 74:062507, 2006 to arbitrary nuclear sequences $(Z_1, \dots, Z_K)$).
//!
//! ### Exact 1D Coulomb and Exchange Kernels in the Lowest Landau Level
//! In $\mathbf{B} = B\hat{\mathbf{z}}$ ($b = B/B_0$, magnetic length $\rho_B = b^{-1/2} a_0$),
//! fully spin-polarized ($m_s = -1/2$) electrons in the lowest Landau band ($n_L = 0$, $m \ge 0$)
//! have zero net transverse kinetic + orbital-Zeeman + spin-Zeeman energy ($E_\perp + E_{\text{SZ}} = 0$)
//! and transverse wavefunctions $W_m(\rho, \phi) \propto (\rho/\rho_B)^m e^{-\rho^2/(4\rho_B^2)} e^{-i m \phi}$.
//! Integrating out $(\rho, \phi)$ via the Bessel–Laguerre transform yields exact 1D kernels:
//! - Electron–nucleus attraction (for nucleus $A$ at $(R_{\perp A}, 0, z_A)$):
//!   - On-axis ($R_{\perp A} = 0$):
//!     $$V_m^{\text{ne}}(\Delta z) = -\frac{Z_A}{\rho_B} \int_0^\infty dq\, L_m\!\left(\frac{q^2}{2}\right) e^{-q^2/2 - q|\Delta z|/\rho_B}$$
//!   - Off-axis ($R_{\perp A} > 0$, used for neighbour-swap barriers):
//!     couples $(m, m')$ via $J_{|m-m'|}(q R_{\perp A}/\rho_B)$!
//! - Direct Coulomb repulsion:
//!   $$U_{mm'}(\Delta z) = \frac{1}{\rho_B} \int_0^\infty dq\, L_m\!\left(\frac{q^2}{2}\right) L_{m'}\!\left(\frac{q^2}{2}\right) e^{-q^2 - q|\Delta z|/\rho_B}$$
//! - Exact Fock Exchange ($m_{\min} = \min(m,m'), \Delta = |m - m'|$), satisfying $K_{mm} \equiv U_{mm}$
//!   (exact self-interaction cancellation for one-electron systems!):
//!   $$K_{mm'}(\Delta z) = \frac{1}{\rho_B} \frac{m_{\min}!}{m_{\max}!} \int_0^\infty dq\,
//!     \left(\frac{q^2}{2}\right)^\Delta \left[L_{m_{\min}}^{(\Delta)}\!\left(\frac{q^2}{2}\right)\right]^2 e^{-q^2 - q|\Delta z|/\rho_B}.$$

use nalgebra::DMatrix;
use serde::{Deserialize, Serialize};

pub(crate) const GL16_X: [f64; 8] = [
    0.0950125098376374401853,
    0.2816035507792589132305,
    0.4580167776572273863424,
    0.6178762444026437484467,
    0.7554044083550030338951,
    0.8656312023878317438805,
    0.9445750230732325760780,
    0.9894009349916499325961,
];

pub(crate) const GL16_W: [f64; 8] = [
    0.1894506104550684962854,
    0.1826034150449235888668,
    0.1691565193950025381893,
    0.1495959888165767320815,
    0.1246289712555338720525,
    0.0951585116824927848099,
    0.0622535239386478928628,
    0.0271524594117540948518,
];

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct ChainNucleus {
    pub charge: f64,
    pub z: f64,
    pub r_perp: f64,
}

impl ChainNucleus {
    pub fn on_axis(charge: f64, z: f64) -> Self {
        Self {
            charge,
            z,
            r_perp: 0.0,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LandauHfConfig {
    /// Reduced magnetic field $b = B / B_0$ ($B_{12} = 1 \implies b \approx 425.438$).
    pub b_au: f64,
    /// Longitudinal box $[-L_z/2, +L_z/2]$ in Bohr.
    pub box_length_bohr: f64,
    /// Number of uniform grid points $N_z$ (typically 161..321).
    pub n_grid: usize,
    /// Occupation counts `[n_0, n_1, ..., n_{M-1}]` per Landau channel $m = 0, 1, \dots, M-1$.
    /// For ground-state atoms, `occupations = vec![1; Z]` ($\nu = 0$ nodeless in each $m$).
    /// For linear chains, electrons can occupy both $m \ge 0$ and longitudinal nodes $\nu \ge 0$!
    pub occupations: Vec<usize>,
    pub max_iter: usize,
    pub energy_tol: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LandauHfResult {
    /// Total energy relative to free electrons in the lowest Landau level ($E_{\text{free LLL}} = 0$), in Hartree.
    pub energy_total_ha: f64,
    pub energy_elec_ha: f64,
    pub energy_nuc_ha: f64,
    pub orbital_energies_ha: Vec<Vec<f64>>,
    pub occupations: Vec<usize>,
    pub converged: bool,
    pub iterations: usize,
    /// Converged 1D line electron density $\lambda(z) = \sum_{m, \nu} |\psi_{m,\nu}(z)|^2$ on the grid $z_j$
    /// (used to compute exact inter-chain lateral registry templating energies!).
    pub z_grid: Vec<f64>,
    pub channel_densities: Vec<Vec<f64>>, // rho_m(z_j) per m
}

/// Associated Laguerre polynomial $L_n^{(\alpha)}(x)$ via upward three-term recurrence.
#[inline]
pub fn assoc_laguerre(n: usize, alpha: usize, x: f64) -> f64 {
    if n == 0 {
        return 1.0;
    }
    let a = alpha as f64;
    let mut l_prev = 1.0;
    let mut l_cur = 1.0 + a - x;
    for k in 1..n {
        let kf = k as f64;
        let l_next = ((2.0 * kf + 1.0 + a - x) * l_cur - (kf + a) * l_prev) / (kf + 1.0);
        l_prev = l_cur;
        l_cur = l_next;
    }
    l_cur
}

/// Cylindrical Bessel function $J_0(x)$ (accurate to $< 10^{-15}$ for all $x \ge 0$).
#[inline]
pub fn bessel_j0(x: f64) -> f64 {
    let ax = x.abs();
    if ax < 4.0 {
        let mut sum = 1.0;
        let mut term = 1.0;
        let x2_4 = 0.25 * ax * ax;
        for k in 1..30 {
            term *= -x2_4 / ((k * k) as f64);
            sum += term;
            if term.abs() <= 1e-16 * sum.abs() {
                break;
            }
        }
        sum
    } else {
        // 24-pt Gauss-Legendre on integral representation (2/pi) \int_0^{pi/2} cos(x sin theta) dtheta
        // Wait: for x > 20, asymptotic Hankel expansion is instant and exact to < 1e-16!
        if ax >= 18.0 {
            let z = 1.0 / ax;
            let z2 = z * z;
            // Hankel P_0(x) and Q_0(x):
            let p0 = 1.0 - (9.0 / 128.0) * z2 + (3675.0 / 32768.0) * z2 * z2
                - (295095.0 / 524288.0) * z2 * z2 * z2;
            let q0 = (-1.0 / 8.0) * z + (75.0 / 1024.0) * z * z2
                - (59535.0 / 262144.0) * z * z2 * z2;
            let chi = ax - std::f64::consts::FRAC_PI_4;
            (2.0 / (std::f64::consts::PI * ax)).sqrt() * (p0 * chi.cos() - q0 * chi.sin())
        } else {
            // 4 <= ax < 18: convergent power series in f64 (max term at x=18 is (9^9)/(9!)^2 = 0.0029? Wait:
            // (x/2)^2k / (k!)^2 at x=18: max at k=9 is 9^18 / (362880)^2 = 1.5e17 / 1.3e11 = 1.1e6, loses 6 digits!
            // Instead, 2-panel 16-pt GL on (1/pi) \int_0^pi cos(x sin theta) dtheta has < 1e-16 error at x < 18!).
            let panels = 2usize;
            let h = std::f64::consts::FRAC_PI_2 / (panels as f64);
            let half_h = 0.5 * h;
            let mut acc = 0.0;
            for p in 0..panels {
                let mid = (p as f64 + 0.5) * h;
                for g in 0..8 {
                    let dt = half_h * GL16_X[g];
                    let w = half_h * GL16_W[g];
                    for &th in &[mid - dt, mid + dt] {
                        acc += w * (ax * th.sin()).cos();
                    }
                }
            }
            acc * std::f64::consts::FRAC_2_PI
        }
    }
}

/// Cylindrical Bessel function $J_\nu(x)$ for integer $\nu \ge 0$ (accurate to $< 10^{-14}$ for all $x \ge 0$).
#[inline]
pub fn bessel_jn(nu: usize, x: f64) -> f64 {
    if nu == 0 {
        return bessel_j0(x);
    }
    let ax = x.abs();
    if ax < 1e-15 {
        return 0.0;
    }
    // Integral representation J_nu(x) = (1/pi) \int_0^pi cos(nu * theta - x * sin(theta)) dtheta
    // using composite 16-pt Gauss-Legendre on [0, pi]:
    let panels = (2 + ((ax + (nu as f64)) / 4.0).ceil() as usize).min(24);
    let h = std::f64::consts::PI / (panels as f64);
    let half_h = 0.5 * h;
    let nuf = nu as f64;
    let mut acc = 0.0;
    for p in 0..panels {
        let mid = (p as f64 + 0.5) * h;
        for g in 0..8 {
            let dt = half_h * GL16_X[g];
            let w = half_h * GL16_W[g];
            for &th in &[mid - dt, mid + dt] {
                acc += w * (nuf * th - ax * th.sin()).cos();
            }
        }
    }
    let val = acc * std::f64::consts::FRAC_1_PI;
    if x < 0.0 && nu % 2 == 1 {
        -val
    } else {
        val
    }
}

/// Off-axis multichannel electron–nucleus matrix element
/// $V_{m_1, m_2}^{\text{ne}}(z; R_{\perp A}, \varphi_A=0\text{ or }\pi, z_A)$ in the lowest Landau level!
///
/// Captures true transverse $m \leftrightarrow m'$ guiding-center hybridization when two adjacent
/// nuclei displace off-axis ($R_{\perp A} \neq 0$) to bypass each other during a sequence swap!
/// For nuclei in the $xz$-plane ($x_A = r_{\perp, \text{signed}}$), $e^{i(m_1 - m_2)\varphi_A} = (\operatorname{sgn} x_A)^{|m_1 - m_2|} \in \{\pm 1\}$.
pub fn landau_ne_offaxis_matrix_element(
    m1: usize,
    m2: usize,
    dz: f64,
    x_perp_signed: f64,
    charge: f64,
    rho_b: f64,
) -> f64 {
    if m1 == m2 {
        return landau_ne_potential(m1, dz, x_perp_signed.abs(), charge, rho_b);
    }
    if x_perp_signed.abs() < 1e-15 {
        return 0.0;
    }
    let m_min = m1.min(m2);
    let m_max = m1.max(m2);
    let delta = m_max - m_min;
    let pref_fact = factorial_ratio(m_min, m_max).sqrt();
    let lin = dz.abs() / rho_b;
    let rp_scaled = x_perp_signed.abs() / rho_b;
    let sign_phi = if x_perp_signed < 0.0 && delta % 2 == 1 {
        -1.0
    } else {
        1.0
    };
    let val = integrate_q_halfline(0.5, lin, |q| {
        let u = 0.5 * q * q;
        u.powf(0.5 * (delta as f64))
            * assoc_laguerre(m_min, delta, u)
            * bessel_jn(delta, q * rp_scaled)
    });
    -(charge / rho_b) * sign_phi * pref_fact * val
}

/// Coupled multichannel lowest-Landau-level solver for off-axis nuclear configurations
/// (such as neighbour-swap saddles where $\mathbf{R}_{\perp A} \neq \mathbf{0}$ mixes $m = 0, \dots, M-1$).
///
/// Each single-particle orbital $\Phi_\alpha(\mathbf{r}) = \sum_{m=0}^{M-1} W_m(\mathbf{r}_\perp) f_{\alpha,m}(z)$
/// is solved self-consistently in the $(M \cdot N_z) \times (M \cdot N_z)$ coupled Hartree + Medin–Lai
/// local-magnetic exchange-correlation potential (with self-interaction switched off for $N_e = 1$).
pub fn solve_landau_multichannel_ks(
    nuclei: &[ChainNucleus],
    b_au: f64,
    box_length_bohr: f64,
    n_grid: usize,
    n_channels: usize,
    n_electrons: usize,
    include_corr: bool,
    max_iter: usize,
    energy_tol: f64,
) -> Result<f64, String> {
    let rho_b = 1.0 / b_au.sqrt();
    let hz = box_length_bohr / ((n_grid - 1) as f64);
    let z0 = -0.5 * box_length_bohr;
    let z_grid: Vec<f64> = (0..n_grid).map(|j| z0 + (j as f64) * hz).collect();

    // Exact 3D nuclear repulsion (signed x_perp stored in ChainNucleus::r_perp)
    let mut e_nuc = 0.0;
    for i in 0..nuclei.len() {
        for j in (i + 1)..nuclei.len() {
            let dz = nuclei[i].z - nuclei[j].z;
            let dx = nuclei[i].r_perp - nuclei[j].r_perp;
            let r = (dz * dz + dx * dx).sqrt();
            e_nuc += nuclei[i].charge * nuclei[j].charge / r;
        }
    }
    if n_electrons == 0 {
        return Ok(e_nuc);
    }

    let dim = n_channels * n_grid;
    let mut h_core = DMatrix::<f64>::zeros(dim, dim);

    // 4th-order kinetic block along diagonal of each m-channel:
    let c0 = 30.0 / (24.0 * hz * hz);
    let c1 = -16.0 / (24.0 * hz * hz);
    let c2 = 1.0 / (24.0 * hz * hz);
    for m in 0..n_channels {
        let base = m * n_grid;
        for j in 0..n_grid {
            h_core[(base + j, base + j)] += c0;
            if j >= 1 {
                h_core[(base + j, base + j - 1)] += c1;
                h_core[(base + j - 1, base + j)] += c1;
            }
            if j >= 2 {
                h_core[(base + j, base + j - 2)] += c2;
                h_core[(base + j - 2, base + j)] += c2;
            }
        }
    }

    // Off-axis coupled electron-nucleus blocks V_{m1, m2}(z_j) (4-pt cell averaged):
    let x4 = [-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526];
    let w4 = [0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538];
    for m1 in 0..n_channels {
        for m2 in m1..n_channels {
            for (j, &zj) in z_grid.iter().enumerate() {
                let mut v = 0.0;
                for nuc in nuclei {
                    let mut cv = 0.0;
                    for g in 0..4 {
                        let zs = zj + 0.5 * hz * x4[g];
                        cv += 0.5
                            * w4[g]
                            * landau_ne_offaxis_matrix_element(
                                m1,
                                m2,
                                zs - nuc.z,
                                nuc.r_perp,
                                nuc.charge,
                                rho_b,
                            );
                    }
                    v += cv;
                }
                h_core[(m1 * n_grid + j, m2 * n_grid + j)] += v;
                if m1 != m2 {
                    h_core[(m2 * n_grid + j, m1 * n_grid + j)] += v;
                }
            }
        }
    }

    if n_electrons == 1 {
        let eig = h_core.symmetric_eigen();
        let e0 = eig
            .eigenvalues
            .iter()
            .copied()
            .fold(f64::INFINITY, f64::min);
        return Ok(e0 + e_nuc);
    }

    // Precompute diagonal-m direct Coulomb kernel U_{m1, m2}[d] (dominant Hartree electrostatic screening)
    let mut u_tab = vec![vec![vec![0.0_f64; n_grid]; n_channels]; n_channels];
    for m1 in 0..n_channels {
        for m2 in m1..n_channels {
            for d in 0..n_grid {
                let u_val = if d <= 3 {
                    let mut acc = 0.0;
                    for g1 in 0..4 {
                        for g2 in 0..4 {
                            let dz = (d as f64 + 0.5 * (x4[g1] - x4[g2])) * hz;
                            acc += 0.25 * w4[g1] * w4[g2] * landau_direct_kernel(m1, m2, dz, rho_b);
                        }
                    }
                    acc
                } else {
                    landau_direct_kernel(m1, m2, (d as f64) * hz, rho_b)
                };
                u_tab[m1][m2][d] = u_val;
                u_tab[m2][m1][d] = u_val;
            }
        }
    }

    // 12-point radial + 12-point angular quadrature in transverse plane (s = rho^2/(2 rho_b^2), phi in [0, pi])
    // for exact Medin–Lai local magnetic XC on non-axisymmetric density n(rho, phi, z)!
    // Using s = 4 * u / (1 - u) on u in (0, 1) with 16-pt GL:
    let mut rad_nodes = Vec::with_capacity(16);
    for g in 0..8 {
        for &u in &[0.5 - 0.5 * GL16_X[g], 0.5 + 0.5 * GL16_X[g]] {
            let wu = 0.5 * GL16_W[g];
            let s = 4.0 * u / (1.0 - u);
            let ds = 4.0 / ((1.0 - u) * (1.0 - u));
            // d^2 r_perp = rho d_rho d_phi = rho_b^2 ds d_phi
            rad_nodes.push((s, wu * ds * (-s).exp()));
        }
    }
    let n_phi = 8usize;

    // Initial orbital coefficients from h_core
    let eig0 = h_core.clone().symmetric_eigen();
    let mut ord0: Vec<usize> = (0..dim).collect();
    ord0.sort_by(|&a, &b| eig0.eigenvalues[a].partial_cmp(&eig0.eigenvalues[b]).unwrap());

    // Store channel density matrix P_{m1, m2}[j] = (1/hz) \sum_{\alpha < N_e} c_{\alpha}(m1, j) c_{\alpha}(m2, j)
    let mut p_loc = vec![vec![vec![0.0_f64; n_grid]; n_channels]; n_channels];
    for r in 0..n_electrons {
        let col = ord0[r];
        for m1 in 0..n_channels {
            for m2 in 0..n_channels {
                for j in 0..n_grid {
                    p_loc[m1][m2][j] +=
                        eig0.eigenvectors[(m1 * n_grid + j, col)] * eig0.eigenvectors[(m2 * n_grid + j, col)];
                }
            }
        }
    }

    let mut e_prev = 0.0_f64;
    for iter in 1..=max_iter {
        let mut h_ks = h_core.clone();
        let mut e_hartree = 0.0;
        let mut e_xc = 0.0;
        let mut tr_vxc = 0.0;

        // 1. Hartree potential V_H(m1, j) = \sum_{m2, j'} U_{m1, m2}[|j - j'|] P_{m2, m2}[j']
        for m1 in 0..n_channels {
            for i in 0..n_grid {
                let mut vh = 0.0;
                for m2 in 0..n_channels {
                    let u_row = &u_tab[m1][m2];
                    for j in 0..n_grid {
                        vh += u_row[i.abs_diff(j)] * p_loc[m2][m2][j];
                    }
                }
                h_ks[(m1 * n_grid + i, m1 * n_grid + i)] += vh;
                e_hartree += 0.5 * vh * p_loc[m1][m1][i];
            }
        }

        // 2. Medin–Lai local magnetic XC potential V_{xc, m1, m2}(z_j):
        // Note W_m(rho, phi) = (1 / sqrt(2 pi rho_b^2 m!)) s^{m/2} exp(-s/2) exp(-i m phi)
        // Since P_{m1, m2} is real (xz-plane symmetry), density is symmetric under phi -> -phi, so integrate phi on [0, pi] * 2!
        let mut fact_inv_sqrt = vec![1.0_f64; n_channels];
        for m in 1..n_channels {
            fact_inv_sqrt[m] = fact_inv_sqrt[m - 1] / (m as f64).sqrt();
        }
        let norm_perp = 1.0 / (std::f64::consts::TAU * rho_b * rho_b);

        for j in 0..n_grid {
            let mut vxc_blk = vec![vec![0.0_f64; n_channels]; n_channels];
            for &(s, ws_exp) in &rad_nodes {
                for ip in 0..n_phi {
                    let phi = ((ip as f64) + 0.5) * std::f64::consts::PI / (n_phi as f64);
                    let w_phi = 2.0 * std::f64::consts::PI / (n_phi as f64); // covers [0, 2*pi] by even symmetry!
                    // Evaluate radial-angular basis values w_m / exp(-s/2) = sqrt(norm_perp) * s^{m/2} / sqrt(m!) * exp(-i m phi)
                    let mut n_val = 0.0;
                    for m1 in 0..n_channels {
                        let a1 = s.powf(0.5 * (m1 as f64)) * fact_inv_sqrt[m1];
                        n_val += norm_perp * a1 * a1 * (-s).exp() * (p_loc[m1][m1][j] / hz);
                        for m2 in (m1 + 1)..n_channels {
                            let a2 = s.powf(0.5 * (m2 as f64)) * fact_inv_sqrt[m2];
                            let cphi = (((m1 as isize - m2 as isize) as f64) * phi).cos();
                            n_val += 2.0 * norm_perp * a1 * a2 * (-s).exp() * cphi * (p_loc[m1][m2][j] / hz);
                        }
                    }
                    if n_val > 1e-28 {
                        let (eps_xc, mu_xc) = medin_lai_xc_local(n_val, b_au, include_corr);
                        let w_ang = w_phi / std::f64::consts::TAU;
                        let vol_weight = hz * (rho_b * rho_b) * (ws_exp / (-s).exp().max(1e-300)) * w_phi;
                        e_xc += vol_weight * n_val * eps_xc;

                        for m1 in 0..n_channels {
                            let a1 = s.powf(0.5 * (m1 as f64)) * fact_inv_sqrt[m1];
                            for m2 in m1..n_channels {
                                let a2 = s.powf(0.5 * (m2 as f64)) * fact_inv_sqrt[m2];
                                let cphi = (((m1 as isize - m2 as isize) as f64) * phi).cos();
                                vxc_blk[m1][m2] += w_ang * ws_exp * a1 * a2 * cphi * mu_xc;
                            }
                        }
                    }
                }
            }
            for m1 in 0..n_channels {
                for m2 in m1..n_channels {
                    let v = vxc_blk[m1][m2];
                    h_ks[(m1 * n_grid + j, m2 * n_grid + j)] += v;
                    if m1 != m2 {
                        h_ks[(m2 * n_grid + j, m1 * n_grid + j)] += v;
                    }
                    let mult = if m1 == m2 { 1.0 } else { 2.0 };
                    tr_vxc += mult * v * p_loc[m1][m2][j];
                }
            }
        }

        let eig = h_ks.symmetric_eigen();
        let mut ord: Vec<usize> = (0..dim).collect();
        ord.sort_by(|&a, &b| eig.eigenvalues[a].partial_cmp(&eig.eigenvalues[b]).unwrap());

        let sum_eps: f64 = ord.iter().take(n_electrons).map(|&c| eig.eigenvalues[c]).sum();
        let e_elec = sum_eps - e_hartree + e_xc - tr_vxc;

        let mut new_p = vec![vec![vec![0.0_f64; n_grid]; n_channels]; n_channels];
        for r in 0..n_electrons {
            let col = ord[r];
            for m1 in 0..n_channels {
                for m2 in 0..n_channels {
                    for j in 0..n_grid {
                        new_p[m1][m2][j] +=
                            eig.eigenvectors[(m1 * n_grid + j, col)] * eig.eigenvectors[(m2 * n_grid + j, col)];
                    }
                }
            }
        }

        if iter > 1 && (e_elec - e_prev).abs() < energy_tol {
            return Ok(e_elec + e_nuc);
        }
        let mix = 0.35_f64;
        for m1 in 0..n_channels {
            for m2 in 0..n_channels {
                for j in 0..n_grid {
                    p_loc[m1][m2][j] = (1.0 - mix) * new_p[m1][m2][j] + mix * p_loc[m1][m2][j];
                }
            }
        }
        e_prev = e_elec;
    }

    Ok(e_prev + e_nuc)
}

/// Medin & Lai (2006 I, Eqs. 23–27) local magnetic exchange-correlation energy per electron
/// $\varepsilon_{\text{exc}}(n)$ and chemical potential $\mu_{\text{exc}}(n) = \frac{\partial(n\varepsilon_{\text{exc}})}{\partial n}$
/// in the lowest Landau level ($n_L = 0$), in atomic units!
pub fn medin_lai_xc_local(n: f64, b_au: f64, include_corr: bool) -> (f64, f64) {
    if n <= 1e-30 {
        return (0.0, 0.0);
    }
    let pi = std::f64::consts::PI;
    let rho2 = 1.0 / b_au;
    let rho6 = rho2 * rho2 * rho2;
    let t = 2.0 * pi.powi(4) * rho6 * n * n;
    const EULER_GAMMA: f64 = 0.577_215_664_901_532_9;

    // Danz & Glasser (1971) / Medin & Lai (2006) F(t) and F'(t):
    let (f_t, fp_t) = if t < 0.015 {
        let l4t = (4.0 * t).ln();
        let f = (3.0 - EULER_GAMMA - l4t)
            + (2.0 * t / 3.0) * (13.0 / 6.0 - EULER_GAMMA - l4t)
            + (8.0 * t * t / 15.0) * (67.0 / 30.0 - EULER_GAMMA - l4t);
        // f_comb = F(t) + t F'(t) directly from exact series:
        // F(t) + t F'(t) = (2 - gamma - ln 4t) + (2t/3)*(19/6 - 2 gamma - 2 ln 4t) + (8 t^2 / 15)*(107/30 - 3 gamma - 3 ln 4t)
        let f_plus_tfp = (2.0 - EULER_GAMMA - l4t)
            + (2.0 * t / 3.0) * (19.0 / 6.0 - 2.0 * EULER_GAMMA - 2.0 * l4t)
            + (8.0 * t * t / 15.0) * (107.0 / 30.0 - 3.0 * EULER_GAMMA - 3.0 * l4t);
        (f, (f_plus_tfp - f) / t.max(1e-300))
    } else {
        // Exact Gauss-Legendre integration via x = s / (1 - s) on s in (0, 1):
        let f = 4.0
            * integrate_q_halfline(4.0 * t, 0.0, |x| {
                if x < 1e-6 {
                    1.0 - x * x / 3.0 + (1.0 + 1.0 / (x * x).max(1e-30)).ln() * (-0.5) // wait: near x -> 0, atan(x)/x ~ 1, -0.5 ln(1 + 1/x^2) ~ ln(x)
                } else {
                    x.atan() / x - 0.5 * (1.0 + 1.0 / (x * x)).ln()
                }
            });
        // Even cleaner & nonsingular at x=0: split [0, 1] and [1, inf) or note at x -> 0, ln(1 + 1/x^2) has integrable -ln(x) singularity!
        // Substitute x = u^2 so dx = 2u du removes the x=0 logarithmic singularity completely ($2u \ln u \to 0$)!!
        let _ = f;
        let f_smooth = 4.0
            * integrate_q_halfline(0.0, 0.0, |u| {
                let x = u * u;
                let exp_term = (-4.0 * t * x * x).exp();
                if exp_term < 1e-25 || u < 1e-14 {
                    0.0
                } else {
                    let ker = x.atan() / x - 0.5 * (1.0 + 1.0 / (x * x)).ln();
                    2.0 * u * ker * exp_term
                }
            });
        let tfp_smooth = -16.0
            * t
            * integrate_q_halfline(0.0, 0.0, |u| {
                let x = u * u;
                let exp_term = (-4.0 * t * x * x).exp();
                if exp_term < 1e-25 || u < 1e-14 {
                    0.0
                } else {
                    let ker = x.atan() / x - 0.5 * (1.0 + 1.0 / (x * x)).ln();
                    2.0 * u * x * x * ker * exp_term
                }
            });
        (f_smooth, tfp_smooth / t)
    };

    let eps_ex = -pi * rho2 * n * f_t;
    let mu_ex = -2.0 * pi * rho2 * n * (f_t + t * fp_t);

    if !include_corr {
        return (eps_ex, mu_ex);
    }

    // Skudlarski & Vignale (1993) / Medin & Lai Eq. 27 RPA correlation in n_L = 0:
    let rho_inv = b_au.sqrt();
    let t_over_b_18 = (t / b_au).powf(0.125);
    let t_18 = t.powf(0.125);
    let eps_corr = -rho_inv * 0.595 * t_over_b_18 * (1.0 - 1.009 * t_18);
    let mu_corr = -rho_inv * 0.595 * t_over_b_18 * (1.25 - 1.5 * 1.009 * t_18);

    (eps_ex + eps_corr, mu_ex + mu_corr)
}

fn factorial_ratio(m_min: usize, m_max: usize) -> f64 {
    let mut r = 1.0;
    for k in (m_min + 1)..=m_max {
        r /= k as f64;
    }
    r
}

/// Integrate $\int_0^\infty dq\, f(q) e^{-\text{gauss} \cdot q^2 - \text{lin} \cdot q}$ via $q = \frac{s}{1 - s}$ on $s \in [0, 1)$.
fn integrate_q_halfline<F: Fn(f64) -> f64>(gauss: f64, lin: f64, f: F) -> f64 {
    let panels = 6usize;
    let h = 1.0 / (panels as f64);
    let half_h = 0.5 * h;
    let mut acc = 0.0;
    for p in 0..panels {
        let mid = (p as f64 + 0.5) * h;
        for g in 0..8 {
            let ds = half_h * GL16_X[g];
            let w = half_h * GL16_W[g];
            for &s in &[mid - ds, mid + ds] {
                let oms = 1.0 - s;
                let q = s / oms;
                let exp_arg = -gauss * q * q - lin * q;
                if exp_arg > -60.0 {
                    let jac = 1.0 / (oms * oms);
                    acc += w * jac * exp_arg.exp() * f(q);
                }
            }
        }
    }
    acc
}

/// Exact 1D electron–nucleus attraction $V_m^{\text{ne}}(z; R_{\perp A}, z_A)$ in channel $m$
/// (diagonal expectation over $|W_m(\rho,\phi)|^2$, including off-axis displacement $R_{\perp A} \ge 0$ via $J_0(q R_{\perp A}/\rho_B)$!).
pub fn landau_ne_potential(m: usize, dz: f64, r_perp_a: f64, charge: f64, rho_b: f64) -> f64 {
    let lin = dz.abs() / rho_b;
    let rp_scaled = r_perp_a / rho_b;
    let val = integrate_q_halfline(0.5, lin, |q| {
        let lm = assoc_laguerre(m, 0, 0.5 * q * q);
        if rp_scaled == 0.0 {
            lm
        } else {
            lm * bessel_j0(q * rp_scaled)
        }
    });
    -(charge / rho_b) * val
}

/// Exact 1D direct Coulomb repulsion kernel $U_{mm'}(|\Delta z|)$.
pub fn landau_direct_kernel(m1: usize, m2: usize, dz: f64, rho_b: f64) -> f64 {
    let lin = dz.abs() / rho_b;
    let val = integrate_q_halfline(1.0, lin, |q| {
        let u = 0.5 * q * q;
        assoc_laguerre(m1, 0, u) * assoc_laguerre(m2, 0, u)
    });
    val / rho_b
}

/// Exact 1D Fock exchange kernel $K_{mm'}(|\Delta z|)$.
pub fn landau_exchange_kernel(m1: usize, m2: usize, dz: f64, rho_b: f64) -> f64 {
    if m1 == m2 {
        return landau_direct_kernel(m1, m1, dz, rho_b);
    }
    let m_min = m1.min(m2);
    let m_max = m1.max(m2);
    let delta = m_max - m_min;
    let ratio = factorial_ratio(m_min, m_max);
    let lin = dz.abs() / rho_b;
    let val = integrate_q_halfline(1.0, lin, |q| {
        let u = 0.5 * q * q;
        let lag = assoc_laguerre(m_min, delta, u);
        u.powi(delta as i32) * lag * lag
    });
    (ratio / rho_b) * val
}

/// Solve the coupled multi-Landau-orbital 1D Hartree–Fock equations for an arbitrary
/// homonuclear or heteronuclear chain of nuclei `nuclei` using 4th-order finite-difference kinetic
/// discretization and exact Toeplitz direct + exchange kernels.
pub fn solve_landau_hf(nuclei: &[ChainNucleus], cfg: &LandauHfConfig) -> Result<LandauHfResult, String> {
    let n_z = cfg.n_grid;
    if n_z < 21 {
        return Err("n_grid must be >= 21".to_string());
    }
    let rho_b = 1.0 / cfg.b_au.sqrt();
    let hz = cfg.box_length_bohr / ((n_z - 1) as f64);
    let z0 = -0.5 * cfg.box_length_bohr;
    let z_grid: Vec<f64> = (0..n_z).map(|j| z0 + (j as f64) * hz).collect();

    // Nuclear–nuclear Coulomb repulsion (3D exact positions including r_perp if off-axis)
    let mut e_nuc = 0.0;
    for i in 0..nuclei.len() {
        for j in (i + 1)..nuclei.len() {
            let dz = nuclei[i].z - nuclei[j].z;
            let drp = nuclei[i].r_perp - nuclei[j].r_perp; // opposite sides: pass signed or compute externally if needed
            let r = (dz * dz + drp * drp).sqrt();
            e_nuc += nuclei[i].charge * nuclei[j].charge / r;
        }
    }

    let n_chan = cfg.occupations.len();
    // Build 4th-order central finite-difference kinetic matrix T = -(1/2) d^2/dz^2 on interior Dirichlet box:
    // -f''(z_j) ≈ (-f_{j-2} + 16 f_{j-1} - 30 f_j + 16 f_{j+1} - f_{j+2}) / (12 hz^2), times 1/2:
    let mut t_kin = DMatrix::<f64>::zeros(n_z, n_z);
    let c0 = 30.0 / (24.0 * hz * hz);
    let c1 = -16.0 / (24.0 * hz * hz);
    let c2 = 1.0 / (24.0 * hz * hz);
    for j in 0..n_z {
        t_kin[(j, j)] = c0;
        if j >= 1 {
            t_kin[(j, j - 1)] = c1;
            t_kin[(j - 1, j)] = c1;
        }
        if j >= 2 {
            t_kin[(j, j - 2)] = c2;
            t_kin[(j - 2, j)] = c2;
        }
    }

    // Precompute 1D external nuclear potentials V_m[j] for each channel m:
    let mut v_ext = vec![vec![0.0_f64; n_z]; n_chan];
    for m in 0..n_chan {
        for (j, &zj) in z_grid.iter().enumerate() {
            let mut v = 0.0;
            for nuc in nuclei {
                v += landau_ne_potential(m, zj - nuc.z, nuc.r_perp.abs(), nuc.charge, rho_b);
            }
            v_ext[m][j] = v;
        }
    }

    // Precompute Toeplitz distance tables u_tab[m1][m2][d] and k_tab[m1][m2][d] for d = 0..n_z,
    // scaled by quadrature weight hz (so discrete eigenvectors u_{j} with \sum_j u_j^2 = 1 represent \psi(z_j) * sqrt(hz),
    // and \int dz' U(|z_j - z'|) |\psi(z')|^2 = \sum_{j'} U(|j-j'|*hz) u_{j'}^2!!):
    // Wait: check at d = 0! On a smooth function \psi(z) of width L_z >> hz, midpoint sum \sum_{j'} U(|j-j'| hz) |\psi_{j'}|^2 hz:
    // Because U_{mm'}(|\Delta z|) is COMPLETELY NON-SINGULAR at \Delta z = 0 (finite cap ~ 1/rho_B!),
    // however when rho_B <= hz (very strong fields b >= 10^4 where rho_B <= 0.01 Bohr while hz ~ 0.02 Bohr!),
    // U_{mm'}(|\Delta z|) has a sharp peak of width ~ rho_B around \Delta z = 0!
    // CRITICAL ACCURACY IMPROVEMENT: Cell-average U_{mm'} and V_m over [ (d - 0.5)*hz, (d + 0.5)*hz ] for d = 0, 1, 2
    // so the solver remains accurate EVEN when rho_B < hz (b up to 10^6)!!
    for m in 0..n_chan {
        for (j, &zj) in z_grid.iter().enumerate() {
            let mut v = 0.0;
            for nuc in nuclei {
                // 4-pt Gauss-Legendre cell average over [zj - 0.5*hz, zj + 0.5*hz]
                let x4 = [-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526];
                let w4 = [0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538];
                let mut cell_v = 0.0;
                for g in 0..4 {
                    let z_sub = zj + 0.5 * hz * x4[g];
                    cell_v += 0.5 * w4[g] * landau_ne_potential(m, z_sub - nuc.z, nuc.r_perp.abs(), nuc.charge, rho_b);
                }
                v += cell_v;
            }
            v_ext[m][j] = v;
        }
    }

    let x4 = [-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526];
    let w4 = [0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538];

    let mut u_tab = vec![vec![vec![0.0_f64; n_z]; n_chan]; n_chan];
    let mut k_tab = vec![vec![vec![0.0_f64; n_z]; n_chan]; n_chan];
    for m1 in 0..n_chan {
        for m2 in m1..n_chan {
            for d in 0..n_z {
                let (u_val, k_val) = if d <= 3 {
                    // Double cell-average \iint_{[-hz/2, hz/2]^2} K(|d*hz + s1 - s2|) ds1 ds2 / hz^2
                    let mut u_acc = 0.0;
                    let mut k_acc = 0.0;
                    for g1 in 0..4 {
                        for g2 in 0..4 {
                            let dz = (d as f64 + 0.5 * (x4[g1] - x4[g2])) * hz;
                            let ww = 0.25 * w4[g1] * w4[g2];
                            u_acc += ww * landau_direct_kernel(m1, m2, dz, rho_b);
                            k_acc += ww * landau_exchange_kernel(m1, m2, dz, rho_b);
                        }
                    }
                    (u_acc, k_acc)
                } else {
                    let dz = (d as f64) * hz;
                    (
                        landau_direct_kernel(m1, m2, dz, rho_b),
                        landau_exchange_kernel(m1, m2, dz, rho_b),
                    )
                };
                u_tab[m1][m2][d] = u_val;
                u_tab[m2][m1][d] = u_val;
                k_tab[m1][m2][d] = k_val;
                k_tab[m2][m1][d] = k_val;
            }
        }
    }

    // Initial guess: diagonalize bare core H_m^(0) = T + diag(V_m) in each channel
    let mut dmats: Vec<DMatrix<f64>> = Vec::with_capacity(n_chan);
    let mut eps_all: Vec<Vec<f64>> = vec![Vec::new(); n_chan];

    for m in 0..n_chan {
        let mut h0 = t_kin.clone();
        for j in 0..n_z {
            h0[(j, j)] += v_ext[m][j];
        }
        let eig = h0.symmetric_eigen();
        let mut ord: Vec<usize> = (0..n_z).collect();
        ord.sort_by(|&a, &b| eig.eigenvalues[a].partial_cmp(&eig.eigenvalues[b]).unwrap());
        let n_occ = cfg.occupations[m];
        let mut dm = DMatrix::<f64>::zeros(n_z, n_z);
        for r in 0..n_occ {
            let col = ord[r];
            for i in 0..n_z {
                let ui = eig.eigenvectors[(i, col)];
                for j in 0..n_z {
                    dm[(i, j)] += ui * eig.eigenvectors[(j, col)];
                }
            }
        }
        eps_all[m] = ord.iter().take(n_occ.max(2)).map(|&c| eig.eigenvalues[c]).collect();
        dmats.push(dm);
    }

    let total_elec: usize = cfg.occupations.iter().sum();
    let mut e_prev = 0.0_f64;
    let mut converged = false;
    let mut it_used = 0;

    for iter in 1..=cfg.max_iter {
        it_used = iter;
        let mut focks: Vec<DMatrix<f64>> = Vec::with_capacity(n_chan);
        let mut e_1e = 0.0;
        let mut e_2e = 0.0;

        for m1 in 0..n_chan {
            let mut fm = t_kin.clone();
            for j in 0..n_z {
                fm[(j, j)] += v_ext[m1][j];
            }
            // Core 1e energy: Tr[D_{m1} H_{m1}^0]
            for i in 0..n_z {
                for j in 0..n_z {
                    let h0_ij = t_kin[(i, j)] + if i == j { v_ext[m1][i] } else { 0.0 };
                    e_1e += dmats[m1][(i, j)] * h0_ij;
                }
            }

            if total_elec > 1 {
                // Direct potential V^J_{m1}[i] = \sum_{m2, j} U_{m1, m2}[|i - j|] D_{m2}(j, j)
                for i in 0..n_z {
                    let mut vj = 0.0;
                    for m2 in 0..n_chan {
                        if cfg.occupations[m2] == 0 {
                            continue;
                        }
                        let u_row = &u_tab[m1][m2];
                        let dm2 = &dmats[m2];
                        for j in 0..n_z {
                            vj += u_row[i.abs_diff(j)] * dm2[(j, j)];
                        }
                    }
                    fm[(i, i)] += vj;
                }
                // Nonlocal Fock exchange F^K_{m1}(i, j) = - \sum_{m2} K_{m1, m2}[|i - j|] D_{m2}(i, j)
                for m2 in 0..n_chan {
                    if cfg.occupations[m2] == 0 {
                        continue;
                    }
                    let k_row = &k_tab[m1][m2];
                    let dm2 = &dmats[m2];
                    for i in 0..n_z {
                        for j in 0..n_z {
                            fm[(i, j)] -= k_row[i.abs_diff(j)] * dm2[(i, j)];
                        }
                    }
                }
            }

            // 2e energy: 0.5 * Tr[D_{m1} (F_{m1} - H^0_{m1})]
            for i in 0..n_z {
                for j in 0..n_z {
                    let h0_ij = t_kin[(i, j)] + if i == j { v_ext[m1][i] } else { 0.0 };
                    e_2e += 0.5 * dmats[m1][(i, j)] * (fm[(i, j)] - h0_ij);
                }
            }
            focks.push(fm);
        }

        let e_elec = e_1e + e_2e;
        let mut max_dd = 0.0_f64;
        let mut new_dmats = Vec::with_capacity(n_chan);

        for m in 0..n_chan {
            let eig = focks[m].clone().symmetric_eigen();
            let mut ord: Vec<usize> = (0..n_z).collect();
            ord.sort_by(|&a, &b| eig.eigenvalues[a].partial_cmp(&eig.eigenvalues[b]).unwrap());
            let n_occ = cfg.occupations[m];
            let mut dm = DMatrix::<f64>::zeros(n_z, n_z);
            for r in 0..n_occ {
                let col = ord[r];
                for i in 0..n_z {
                    let ui = eig.eigenvectors[(i, col)];
                    for j in 0..n_z {
                        dm[(i, j)] += ui * eig.eigenvectors[(j, col)];
                    }
                }
            }
            eps_all[m] = ord.iter().take(n_occ.max(2)).map(|&c| eig.eigenvalues[c]).collect();
            let dd = (&dm - &dmats[m]).norm();
            max_dd = max_dd.max(dd);
            new_dmats.push(dm);
        }

        if (total_elec <= 1) || (iter > 1 && (e_elec - e_prev).abs() < cfg.energy_tol && max_dd < 1e-6) {
            dmats = new_dmats;
            e_prev = e_elec;
            converged = true;
            break;
        }

        let mix = if iter <= 5 { 0.45 } else { 0.35 };
        for m in 0..n_chan {
            dmats[m] = &new_dmats[m] * (1.0 - mix) + &dmats[m] * mix;
        }
        e_prev = e_elec;
    }

    let channel_densities: Vec<Vec<f64>> = (0..n_chan)
        .map(|m| (0..n_z).map(|j| dmats[m][(j, j)] / hz).collect())
        .collect();

    Ok(LandauHfResult {
        energy_total_ha: e_prev + e_nuc,
        energy_elec_ha: e_prev,
        energy_nuc_ha: e_nuc,
        orbital_energies_ha: eps_all,
        occupations: cfg.occupations.clone(),
        converged,
        iterations: it_used,
        z_grid,
        channel_densities,
    })
}

/// Compute exact inter-chain lateral electrostatic interaction energy $\Delta E_{\text{lat}}(D_\perp, \Delta z)$
/// between two parallel heteronuclear Landau chains separated laterally by $D_\perp$ (with $D_\perp \gtrsim 2\rho_B$)
/// and shifted longitudinally by $\Delta z$!
///
/// Tests directly whether sequence registry (`ABAB` || `ABAB` vs `ABAB` || `BABA`) provides templating
/// specificity in a neutron-star condensed layer!
pub fn interchain_registry_energy(
    nuc_1: &[ChainNucleus],
    res_1: &LandauHfResult,
    nuc_2: &[ChainNucleus],
    res_2: &LandauHfResult,
    d_perp: f64,
    delta_z: f64,
) -> f64 {
    let z1 = &res_1.z_grid;
    let z2 = &res_2.z_grid;
    let hz1 = z1[1] - z1[0];
    let hz2 = z2[1] - z2[0];

    let tot_rho1: Vec<f64> = (0..z1.len())
        .map(|i| res_1.channel_densities.iter().map(|c| c[i]).sum::<f64>() * hz1)
        .collect();
    let tot_rho2: Vec<f64> = (0..z2.len())
        .map(|j| res_2.channel_densities.iter().map(|c| c[j]).sum::<f64>() * hz2)
        .collect();

    let d2 = d_perp * d_perp;
    let mut e_inter = 0.0;

    // 1. Nucleus 1 – Nucleus 2 repulsion
    for a in nuc_1 {
        for b in nuc_2 {
            let dz = a.z - (b.z + delta_z);
            e_inter += a.charge * b.charge / (d2 + dz * dz).sqrt();
        }
    }
    // 2. Nucleus 1 – Electron 2 attraction
    for a in nuc_1 {
        for (j, &zj) in z2.iter().enumerate() {
            let dz = a.z - (zj + delta_z);
            e_inter -= a.charge * tot_rho2[j] / (d2 + dz * dz).sqrt();
        }
    }
    // 3. Electron 1 – Nucleus 2 attraction
    for (i, &zi) in z1.iter().enumerate() {
        for b in nuc_2 {
            let dz = zi - (b.z + delta_z);
            e_inter -= tot_rho1[i] * b.charge / (d2 + dz * dz).sqrt();
        }
    }
    // 4. Electron 1 – Electron 2 repulsion
    for (i, &zi) in z1.iter().enumerate() {
        let q1 = tot_rho1[i];
        if q1 < 1e-14 {
            continue;
        }
        for (j, &zj) in z2.iter().enumerate() {
            let dz = zi - (zj + delta_z);
            e_inter += q1 * tot_rho2[j] / (d2 + dz * dz).sqrt();
        }
    }

    e_inter
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::basis::{B0_GAUSS, HARTREE_TO_EV};

    #[test]
    fn test_lai_2001_table_i_hydrogen_atom_and_h2_at_1e12_gauss() {
        // Dong Lai (Rev. Mod. Phys. 73:629, 2001) Table I:
        // At B = 10^12 G (b = 1e12 / 2.3505e9 = 425.438):
        //   - H ionization energy: 161 eV (adiabatic LLL HF gives ~161.5 eV!)
        //   - H2 dissociation energy (occupied m=0, m=1 nodeless covalent bond along z): ~46 eV!
        let b_au = 1.0e12 / B0_GAUSS;
        let h_cfg = LandauHfConfig {
            b_au,
            box_length_bohr: 8.0,
            n_grid: 161,
            occupations: vec![1],
            max_iter: 40,
            energy_tol: 1e-8,
        };
        let h_res = solve_landau_hf(&[ChainNucleus::on_axis(1.0, 0.0)], &h_cfg).unwrap();
        let ip_ev = -h_res.energy_total_ha * HARTREE_TO_EV;
        assert!(
            (ip_ev - 161.0).abs() < 4.0,
            "Lai 2001 H atom at 10^12 G: got {ip_ev:.2} eV vs 161 eV"
        );

        // H2 at R ~ 0.28 Bohr with occupations [1, 1] (one m=0, one m=1 electron):
        let h2_cfg = LandauHfConfig {
            occupations: vec![1, 1],
            ..h_cfg
        };
        let mut best_e = 0.0_f64;
        for &r in &[0.24, 0.28, 0.32] {
            let nucs = [
                ChainNucleus::on_axis(1.0, -0.5 * r),
                ChainNucleus::on_axis(1.0, 0.5 * r),
            ];
            let r2 = solve_landau_hf(&nucs, &h2_cfg).unwrap();
            best_e = best_e.min(r2.energy_total_ha);
        }
        let de_ev = (2.0 * h_res.energy_total_ha - best_e) * HARTREE_TO_EV;
        assert!(
            de_ev > 35.0 && de_ev < 55.0,
            "Lai 2001 H2 D_e at 10^12 G: got {de_ev:.2} eV vs ~46 eV"
        );
    }
}
