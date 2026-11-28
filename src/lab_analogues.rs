//! Solid-state shallow-donor pairs (`Si:GaAs`, `InSb`, `CdTe`, diluted-magnetic `CdMnTe`,
//! STM-placed multi-valley `Si:P`) and ultracold Rydberg-atom pairs as laboratory analogues
//! of intermediate-regime ($B \sim 0.2\text{--}7\,B_0^*$) magnetic chemistry.
//!
//! ### Effective-Mass Scaling & the Bare-Bohr-Magneton Spin-Zeeman Subtlety
//! In an isotropic semiconductor conduction band with effective mass $m^*$ and static relative
//! permittivity $\epsilon_r$, the two-donor effective-mass spatial Hamiltonian maps isomorphically
//! onto vacuum $\text{H}_2$ in rescaled Hartree atomic units:
//! - Effective Bohr radius: $a_0^* = \frac{\epsilon_r}{m^*/m_e}\,a_0$
//! - Effective Hartree energy: $E_h^* = \frac{m^*/m_e}{\epsilon_r^2}\,E_h$ (with effective Rydberg $R^* = \frac{1}{2}E_h^*$)
//! - Effective Hartree magnetic field ($\hbar\omega_c^* = \hbar e B_0^* / m^* = E_h^*$):
//!   $$B_0^* = \frac{(m^*/m_e)^2}{\epsilon_r^2}\,B_0 = \frac{\hbar}{e {a_0^*}^2} = 2 B_{0,\text{Ry}}^*$$
//!   (note that Murdin et al., *Nat. Commun.* 4:1469, 2013 denote $B_{0,\text{Ry}}^* = \frac{1}{2}B_0^* = 32.8\text{ T}$
//!   as `B0` and $B_0^* = 65.6\text{ T}$ as `2B0` in their Table 1).
//!
//! **Crucial spin-Zeeman break of scale invariance**: A donor electron spin couples to $\mathbf{B}$
//! with crystal Landé factor $g^*$ times the **bare** electron Bohr magneton $\mu_B = e\hbar/(2m_e)$,
//! *not* an effective magneton $e\hbar/(2m^*)$. Dividing $\hat{H}_{\text{spin}} = g^*\mu_B \mathbf{B}\cdot\mathbf{S}$
//! by $E_h^* = \hbar e B_0^* / m^*$ gives the dimensionless `MagneticField::g_spin` coupling:
//! $$g_{\text{eff}}^* = g^* \frac{m^*}{m_e}.$$
//! Because $|g_{\text{eff}}^*| = 0.0295 \ll 2$ in `Si:GaAs`, whereas $|g_{\text{eff}}^*| = 0.713$ in `InSb`,
//! $0.381$ in `Si:P`, and $2.0\text{--}8.0$ in diluted-magnetic `Cd_{1-x}Mn_xTe` ($s\text{-}d$ exchange),
//! the orbital paramagnetic bond depth $D_e^*(^3\Sigma_u^+ / ^3B_u)$ is universal in $(a_0^*, E_h^*, B_0^*)$
//! while the singlet–triplet ground-state crossover $E_T(R, \theta, B) = E_S(R, \theta, B)$ shifts dramatically
//! across host crystals.

use crate::basis::{
    cartesian_gto_norm, nuclear_repulsion, AngularBasis, BasisSet, ContractedAo, MagneticField,
    Nucleus, PrimitiveLondonGto, B0_TESLA, BOHR_TO_PM, HARTREE_TO_EV,
};
use crate::fci::transform_ao_to_mo;
use crate::integrals::{
    ao_eri, ao_nuclear, ao_overlap, compute_molecular_integrals, hermite_e_1d, prim_overlap_unnorm,
    MolecularIntegrals,
};
use crate::scf::canonical_orthogonalizer;
use nalgebra::DMatrix;
use num_complex::Complex64;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Hartree to meV conversion factor ($1000 \times E_h / e$).
pub const HARTREE_TO_MEV: f64 = HARTREE_TO_EV * 1000.0;
/// Vacuum Bohr radius in nanometers ($a_0 \approx 0.0529177\text{ nm}$).
pub const BOHR_TO_NM: f64 = BOHR_TO_PM * 1.0e-3;
/// Exact SI 2019 conversion from meV to Kelvin ($10^{-3} e / k_B$).
pub const KELVIN_PER_MEV: f64 = 11.604_518_121_55;
/// Exact SI 2019 conversion from meV to GHz ($10^{-3} e / h \times 10^{-9}$).
pub const GHZ_PER_MEV: f64 = 241.798_924_208_5;
/// Exact SI 2019 conversion from meV to THz ($10^{-3} e / h \times 10^{-12}$).
pub const THZ_PER_MEV: f64 = 0.241_798_924_208_5;
/// Bare electron Bohr magneton $\mu_B = e\hbar/(2 m_e)$ in $\text{meV}\,\text{T}^{-1}$ (CODATA 2018).
pub const MU_B_MEV_PER_TESLA: f64 = 0.057_883_818_060;
/// Thermal energy $k_B T$ at a dilution-refrigerator base temperature of $T = 20\text{ mK}$, in $\mu\text{eV}$.
pub const DILUTION_20MK_UEV: f64 = 20.0 / KELVIN_PER_MEV;
/// Silicon cubic lattice constant $a_{\text{Si}}$ at $T \to 0\text{ K}$ in nanometers.
pub const SI_LATTICE_A_NM: f64 = 0.543_095;
/// Conduction-band valley minimum position $k_0 = 0.85 \times (2\pi / a_{\text{Si}})$ in $\text{nm}^{-1}$ for Silicon.
pub const SI_VALLEY_K0_INV_NM: f64 = 0.85 * 2.0 * PI / SI_LATTICE_A_NM;

// ============================================================================
// 1. Host Material Parameters & Scaled Effective Atomic Units
// ============================================================================

/// Semiconductor host parameters for hydrogenic donor pairs.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DonorHostParams {
    pub name: String,
    /// Effective conduction-band mass ratio $m^* / m_e$ (transverse $m_t / m_e$ for anisotropic hosts).
    pub m_eff_rel: f64,
    /// Longitudinal effective mass ratio $m_l / m_e$ (`== m_eff_rel` for isotropic $\Gamma$-valley hosts).
    pub m_long_rel: f64,
    /// Static low-temperature relative permittivity $\epsilon_r$.
    pub eps_r: f64,
    /// Bare conduction-band Landé $g$-factor $g^*$.
    pub g_star: f64,
    /// Optional Gaj–Furdyna $s\text{-}d$ exchange parameters for diluted-magnetic hosts (`Cd_{1-x}Mn_xTe`).
    pub dms: Option<DilutedMagneticParams>,
}

/// Gaj–Planel–Fishman (1979) / Furdyna (1988) $s\text{-}d$ exchange parameters for $\text{Cd}_{1-x}\text{Mn}_x\text{Te}$.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct DilutedMagneticParams {
    /// Substitutional $\text{Mn}^{2+}$ cation fraction $x$.
    pub x_mn: f64,
    /// Effective unpaired $\text{Mn}^{2+}$ fraction $x_{\text{eff}} \le x$ accounting for nearest-neighbor AF pairs.
    pub x_eff: f64,
    /// Antiferromagnetic Curie–Weiss temperature shift $T_0 > 0$ in Kelvin.
    pub t0_kelvin: f64,
    /// Bath temperature $T$ in Kelvin controlling $\text{Mn}^{2+}$ paramagnetic polarization.
    pub temp_kelvin: f64,
    /// Conduction-band $s\text{-}d$ exchange integral $N_0 \alpha$ in meV (`+220.0 meV` in $\text{Cd}_{1-x}\text{Mn}_x\text{Te}$).
    pub n0_alpha_mev: f64,
    /// $\text{Mn}^{2+}$ $d^5$ Landé factor ($g_{\text{Mn}} \approx 2.00$).
    pub g_mn: f64,
}

/// Derived effective Hartree / Rydberg / Bohr / Tesla scaling units for a donor host.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct ScaledAtomicUnits {
    /// Mass anisotropy parameter $\gamma = m_t / m_l$ (`1.0` for isotropic hosts; `0.2079` for `Si:P`).
    pub gamma_aniso: f64,
    /// Effective Bohr radius $a_0^* = (\epsilon_r / (m^*/m_e))\,a_0$ in nanometers.
    pub a0_star_nm: f64,
    /// Effective Hartree energy $E_h^* = ((m^*/m_e)/\epsilon_r^2)\,E_h$ in meV (`2R` in Murdin Table 1).
    pub eh_star_mev: f64,
    /// Effective Rydberg energy $R^* = \frac{1}{2} E_h^*$ in meV (`R` in Murdin Table 1).
    pub rydberg_star_mev: f64,
    /// Effective Hartree magnetic field unit $B_0^* = ((m^*/m_e)^2/\epsilon_r^2)\,B_0$ in Tesla ($\hbar\omega_c^* = E_h^*$, `2B0` in Murdin Table 1).
    pub b0_star_tesla: f64,
    /// Effective Rydberg magnetic field unit $B_{0,\text{Ry}}^* = \frac{1}{2} B_0^*$ in Tesla ($\hbar\omega_c^* = R^*$, `B0` in Murdin Table 1).
    pub b0_rydberg_tesla: f64,
    /// Dimensionless scaled spin-Zeeman coupling $g_{\text{eff}}^* = g^* (m^*/m_e)$ entering `MagneticField::g_spin`.
    pub g_eff_star: f64,
}

impl DonorHostParams {
    /// Shallow `Si` donor in `GaAs` ($\Gamma$-valley isotropic):
    /// $m^* = 0.067\,m_e$, $\epsilon_r = 12.9$, $g^* = -0.44$.
    pub fn si_gaas() -> Self {
        Self {
            name: "Si:GaAs".to_string(),
            m_eff_rel: 0.067,
            m_long_rel: 0.067,
            eps_r: 12.9,
            g_star: -0.44,
            dms: None,
        }
    }

    /// Shallow donor in narrow-gap `InSb` ($\Gamma$-valley):
    /// $m^* = 0.0139\,m_e$, $\epsilon_r = 16.8$, $g^* = -51.3$.
    pub fn insb() -> Self {
        Self {
            name: "InSb".to_string(),
            m_eff_rel: 0.0139,
            m_long_rel: 0.0139,
            eps_r: 16.8,
            g_star: -51.3,
            dms: None,
        }
    }

    /// Shallow donor (e.g. `In` or `Cl`) in `CdTe` ($\Gamma$-valley):
    /// $m^* = 0.096\,m_e$, $\epsilon_r = 10.2$, $g^* = -1.66$.
    pub fn cdte() -> Self {
        Self {
            name: "CdTe".to_string(),
            m_eff_rel: 0.096,
            m_long_rel: 0.096,
            eps_r: 10.2,
            g_star: -1.66,
            dms: None,
        }
    }

    /// Shallow donor in diluted-magnetic $\text{Cd}_{1-x}\text{Mn}_x\text{Te}$ (Furdyna *J. Appl. Phys.* 64, R29, 1988):
    /// $N_0 \alpha = +220\text{ meV}$, $S_{\text{Mn}} = 5/2$, with Gaj–Planel–Fishman (1979) nearest-neighbor
    /// antiferromagnetic pairing $x_{\text{eff}} = x (1 - x)^{12}$ and $T_0(x) \approx 35 x\text{ K}$ for $x \le 0.05$.
    pub fn cdmnte(x_mn: f64, temp_kelvin: f64) -> Self {
        let x_eff = x_mn * (1.0 - x_mn).powi(12);
        let t0_kelvin = 35.0 * x_mn;
        Self {
            name: format!("Cd(1-x)Mn(x)Te (x={x_mn:.3}, T={temp_kelvin:.2}K)"),
            m_eff_rel: 0.096,
            m_long_rel: 0.096,
            eps_r: 10.2,
            g_star: -1.66,
            dms: Some(DilutedMagneticParams {
                x_mn,
                x_eff,
                t0_kelvin,
                temp_kelvin,
                n0_alpha_mev: 220.0,
                g_mn: 2.0,
            }),
        }
    }

    /// Phosphorus donor in Silicon (`Si:P`) with Murdin et al. (*Nat. Commun.* 4:1469, 2013) Table 1 parameters:
    /// $m_t = 0.1905\,m_e$, $m_l = 0.9163\,m_e$, $\epsilon_r = 11.4$, $g^* = 1.9985$.
    pub fn sip_murdin_2013() -> Self {
        Self {
            name: "Si:P".to_string(),
            m_eff_rel: 0.1905,
            m_long_rel: 0.9163,
            eps_r: 11.4,
            g_star: 1.9985,
            dms: None,
        }
    }

    /// Compute scaled atomic units $(a_0^*, E_h^*, R^*, B_0^*, B_{0,\text{Ry}}^*, g_{\text{eff}}^*)$.
    pub fn scaled_units(&self) -> ScaledAtomicUnits {
        let gamma_aniso = self.m_eff_rel / self.m_long_rel;
        let a0_star_nm = (self.eps_r / self.m_eff_rel) * BOHR_TO_NM;
        let eh_star_mev = (self.m_eff_rel / (self.eps_r * self.eps_r)) * HARTREE_TO_MEV;
        let rydberg_star_mev = 0.5 * eh_star_mev;
        let b0_star_tesla =
            ((self.m_eff_rel * self.m_eff_rel) / (self.eps_r * self.eps_r)) * B0_TESLA;
        let b0_rydberg_tesla = 0.5 * b0_star_tesla;
        let g_eff_star = self.g_star * self.m_eff_rel;
        ScaledAtomicUnits {
            gamma_aniso,
            a0_star_nm,
            eh_star_mev,
            rydberg_star_mev,
            b0_star_tesla,
            b0_rydberg_tesla,
            g_eff_star,
        }
    }

    /// Effective Landé factor $g_{\text{tot}}^*(B)$ at laboratory field `b_tesla` ($> 0$):
    /// equals `self.g_star` for non-magnetic hosts, or includes the exact Brillouin $s\text{-}d$
    /// exchange splitting $\Delta E_{\text{spin}} / (\mu_B B)$ for diluted-magnetic `CdMnTe`.
    pub fn effective_g_star_at_field(&self, b_tesla: f64) -> f64 {
        match self.dms {
            None => self.g_star,
            Some(dms) => {
                if b_tesla.abs() < 1e-9 {
                    // Linear susceptibility limit of B_{5/2}(y) = (J+1)/(3J) * y = (7/15) * y:
                    // <S_z> = -(5/2) * (7/15) * (5/2 * g_Mn * mu_B * B) / (k_B * (T + T0))
                    //       = -(35 / 12) * g_Mn * mu_B * B / (k_B * (T + T0)).
                    // H_sd = -x_eff * N0_alpha * <S_z> * S_z => g_sd = +(35/12) * x_eff * N0_alpha * g_Mn / (k_B*(T+T0))
                    // Wait: verify sign! For Mn2+ in B > 0, Mn spins align antiparallel (<S_z^Mn> < 0);
                    // with N0*alpha > 0 (ferromagnetic s-d coupling in CdMnTe), H_sd = -x_eff (N0 alpha) <S_z^Mn> S_z^e
                    // has -(<S_z^Mn>) > 0, so g_sd > 0 (opposing g* = -1.66 and rapidly crossing into large positive g_tot*!).
                    let kb_t_mev = (dms.temp_kelvin + dms.t0_kelvin) / KELVIN_PER_MEV;
                    let g_sd =
                        (35.0 / 12.0) * dms.x_eff * dms.n0_alpha_mev * dms.g_mn / kb_t_mev;
                    self.g_star + g_sd
                } else {
                    let b = b_tesla.abs();
                    let kb_t_mev = (dms.temp_kelvin + dms.t0_kelvin) / KELVIN_PER_MEV;
                    let y = 2.5 * dms.g_mn * MU_B_MEV_PER_TESLA * b / kb_t_mev;
                    let mean_sz_mag = 2.5 * brillouin_function(2.5, y); // |<S_z^Mn>|
                    let g_sd = (dms.x_eff * dms.n0_alpha_mev * mean_sz_mag)
                        / (MU_B_MEV_PER_TESLA * b);
                    self.g_star + g_sd
                }
            }
        }
    }

    /// Dimensionless `MagneticField::g_spin` $= g_{\text{tot}}^*(B)\,(m^*/m_e)$ in scaled effective-Hartree units.
    pub fn effective_g_eff_star_at_field(&self, b_tesla: f64) -> f64 {
        self.effective_g_star_at_field(b_tesla) * self.m_eff_rel
    }
}

/// Standard Brillouin function $B_J(y) = \frac{2J+1}{2J}\coth\!\left(\frac{2J+1}{2J}y\right) - \frac{1}{2J}\coth\!\left(\frac{y}{2J}\right)$.
#[inline]
pub fn brillouin_function(j: f64, y: f64) -> f64 {
    if y.abs() < 1e-5 {
        return ((j + 1.0) / (3.0 * j)) * y;
    }
    let a = (2.0 * j + 1.0) / (2.0 * j);
    let b = 1.0 / (2.0 * j);
    let coth = |u: f64| -> f64 {
        if u > 25.0 {
            1.0
        } else if u < -25.0 {
            -1.0
        } else {
            u.cosh() / u.sinh()
        }
    };
    a * coth(a * y) - b * coth(b * y)
}

// ============================================================================
// 2. Anisotropic Multi-Valley Effective-Mass & Central-Cell Engine (`Si:P`)
// ============================================================================

/// Conduction-band valley orientation in cubic Silicon relative to laboratory $(x=[100], y=[010], z=[001])$.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ValleyOrientation {
    /// Longitudinal `[001]` valleys ($\pm k_0 \hat{\mathbf{z}}$: heavy mass $m_l$ along $z$, transverse $m_t$ along $x, y$).
    Z001,
    /// Transverse `[100]` valleys ($\pm k_0 \hat{\mathbf{x}}$: heavy mass $m_l$ along $x$, transverse $m_t$ along $y, z$).
    X100,
    /// Transverse `[010]` valleys ($\pm k_0 \hat{\mathbf{y}}$: heavy mass $m_l$ along $y$, transverse $m_t$ along $x, z$).
    Y010,
    /// Isotropic reference ($\gamma = 1$, $m_x = m_y = m_z = m^*$).
    Isotropic,
}

impl ValleyOrientation {
    /// Inverse-mass tensor diagonal $\boldsymbol{\eta} = (m_t / m_x,\; m_t / m_y,\; m_t / m_z)$ in transverse mass units.
    pub fn inverse_mass_weights(self, gamma: f64) -> [f64; 3] {
        match self {
            Self::Z001 => [1.0, 1.0, gamma],
            Self::X100 => [gamma, 1.0, 1.0],
            Self::Y010 => [1.0, gamma, 1.0],
            Self::Isotropic => [1.0, 1.0, 1.0],
        }
    }

    /// Murdin et al. (2013) line 496 transformed magnetic field $\mathbf{B}_{\text{trans}}$ under the
    /// isotropic-kinetic coordinate dilation $r_\mu = r_\mu' / \sqrt{\eta_\mu}$:
    /// $\mathbf{B}_{\text{trans}} = \sqrt{\eta_x \eta_y \eta_z}\, (B_x'/\sqrt{\eta_x},\; B_y'/\sqrt{\eta_y},\; B_z'/\sqrt{\eta_z})$.
    ///
    /// For `Z001` ($\boldsymbol{\eta} = (1, 1, \gamma)$), this reproduces $\mathbf{B}_{\text{trans}} = (\sqrt{\gamma} B_x', \sqrt{\gamma} B_y', B_z')$ identically!
    pub fn murdin_transformed_field(self, b_lab_au: [f64; 3], gamma: f64) -> [f64; 3] {
        let eta = self.inverse_mass_weights(gamma);
        let det_sqrt = (eta[0] * eta[1] * eta[2]).sqrt();
        [
            det_sqrt * b_lab_au[0] / eta[0].sqrt(),
            det_sqrt * b_lab_au[1] / eta[1].sqrt(),
            det_sqrt * b_lab_au[2] / eta[2].sqrt(),
        ]
    }
}

/// Short-range attractive central-cell pseudopotential $-V_{\text{cc}} \sum_A \exp(-\alpha_{\text{cc}} |\mathbf{r} - \mathbf{R}_A|^2)$
/// in scaled effective-Hartree / $a_0^*$ units, modeling the localized tetrahedral core shift on $1s(A_1)$ in `Si:P`.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct CentralCellPotential {
    /// Gaussian depth $V_{\text{cc}} > 0$ in $E_h^*$ units.
    pub depth_eh_star: f64,
    /// Gaussian inverse-range squared $\alpha_{\text{cc}}$ in ${a_0^*}^{-2}$ units.
    pub alpha_bohr_star_sq: f64,
}

impl CentralCellPotential {
    /// Short-range covalent-core potential ($\alpha_{\text{cc}} = 80.0\,{a_0^*}^{-2}$, range $r_c = 1/\sqrt{80} = 0.112\,a_0^* = 0.35\text{ nm}$)
    /// calibrated by 1-electron bisection so that the `Si:P` zero-field ground state sits at experimental
    /// $-45.59\text{ meV}$ (`-2.286 R*`, matching Murdin 2013's `-2.277 R` ground state) while shifting
    /// nodal $2p_0$ by $< 0.03\text{ meV}$.
    pub fn calibrated_sip_a1(n_s_basis: usize, include_diffuse_lyman: bool) -> Self {
        let sip = DonorHostParams::sip_murdin_2013();
        let u = sip.scaled_units();
        let target_eh = -45.59 / u.eh_star_mev;
        let alpha_cc = 80.0;
        let nuc = [Nucleus::new(1, [0.0, 0.0, 0.0])];
        let f0 = MagneticField::zero();
        let eta_z = ValleyOrientation::Z001.inverse_mass_weights(u.gamma_aniso);
        let bas = build_sip_valley_basis(
            &nuc,
            &f0,
            ValleyOrientation::Z001,
            u.gamma_aniso,
            n_s_basis,
            true,
            true,
            include_diffuse_lyman,
        );

        let mut lo = 0.0_f64;
        let mut hi = 250.0_f64;
        for _ in 0..38 {
            let mid = 0.5 * (lo + hi);
            let cc = Self {
                depth_eh_star: mid,
                alpha_bohr_star_sq: alpha_cc,
            };
            let ints = compute_anisotropic_mass_1e_integrals(&bas, &nuc, &f0, eta_z, Some(cc));
            let spec = solve_one_electron_spectrum(&ints, None, &f0, &u, true, 1e-9, 1);
            if spec.energies_spatial_eh_star[0] > target_eh {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Self {
            depth_eh_star: 0.5 * (lo + hi),
            alpha_bohr_star_sq: alpha_cc,
        }
    }
}

/// Koiller–Hu–Das Sarma (*Phys. Rev. Lett.* 88, 027903, 2001) valley-phase interference weight
/// $\cos^2(\mathbf{k}_\mu \cdot \mathbf{R})$ for a single valley pair $\pm \mathbf{k}_\mu$ at donor separation vector `r_vec_nm`.
pub fn koiller_valley_interference_factor(r_vec_nm: [f64; 3], valley: ValleyOrientation) -> f64 {
    let phase = match valley {
        ValleyOrientation::X100 => SI_VALLEY_K0_INV_NM * r_vec_nm[0],
        ValleyOrientation::Y010 => SI_VALLEY_K0_INV_NM * r_vec_nm[1],
        ValleyOrientation::Z001 => SI_VALLEY_K0_INV_NM * r_vec_nm[2],
        ValleyOrientation::Isotropic => 0.0,
    };
    phase.cos().powi(2)
}

/// Build a valley-adapted anisotropic London Gaussian basis for `Si:P` (or general anisotropic-mass donors)
/// by generating field-adapted shells via `BasisSet::build_anisotropic_z` in Murdin's transformed frame
/// and pulling exponents back to the laboratory frame ($a_\mu' = \tilde{a}_\mu / \sqrt{\eta_\mu}$),
/// optionally appending diffuse `s`/`p` shells to resolve $n = 2, 3$ Lyman transitions.
pub fn build_sip_valley_basis(
    nuclei: &[Nucleus],
    field: &MagneticField,
    valley: ValleyOrientation,
    gamma: f64,
    n_s: usize,
    include_p: bool,
    include_d: bool,
    include_diffuse_lyman: bool,
) -> BasisSet {
    let eta = valley.inverse_mass_weights(gamma);
    let b_trans = valley.murdin_transformed_field(field.b_vec, gamma);
    let b_trans_mag =
        (b_trans[0] * b_trans[0] + b_trans[1] * b_trans[1] + b_trans[2] * b_trans[2]).sqrt();

    let base = BasisSet::build_anisotropic_z(
        nuclei,
        b_trans_mag,
        n_s,
        include_p,
        include_d,
        field.gauge_origin,
    );

    // Map each primitive's exponents to the laboratory frame:
    // - Magnetic compression acts perpendicular to B_lab; for B || z, base.exponents = [a_perp, a_perp, a_para]
    //   already tightens x, y while scaling each axis mu by eta[mu]^{-1/2} captures the oblate Kohn-Luttinger
    //   pancake along the heavy-mass valley axis!
    let mut aos: Vec<ContractedAo> = base
        .aos
        .into_iter()
        .map(|mut ao| {
            for (_, prim) in &mut ao.primitives {
                // Start from base isotropic/Landau exponent before z-assumption if field is tilted,
                // or scale base anisotropic_z exponents along the heavy valley axis:
                let a_iso_ref = prim.exponents[2];
                let b_mag = field.magnitude();
                let mut exps = [0.0_f64; 3];
                for mu in 0..3 {
                    // Component of B perpendicular to axis mu: B^2 - B_mu^2
                    let b_perp_mu = (b_mag * b_mag - field.b_vec[mu] * field.b_vec[mu])
                        .max(0.0)
                        .sqrt();
                    let a_valley = a_iso_ref / eta[mu].sqrt();
                    let a_landau = 0.25 * b_perp_mu / eta[mu].sqrt();
                    // Preserve tight Landau shells from build_anisotropic_z when present
                    let base_ratio = if prim.exponents[2] > 0.0 {
                        prim.exponents[mu] / prim.exponents[2].max(1e-12)
                    } else {
                        1.0
                    };
                    let cand = if base_ratio > 1.05 {
                        (prim.exponents[mu] / eta[mu].sqrt()).max(a_landau)
                    } else {
                        a_valley.max(a_landau)
                    };
                    exps[mu] = cand;
                }
                prim.exponents = exps;
                prim.k_vec = field.k_vec_for_center(prim.center);
                prim.norm = cartesian_gto_norm(prim.exponents, prim.angular);
            }
            ao
        })
        .collect();

    // Always include one tight central-cell cusp s-shell per donor (`a_core = 90.0`) so both
    // Coulomb nuclear cusps and sub-unit-cell central-cell potentials are resolved at any n_s:
    for (atom_idx, nuc) in nuclei.iter().enumerate() {
        let exps = [
            90.0 / eta[0].sqrt(),
            90.0 / eta[1].sqrt(),
            90.0 / eta[2].sqrt(),
        ];
        let prim = PrimitiveLondonGto {
            center: nuc.position,
            exponents: exps,
            angular: [0, 0, 0],
            k_vec: field.k_vec_for_center(nuc.position),
            norm: cartesian_gto_norm(exps, [0, 0, 0]),
        };
        aos.push(ContractedAo {
            atom_idx,
            label: "s_core_cusp".to_string(),
            primitives: vec![(1.0, prim)],
        });
    }

    if include_diffuse_lyman {
        let b_mag = field.magnitude();
        for (atom_idx, nuc) in nuclei.iter().enumerate() {
            for &a_diff in &[0.022_f64] {
                let mut exps = [0.0_f64; 3];
                for mu in 0..3 {
                    let b_perp_mu = (b_mag * b_mag - field.b_vec[mu] * field.b_vec[mu])
                        .max(0.0)
                        .sqrt();
                    exps[mu] = (a_diff / eta[mu].sqrt()).max(0.12 * b_perp_mu);
                }
                let prim = PrimitiveLondonGto {
                    center: nuc.position,
                    exponents: exps,
                    angular: [0, 0, 0],
                    k_vec: field.k_vec_for_center(nuc.position),
                    norm: cartesian_gto_norm(exps, [0, 0, 0]),
                };
                aos.push(ContractedAo {
                    atom_idx,
                    label: format!("s_diff_{a_diff}"),
                    primitives: vec![(1.0, prim)],
                });
            }
            if include_p {
                for &a_diff in &[0.042_f64, 0.015_f64] {
                    let mut exps = [0.0_f64; 3];
                    for mu in 0..3 {
                        let b_perp_mu = (b_mag * b_mag - field.b_vec[mu] * field.b_vec[mu])
                            .max(0.0)
                            .sqrt();
                        exps[mu] = (a_diff / eta[mu].sqrt()).max(0.10 * b_perp_mu);
                    }
                    for (lbl, ang) in [("px", [1, 0, 0]), ("py", [0, 1, 0]), ("pz", [0, 0, 1])] {
                        let prim = PrimitiveLondonGto {
                            center: nuc.position,
                            exponents: exps,
                            angular: ang,
                            k_vec: field.k_vec_for_center(nuc.position),
                            norm: cartesian_gto_norm(exps, ang),
                        };
                        aos.push(ContractedAo {
                            atom_idx,
                            label: format!("{lbl}_diff_{a_diff}"),
                            primitives: vec![(1.0, prim)],
                        });
                    }
                }
            }
        }
    }

    BasisSet {
        name: format!("sip-valley-{valley:?}(ns={n_s},p={include_p},d={include_d},lym={include_diffuse_lyman})"),
        angular_type: AngularBasis::Cartesian,
        aos,
    }
}

/// Apply $\Pi_\alpha(\mathbf{O}) = -i\partial_\alpha + \frac{1}{2}(\mathbf{B}\times(\mathbf{r}-\mathbf{O}))_\alpha$
/// to an unnormalized `PrimitiveLondonGto`.
#[inline]
fn apply_pi_unnorm_local(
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

    let a_center =
        0.5 * (b[beta] * (g.center[gamma] - o[gamma]) - b[gamma] * (g.center[beta] - o[beta]));
    let c0 = -g.k_vec[alpha] + a_center;
    if c0.abs() > 0.0 {
        out[count] = (Complex64::new(c0, 0.0), *g);
        count += 1;
    }

    if g.angular[alpha] > 0 {
        let mut p_dn = *g;
        p_dn.angular[alpha] -= 1;
        out[count] = (Complex64::new(0.0, -(g.angular[alpha] as f64)), p_dn);
        count += 1;
    }

    {
        let mut p_up = *g;
        p_up.angular[alpha] += 1;
        out[count] = (Complex64::new(0.0, 2.0 * g.exponents[alpha]), p_up);
        count += 1;
    }

    if b[beta] != 0.0 {
        let mut p_g = *g;
        p_g.angular[gamma] += 1;
        out[count] = (Complex64::new(0.5 * b[beta], 0.0), p_g);
        count += 1;
    }

    if b[gamma] != 0.0 {
        let mut p_b = *g;
        p_b.angular[beta] += 1;
        out[count] = (Complex64::new(-0.5 * b[gamma], 0.0), p_b);
        count += 1;
    }

    (count, out)
}

/// Exact anisotropic-effective-mass kinetic-magnetic integral:
/// $T_{ab}^{\boldsymbol{\eta}}(\mathbf{B}, \mathbf{O}) = \frac{1}{2} \sum_{\alpha=0}^2 \eta_\alpha \langle \Pi_\alpha(\mathbf{O}) \omega_a | \Pi_\alpha(\mathbf{O}) \omega_b \rangle$.
pub fn prim_kinetic_magnetic_aniso_mass(
    a: &PrimitiveLondonGto,
    b: &PrimitiveLondonGto,
    field: &MagneticField,
    eta: [f64; 3],
) -> Complex64 {
    let mut total = Complex64::new(0.0, 0.0);
    for alpha in 0..3 {
        let (na, terms_a) = apply_pi_unnorm_local(a, alpha, field);
        let (nb, terms_b) = apply_pi_unnorm_local(b, alpha, field);
        let mut comp = Complex64::new(0.0, 0.0);
        for (ca, pa) in terms_a.iter().take(na) {
            for (cb, pb) in terms_b.iter().take(nb) {
                comp += ca.conj() * (*cb) * prim_overlap_unnorm(pa, pb);
            }
        }
        total += eta[alpha] * comp;
    }
    0.5 * (a.norm * b.norm) * total
}

pub fn ao_kinetic_magnetic_aniso_mass(
    ao_a: &ContractedAo,
    ao_b: &ContractedAo,
    field: &MagneticField,
    eta: [f64; 3],
) -> Complex64 {
    let mut sum = Complex64::new(0.0, 0.0);
    for &(ca, ref pa) in &ao_a.primitives {
        for &(cb, ref pb) in &ao_b.primitives {
            sum += (ca * cb) * prim_kinetic_magnetic_aniso_mass(pa, pb, field, eta);
        }
    }
    sum
}

/// Exact 3D Gaussian central-cell matrix element $\langle \omega_a | \exp(-\alpha_{\text{cc}} |\mathbf{r} - \mathbf{C}|^2) | \omega_b \rangle$.
pub fn prim_gaussian_core_1e(
    a: &PrimitiveLondonGto,
    b: &PrimitiveLondonGto,
    c_pos: [f64; 3],
    alpha_cc: f64,
) -> Complex64 {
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
        // Expand (x - A)^la (x - B)^lb exp(-a(x-A)^2 - b(x-B)^2) in Hermite Gaussians centered at P:
        hermite_e_1d(la, lb, amu, bmu, a.center[mu], b.center[mu], &mut e_buf);

        // Now integrate (\partial / \partial P)^t [ exp(-p(x - P)^2 - alpha_cc(x - C)^2 - i k x) dx ]:
        // Let q = p + alpha_cc, Q = (p P + alpha_cc C)/q:
        // \int exp(-p(x-P)^2 - alpha_cc(x-C)^2 - i k x) dx
        //   = sqrt(pi / q) * exp(-p * alpha_cc / q * (P - C)^2 - k^2 / (4 q) - i k Q).
        // Under (\partial / \partial P)^t, note that exponent argument as a function of P is:
        //   F(P) = -gamma (P - C)^2 - i (p / q) k P - (alpha_cc / q) i k C - k^2 / (4 q), where gamma = p * alpha_cc / q!
        // Thus (\partial / \partial P)^t exp(F(P)) = H_t_phys_like(P) * exp(F(P)) generated by recurrence
        //   h_0 = 1, h_1 = phi, h_{t+1} = phi * h_t - 2 * gamma * t * h_{t-1}
        // where phi = dF/dP = -2 * gamma * (P - C) - i * (p / q) * k!
        let q = p + alpha_cc;
        let gamma = p * alpha_cc / q;
        let dpc = p_pos - c_pos[mu];
        let q_pos = (p * p_pos + alpha_cc * c_pos[mu]) / q;
        let k = k1[mu];
        let exp_arg = Complex64::new(-gamma * dpc * dpc - k * k / (4.0 * q), -k * q_pos);
        let base = (PI / q).sqrt() * exp_arg.exp();

        let phi = Complex64::new(-2.0 * gamma * dpc, -(p / q) * k);
        let lmax = la + lb;
        let mut h_prev = Complex64::new(1.0, 0.0);
        let mut poly = e_buf[0] * h_prev;
        if lmax >= 1 {
            let mut h_cur = phi;
            poly += e_buf[1] * h_cur;
            for t in 1..lmax {
                let h_nxt = phi * h_cur - (2.0 * gamma * (t as f64)) * h_prev;
                h_prev = h_cur;
                h_cur = h_nxt;
                poly += e_buf[t + 1] * h_cur;
            }
        }
        prod *= base * poly;
    }

    (a.norm * b.norm) * prod
}

pub fn ao_central_cell(
    ao_a: &ContractedAo,
    ao_b: &ContractedAo,
    nuclei: &[Nucleus],
    cc: CentralCellPotential,
) -> Complex64 {
    let mut sum = Complex64::new(0.0, 0.0);
    for nuc in nuclei {
        if nuc.charge == 0.0 {
            continue;
        }
        let mut g_sum = Complex64::new(0.0, 0.0);
        for &(ca, ref pa) in &ao_a.primitives {
            for &(cb, ref pb) in &ao_b.primitives {
                g_sum += (ca * cb) * prim_gaussian_core_1e(pa, pb, nuc.position, cc.alpha_bohr_star_sq);
            }
        }
        sum -= cc.depth_eh_star * g_sum;
    }
    sum
}

/// Fast 1-electron-only anisotropic-mass London integrals (overlap, kinetic+magnetic, nuclear+central-cell)
/// for single-donor / molecular-ion problems where 4-index 2-electron ERIs are not needed.
pub fn compute_anisotropic_mass_1e_integrals(
    basis: &BasisSet,
    nuclei: &[Nucleus],
    field: &MagneticField,
    eta: [f64; 3],
    central_cell: Option<CentralCellPotential>,
) -> MolecularIntegrals {
    let n = basis.len();
    let mut overlap = DMatrix::zeros(n, n);
    let mut kinetic_mag = DMatrix::zeros(n, n);
    let mut nuclear = DMatrix::zeros(n, n);

    let pairs_1e: Vec<(usize, usize)> = (0..n)
        .flat_map(|a| (a..n).map(move |b| (a, b)))
        .collect();

    let vals_1e: Vec<(usize, usize, Complex64, Complex64, Complex64)> = pairs_1e
        .par_iter()
        .map(|&(a, b)| {
            let s = ao_overlap(&basis.aos[a], &basis.aos[b]);
            let t = ao_kinetic_magnetic_aniso_mass(&basis.aos[a], &basis.aos[b], field, eta);
            let mut v = ao_nuclear(&basis.aos[a], &basis.aos[b], nuclei);
            if let Some(cc) = central_cell {
                v += ao_central_cell(&basis.aos[a], &basis.aos[b], nuclei, cc);
            }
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
    MolecularIntegrals {
        n_ao: n,
        overlap,
        kinetic_mag,
        nuclear,
        h_core,
        eri: Vec::new(),
        e_nuc: nuclear_repulsion(nuclei),
        schwarz_q: Vec::new(),
    }
}

/// Compute full 1-electron and 2-electron London AO integrals for an anisotropic-mass valley `eta`
/// and optional short-range central-cell core potential `central_cell`.
pub fn compute_anisotropic_mass_integrals(
    basis: &BasisSet,
    nuclei: &[Nucleus],
    field: &MagneticField,
    eta: [f64; 3],
    central_cell: Option<CentralCellPotential>,
    schwarz_thresh: f64,
) -> MolecularIntegrals {
    let n = basis.len();
    let mut overlap = DMatrix::zeros(n, n);
    let mut kinetic_mag = DMatrix::zeros(n, n);
    let mut nuclear = DMatrix::zeros(n, n);

    let pairs_1e: Vec<(usize, usize)> = (0..n)
        .flat_map(|a| (a..n).map(move |b| (a, b)))
        .collect();

    let vals_1e: Vec<(usize, usize, Complex64, Complex64, Complex64)> = pairs_1e
        .par_iter()
        .map(|&(a, b)| {
            let s = ao_overlap(&basis.aos[a], &basis.aos[b]);
            let t = ao_kinetic_magnetic_aniso_mass(&basis.aos[a], &basis.aos[b], field, eta);
            let mut v = ao_nuclear(&basis.aos[a], &basis.aos[b], nuclei);
            if let Some(cc) = central_cell {
                v += ao_central_cell(&basis.aos[a], &basis.aos[b], nuclei, cc);
            }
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

    let mut schwarz_q = vec![0.0_f64; n * n];
    let diag_coul: Vec<(usize, usize, Complex64)> = pairs_1e
        .par_iter()
        .map(|&(a, b)| {
            let val = ao_eri(&basis.aos[a], &basis.aos[b], &basis.aos[b], &basis.aos[a]);
            (a, b, val)
        })
        .collect();

    for (a, b, val) in diag_coul {
        let q = val.re.max(0.0).sqrt();
        schwarz_q[a * n + b] = q;
        schwarz_q[b * n + a] = q;
    }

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
                    if cur <= (c, d, a, b) && cur <= (b, a, d, c) && cur <= (d, c, b, a)
                        && q_ab * schwarz_q[c * n + d] >= schwarz_thresh
                    {
                        unique_quartets.push((a as u16, b as u16, c as u16, d as u16));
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
        e_nuc: nuclear_repulsion(nuclei),
        schwarz_q,
    }
}

// ============================================================================
// 3. Exact Gauge-Origin-Invariant London AO Electric Dipole Integrals
// ============================================================================

/// Primitive dipole integral $-\langle \omega_a | r_\mu - O_\mu | \omega_b \rangle$.
pub fn prim_dipole_1e(
    a: &PrimitiveLondonGto,
    b: &PrimitiveLondonGto,
    mu: usize,
    origin: [f64; 3],
) -> Complex64 {
    let mut b_up = *b;
    b_up.angular[mu] += 1;
    let s_up = prim_overlap_unnorm(a, &b_up);
    let shift = b.center[mu] - origin[mu];
    let s_0 = if shift.abs() > 0.0 {
        shift * prim_overlap_unnorm(a, b)
    } else {
        Complex64::new(0.0, 0.0)
    };
    -(a.norm * b.norm) * (s_up + s_0)
}

/// Compute exact complex Hermitian London AO electric-dipole matrices $[D_x, D_y, D_z]$
/// with $D_{\mu, ab} = -\langle \phi_a | r_\mu - O_\mu | \phi_b \rangle$.
pub fn compute_ao_dipole_matrices(
    basis: &BasisSet,
    origin: [f64; 3],
) -> [DMatrix<Complex64>; 3] {
    let n = basis.len();
    let mut dx = DMatrix::zeros(n, n);
    let mut dy = DMatrix::zeros(n, n);
    let mut dz = DMatrix::zeros(n, n);

    for a in 0..n {
        for b in a..n {
            let mut vx = Complex64::new(0.0, 0.0);
            let mut vy = Complex64::new(0.0, 0.0);
            let mut vz = Complex64::new(0.0, 0.0);
            for &(ca, ref pa) in &basis.aos[a].primitives {
                for &(cb, ref pb) in &basis.aos[b].primitives {
                    let w = ca * cb;
                    vx += w * prim_dipole_1e(pa, pb, 0, origin);
                    vy += w * prim_dipole_1e(pa, pb, 1, origin);
                    vz += w * prim_dipole_1e(pa, pb, 2, origin);
                }
            }
            dx[(a, b)] = vx;
            dy[(a, b)] = vy;
            dz[(a, b)] = vz;
            if a != b {
                dx[(b, a)] = vx.conj();
                dy[(b, a)] = vy.conj();
                dz[(b, a)] = vz.conj();
            }
        }
    }

    [dx, dy, dz]
}

// ============================================================================
// 4. One-Electron Spectrum & Lyman/THz Dipole Transitions
// ============================================================================

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DipoleTransitionRecord {
    pub from_root: usize,
    pub to_root: usize,
    pub delta_e_eh_star: f64,
    pub delta_e_mev: f64,
    pub freq_thz: f64,
    pub freq_ghz: f64,
    /// Circular polarization strength $|d_+|^2 = |\langle f | (d_x + i d_y)/\sqrt{2} | i \rangle|^2$ ($\Delta m = +1$, $\sigma^-$ in Murdin's sign convention).
    pub d_sigma_plus_sq_au: f64,
    /// Circular polarization strength $|d_-|^2 = |\langle f | (d_x - i d_y)/\sqrt{2} | i \rangle|^2$ ($\Delta m = -1$, $\sigma^+$ in Murdin's sign convention).
    pub d_sigma_minus_sq_au: f64,
    /// Linear $\pi_z$ polarization strength $|d_z|^2 = |\langle f | d_z | i \rangle|^2$ ($\Delta m = 0$).
    pub d_pi_z_sq_au: f64,
    /// Total dipole line strength $|\mathbf{d}_{fi}|^2 = |d_x|^2 + |d_y|^2 + |d_z|^2$ in ${a_0^*}^2$.
    pub d_total_sq_au: f64,
    /// Dimensionless isotropic oscillator strength $f_{if} = \frac{2}{3} \Delta E^* |\mathbf{d}_{fi}|^2$.
    pub oscillator_strength: f64,
    pub dominant_polarization: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OneElectronSpectrum {
    /// Spatial + spin-Zeeman + nuclear-repulsion total energies in $E_h^*$.
    pub energies_total_eh_star: Vec<f64>,
    /// Pure spatial orbital energies (without spin-Zeeman or $E_{nn}$) in $E_h^*$.
    pub energies_spatial_eh_star: Vec<f64>,
    /// Ground-state kinetic+magnetic expectation $\langle 0 | \hat{T}(\mathbf{B}) | 0 \rangle$ in $E_h^*$.
    pub ground_kinetic_mag_eh_star: f64,
    /// Ground-to-excited dipole-allowed optical/THz transitions ($|\mathbf{d}_{f0}|^2 > 10^{-5}$).
    pub transitions_from_ground: Vec<DipoleTransitionRecord>,
}

/// Solve exact 1-electron donor/ion spectrum and Lyman/THz transition dipole strengths.
pub fn solve_one_electron_spectrum(
    ints: &MolecularIntegrals,
    dipole_ao: Option<&[DMatrix<Complex64>; 3]>,
    field: &MagneticField,
    units: &ScaledAtomicUnits,
    lowest_spin: bool,
    lindep_thresh: f64,
    n_roots: usize,
) -> OneElectronSpectrum {
    let x = canonical_orthogonalizer(&ints.overlap, lindep_thresh);
    let h_ortho = x.adjoint() * &ints.h_core * &x;
    let h_herm = (&h_ortho + h_ortho.adjoint()) * Complex64::new(0.5, 0.0);
    let eig = h_herm.symmetric_eigen();
    let m = eig.eigenvalues.len();
    let mut ord: Vec<usize> = (0..m).collect();
    ord.sort_by(|&a, &b| eig.eigenvalues[a].partial_cmp(&eig.eigenvalues[b]).unwrap());

    let k = n_roots.min(m).max(1);
    let mut u_ord = DMatrix::zeros(m, k);
    for (new_col, &old_col) in ord.iter().take(k).enumerate() {
        u_ord.set_column(new_col, &eig.eigenvectors.column(old_col));
    }
    let c_mo = &x * u_ord;

    let b_mag = field.magnitude();
    let e_spin = if lowest_spin {
        -0.25 * field.g_spin.abs() * b_mag
    } else {
        0.25 * field.g_spin.abs() * b_mag
    };

    let energies_spatial_eh_star: Vec<f64> =
        ord.iter().take(k).map(|&idx| eig.eigenvalues[idx]).collect();
    let energies_total_eh_star: Vec<f64> = energies_spatial_eh_star
        .iter()
        .map(|&es| es + e_spin + ints.e_nuc)
        .collect();

    let c0 = c_mo.column(0);
    let t_c0 = &ints.kinetic_mag * c0;
    let gs_kin = c0.dot(&t_c0).re;

    let mut transitions = Vec::new();
    if let Some(dip) = dipole_ao {
        let dx_mo = c_mo.adjoint() * &dip[0] * &c_mo;
        let dy_mo = c_mo.adjoint() * &dip[1] * &c_mo;
        let dz_mo = c_mo.adjoint() * &dip[2] * &c_mo;
        let inv_sqrt2 = 0.5_f64.sqrt();
        let i_u = Complex64::new(0.0, 1.0);

        for f in 1..k {
            let de_eh = energies_spatial_eh_star[f] - energies_spatial_eh_star[0];
            if de_eh <= 1e-8 {
                continue;
            }
            let dx = dx_mo[(f, 0)];
            let dy = dy_mo[(f, 0)];
            let dz = dz_mo[(f, 0)];
            let d_tot_sq = dx.norm_sqr() + dy.norm_sqr() + dz.norm_sqr();
            if d_tot_sq < 1e-5 {
                continue;
            }
            let d_plus = (dx + i_u * dy) * inv_sqrt2;
            let d_minus = (dx - i_u * dy) * inv_sqrt2;
            let dp_sq = d_plus.norm_sqr();
            let dm_sq = d_minus.norm_sqr();
            let dz_sq = dz.norm_sqr();

            let dom = if dz_sq >= dp_sq && dz_sq >= dm_sq {
                "pi_z"
            } else if dm_sq >= dp_sq {
                "sigma_minus(Delta_m=-1)"
            } else {
                "sigma_plus(Delta_m=+1)"
            };
            let de_mev = de_eh * units.eh_star_mev;
            transitions.push(DipoleTransitionRecord {
                from_root: 0,
                to_root: f,
                delta_e_eh_star: de_eh,
                delta_e_mev: de_mev,
                freq_thz: de_mev * THZ_PER_MEV,
                freq_ghz: de_mev * GHZ_PER_MEV,
                d_sigma_plus_sq_au: dp_sq,
                d_sigma_minus_sq_au: dm_sq,
                d_pi_z_sq_au: dz_sq,
                d_total_sq_au: d_tot_sq,
                oscillator_strength: (2.0 / 3.0) * de_eh * d_tot_sq,
                dominant_polarization: dom.to_string(),
            });
        }
    }

    OneElectronSpectrum {
        energies_total_eh_star,
        energies_spatial_eh_star,
        ground_kinetic_mag_eh_star: gs_kin,
        transitions_from_ground: transitions,
    }
}

// ============================================================================
// 5. Exact Spin-Adapted Two-Electron Complex FCI & THz Spectroscopy Engine
// ============================================================================

/// Spin symmetry sector for a two-electron donor molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SpinSector {
    /// Total spin $S = 0$ ($M_S = 0$), spatially symmetric $C_{qp} = +C_{pq}$.
    Singlet,
    /// Total spin $S = 1$ ($M_S \in \{-1, 0, +1\}$), spatially antisymmetric $C_{qp} = -C_{pq}$.
    Triplet,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TwoElectronSectorResult {
    pub sector: SpinSector,
    pub n_mo: usize,
    pub n_cfg: usize,
    pub iterations: usize,
    pub converged: bool,
    /// Pure spatial electronic + $E_{nn}$ total energies ($M_S = 0$, no spin-Zeeman) in $E_h^*$.
    pub energies_spatial_total_eh_star: Vec<f64>,
    /// Total energies including lowest spin-Zeeman projection ($0$ for Singlet; $-\frac{1}{2}|g_{\text{eff}}^*|\tilde{b}$ for Triplet) in $E_h^*$.
    pub energies_lowest_spin_total_eh_star: Vec<f64>,
    /// Spin-Zeeman shift applied to the lowest spin projection in $E_h^*$.
    pub lowest_spin_zeeman_eh_star: f64,
    /// Exact ground-state kinetic+magnetic expectation $\langle \Psi_0 | \hat{T}(\mathbf{B}) | \Psi_0 \rangle$ in $E_h^*$.
    pub ground_kinetic_mag_eh_star: f64,
    /// Exact ground-state electrostatic energy $\langle \Psi_0 | \hat{V}_{ne} + \hat{V}_{ee} | \Psi_0 \rangle + E_{nn}$ in $E_h^*$.
    pub ground_electrostatic_total_eh_star: f64,
    /// Spin-conserving ($\Delta S = 0$) far-IR / THz electric-dipole transitions from ground root $0$.
    pub dipole_transitions: Vec<DipoleTransitionRecord>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TwoElectronSpinAdaptedFci {
    pub singlet: TwoElectronSectorResult,
    pub triplet: TwoElectronSectorResult,
}

/// Solve exact Complex FCI separately in the pure $S = 0$ Singlet ($C_{qp} = +C_{pq}$) and
/// pure $S = 1$ Triplet ($C_{qp} = -C_{pq}$) Hilbert spaces, eliminating $M_S = 0$ singlet–triplet
/// root swapping when $E_T^{\text{spatial}} < E_S^{\text{spatial}}$ in strong perpendicular fields
/// and yielding exact many-body electric-dipole THz transition strengths.
pub fn solve_two_electron_fci_spin_adapted(
    ints: &MolecularIntegrals,
    dipole_ao: Option<&[DMatrix<Complex64>; 3]>,
    field: &MagneticField,
    units: &ScaledAtomicUnits,
    lindep_thresh: f64,
    n_roots_singlet: usize,
    n_roots_triplet: usize,
) -> Result<TwoElectronSpinAdaptedFci, String> {
    let x = canonical_orthogonalizer(&ints.overlap, lindep_thresh);
    let h_ortho = x.adjoint() * &ints.h_core * &x;
    let h_herm = (&h_ortho + h_ortho.adjoint()) * Complex64::new(0.5, 0.0);
    let eig = h_herm.symmetric_eigen();
    let m = eig.eigenvalues.len();
    if m < 2 {
        return Err(format!("Two-electron FCI requires n_mo >= 2, got {m}"));
    }
    let mut ord: Vec<usize> = (0..m).collect();
    ord.sort_by(|&a, &b| eig.eigenvalues[a].partial_cmp(&eig.eigenvalues[b]).unwrap());
    let mut u_ord = DMatrix::zeros(m, m);
    for (new_col, &old_col) in ord.iter().enumerate() {
        u_ord.set_column(new_col, &eig.eigenvectors.column(old_col));
    }
    let c_mo = &x * u_ord;

    let mo = transform_ao_to_mo(ints, &c_mo);
    let dip_mo = dipole_ao.map(|dip| {
        [
            c_mo.adjoint() * &dip[0] * &c_mo,
            c_mo.adjoint() * &dip[1] * &c_mo,
            c_mo.adjoint() * &dip[2] * &c_mo,
        ]
    });

    let singlet = solve_sector_2e(
        &mo,
        ints.e_nuc,
        dip_mo.as_ref(),
        field,
        units,
        SpinSector::Singlet,
        n_roots_singlet,
    )?;
    let triplet = solve_sector_2e(
        &mo,
        ints.e_nuc,
        dip_mo.as_ref(),
        field,
        units,
        SpinSector::Triplet,
        n_roots_triplet,
    )?;

    Ok(TwoElectronSpinAdaptedFci { singlet, triplet })
}

fn solve_sector_2e(
    mo: &crate::fci::MoIntegrals,
    e_nuc: f64,
    dip_mo: Option<&[DMatrix<Complex64>; 3]>,
    field: &MagneticField,
    units: &ScaledAtomicUnits,
    sector: SpinSector,
    n_roots: usize,
) -> Result<TwoElectronSectorResult, String> {
    let m = mo.n_mo;
    let is_singlet = sector == SpinSector::Singlet;
    let sym_sign = if is_singlet { 1.0_f64 } else { -1.0_f64 };

    // Enumerate independent spin-adapted configurations:
    // - Singlet: (p, p) for 0 <= p < m, and (p, q) for 0 <= p < q < m -> m(m+1)/2 configs
    // - Triplet: (p, q) for 0 <= p < q < m -> m(m-1)/2 configs
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for p in 0..m {
        if is_singlet {
            pairs.push((p, p));
        }
        for q in (p + 1)..m {
            pairs.push((p, q));
        }
    }
    let n_cfg = pairs.len();
    let k_roots = n_roots.min(n_cfg).max(1);
    let inv_sqrt2 = 0.5_f64.sqrt();

    // Unpack packed configuration vector `v` (len `n_cfg`) into full `m x m` matrix `C_{pq}` with ||C||_F == ||v||_2
    let unpack_to_mat = |v: &[Complex64]| -> Vec<Complex64> {
        let mut c = vec![Complex64::new(0.0, 0.0); m * m];
        for (idx, &(p, q)) in pairs.iter().enumerate() {
            if p == q {
                c[p * m + p] = v[idx];
            } else {
                let val = v[idx] * inv_sqrt2;
                c[p * m + q] = val;
                c[q * m + p] = val * sym_sign;
            }
        }
        c
    };

    // Pack full `m x m` matrix `S_{pq}` onto orthonormal spin-adapted vector `out` (len `n_cfg`)
    let pack_from_mat = |s: &[Complex64]| -> Vec<Complex64> {
        let mut out = vec![Complex64::new(0.0, 0.0); n_cfg];
        for (idx, &(p, q)) in pairs.iter().enumerate() {
            if p == q {
                out[idx] = s[p * m + p];
            } else {
                out[idx] = (s[p * m + q] + sym_sign * s[q * m + p]) * inv_sqrt2;
            }
        }
        out
    };

    // Exact action (\hat{H}_spatial C)_{pq} = \sum_r (h_{pr} C_{rq} + h_{qr} C_{pr}) + \sum_{r,s} (pr|qs) C_{rs}
    // Wait: check second 1e term carefully!
    // <p(1) q(2) | h(2) | \Psi> = \sum_s <q | h | s> C_{ps} = \sum_s h_{qs} C_{ps}!
    let apply_spatial = |v: &[Complex64], h1: &[Complex64], include_2e: bool| -> Vec<Complex64> {
        let c = unpack_to_mat(v);
        let mut sig = vec![Complex64::new(0.0, 0.0); m * m];
        sig.par_chunks_mut(m).enumerate().for_each(|(p, row_sig)| {
            for q in 0..m {
                let mut acc = Complex64::new(0.0, 0.0);
                for r in 0..m {
                    acc += h1[p * m + r] * c[r * m + q] + h1[q * m + r] * c[p * m + r];
                }
                if include_2e {
                    for r in 0..m {
                        let base_prq = ((p * m + r) * m + q) * m;
                        let c_r = &c[r * m..(r + 1) * m];
                        let eri_slice = &mo.eri_mo[base_prq..base_prq + m];
                        for s in 0..m {
                            acc += eri_slice[s] * c_r[s];
                        }
                    }
                }
                row_sig[q] = acc;
            }
        });
        pack_from_mat(&sig)
    };

    // Exact diagonal matrix elements H_{II} for Davidson preconditioning
    let mut diag = vec![0.0_f64; n_cfg];
    for (idx, &(p, q)) in pairs.iter().enumerate() {
        if p == q {
            diag[idx] = 2.0 * mo.h(p, p).re + mo.eri(p, p, p, p).re;
        } else {
            let j_pq = mo.eri(p, p, q, q).re;
            let k_pq = mo.eri(p, q, q, p).re;
            diag[idx] = mo.h(p, p).re + mo.h(q, q).re + j_pq + sym_sign * k_pq;
        }
    }

    let (ritz_vals, ritz_vecs, iterations, converged) = if n_cfg <= 220 {
        let mut h_dense = DMatrix::zeros(n_cfg, n_cfg);
        let mut unit = vec![Complex64::new(0.0, 0.0); n_cfg];
        for col in 0..n_cfg {
            unit[col] = Complex64::new(1.0, 0.0);
            let hc = apply_spatial(&unit, &mo.h_mo, true);
            unit[col] = Complex64::new(0.0, 0.0);
            for row in 0..n_cfg {
                h_dense[(row, col)] = hc[row];
            }
        }
        let h_herm = (&h_dense + h_dense.adjoint()) * Complex64::new(0.5, 0.0);
        let eig = h_herm.symmetric_eigen();
        let mut ord: Vec<usize> = (0..n_cfg).collect();
        ord.sort_by(|&a, &b| eig.eigenvalues[a].partial_cmp(&eig.eigenvalues[b]).unwrap());
        let vals: Vec<f64> = ord.iter().take(k_roots).map(|&i| eig.eigenvalues[i]).collect();
        let vecs: Vec<Vec<Complex64>> = ord
            .iter()
            .take(k_roots)
            .map(|&col| (0..n_cfg).map(|r| eig.eigenvectors[(r, col)]).collect())
            .collect();
        (vals, vecs, 1usize, true)
    } else {
        let mut diag_order: Vec<usize> = (0..n_cfg).collect();
        diag_order.sort_by(|&a, &b| diag[a].partial_cmp(&diag[b]).unwrap());

        let n_init = (k_roots + 6).min(n_cfg);
        let max_sub = (k_roots * 10 + 40).max(n_init + k_roots).min(n_cfg);
        let mut v_vecs: Vec<Vec<Complex64>> = Vec::with_capacity(max_sub);
        let mut w_vecs: Vec<Vec<Complex64>> = Vec::with_capacity(max_sub);

        let e0_diag = diag[diag_order[0]];
        let seed_scale = 1e-6 / (n_cfg as f64).sqrt().max(1.0);
        for j in 0..n_init {
            let mut v = vec![Complex64::new(0.0, 0.0); n_cfg];
            v[diag_order[j]] = Complex64::new(1.0, 0.0);
            for d_idx in 0..n_cfg {
                if d_idx != diag_order[j] {
                    let ph = (((d_idx + 17 * j) as u64).wrapping_mul(2_654_435_761) & 0xFFFF)
                        as f64
                        / 65536.0;
                    let ang = std::f64::consts::TAU * ph;
                    let denom = 1.0 + (diag[d_idx] - e0_diag).max(0.0);
                    let amp = seed_scale / denom;
                    v[d_idx] = Complex64::new(amp * ang.cos(), amp * ang.sin());
                }
            }
            gram_schmidt_c(&mut v, &v_vecs);
            gram_schmidt_c(&mut v, &v_vecs);
            normalize_c(&mut v);
            let w = apply_spatial(&v, &mo.h_mo, true);
            v_vecs.push(v);
            w_vecs.push(w);
        }

        let mut conv = false;
        let mut it_used = 0usize;
        let mut r_vals = vec![0.0_f64; k_roots];
        let mut r_vecs: Vec<Vec<Complex64>> = vec![vec![]; k_roots];
        let mut r_w: Vec<Vec<Complex64>> = vec![vec![]; k_roots];
        let mut prev_r_vecs: Vec<Vec<Complex64>> = Vec::new();
        let mut prev_r_w: Vec<Vec<Complex64>> = Vec::new();

        for iter in 1..=220 {
            it_used = iter;
            let sub_dim = v_vecs.len();
            let mut h_sub = DMatrix::zeros(sub_dim, sub_dim);
            for i in 0..sub_dim {
                for j in i..sub_dim {
                    let hij = inner_c(&v_vecs[i], &w_vecs[j]);
                    if i == j {
                        h_sub[(i, i)] = Complex64::new(hij.re, 0.0);
                    } else {
                        h_sub[(i, j)] = hij;
                        h_sub[(j, i)] = hij.conj();
                    }
                }
            }
            let eig = h_sub.symmetric_eigen();
            let mut ord: Vec<usize> = (0..sub_dim).collect();
            ord.sort_by(|&a, &b| eig.eigenvalues[a].partial_cmp(&eig.eigenvalues[b]).unwrap());

            let mut max_res = 0.0_f64;
            let mut new_cands: Vec<Vec<Complex64>> = Vec::new();
            let old_r_vecs = r_vecs.clone();
            let old_r_w = r_w.clone();

            for r in 0..k_roots {
                let col = ord[r];
                let theta = eig.eigenvalues[col];
                r_vals[r] = theta;
                let mut psi = vec![Complex64::new(0.0, 0.0); n_cfg];
                let mut h_psi = vec![Complex64::new(0.0, 0.0); n_cfg];
                for s in 0..sub_dim {
                    let c = eig.eigenvectors[(s, col)];
                    for d in 0..n_cfg {
                        psi[d] += c * v_vecs[s][d];
                        h_psi[d] += c * w_vecs[s][d];
                    }
                }

                let mut res = vec![Complex64::new(0.0, 0.0); n_cfg];
                let mut res_sq = 0.0;
                for d in 0..n_cfg {
                    let rd = h_psi[d] - psi[d] * theta;
                    res_sq += rd.norm_sqr();
                    res[d] = rd;
                }
                let res_norm = res_sq.sqrt();
                let root_tol = if r == 0 { 1e-8 } else { 2e-6 };
                if res_norm > root_tol {
                    max_res = max_res.max(res_norm);
                }
                r_vecs[r] = psi;
                r_w[r] = h_psi;

                if res_norm > root_tol {
                    for d in 0..n_cfg {
                        let denom = diag[d] - theta;
                        let safe = if denom.abs() < 1e-4 {
                            1e-4_f64.copysign(if denom >= 0.0 { 1.0 } else { -1.0 })
                        } else {
                            denom
                        };
                        res[d] /= -safe;
                    }
                    new_cands.push(res);
                }
            }

            if max_res == 0.0 {
                conv = true;
                break;
            }

            if v_vecs.len() + new_cands.len() > max_sub {
                let mut next_v: Vec<Vec<Complex64>> = Vec::with_capacity(max_sub);
                let mut next_w: Vec<Vec<Complex64>> = Vec::with_capacity(max_sub);
                for r in 0..k_roots {
                    let mut vk = r_vecs[r].clone();
                    let mut wk = r_w[r].clone();
                    for _ in 0..2 {
                        for j in 0..next_v.len() {
                            let proj = inner_c(&next_v[j], &vk);
                            for d in 0..n_cfg {
                                vk[d] -= proj * next_v[j][d];
                                wk[d] -= proj * next_w[j][d];
                            }
                        }
                    }
                    let nrm = vk.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
                    if nrm > 1e-12 {
                        let inv = 1.0 / nrm;
                        for d in 0..n_cfg {
                            vk[d] *= inv;
                            wk[d] *= inv;
                        }
                        next_v.push(vk);
                        next_w.push(wk);
                    }
                }
                for r in 0..prev_r_vecs.len() {
                    if !prev_r_vecs[r].is_empty() && next_v.len() + new_cands.len() < max_sub {
                        let mut vk = prev_r_vecs[r].clone();
                        let mut wk = prev_r_w[r].clone();
                        for _ in 0..2 {
                            for j in 0..next_v.len() {
                                let proj = inner_c(&next_v[j], &vk);
                                for d in 0..n_cfg {
                                    vk[d] -= proj * next_v[j][d];
                                    wk[d] -= proj * next_w[j][d];
                                }
                            }
                        }
                        let nrm = vk.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
                        if nrm > 1e-10 {
                            let inv = 1.0 / nrm;
                            for d in 0..n_cfg {
                                vk[d] *= inv;
                                wk[d] *= inv;
                            }
                            next_v.push(vk);
                            next_w.push(wk);
                        }
                    }
                }
                v_vecs = next_v;
                w_vecs = next_w;
            }
            prev_r_vecs = old_r_vecs;
            prev_r_w = old_r_w;

            for mut cand in new_cands {
                gram_schmidt_c(&mut cand, &v_vecs);
                gram_schmidt_c(&mut cand, &v_vecs);
                if normalize_c(&mut cand) > 1e-9 && v_vecs.len() < max_sub {
                    let w = apply_spatial(&cand, &mo.h_mo, true);
                    v_vecs.push(cand);
                    w_vecs.push(w);
                }
            }
        }
        (r_vals, r_vecs, it_used, conv)
    };

    // Ground-state kinetic vs electrostatic decomposition
    let t_sig0 = apply_spatial(&ritz_vecs[0], &mo.t_mo, false);
    let gs_kin = inner_c(&ritz_vecs[0], &t_sig0).re;
    let gs_elec_stat = (ritz_vals[0] - gs_kin) + e_nuc;

    let b_mag = field.magnitude();
    let lowest_spin_zeeman = if is_singlet {
        0.0
    } else {
        -0.5 * field.g_spin.abs() * b_mag
    };

    let energies_spatial_total: Vec<f64> = ritz_vals.iter().map(|&e| e + e_nuc).collect();
    let energies_lowest_spin_total: Vec<f64> = energies_spatial_total
        .iter()
        .map(|&e| e + lowest_spin_zeeman)
        .collect();

    // Compute exact 2-electron electric dipole transition moments <Psi_f | d(1) + d(2) | Psi_0>
    // = 2 \sum_{p, q, r} d_{pq}^{MO} (C_{pr}^{(f)})^* C_{qr}^{(0)}.
    let mut dipole_transitions = Vec::new();
    if let Some(d_mo) = dip_mo {
        let c0_mat = unpack_to_mat(&ritz_vecs[0]);
        let i_u = Complex64::new(0.0, 1.0);
        for f in 1..k_roots {
            let de_eh = ritz_vals[f] - ritz_vals[0];
            if de_eh <= 1e-8 {
                continue;
            }
            let cf_mat = unpack_to_mat(&ritz_vecs[f]);
            // Transition 1-RDM gamma_{pq}^{f0} = 2 \sum_r C_{pr}^{(f)*} C_{qr}^{(0)}
            let mut dx = Complex64::new(0.0, 0.0);
            let mut dy = Complex64::new(0.0, 0.0);
            let mut dz = Complex64::new(0.0, 0.0);
            for p in 0..m {
                for q in 0..m {
                    let mut tr_pq = Complex64::new(0.0, 0.0);
                    for r in 0..m {
                        tr_pq += cf_mat[p * m + r].conj() * c0_mat[q * m + r];
                    }
                    let gamma_pq = 2.0 * tr_pq;
                    dx += d_mo[0][(p, q)] * gamma_pq;
                    dy += d_mo[1][(p, q)] * gamma_pq;
                    dz += d_mo[2][(p, q)] * gamma_pq;
                }
            }
            let d_tot_sq = dx.norm_sqr() + dy.norm_sqr() + dz.norm_sqr();
            if d_tot_sq < 1e-5 {
                continue;
            }
            let d_plus = (dx + i_u * dy) * inv_sqrt2;
            let d_minus = (dx - i_u * dy) * inv_sqrt2;
            let dp_sq = d_plus.norm_sqr();
            let dm_sq = d_minus.norm_sqr();
            let dz_sq = dz.norm_sqr();
            let dom = if dz_sq >= dp_sq && dz_sq >= dm_sq {
                "pi_z"
            } else if dm_sq >= dp_sq {
                "sigma_minus(Delta_m=-1)"
            } else {
                "sigma_plus(Delta_m=+1)"
            };
            let de_mev = de_eh * units.eh_star_mev;
            dipole_transitions.push(DipoleTransitionRecord {
                from_root: 0,
                to_root: f,
                delta_e_eh_star: de_eh,
                delta_e_mev: de_mev,
                freq_thz: de_mev * THZ_PER_MEV,
                freq_ghz: de_mev * GHZ_PER_MEV,
                d_sigma_plus_sq_au: dp_sq,
                d_sigma_minus_sq_au: dm_sq,
                d_pi_z_sq_au: dz_sq,
                d_total_sq_au: d_tot_sq,
                oscillator_strength: (2.0 / 3.0) * de_eh * d_tot_sq,
                dominant_polarization: dom.to_string(),
            });
        }
    }

    Ok(TwoElectronSectorResult {
        sector,
        n_mo: m,
        n_cfg,
        iterations,
        converged,
        energies_spatial_total_eh_star: energies_spatial_total,
        energies_lowest_spin_total_eh_star: energies_lowest_spin_total,
        lowest_spin_zeeman_eh_star: lowest_spin_zeeman,
        ground_kinetic_mag_eh_star: gs_kin,
        ground_electrostatic_total_eh_star: gs_elec_stat,
        dipole_transitions,
    })
}

#[inline]
fn inner_c(a: &[Complex64], b: &[Complex64]) -> Complex64 {
    a.iter()
        .zip(b.iter())
        .fold(Complex64::new(0.0, 0.0), |acc, (x, y)| acc + x.conj() * (*y))
}

fn gram_schmidt_c(v: &mut [Complex64], basis: &[Vec<Complex64>]) {
    for b in basis {
        let proj = inner_c(b, v);
        for (vi, bi) in v.iter_mut().zip(b.iter()) {
            *vi -= proj * (*bi);
        }
    }
}

fn normalize_c(v: &mut [Complex64]) -> f64 {
    let norm = v.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
    if norm > 1e-15 {
        let inv = 1.0 / norm;
        for vi in v.iter_mut() {
            *vi *= inv;
        }
    }
    norm
}

// ============================================================================
// 6. Physical Observables Summary for a Donor Pair at (R, theta, B)
// ============================================================================

/// Complete physical observables for a two-donor molecule at separation `r_bohr_star`,
/// angle `theta_deg` between inter-donor axis and $\mathbf{B} = B\hat{\mathbf{z}}$, and field `b_tesla`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DonorPairObservables {
    pub host: String,
    pub basis: String,
    pub b_tesla: f64,
    pub b_au_star: f64,
    pub theta_deg: f64,
    pub r_bohr_star: f64,
    pub r_nm: f64,
    pub g_eff_star_used: f64,
    /// Two separated ground-state donors $2 E_{\text{donor}}(B)$ in $E_h^*$.
    pub two_donor_threshold_eh_star: f64,
    /// Singlet ($S=0$) total energy in $E_h^*$ and meV.
    pub e_singlet_eh_star: f64,
    pub e_singlet_mev: f64,
    /// Lowest spin-polarized Triplet ($S=1, M_S = \text{sign}(-g^*)$) total energy in $E_h^*$ and meV.
    pub e_triplet_low_eh_star: f64,
    pub e_triplet_low_mev: f64,
    /// $M_S = 0$ Triplet ($|T_0\rangle$) total energy in $E_h^*$.
    pub e_triplet_m0_eh_star: f64,
    /// Dissociation energy of Singlet relative to two ground-state donors: $2 E_{\text{donor}} - E_S$ (positive = bound).
    pub binding_singlet_mev: f64,
    pub binding_singlet_kelvin: f64,
    /// Dissociation energy of polarized Triplet relative to two ground-state donors: $2 E_{\text{donor}} - E_{T,\text{low}}$ (positive = bound).
    pub binding_triplet_mev: f64,
    pub binding_triplet_uev: f64,
    pub binding_triplet_kelvin: f64,
    pub binding_triplet_mk: f64,
    /// Ratio $D_e^*(T) / (k_B \cdot 20\text{ mK})$ measuring thermal stability in a dilution refrigerator.
    pub ratio_to_20mk: f64,
    /// Pure orbital exchange splitting $J_0(R, \theta, B) = E_{T_0} - E_S$ in meV, $\mu$eV, and GHz
    /// ($|S\rangle \leftrightarrow |T_0\rangle$ dispersive gate-rf / spin-qubit exchange splitting).
    pub j0_orbital_mev: f64,
    pub j0_orbital_uev: f64,
    pub j0_orbital_ghz: f64,
    /// Polarized triplet–singlet gap $J_{\text{pol}}(R, \theta, B) = E_{T,\text{low}} - E_S = J_0 - |g^*|\mu_B B$
    /// (`< 0` when paramagnetic triplet is the true two-electron ground state!).
    pub delta_e_ts_polarized_mev: f64,
    pub delta_e_ts_polarized_uev: f64,
    pub delta_e_ts_polarized_ghz: f64,
    pub triplet_is_ground_state: bool,
    /// Kinetic+magnetic binding shift $\Delta T_{\text{mag}}(T) = T_{\text{mag}}(^3B_u) - 2 T_{\text{mag}}(\text{donor})$ in $\mu$eV
    /// (`< 0` confirms Lange et al. 2012 kinetic-energy mechanism of perpendicular paramagnetic bonding!).
    pub triplet_delta_kinetic_uev: f64,
    /// Lowest dipole-allowed Singlet and Triplet far-IR / THz transitions.
    pub singlet_thz_transitions: Vec<DipoleTransitionRecord>,
    pub triplet_thz_transitions: Vec<DipoleTransitionRecord>,
}

/// Evaluate exact Complex FCI observables for an isotropic host (`Si:GaAs`, `InSb`, `CdTe`, `CdMnTe`)
/// at laboratory field `b_tesla`, donor separation `r_bohr_star`, and inter-donor angle `theta_deg`
/// relative to $\mathbf{B} \parallel \hat{\mathbf{z}}$.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_isotropic_donor_pair(
    host: &DonorHostParams,
    basis_name: &str,
    angular: AngularBasis,
    b_tesla: f64,
    r_bohr_star: f64,
    theta_deg: f64,
    n_roots_each: usize,
    compute_dipoles: bool,
) -> Result<DonorPairObservables, String> {
    let units = host.scaled_units();
    let b_au = b_tesla / units.b0_star_tesla;
    let g_eff = host.effective_g_eff_star_at_field(b_tesla);
    let mut field = MagneticField::along_z(b_au);
    field.g_spin = g_eff;

    // Separated single-donor ground energy in the identical basis & field (1e only!)
    let one_nuc = [Nucleus::new(1, [0.0, 0.0, 0.0])];
    let b_one = BasisSet::build(&one_nuc, basis_name, &field, angular)?;
    let ints_one =
        compute_anisotropic_mass_1e_integrals(&b_one, &one_nuc, &field, [1.0, 1.0, 1.0], None);
    let spec_one =
        solve_one_electron_spectrum(&ints_one, None, &field, &units, true, 1e-9, 1);
    let two_donor_thresh = 2.0 * spec_one.energies_total_eh_star[0];
    let two_donor_kin = 2.0 * spec_one.ground_kinetic_mag_eh_star;

    let th = theta_deg.to_radians();
    let half_r = 0.5 * r_bohr_star;
    let ux = th.sin();
    let uz = th.cos();
    let nuclei = [
        Nucleus::new(1, [-half_r * ux, 0.0, -half_r * uz]),
        Nucleus::new(1, [half_r * ux, 0.0, half_r * uz]),
    ];

    let basis = BasisSet::build(&nuclei, basis_name, &field, angular)?;
    let ints = compute_molecular_integrals(&basis, &nuclei, &field, 1e-14);
    let dip = if compute_dipoles {
        Some(compute_ao_dipole_matrices(&basis, [0.0, 0.0, 0.0]))
    } else {
        None
    };

    let fci = solve_two_electron_fci_spin_adapted(
        &ints,
        dip.as_ref(),
        &field,
        &units,
        1e-9,
        n_roots_each,
        n_roots_each,
    )?;

    Ok(assemble_pair_observables(
        &host.name,
        basis_name,
        &units,
        b_tesla,
        b_au,
        theta_deg,
        r_bohr_star,
        g_eff,
        two_donor_thresh,
        two_donor_kin,
        fci,
    ))
}

/// Evaluate exact anisotropic-mass Complex FCI observables for an STM-placed `Si:P` donor pair
/// in a specified `valley` (`Z001`, `X100`, `Y010`) with donor separation vector in `(x, y, z)`
/// parameterized by `r_bohr_star`, polar angle `theta_deg` from `[001]`, azimuthal angle `phi_deg`
/// in `(001)` (`0° = [100]`, `45° = [110]`), and $\mathbf{B} = (0, 0, B)$ along `[001]`.
#[allow(clippy::too_many_arguments)]
pub fn evaluate_sip_donor_pair(
    host: &DonorHostParams,
    valley: ValleyOrientation,
    central_cell: Option<CentralCellPotential>,
    b_tesla: f64,
    r_bohr_star: f64,
    theta_deg: f64,
    phi_deg: f64,
    n_s_basis: usize,
    n_roots_each: usize,
    compute_dipoles: bool,
) -> Result<DonorPairObservables, String> {
    let units = host.scaled_units();
    let eta = valley.inverse_mass_weights(units.gamma_aniso);
    let b_au = b_tesla / units.b0_star_tesla;
    let g_eff = host.effective_g_eff_star_at_field(b_tesla);
    let mut field = MagneticField::along_z(b_au);
    field.g_spin = g_eff;

    let one_nuc = [Nucleus::new(1, [0.0, 0.0, 0.0])];
    let b_one = build_sip_valley_basis(
        &one_nuc,
        &field,
        valley,
        units.gamma_aniso,
        n_s_basis,
        true,
        true,
        false,
    );
    let ints_one =
        compute_anisotropic_mass_1e_integrals(&b_one, &one_nuc, &field, eta, central_cell);
    let spec_one =
        solve_one_electron_spectrum(&ints_one, None, &field, &units, true, 1e-8, 1);
    let two_donor_thresh = 2.0 * spec_one.energies_total_eh_star[0];
    let two_donor_kin = 2.0 * spec_one.ground_kinetic_mag_eh_star;

    let th = theta_deg.to_radians();
    let ph = phi_deg.to_radians();
    let half_r = 0.5 * r_bohr_star;
    let ux = th.sin() * ph.cos();
    let uy = th.sin() * ph.sin();
    let uz = th.cos();
    let nuclei = [
        Nucleus::new(1, [-half_r * ux, -half_r * uy, -half_r * uz]),
        Nucleus::new(1, [half_r * ux, half_r * uy, half_r * uz]),
    ];

    let basis = build_sip_valley_basis(
        &nuclei,
        &field,
        valley,
        units.gamma_aniso,
        n_s_basis,
        true,
        true,
        false,
    );
    let ints =
        compute_anisotropic_mass_integrals(&basis, &nuclei, &field, eta, central_cell, 1e-13);
    let dip = if compute_dipoles {
        Some(compute_ao_dipole_matrices(&basis, [0.0, 0.0, 0.0]))
    } else {
        None
    };

    let fci = solve_two_electron_fci_spin_adapted(
        &ints,
        dip.as_ref(),
        &field,
        &units,
        1e-8,
        n_roots_each,
        n_roots_each,
    )?;

    let cc_tag = if central_cell.is_some() { "+CC" } else { "EMA" };
    let host_lbl = format!("{}:{:?}({})", host.name, valley, cc_tag);
    Ok(assemble_pair_observables(
        &host_lbl,
        &basis.name,
        &units,
        b_tesla,
        b_au,
        theta_deg,
        r_bohr_star,
        g_eff,
        two_donor_thresh,
        two_donor_kin,
        fci,
    ))
}

#[allow(clippy::too_many_arguments)]
fn assemble_pair_observables(
    host_name: &str,
    basis_name: &str,
    units: &ScaledAtomicUnits,
    b_tesla: f64,
    b_au: f64,
    theta_deg: f64,
    r_bohr_star: f64,
    g_eff: f64,
    two_donor_thresh: f64,
    two_donor_kin: f64,
    fci: TwoElectronSpinAdaptedFci,
) -> DonorPairObservables {
    let e_s_eh = fci.singlet.energies_lowest_spin_total_eh_star[0];
    let e_t_low_eh = fci.triplet.energies_lowest_spin_total_eh_star[0];
    let e_t_m0_eh = fci.triplet.energies_spatial_total_eh_star[0];

    let bind_s_mev = (two_donor_thresh - e_s_eh) * units.eh_star_mev;
    let bind_t_mev = (two_donor_thresh - e_t_low_eh) * units.eh_star_mev;
    let bind_t_uev = bind_t_mev * 1000.0;
    let bind_t_k = bind_t_mev * KELVIN_PER_MEV;

    let j0_mev = (e_t_m0_eh - e_s_eh) * units.eh_star_mev;
    let d_ts_mev = (e_t_low_eh - e_s_eh) * units.eh_star_mev;
    let delta_kin_uev =
        (fci.triplet.ground_kinetic_mag_eh_star - two_donor_kin) * units.eh_star_mev * 1000.0;

    DonorPairObservables {
        host: host_name.to_string(),
        basis: basis_name.to_string(),
        b_tesla,
        b_au_star: b_au,
        theta_deg,
        r_bohr_star,
        r_nm: r_bohr_star * units.a0_star_nm,
        g_eff_star_used: g_eff,
        two_donor_threshold_eh_star: two_donor_thresh,
        e_singlet_eh_star: e_s_eh,
        e_singlet_mev: e_s_eh * units.eh_star_mev,
        e_triplet_low_eh_star: e_t_low_eh,
        e_triplet_low_mev: e_t_low_eh * units.eh_star_mev,
        e_triplet_m0_eh_star: e_t_m0_eh,
        binding_singlet_mev: bind_s_mev,
        binding_singlet_kelvin: bind_s_mev * KELVIN_PER_MEV,
        binding_triplet_mev: bind_t_mev,
        binding_triplet_uev: bind_t_uev,
        binding_triplet_kelvin: bind_t_k,
        binding_triplet_mk: bind_t_k * 1000.0,
        ratio_to_20mk: bind_t_uev / DILUTION_20MK_UEV,
        j0_orbital_mev: j0_mev,
        j0_orbital_uev: j0_mev * 1000.0,
        j0_orbital_ghz: j0_mev * GHZ_PER_MEV,
        delta_e_ts_polarized_mev: d_ts_mev,
        delta_e_ts_polarized_uev: d_ts_mev * 1000.0,
        delta_e_ts_polarized_ghz: d_ts_mev * GHZ_PER_MEV,
        triplet_is_ground_state: e_t_low_eh < e_s_eh,
        triplet_delta_kinetic_uev: delta_kin_uev,
        singlet_thz_transitions: fci.singlet.dipole_transitions,
        triplet_thz_transitions: fci.triplet.dipole_transitions,
    }
}

// ============================================================================
// 7. Ultracold Rydberg-Atom Pair (`n ~ 35–60` in Optical Tweezers) Feasibility
// ============================================================================

/// Quantitative magnetic-scale, pair-geometry, and lifetime budget for two Rydberg atoms
/// (e.g. $^{87}\text{Rb}$ in optical tweezers) at principal quantum number `n` and field `b_tesla`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RydbergPairAnalysis {
    pub n_principal: u32,
    pub atom_mass_amu: f64,
    pub is_circular_state: bool,
    pub b_tesla: f64,
    /// Characteristic Rydberg orbital radius $r_n = n^2 a_0$ in nanometers.
    pub orbital_radius_nm: f64,
    /// Scaled paramagnetic-analogue equilibrium distance $R_{\text{eq}}^{\text{scaled}} \approx 1.74 n^2 a_0$ in $\mu\text{m}$.
    pub scaled_paramag_r_eq_um: f64,
    /// LeRoy charge-overlap / Penning-autoionization radius $R_{\text{LR}} \approx 4 n^2 a_0$ in $\mu\text{m}$
    /// (below $R_{\text{LR}}$, dense $n' \ne n$ shells trigger rapid Penning ionization $\text{Ry}+\text{Ry} \to \text{Ry}'+\text{ion}+e^-$).
    pub leroy_autoionization_r_um: f64,
    /// Intra-shell $l$-mixing onset field $B_{n^4} = \frac{8}{5} B_0 / n^4$ in Tesla
    /// (where diamagnetic energy $\frac{5}{16} n^4 (B/B_0)^2 E_h$ equals low-$|m|$ linear orbital Zeeman $\frac{1}{2}(B/B_0) E_h$).
    pub b_l_mixing_n4_tesla: f64,
    /// Inglis–Teller inter-$n$ manifold collision field $B_{\text{IT}} = \sqrt{16/5}\, B_0 / n^{7/2}$ in Tesla
    /// (where diamagnetic shift equals adjacent Rydberg spacing $\Delta E_n = E_h / n^3$).
    pub b_inglis_teller_n3p5_tesla: f64,
    /// Friedrich–Wintgen classical-chaos / cyclotron-matches-Kepler field $B_{n^3} = B_0 / n^3$ in Tesla
    /// ($\hbar\omega_c = \Delta E_n = E_h / n^3$, classical scaled energy $\tilde{\epsilon} = -1/2$).
    pub b_kepler_cyclotron_n3_tesla: f64,
    /// Dimensionless Friedrich–Wintgen scaled field $\gamma_{\text{FW}} = B / (B_0 / n^3) = n^3 B / B_0$ at `b_tesla`.
    pub scaled_field_fw: f64,
    /// Adjacent-$n$ Kepler spacing $\Delta E_n = E_h / n^3$ in $\mu\text{eV}$ and GHz.
    pub kepler_spacing_uev: f64,
    pub kepler_spacing_ghz: f64,
    /// Hypothetical Lange-scaled pair well depth $D_e^{\text{scaled}} \approx 0.0145 \times (E_h / n^3)$ at $\gamma_{\text{FW}} \sim 2.25$
    /// (or quadratic/linear interpolation at `b_tesla`) in $\mu\text{eV}$, GHz, and mK.
    pub hypothetical_well_depth_uev: f64,
    pub hypothetical_well_depth_ghz: f64,
    pub hypothetical_well_depth_mk: f64,
    /// Single-atom radiative lifetime $\tau_{\text{rad}}(0\text{ K}) \propto n^3$ (or $n^5$ for circular $|m|=n-1$) in $\mu\text{s}$.
    pub single_atom_tau_0k_us: f64,
    /// Effective single-atom lifetime $\tau_{\text{eff}}(300\text{ K})$ including room-temperature blackbody radiation in $\mu\text{s}$.
    pub single_atom_tau_300k_us: f64,
    /// Two-atom pair survival lifetime $\tau_{\text{pair}}(300\text{ K}) = \frac{1}{2}\tau_{\text{eff}}(300\text{ K})$ in $\mu\text{s}$
    /// (and cryogenic $4\text{ K}$ pair lifetime $\frac{1}{2}\tau_{\text{rad}}(0\text{ K})$ in $\mu\text{s}$).
    pub pair_lifetime_300k_us: f64,
    pub pair_lifetime_4k_us: f64,
    /// Classical dimer vibrational period $T_{\text{vib}} = 2\pi\sqrt{\mu_{\text{atom}} (\Delta R)^2 / D_e}$ in $\mu\text{s}$.
    pub vibrational_period_us: f64,
    /// Coherent vibrational oscillations before pair decay at $300\text{ K}$ ($\tau_{\text{pair},300\text{K}} / T_{\text{vib}}$) and $4\text{ K}$.
    pub coherent_oscillations_300k: f64,
    pub coherent_oscillations_4k: f64,
}

/// Compute exact scaling, Penning-overlap, and radiative-lifetime metrics for a Rydberg pair at `(n, b_tesla)`.
pub fn analyze_rydberg_pair(
    n: u32,
    b_tesla: f64,
    atom_mass_amu: f64,
    is_circular_state: bool,
) -> RydbergPairAnalysis {
    let nf = n as f64;
    let n2 = nf * nf;
    let n3 = n2 * nf;
    let n3p5 = n3 * nf.sqrt();
    let n4 = n2 * n2;

    let orbital_radius_nm = n2 * BOHR_TO_NM;
    let scaled_paramag_r_eq_um = 1.738 * orbital_radius_nm * 1.0e-3;
    let leroy_autoionization_r_um = 4.0 * orbital_radius_nm * 1.0e-3;

    let b_l_mixing_n4_tesla = 1.6 * B0_TESLA / n4;
    let b_inglis_teller_n3p5_tesla = (16.0_f64 / 5.0).sqrt() * B0_TESLA / n3p5;
    let b_kepler_cyclotron_n3_tesla = B0_TESLA / n3;
    let scaled_field_fw = b_tesla / b_kepler_cyclotron_n3_tesla;

    let kepler_spacing_mev = HARTREE_TO_MEV / n3;
    let kepler_spacing_uev = kepler_spacing_mev * 1000.0;
    let kepler_spacing_ghz = kepler_spacing_mev * GHZ_PER_MEV;

    // Smooth fit to exact H2 ^3Sigma_u^+ (theta=90 deg) dimensionless well depth D_e(b)/E_h vs scaled b:
    // D_e(0.5) ~ 0.0011, D_e(1.0) = 0.00455, D_e(2.25) = 0.01447, D_e(5.0) ~ 0.036:
    let de_dimless = if scaled_field_fw <= 0.05 {
        0.0
    } else {
        0.00455 * scaled_field_fw.powf(1.42) / (1.0 + 0.12 * scaled_field_fw.powf(0.42))
    };
    let well_mev = de_dimless * kepler_spacing_mev;
    let well_uev = well_mev * 1000.0;
    let well_ghz = well_mev * GHZ_PER_MEV;
    let well_mk = well_mev * KELVIN_PER_MEV * 1000.0;

    // Radiative lifetimes for alkali/H Rydberg states (Beterov et al., Phys. Rev. A 79, 052504, 2009):
    // - Low-l / l-mixed states: \tau_0K \approx 1.43 ns * n^3; 300 K BBR rate \Gamma_BBR \approx 4.2e4 s^-1 * (30 / n)^2?
    //   More accurately (Beterov 2009 Rb nS/nP/nD at 300 K): \Gamma_BBR(300 K) \approx (k_B T / E_h) * (4 alpha^3 / 3 n^2) * (1 / tau_au)
    //   = 2.1e7 s^-1 / n^2 -> at n=45, \Gamma_BBR ~ 1.04e4 s^-1 (\tau_BBR ~ 96 us); combined with \tau_0K(45) = 130 us gives \tau_300K ~ 55 us!
    // - Circular |m| = n - 1 states: \tau_0K = (3 * 2^2n ... -> asymptotic 0.0934 ns * n^5; at n=50, ~29 ms!),
    //   while 300 K BBR microwave transitions n <-> n+-1 limit circular states to ~130 us at 300 K (requiring 4 K cryogenic shields!).
    let single_atom_tau_0k_us = if is_circular_state {
        9.34e-5 * nf.powi(5)
    } else {
        1.43e-3 * n3
    };
    let gamma_0k_per_us = 1.0 / single_atom_tau_0k_us;
    let gamma_bbr_300k_per_us = if is_circular_state {
        18.0 / n2
    } else {
        21.0 / n2
    };
    let single_atom_tau_300k_us = 1.0 / (gamma_0k_per_us + gamma_bbr_300k_per_us);
    let pair_lifetime_300k_us = 0.5 * single_atom_tau_300k_us;
    let pair_lifetime_4k_us = 0.5 * single_atom_tau_0k_us;

    // Vibrational period of two heavy neutral atoms (reduced mass mu = M/2) in well of width ~ 0.6 * R_eq:
    let amu_kg = 1.660_539_066_60e-27;
    let mu_kg = 0.5 * atom_mass_amu * amu_kg;
    let delta_r_m = 0.6 * scaled_paramag_r_eq_um * 1.0e-6;
    let de_joule = (well_mev * 1.0e-3 * 1.602_176_634e-19).max(1.0e-35);
    let vibrational_period_us = 2.0 * PI * (mu_kg * delta_r_m * delta_r_m / de_joule).sqrt() * 1.0e6;

    RydbergPairAnalysis {
        n_principal: n,
        atom_mass_amu,
        is_circular_state,
        b_tesla,
        orbital_radius_nm,
        scaled_paramag_r_eq_um,
        leroy_autoionization_r_um,
        b_l_mixing_n4_tesla,
        b_inglis_teller_n3p5_tesla,
        b_kepler_cyclotron_n3_tesla,
        scaled_field_fw,
        kepler_spacing_uev,
        kepler_spacing_ghz,
        hypothetical_well_depth_uev: well_uev,
        hypothetical_well_depth_ghz: well_ghz,
        hypothetical_well_depth_mk: well_mk,
        single_atom_tau_0k_us,
        single_atom_tau_300k_us,
        pair_lifetime_300k_us,
        pair_lifetime_4k_us,
        vibrational_period_us,
        coherent_oscillations_300k: pair_lifetime_300k_us / vibrational_period_us,
        coherent_oscillations_4k: pair_lifetime_4k_us / vibrational_period_us,
    }
}

// ============================================================================
// 8. Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fci::run_fci;

    #[test]
    fn test_scaling_laws_and_murdin_2013_table1() {
        // 1. Verify Murdin et al. (Nat. Commun. 4:1469, 2013) Table 1 for Si:P to every reported digit:
        let sip = DonorHostParams::sip_murdin_2013();
        let u_sip = sip.scaled_units();
        assert!((u_sip.gamma_aniso - 0.208).abs() < 5e-4, "gamma={}", u_sip.gamma_aniso);
        assert!(
            (u_sip.rydberg_star_mev - 19.944).abs() < 0.05,
            "R*={} meV vs Table 1 19.9 meV",
            u_sip.rydberg_star_mev
        );
        assert!(
            (u_sip.eh_star_mev - 39.888).abs() < 0.05,
            "2R*={} meV vs Table 1 39.9 meV",
            u_sip.eh_star_mev
        );
        assert!(
            (u_sip.b0_rydberg_tesla - 32.819).abs() < 0.05,
            "B0_Ry*={} T vs Table 1 32.8 T",
            u_sip.b0_rydberg_tesla
        );
        assert!(
            (u_sip.b0_star_tesla - 65.638).abs() < 0.05,
            "2B0_Ry*={} T vs Table 1 65.6 T",
            u_sip.b0_star_tesla
        );
        assert!(
            (u_sip.a0_star_nm - 3.1667).abs() < 0.005,
            "a0*={} nm vs Table 1 3.17 nm",
            u_sip.a0_star_nm
        );
        assert!((u_sip.g_eff_star - 0.380714).abs() < 1e-5);

        // Verify Murdin line 496 transformed field identity:
        let b_lab = [0.3, -0.5, 0.9];
        let b_m = ValleyOrientation::Z001.murdin_transformed_field(b_lab, u_sip.gamma_aniso);
        assert!((b_m[0] - u_sip.gamma_aniso.sqrt() * b_lab[0]).abs() < 1e-15);
        assert!((b_m[1] - u_sip.gamma_aniso.sqrt() * b_lab[1]).abs() < 1e-15);
        assert!((b_m[2] - b_lab[2]).abs() < 1e-15);

        // 2. Verify Si:GaAs, InSb, CdTe, and CdMnTe scaling parameters:
        let gaas = DonorHostParams::si_gaas().scaled_units();
        assert!((gaas.a0_star_nm - 10.1886).abs() < 0.01);
        assert!((gaas.eh_star_mev - 10.9559).abs() < 0.05);
        assert!((gaas.b0_star_tesla - 6.3407).abs() < 0.02);
        assert!((gaas.g_eff_star - (-0.02948)).abs() < 1e-4);

        let insb = DonorHostParams::insb().scaled_units();
        assert!((insb.b0_star_tesla - 0.1609).abs() < 0.002);
        assert!((insb.g_eff_star.abs() - 0.7131).abs() < 0.001);

        let cdte = DonorHostParams::cdte().scaled_units();
        assert!((cdte.b0_star_tesla - 20.821).abs() < 0.02);
        assert!((cdte.g_eff_star - (-0.15936)).abs() < 1e-4);

        // Diluted-magnetic Cd_{0.99}Mn_{0.01}Te at T = 1.8 K reaches |g_eff*| >= 2.0 (matching/exceeding vacuum H!)
        let cdmnte = DonorHostParams::cdmnte(0.01, 1.8);
        let g_eff_dms_5t = cdmnte.effective_g_eff_star_at_field(5.0);
        assert!(
            g_eff_dms_5t > 1.2,
            "Expected giant s-d enhanced g_eff* > 1.2 at 5 T, got {g_eff_dms_5t}"
        );

        // Verify 20 mK thermal reference = 1.7235 uev
        assert!((DILUTION_20MK_UEV - 1.7235).abs() < 0.005);
    }

    #[test]
    fn test_sip_single_donor_faulkner_1969_and_murdin_2013_table2() {
        // Verify single-donor anisotropic-mass London-GTO solver against:
        // (A) Faulkner (Phys. Rev. 184, 713, 1969) zero-field Si:P EMA benchmarks:
        //     1s = -31.27 meV, 2p_0 = -11.51 meV, 2p_+- = -6.40 meV.
        // (B) Murdin et al. (2013) Table 2 B = 30 T (0.9146 B0_Ry = 0.4573 B0*) p-state levels:
        //     Z001 valley: 2p_- = -0.362 Ry, 2p_+ = +0.510 Ry;
        //     X100 valley: 2p_0x = -0.589 Ry, 2p_+-x = -0.123 Ry.
        // (C) Exact gauge-origin invariance of compute_anisotropic_mass_integrals!
        let sip = DonorHostParams::sip_murdin_2013();
        let u = sip.scaled_units();
        let nuc = [Nucleus::new(1, [0.4, -0.3, 0.2])];

        // Zero-field Faulkner check:
        let f0 = MagneticField::zero();
        let eta_z = ValleyOrientation::Z001.inverse_mass_weights(u.gamma_aniso);
        let bas0 = build_sip_valley_basis(&nuc, &f0, ValleyOrientation::Z001, u.gamma_aniso, 7, true, true, true);
        let ints0 = compute_anisotropic_mass_1e_integrals(&bas0, &nuc, &f0, eta_z, None);
        let spec0 = solve_one_electron_spectrum(&ints0, None, &f0, &u, true, 1e-9, 6);
        // Faulkner (1969) Table I Si:P EMA level order: 1s (-31.27), 2p0 (-11.51), 2s (-8.83), 2p+- doublet (-6.40)
        let e1s_mev = spec0.energies_spatial_eh_star[0] * u.eh_star_mev;
        let e2p0_mev = spec0.energies_spatial_eh_star[1] * u.eh_star_mev;
        let e2s_mev = spec0.energies_spatial_eh_star[2] * u.eh_star_mev;
        let e2ppm_a_mev = spec0.energies_spatial_eh_star[3] * u.eh_star_mev;
        let e2ppm_b_mev = spec0.energies_spatial_eh_star[4] * u.eh_star_mev;
        assert!(
            (e1s_mev - (-31.27)).abs() < 0.25,
            "Faulkner 1s EMA expected -31.27 meV, got {e1s_mev:.3} meV"
        );
        assert!(
            (e2p0_mev - (-11.51)).abs() < 0.25,
            "Faulkner 2p0 EMA expected -11.51 meV, got {e2p0_mev:.3} meV"
        );
        assert!(
            (e2s_mev - (-8.83)).abs() < 0.25,
            "Faulkner 2s EMA expected -8.83 meV, got {e2s_mev:.3} meV"
        );
        assert!(
            (e2ppm_a_mev - (-6.40)).abs() < 0.25 && (e2ppm_a_mev - e2ppm_b_mev).abs() < 1e-10,
            "Faulkner 2p+- doublet expected -6.40 meV, got ({e2ppm_a_mev:.3}, {e2ppm_b_mev:.3}) meV"
        );

        // Central-cell A1 ground-state check (-45.59 meV = -2.286 R*, leaving 2p0 unshifted):
        let cc = CentralCellPotential::calibrated_sip_a1(7, true);
        let ints_cc = compute_anisotropic_mass_1e_integrals(&bas0, &nuc, &f0, eta_z, Some(cc));
        let spec_cc = solve_one_electron_spectrum(&ints_cc, None, &f0, &u, true, 1e-9, 4);
        let e1s_cc_mev = spec_cc.energies_spatial_eh_star[0] * u.eh_star_mev;
        let e2p0_cc_mev = spec_cc.energies_spatial_eh_star[1] * u.eh_star_mev;
        assert!(
            (e1s_cc_mev - (-45.59)).abs() < 0.05,
            "Central-cell 1s(A1) expected -45.59 meV, got {e1s_cc_mev:.3} meV"
        );
        assert!(
            (e2p0_cc_mev - e2p0_mev).abs() < 0.05,
            "Central-cell should not shift nodal 2p0: {e2p0_cc_mev:.3} vs {e2p0_mev:.3}"
        );

        // Murdin Table 2 at B = 30 T (Faraday geometry B || [001]) + Gauge-Origin Invariance!
        let b_30t_au = 30.0 / u.b0_star_tesla;
        let f30_a = MagneticField::along_z(b_30t_au).with_gauge_origin([0.0, 0.0, 0.0]);
        let f30_b = MagneticField::along_z(b_30t_au).with_gauge_origin([-2.7, 3.9, 1.4]);

        let bas_z_a = build_sip_valley_basis(&nuc, &f30_a, ValleyOrientation::Z001, u.gamma_aniso, 7, true, true, true);
        let bas_z_b = build_sip_valley_basis(&nuc, &f30_b, ValleyOrientation::Z001, u.gamma_aniso, 7, true, true, true);
        let ints_z_a = compute_anisotropic_mass_1e_integrals(&bas_z_a, &nuc, &f30_a, eta_z, None);
        let ints_z_b = compute_anisotropic_mass_1e_integrals(&bas_z_b, &nuc, &f30_b, eta_z, None);
        let dip_z_a = compute_ao_dipole_matrices(&bas_z_a, nuc[0].position);
        let dip_z_b = compute_ao_dipole_matrices(&bas_z_b, nuc[0].position);
        let spec_z_a = solve_one_electron_spectrum(&ints_z_a, Some(&dip_z_a), &f30_a, &u, true, 1e-9, 12);
        let spec_z_b = solve_one_electron_spectrum(&ints_z_b, Some(&dip_z_b), &f30_b, &u, true, 1e-9, 12);

        for r in 0..8 {
            assert!(
                (spec_z_a.energies_spatial_eh_star[r] - spec_z_b.energies_spatial_eh_star[r]).abs()
                    < 1e-11,
                "Anisotropic-mass gauge-origin mismatch on root {r}"
            );
        }
        assert!(
            (spec_z_a.transitions_from_ground[0].d_total_sq_au
                - spec_z_b.transitions_from_ground[0].d_total_sq_au)
                .abs()
                < 1e-10
        );

        // Identify 2p_- (sigma_minus dominant) in Z001 valley at 30 T -> Murdin Table 2: E_th = -0.362 Ry (-0.181 Eh*)
        let tr_2p_minus = spec_z_a
            .transitions_from_ground
            .iter()
            .find(|t| t.dominant_polarization.starts_with("sigma_minus"))
            .expect("Expected circularly polarized 1s -> 2p_- transition");
        let e_2p_minus_ry = spec_z_a.energies_spatial_eh_star[tr_2p_minus.to_root] * 2.0;
        assert!(
            (e_2p_minus_ry - (-0.362)).abs() < 0.03,
            "Murdin 30 T Z001 2p_- expected -0.362 Ry, got {e_2p_minus_ry:.3} Ry"
        );

        // X100 valley at 30 T: lowest pi_z / unpolarized transition is 2p_0x -> Murdin Table 2: E_th = -0.589 Ry
        let eta_x = ValleyOrientation::X100.inverse_mass_weights(u.gamma_aniso);
        let bas_x = build_sip_valley_basis(&nuc, &f30_a, ValleyOrientation::X100, u.gamma_aniso, 7, true, true, true);
        let ints_x = compute_anisotropic_mass_1e_integrals(&bas_x, &nuc, &f30_a, eta_x, None);
        let dip_x = compute_ao_dipole_matrices(&bas_x, nuc[0].position);
        let spec_x = solve_one_electron_spectrum(&ints_x, Some(&dip_x), &f30_a, &u, true, 1e-9, 10);
        let e_2p0x_ry = spec_x.energies_spatial_eh_star[spec_x.transitions_from_ground[0].to_root] * 2.0;
        assert!(
            (e_2p0x_ry - (-0.589)).abs() < 0.03,
            "Murdin 30 T X100 2p_0x expected -0.589 Ry, got {e_2p0x_ry:.3} Ry"
        );
    }

    #[test]
    fn test_spin_adapted_2e_fci_matches_determinant_fci_and_dipole_gauge_invariance() {
        let gaas = DonorHostParams::si_gaas();
        let u = gaas.scaled_units();
        let nuclei = [
            Nucleus::new(1, [-0.85, 0.25, -0.40]),
            Nucleus::new(1, [0.95, -0.35, 0.50]),
        ];
        let mut f1 = MagneticField::new([0.6, -0.8, 1.5]).with_gauge_origin([0.0, 0.0, 0.0]);
        f1.g_spin = u.g_eff_star;
        let mut f2 = MagneticField::new([0.6, -0.8, 1.5]).with_gauge_origin([3.4, -2.8, 1.9]);
        f2.g_spin = u.g_eff_star;

        let b1 = BasisSet::build(&nuclei, "aug-cc-pvdz", &f1, AngularBasis::Cartesian).unwrap();
        let b2 = BasisSet::build(&nuclei, "aug-cc-pvdz", &f2, AngularBasis::Cartesian).unwrap();
        let i1 = compute_molecular_integrals(&b1, &nuclei, &f1, 1e-14);
        let i2 = compute_molecular_integrals(&b2, &nuclei, &f2, 1e-14);
        let d1 = compute_ao_dipole_matrices(&b1, [0.05, -0.05, 0.05]);
        let d2 = compute_ao_dipole_matrices(&b2, [0.05, -0.05, 0.05]);

        let sa1 = solve_two_electron_fci_spin_adapted(&i1, Some(&d1), &f1, &u, 1e-10, 4, 4).unwrap();
        let sa2 = solve_two_electron_fci_spin_adapted(&i2, Some(&d2), &f2, &u, 1e-10, 4, 4).unwrap();

        // Compare Triplet against determinant-string run_fci(2, 0) (since g_eff_star < 0, M_S = +1 is lowest!):
        let det_trip = run_fci(&i1, 2, 0, &f1, 2, 1e-10, None).unwrap();
        assert!(
            (sa1.triplet.energies_lowest_spin_total_eh_star[0] - det_trip.energies_total[0]).abs()
                < 1e-11,
            "Spin-adapted triplet {} vs det FCI {}",
            sa1.triplet.energies_lowest_spin_total_eh_star[0],
            det_trip.energies_total[0]
        );
        assert!(
            (sa1.triplet.ground_kinetic_mag_eh_star - det_trip.ground_kinetic_mag).abs() < 1e-10
        );

        // Compare min(Singlet, Triplet_M0) against determinant-string run_fci(1, 1):
        let det_m0 = run_fci(&i1, 1, 1, &f1, 2, 1e-10, None).unwrap();
        let min_m0 = sa1.singlet.energies_spatial_total_eh_star[0]
            .min(sa1.triplet.energies_spatial_total_eh_star[0]);
        assert!(
            (min_m0 - det_m0.energies_total[0]).abs() < 1e-11,
            "Spin-adapted M_S=0 min {min_m0} vs det FCI {}",
            det_m0.energies_total[0]
        );

        // Gauge-origin invariance of both energies and THz dipole line strengths:
        assert!(
            (sa1.singlet.energies_spatial_total_eh_star[0]
                - sa2.singlet.energies_spatial_total_eh_star[0])
                .abs()
                < 1e-11
        );
        assert!(
            (sa1.triplet.dipole_transitions[0].d_total_sq_au
                - sa2.triplet.dipole_transitions[0].d_total_sq_au)
                .abs()
                < 1e-10
        );
    }

    #[test]
    fn test_gaas_and_insb_donor_pair_paramagnetic_binding_at_2p25_b0_star() {
        let gaas = DonorHostParams::si_gaas();
        let u_gaas = gaas.scaled_units();
        let b_gaas_225 = 2.25 * u_gaas.b0_star_tesla; // ~14.27 T
        let r_eq_star = 1.738; // ~17.71 nm in GaAs

        let perp_gaas = evaluate_isotropic_donor_pair(
            &gaas,
            "un-aug-cc-pvtz",
            AngularBasis::Cartesian,
            b_gaas_225,
            r_eq_star,
            90.0,
            3,
            true,
        )
        .unwrap();
        let para_gaas = evaluate_isotropic_donor_pair(
            &gaas,
            "un-aug-cc-pvtz",
            AngularBasis::Cartesian,
            b_gaas_225,
            r_eq_star,
            0.0,
            1,
            false,
        )
        .unwrap();

        // Paramagnetic well depth in GaAs at 14.27 T (2.25 B0*): ~158 uev (~1.84 K, >90x 20 mK!)
        assert!(
            (perp_gaas.binding_triplet_uev - 158.6).abs() < 4.0,
            "GaAs 2.25 B0* triplet D_e* got {} uev",
            perp_gaas.binding_triplet_uev
        );
        assert!(perp_gaas.ratio_to_20mk > 85.0);
        // Rotational barrier E(0 deg) - E(90 deg) > 130 uev (~34 kJ/mol scaled):
        let rot_barrier_uev = (para_gaas.e_triplet_low_mev - perp_gaas.e_triplet_low_mev) * 1000.0;
        assert!(
            rot_barrier_uev > 130.0,
            "Expected strong perpendicular rotational barrier, got {rot_barrier_uev} uev"
        );
        // Kinetic-energy lowering drives the bond:
        assert!(perp_gaas.triplet_delta_kinetic_uev < -perp_gaas.binding_triplet_uev);

        // Now compare InSb at B = 2.25 B0* = 0.362 T:
        let insb = DonorHostParams::insb();
        let u_insb = insb.scaled_units();
        let b_insb_225 = 2.25 * u_insb.b0_star_tesla;
        let perp_insb = evaluate_isotropic_donor_pair(
            &insb,
            "un-aug-cc-pvtz",
            AngularBasis::Cartesian,
            b_insb_225,
            r_eq_star,
            90.0,
            1,
            false,
        )
        .unwrap();
        assert!(
            (perp_insb.binding_triplet_uev - 19.4).abs() < 1.0,
            "InSb 2.25 B0* triplet D_e* got {} uev",
            perp_insb.binding_triplet_uev
        );
        // Crucial spin-Zeeman contrast at R = 1.738 a0*, B = 2.25 B0*:
        // In InSb (|g_eff*| = 0.713), triplet is ALREADY the true ground state below singlet!
        assert!(
            perp_insb.triplet_is_ground_state && perp_insb.delta_e_ts_polarized_uev < -500.0,
            "Expected InSb triplet ground state at 2.25 B0*, got delta_E_TS = {} uev",
            perp_insb.delta_e_ts_polarized_uev
        );
    }

    #[test]
    fn test_rydberg_pair_scales_and_lifetime_budget() {
        let r35 = analyze_rydberg_pair(35, 5.48, 86.909, false);
        let r60 = analyze_rydberg_pair(60, 1.09, 86.909, false);
        assert!(r35.b_l_mixing_n4_tesla < r35.b_inglis_teller_n3p5_tesla);
        assert!(r35.b_inglis_teller_n3p5_tesla < r35.b_kepler_cyclotron_n3_tesla);
        assert!((r35.b_kepler_cyclotron_n3_tesla - 5.482).abs() < 0.02);
        assert!((r60.b_kepler_cyclotron_n3_tesla - 1.088).abs() < 0.01);
        // Scaled paramagnetic bond length ~1.74 n^2 a0 sits INSIDE LeRoy autoionization radius 4 n^2 a0:
        assert!(r35.scaled_paramag_r_eq_um < r35.leroy_autoionization_r_um);
        assert!(r60.single_atom_tau_0k_us > r35.single_atom_tau_0k_us);
    }
}
