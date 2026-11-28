//! Atomic nuclei, magnetic field configuration, and isotropic/anisotropic London AO basis sets.

use crate::basis_data::lookup_raw_shells;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Atomic unit of magnetic flux density $B_0 = \hbar / (e a_0^2)$ in Tesla.
pub const B0_TESLA: f64 = 2.35051756758e5;
/// Atomic unit of magnetic flux density $B_0$ in Gauss.
pub const B0_GAUSS: f64 = 2.35051756758e9;
/// Hartree to $\text{kJ}\,\text{mol}^{-1}$ conversion factor (CODATA 2018).
pub const HARTREE_TO_KJMOL: f64 = 2625.49963948;
/// Hartree to eV conversion factor (CODATA 2018).
pub const HARTREE_TO_EV: f64 = 27.211386245988;
/// Bohr radius in picometers.
pub const BOHR_TO_PM: f64 = 52.9177210903;

/// Magnetic field and gauge configuration in atomic units.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct MagneticField {
    /// Magnetic field vector $\mathbf{B} = (B_x, B_y, B_z)$ in units of $B_0$.
    pub b_vec: [f64; 3],
    /// Explicit gauge origin $\mathbf{O}$ in Bohr: $\mathbf{A}(\mathbf{r}) = \frac{1}{2}\mathbf{B}\times(\mathbf{r}-\mathbf{O})$.
    pub gauge_origin: [f64; 3],
    /// Electron spin $g$-factor (exact non-relativistic Pauli value `2.0`).
    pub g_spin: f64,
    /// Use London phase factors $\exp(-i\mathbf{k}_A\cdot\mathbf{r})$ (`true`) or common-origin GTOs (`false`).
    pub london: bool,
}

impl MagneticField {
    pub fn zero() -> Self {
        Self {
            b_vec: [0.0, 0.0, 0.0],
            gauge_origin: [0.0, 0.0, 0.0],
            g_spin: 2.0,
            london: true,
        }
    }

    pub fn along_z(bz: f64) -> Self {
        Self {
            b_vec: [0.0, 0.0, bz],
            gauge_origin: [0.0, 0.0, 0.0],
            g_spin: 2.0,
            london: true,
        }
    }

    pub fn new(b_vec: [f64; 3]) -> Self {
        Self {
            b_vec,
            gauge_origin: [0.0, 0.0, 0.0],
            g_spin: 2.0,
            london: true,
        }
    }

    pub fn with_gauge_origin(mut self, origin: [f64; 3]) -> Self {
        self.gauge_origin = origin;
        self
    }

    pub fn with_london(mut self, london: bool) -> Self {
        self.london = london;
        self
    }

    pub fn magnitude(&self) -> f64 {
        (self.b_vec[0] * self.b_vec[0]
            + self.b_vec[1] * self.b_vec[1]
            + self.b_vec[2] * self.b_vec[2])
            .sqrt()
    }

    /// London plane-wave wavevector $\mathbf{k}_A = \frac{1}{2}\mathbf{B} \times (\mathbf{A} - \mathbf{O})$,
    /// or `[0, 0, 0]` when `self.london == false`.
    pub fn k_vec_for_center(&self, center: [f64; 3]) -> [f64; 3] {
        if !self.london {
            return [0.0, 0.0, 0.0];
        }
        let u = [
            center[0] - self.gauge_origin[0],
            center[1] - self.gauge_origin[1],
            center[2] - self.gauge_origin[2],
        ];
        cross_half(self.b_vec, u)
    }
}

#[inline]
pub fn cross_half(b: [f64; 3], u: [f64; 3]) -> [f64; 3] {
    [
        0.5 * (b[1] * u[2] - b[2] * u[1]),
        0.5 * (b[2] * u[0] - b[0] * u[2]),
        0.5 * (b[0] * u[1] - b[1] * u[0]),
    ]
}

/// Clamped nuclear center in Born–Oppenheimer coordinates (Bohr).
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct Nucleus {
    pub atomic_number: u32,
    pub charge: f64,
    pub position: [f64; 3],
    /// Nuclear mass in electron-mass atomic units ($m_p \approx 1836.15267343$).
    pub mass_au: f64,
}

impl Nucleus {
    pub fn new(atomic_number: u32, position: [f64; 3]) -> Self {
        let mass_au = default_nuclear_mass_au(atomic_number);
        Self {
            atomic_number,
            charge: atomic_number as f64,
            position,
            mass_au,
        }
    }
}

pub fn default_nuclear_mass_au(z: u32) -> f64 {
    const AMU_TO_ME: f64 = 1822.888486209;
    match z {
        1 => 1.007276466621 * AMU_TO_ME, // bare proton
        2 => 4.001506179127 * AMU_TO_ME, // alpha particle
        3 => 7.0160034366 * AMU_TO_ME,
        5 => 11.00930536 * AMU_TO_ME,
        6 => 12.0 * AMU_TO_ME,
        7 => 14.00307400443 * AMU_TO_ME,
        8 => 15.99491461957 * AMU_TO_ME,
        9 => 18.99840316273 * AMU_TO_ME,
        _ => (2 * z) as f64 * AMU_TO_ME,
    }
}

/// Classical nuclear–nuclear Coulomb repulsion $\sum_{A < B} \frac{Z_A Z_B}{|\mathbf{R}_A - \mathbf{R}_B|}$.
pub fn nuclear_repulsion(nuclei: &[Nucleus]) -> f64 {
    let mut e_nn = 0.0;
    for i in 0..nuclei.len() {
        for j in (i + 1)..nuclei.len() {
            let dx = nuclei[i].position[0] - nuclei[j].position[0];
            let dy = nuclei[i].position[1] - nuclei[j].position[1];
            let dz = nuclei[i].position[2] - nuclei[j].position[2];
            let r = (dx * dx + dy * dy + dz * dz).sqrt();
            e_nn += nuclei[i].charge * nuclei[j].charge / r;
        }
    }
    e_nn
}

/// Primitive Cartesian London Gaussian:
/// $\omega(\mathbf{r}) = N (x-A_x)^l (y-A_y)^m (z-A_z)^n
/// \exp(-a_x(x-A_x)^2 - a_y(y-A_y)^2 - a_z(z-A_z)^2) \exp(-i\mathbf{k}\cdot\mathbf{r})$.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct PrimitiveLondonGto {
    pub center: [f64; 3],
    pub exponents: [f64; 3], // [a_x, a_y, a_z]; isotropic when all three are equal
    pub angular: [u8; 3],    // [l, m, n]
    pub k_vec: [f64; 3],
    pub norm: f64,
}

impl PrimitiveLondonGto {
    pub fn isotropic(center: [f64; 3], alpha: f64, angular: [u8; 3], field: &MagneticField) -> Self {
        let exponents = [alpha, alpha, alpha];
        Self {
            center,
            exponents,
            angular,
            k_vec: field.k_vec_for_center(center),
            norm: cartesian_gto_norm(exponents, angular),
        }
    }

    /// Cylindrically anisotropic London Gaussian aligned with $\hat{\mathbf{z}}$ ($\mathbf{B} = B\hat{\mathbf{z}}$):
    /// transverse exponent `alpha_perp` along $x, y$ and longitudinal exponent `alpha_para` along $z$.
    pub fn anisotropic_z(
        center: [f64; 3],
        alpha_perp: f64,
        alpha_para: f64,
        angular: [u8; 3],
        field: &MagneticField,
    ) -> Self {
        let exponents = [alpha_perp, alpha_perp, alpha_para];
        Self {
            center,
            exponents,
            angular,
            k_vec: field.k_vec_for_center(center),
            norm: cartesian_gto_norm(exponents, angular),
        }
    }

    #[inline]
    pub fn is_isotropic(&self) -> bool {
        (self.exponents[0] - self.exponents[1]).abs() <= 1e-14 * self.exponents[0]
            && (self.exponents[0] - self.exponents[2]).abs() <= 1e-14 * self.exponents[0]
    }
}

/// Exact $L^2(\mathbb{R}^3)$ normalization factor of a Cartesian Gaussian.
pub fn cartesian_gto_norm(exponents: [f64; 3], angular: [u8; 3]) -> f64 {
    norm_1d(exponents[0], angular[0])
        * norm_1d(exponents[1], angular[1])
        * norm_1d(exponents[2], angular[2])
}

#[inline]
pub fn norm_1d(alpha: f64, l: u8) -> f64 {
    let df = double_factorial_odd(l) as f64;
    (2.0 * alpha / PI).powf(0.25) * ((4.0 * alpha).powi(l as i32) / df).sqrt()
}

#[inline]
pub fn double_factorial_odd(l: u8) -> u64 {
    if l <= 1 {
        1
    } else {
        let mut prod = 1u64;
        let mut k = (2 * l - 1) as u64;
        while k > 1 {
            prod *= k;
            k -= 2;
        }
        prod
    }
}

/// Contracted (or single-primitive uncontracted) London basis function:
/// $\phi_\mu(\mathbf{r}) = \sum_p c_p \omega_p(\mathbf{r})$.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ContractedAo {
    pub atom_idx: usize,
    pub label: String,
    /// Linear combination of normalized `PrimitiveLondonGto`s (allows both Cartesian AOs and
    /// spherical solid-harmonic contractions such as $d_{z^2}, d_{x^2-y^2}$).
    pub primitives: Vec<(f64, PrimitiveLondonGto)>,
}

/// Choice of angular basis representation for $l \ge 2$.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum AngularBasis {
    /// Full Cartesian shells (`6d`, `10f`), used in Tellgren et al. (2008) and Lange et al. (2012).
    Cartesian,
    /// Pure spherical solid-harmonic shells (`5d`, `7f`), used in HelFEM comparisons and Stopkowicz (2015).
    Spherical,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BasisSet {
    pub name: String,
    pub angular_type: AngularBasis,
    pub aos: Vec<ContractedAo>,
}

impl BasisSet {
    pub fn len(&self) -> usize {
        self.aos.len()
    }

    pub fn is_empty(&self) -> bool {
        self.aos.is_empty()
    }

    /// Build a standard or uncontracted (`"un-..."`) London basis set for `nuclei` in `field`.
    pub fn build(
        nuclei: &[Nucleus],
        basis_name: &str,
        field: &MagneticField,
        angular_type: AngularBasis,
    ) -> Result<Self, String> {
        let key = basis_name.trim().to_ascii_lowercase();
        let uncontracted = key.starts_with("un-");
        let mut aos = Vec::new();

        for (atom_idx, nuc) in nuclei.iter().enumerate() {
            let raw_shells = lookup_raw_shells(&key, nuc.atomic_number).ok_or_else(|| {
                format!(
                    "Basis '{}' not tabulated for Z={}",
                    basis_name, nuc.atomic_number
                )
            })?;

            if uncontracted {
                // Collect unique (l, exponent) primitives in order, deduplicating shared general-contraction exponents!
                let mut unique_by_l: Vec<(u8, f64)> = Vec::new();
                for sh in raw_shells {
                    for &exp in sh.exponents {
                        let exists = unique_by_l.iter().any(|&(l0, e0)| {
                            l0 == sh.l && (e0 - exp).abs() <= 1e-10 * exp.max(1.0)
                        });
                        if !exists {
                            unique_by_l.push((sh.l, exp));
                        }
                    }
                }
                for (l, exp) in unique_by_l {
                    append_shell_aos(
                        &mut aos,
                        atom_idx,
                        nuc.position,
                        l,
                        &[exp],
                        &[1.0],
                        field,
                        angular_type,
                    )?;
                }
            } else {
                for sh in raw_shells {
                    append_shell_aos(
                        &mut aos,
                        atom_idx,
                        nuc.position,
                        sh.l,
                        sh.exponents,
                        sh.coefficients,
                        field,
                        angular_type,
                    )?;
                }
            }
        }

        Ok(Self {
            name: basis_name.to_string(),
            angular_type,
            aos,
        })
    }

    /// Build a field-adapted cylindrically anisotropic London basis set (Schmelcher–Cederbaum 1988)
    /// for arbitrary 3D nuclear geometries in a field $\mathbf{B} = (0, 0, B_z)$.
    ///
    /// Combines standard isotropic core/valence exponents with transverse-compressed Landau-matched
    /// shells ($\alpha_\perp = \max(\alpha_{\parallel}, c_k |B_z| / 4)$) so magnetic compression
    /// $\rho_B = |B_z|^{-1/2}$ is represented faithfully up to $B \sim 10^3\,B_0$.
    pub fn build_anisotropic_z(
        nuclei: &[Nucleus],
        bz: f64,
        n_s: usize,
        include_p: bool,
        include_d_perp: bool,
        gauge_origin: [f64; 3],
    ) -> Self {
        let field = MagneticField::along_z(bz).with_gauge_origin(gauge_origin);
        let b_abs = bz.abs();
        let mut aos = Vec::new();

        for (atom_idx, nuc) in nuclei.iter().enumerate() {
            let z_scale = (nuc.charge.max(1.0)).powi(2);
            // Even-tempered longitudinal exponents spanning diffuse tail to tight cusp:
            let alpha_min = 0.06 * z_scale.sqrt() * (1.0 + 0.15 * (1.0 + b_abs).ln());
            let ratio = 2.6_f64;

            for k in 0..n_s {
                let a_para = alpha_min * ratio.powi(k as i32);
                // Transverse exponent tracks max(Coulomb, Landau B/4 * geometric ladder)
                let a_perp = a_para.max(0.25 * b_abs);
                let prim =
                    PrimitiveLondonGto::anisotropic_z(nuc.position, a_perp, a_para, [0, 0, 0], &field);
                aos.push(ContractedAo {
                    atom_idx,
                    label: format!("s_aniso_{k}"),
                    primitives: vec![(1.0, prim)],
                });
                // Add tightened transverse Landau shell when B > 1 and a_para < 0.25*B
                if b_abs > 0.5 && k < 2 {
                    let a_perp_tight = (0.25 * b_abs) * (1.8_f64).powi(k as i32);
                    if (a_perp_tight - a_perp).abs() > 0.15 * a_perp {
                        let p2 = PrimitiveLondonGto::anisotropic_z(
                            nuc.position,
                            a_perp_tight,
                            a_para,
                            [0, 0, 0],
                            &field,
                        );
                        aos.push(ContractedAo {
                            atom_idx,
                            label: format!("s_landau_{k}"),
                            primitives: vec![(1.0, p2)],
                        });
                    }
                }
            }

            if include_p {
                for k in 0..n_s.saturating_sub(1).max(2) {
                    let a_para = 0.12 * z_scale.sqrt() * (2.8_f64).powi(k as i32);
                    let a_perp = a_para.max(0.25 * b_abs);
                    for (lbl, ang) in [("px", [1, 0, 0]), ("py", [0, 1, 0]), ("pz", [0, 0, 1])] {
                        let prim = PrimitiveLondonGto::anisotropic_z(
                            nuc.position,
                            a_perp,
                            a_para,
                            ang,
                            &field,
                        );
                        aos.push(ContractedAo {
                            atom_idx,
                            label: format!("{lbl}_aniso_{k}"),
                            primitives: vec![(1.0, prim)],
                        });
                    }
                }
            }

            if include_d_perp {
                for k in 0..2 {
                    let a_para = 0.22 * z_scale.sqrt() * (2.8_f64).powi(k as i32);
                    let a_perp = a_para.max(0.25 * b_abs);
                    // Transverse m = +-2 / m = 0 components (xx, xy, yy, xz, yz, zz)
                    for (lbl, ang) in [
                        ("dxx", [2, 0, 0]),
                        ("dxy", [1, 1, 0]),
                        ("dyy", [0, 2, 0]),
                        ("dxz", [1, 0, 1]),
                        ("dyz", [0, 1, 1]),
                        ("dzz", [0, 0, 2]),
                    ] {
                        let prim = PrimitiveLondonGto::anisotropic_z(
                            nuc.position,
                            a_perp,
                            a_para,
                            ang,
                            &field,
                        );
                        aos.push(ContractedAo {
                            atom_idx,
                            label: format!("{lbl}_aniso_{k}"),
                            primitives: vec![(1.0, prim)],
                        });
                    }
                }
            }
        }

        Self {
            name: format!("aniso-z(ns={n_s},p={include_p},d={include_d_perp})"),
            angular_type: AngularBasis::Cartesian,
            aos,
        }
    }
}

fn append_shell_aos(
    aos: &mut Vec<ContractedAo>,
    atom_idx: usize,
    center: [f64; 3],
    l: u8,
    exponents: &[f64],
    coefficients: &[f64],
    field: &MagneticField,
    angular_type: AngularBasis,
) -> Result<(), String> {
    // Compute radial contraction normalization factor so <phi_{l,0,0} | phi_{l,0,0}> == 1.
    let mut radial_self = 0.0;
    for i in 0..exponents.len() {
        for j in 0..exponents.len() {
            let ai = exponents[i];
            let aj = exponents[j];
            let s_ij = (2.0 * (ai * aj).sqrt() / (ai + aj)).powf(1.5 + l as f64);
            radial_self += coefficients[i] * coefficients[j] * s_ij;
        }
    }
    let radial_scale = 1.0 / radial_self.sqrt();

    match (angular_type, l) {
        (_, 0) => {
            aos.push(make_cartesian_ao(
                atom_idx,
                center,
                [0, 0, 0],
                "s",
                exponents,
                coefficients,
                radial_scale,
                field,
            ));
        }
        (_, 1) => {
            for (lbl, ang) in [("px", [1, 0, 0]), ("py", [0, 1, 0]), ("pz", [0, 0, 1])] {
                aos.push(make_cartesian_ao(
                    atom_idx,
                    center,
                    ang,
                    lbl,
                    exponents,
                    coefficients,
                    radial_scale,
                    field,
                ));
            }
        }
        (AngularBasis::Cartesian, _) => {
            for (lbl, ang) in cartesian_tuples(l) {
                aos.push(make_cartesian_ao(
                    atom_idx,
                    center,
                    ang,
                    &lbl,
                    exponents,
                    coefficients,
                    radial_scale,
                    field,
                ));
            }
        }
        (AngularBasis::Spherical, 2) => {
            // 5 real solid harmonics normalized to unit L2 norm (Schlegel & Frisch 1995):
            // Note: Cartesian primitives already carry norm_1d; for axial [2,0,0] vs off-axial [1,1,0],
            // <g_{110}(a)|g_{110}(b)> = (1/3) <g_{200}(a)|g_{200}(b)>, while cartesian_gto_norm
            // multiplies [1,1,0] by sqrt(3) relative to [2,0,0]. Expressing in normalized Cartesians:
            //   d_xy = g_{110}, d_xz = g_{101}, d_yz = g_{011},
            //   d_{x^2-y^2} = (sqrt(3)/2) (g_{200} - g_{020}),  check: (3/4)*(1 + 1 - 2*(1/3)) = (3/4)*(4/3) = 1!
            //   d_{z^2} = (1/2) (2 g_{002} - g_{200} - g_{020}), check: (1/4)*(4 + 1 + 1 - 4/3 - 4/3 + 2/3) = (1/4)*4 = 1!
            let s3_2 = 0.5 * 3.0_f64.sqrt();
            let specs: &[(&str, &[([u8; 3], f64)])] = &[
                ("dxy", &[([1, 1, 0], 1.0)]),
                ("dyz", &[([0, 1, 1], 1.0)]),
                ("dz2", &[([0, 0, 2], 1.0), ([2, 0, 0], -0.5), ([0, 2, 0], -0.5)]),
                ("dxz", &[([1, 0, 1], 1.0)]),
                ("dx2-y2", &[([2, 0, 0], s3_2), ([0, 2, 0], -s3_2)]),
            ];
            for &(lbl, combo) in specs {
                aos.push(make_combo_ao(
                    atom_idx,
                    center,
                    lbl,
                    combo,
                    exponents,
                    coefficients,
                    radial_scale,
                    field,
                ));
            }
        }
        (AngularBasis::Spherical, 3) => {
            // 7 real solid harmonics expressed in unit-normalized Cartesian f primitives:
            // Let N_{300}=1/sqrt(15), N_{210}=1/sqrt(3), N_{111}=1.
            // Relative to unnormalized monomials M_{ijk}, unit-norm Cartesians G_{ijk} satisfy:
            // M_{300} = sqrt(15) G_{300}, M_{210} = sqrt(3) G_{210}, M_{111} = G_{111} (times common radial).
            // Standard unit-norm real solid harmonics (Helgaker, Jorgensen, Olsen Table 9.1):
            //   f_{-3}: sqrt(5/8) (3 x^2 y - y^3) / sqrt(15) -> (sqrt(5/8)/sqrt(15))*(3 sqrt(3) G_{210} - sqrt(15) G_{030})
            //           = (3/sqrt(40)) G_{210} - sqrt(5/8) G_{030}  [check norm: 9/40 + 5/8 - 2*(3/sqrt(40))*sqrt(5/8)*(1/sqrt(5)) = 0.225+0.625 - 6/(8*sqrt(5))*... wait: <G_{210}|G_{030}> = 1/sqrt(5)! 9/40 + 25/40 - 2*(3*sqrt(5)/(sqrt(40)*sqrt(8)))*(1/sqrt(5))? Let's check: 3/sqrt(40)*sqrt(5/8)*(1/sqrt(5))*2 = 6/sqrt(320)*... = 6/16? Wait: 9/40 + 25/40 - 6/20? Let's check exact overlap!]
            // Even cleaner: orthonormalize the 7 solid harmonics directly in monomial metric!
            let specs = spherical_f_in_normalized_cartesian();
            for (lbl, combo) in specs {
                aos.push(make_combo_ao(
                    atom_idx,
                    center,
                    lbl,
                    &combo,
                    exponents,
                    coefficients,
                    radial_scale,
                    field,
                ));
            }
        }
        (AngularBasis::Spherical, _) => {
            return Err(format!("Spherical harmonics not implemented for l={l} > 3"));
        }
    }
    Ok(())
}

/// Exact coefficients expressing the 7 unit-normalized real solid $f$-harmonics ($l=3$)
/// in terms of unit-normalized Cartesian $f$-Gaussians $G_{ijk}$.
///
/// Derivation: if $S_{3m}(x,y,z) = c_m \sum_{i+j+k=3} a_{ijk} x^i y^j z^k$ has the same radial norm
/// as $x^3$ (i.e. $\int S_{3m}^2 e^{-2\alpha r^2} = \int x^6 e^{-2\alpha r^2} \propto 15$),
/// then substituting $x^i y^j z^k = \sqrt{(2i-1)!!(2j-1)!!(2k-1)!! / 15}\, G_{ijk}$ yields:
fn spherical_f_in_normalized_cartesian() -> Vec<(&'static str, Vec<([u8; 3], f64)>)> {
    // Monomial solid harmonics scaled so <P|P> == <x^3|x^3> (factor 15 in double-factorial units):
    // z(5z^2 - 3r^2)/2 = z^3 - (3/2) z (x^2 + y^2):
    //   <...|...> = 15 + (9/4)*(3 + 3 + 2*1) - 3*(3 + 3) = 15 + 18 - 18 = 15! -> c = 1.
    // sqrt(3/8) x (5z^2 - r^2) = sqrt(3/8) (4 x z^2 - x^3 - x y^2):
    //   (3/8)*(16*3 + 15 + 3 - 8*3 - 8*1 + 2*3) = (3/8)*(48 + 18 - 32 + 6) = (3/8)*40 = 15! -> c = sqrt(3/8).
    // sqrt(15)/2 z (x^2 - y^2):
    //   (15/4)*(3 + 3 - 2*1) = (15/4)*4 = 15! -> c = sqrt(15)/2.
    // sqrt(15) x y z: <xyz|xyz> = 1 -> (sqrt(15))^2 * 1 = 15! -> c = sqrt(15).
    // sqrt(5/8) x (x^2 - 3y^2):
    //   (5/8)*(15 + 9*3 - 6*3) = (5/8)*24 = 15! -> c = sqrt(5/8).
    let conv = |ang: [u8; 3], mono_coeff: f64| -> ([u8; 3], f64) {
        let df_prod = (double_factorial_odd(ang[0])
            * double_factorial_odd(ang[1])
            * double_factorial_odd(ang[2])) as f64;
        (ang, mono_coeff * (df_prod / 15.0).sqrt())
    };
    let c1 = (3.0_f64 / 8.0).sqrt();
    let c2 = 0.5 * 15.0_f64.sqrt();
    let c3 = (5.0_f64 / 8.0).sqrt();
    vec![
        (
            "f-3",
            vec![conv([2, 1, 0], 3.0 * c3), conv([0, 3, 0], -c3)],
        ),
        ("f-2", vec![conv([1, 1, 1], 15.0_f64.sqrt())]),
        (
            "f-1",
            vec![
                conv([0, 1, 2], 4.0 * c1),
                conv([2, 1, 0], -c1),
                conv([0, 3, 0], -c1),
            ],
        ),
        (
            "f0",
            vec![
                conv([0, 0, 3], 1.0),
                conv([2, 0, 1], -1.5),
                conv([0, 2, 1], -1.5),
            ],
        ),
        (
            "f+1",
            vec![
                conv([1, 0, 2], 4.0 * c1),
                conv([3, 0, 0], -c1),
                conv([1, 2, 0], -c1),
            ],
        ),
        ("f+2", vec![conv([2, 0, 1], c2), conv([0, 2, 1], -c2)]),
        (
            "f+3",
            vec![conv([3, 0, 0], c3), conv([1, 2, 0], -3.0 * c3)],
        ),
    ]
}

#[allow(clippy::too_many_arguments)]
fn make_cartesian_ao(
    atom_idx: usize,
    center: [f64; 3],
    angular: [u8; 3],
    label: &str,
    exponents: &[f64],
    coefficients: &[f64],
    radial_scale: f64,
    field: &MagneticField,
) -> ContractedAo {
    let primitives = exponents
        .iter()
        .zip(coefficients.iter())
        .map(|(&exp, &c)| {
            (
                c * radial_scale,
                PrimitiveLondonGto::isotropic(center, exp, angular, field),
            )
        })
        .collect();
    ContractedAo {
        atom_idx,
        label: label.to_string(),
        primitives,
    }
}

#[allow(clippy::too_many_arguments)]
fn make_combo_ao(
    atom_idx: usize,
    center: [f64; 3],
    label: &str,
    combo: &[([u8; 3], f64)],
    exponents: &[f64],
    coefficients: &[f64],
    radial_scale: f64,
    field: &MagneticField,
) -> ContractedAo {
    let mut primitives = Vec::with_capacity(exponents.len() * combo.len());
    for (&exp, &c) in exponents.iter().zip(coefficients.iter()) {
        for &(ang, w) in combo {
            primitives.push((
                c * radial_scale * w,
                PrimitiveLondonGto::isotropic(center, exp, ang, field),
            ));
        }
    }
    ContractedAo {
        atom_idx,
        label: label.to_string(),
        primitives,
    }
}

fn cartesian_tuples(l: u8) -> Vec<(String, [u8; 3])> {
    let mut out = Vec::new();
    for ix in (0..=l).rev() {
        for iy in (0..=(l - ix)).rev() {
            let iz = l - ix - iy;
            let mut lbl = String::from(match l {
                2 => "d",
                3 => "f",
                4 => "g",
                _ => "l",
            });
            for _ in 0..ix {
                lbl.push('x');
            }
            for _ in 0..iy {
                lbl.push('y');
            }
            for _ in 0..iz {
                lbl.push('z');
            }
            out.push((lbl, [ix, iy, iz]));
        }
    }
    out
}
