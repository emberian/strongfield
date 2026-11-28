//! Symmetric-gauge Landau orbitals times Dirichlet sine functions, in atomic units.
//! See `docs/landau-complete-basis.md` for conventions and finite-box integrals.

use crate::basis::Nucleus;
use crate::landau::{GL16_W, GL16_X};
use nalgebra::{DMatrix, DVector};
use num_complex::Complex64 as C;
use rayon::prelude::*;
use rustfft::{algorithm::Radix4, Fft, FftDirection};
use serde::{Deserialize, Serialize};
use std::{f64::consts::PI, sync::Arc};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Channel {
    pub n: usize,
    pub m: i32,
}

impl Channel {
    fn circular(self) -> (usize, usize) {
        (
            self.n + self.m.max(0) as usize,
            self.n + (-self.m).max(0) as usize,
        )
    }
    /// Orbital energy before electron spin Zeeman.
    pub fn energy(self, b: f64) -> f64 {
        b * (self.circular().0 as f64 + 0.5)
    }
}

/// Gaussian-weighted, normalized displacement matrix without its phase.
fn displacement(a: usize, b: usize, x: f64) -> f64 {
    let n = a.min(b);
    let d = a.abs_diff(b);
    let mut prev = 0.;
    let mut cur = (-0.5 * x).exp();
    for j in 1..=d {
        cur *= (x / j as f64).sqrt();
    }
    for j in 0..n {
        let denom = (((j + 1) * (j + d + 1)) as f64).sqrt();
        let next = ((2 * j + d + 1) as f64 - x) * cur / denom
            - ((j * (j + d)) as f64).sqrt() * prev / denom;
        prev = cur;
        cur = next;
    }
    cur
}

/// Real Hankel amplitude I such that F = i^|m'-m| exp(i(m'-m) phi_k) I.
/// Oscillator number states fix the sign of radial Laguerres to (-1)^n.
pub fn hankel(a: Channel, b: Channel, q: f64) -> f64 {
    let (u, v) = a.circular();
    let (s, t) = b.circular();
    let d = a.m.abs_diff(b.m) as usize;
    let sign = if (u.abs_diff(s) + v.abs_diff(t) - d) % 4 == 0 {
        1.
    } else {
        -1.
    };
    let x = q * q * 0.5;
    sign * displacement(u, s, x) * displacement(v, t, x)
}

/// q is transverse momentum in units of sqrt(B).
pub fn form_factor(a: Channel, b: Channel, q: f64, phi: f64) -> C {
    let d = b.m - a.m;
    C::from_polar(hankel(a, b, q), d.abs() as f64 * PI / 2. + d as f64 * phi)
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Basis {
    pub b: f64,
    pub n_max: usize,
    pub m_min: i32,
    pub m_max: i32,
    /// Number of longitudinal sine modes, numbered from one.
    pub nz: usize,
    /// Full width of the centered open box, in bohr.
    pub length: f64,
}

impl Basis {
    fn validate(self) -> Result<(), String> {
        if !(self.b > 0. && self.b.is_finite() && self.length > 0. && self.length.is_finite())
            || self.m_min > self.m_max
            || self.nz == 0
            || self.m_min == i32::MIN
        {
            return Err("invalid Landau basis or longitudinal box".into());
        }
        Ok(())
    }
    pub fn channels(self) -> Vec<Channel> {
        (self.m_min..=self.m_max)
            .flat_map(|m| (0..=self.n_max).map(move |n| Channel { n, m }))
            .collect()
    }
    /// Composite Gauss-Legendre in magnetic-length units. Resolve polynomial support,
    /// off-axis Bessel oscillations, and the boundary layer of the box exponential at k=0.
    fn quadrature(self, radius: f64) -> Vec<(f64, f64)> {
        let highest =
            self.n_max + self.m_min.unsigned_abs().max(self.m_max.unsigned_abs()) as usize;
        let end = 2.0 * (2. * highest as f64 + 1.).sqrt() + 11.;
        let scale = self.b.sqrt();
        let max_width = 1.4 / (1. + (radius * scale) / 8.);
        let mut width = (4. / (self.length * scale)).min(max_width);
        let mut left = 0.;
        let mut rule = vec![];
        while left < end {
            let right = (left + width).min(end);
            let half = (right - left) * 0.5;
            for (&t, &w) in GL16_X.iter().zip(&GL16_W) {
                for sign in [-1., 1.] {
                    rule.push(((left + half * (1. + sign * t)) * scale, half * w * scale));
                }
            }
            left = right;
            width = (2. * width).min(max_width);
        }
        rule
    }
}

fn repulsion(nuclei: &[Nucleus]) -> Result<f64, String> {
    let mut e = 0.;
    for (i, a) in nuclei.iter().enumerate() {
        if !a.charge.is_finite() || !a.position.iter().all(|x| x.is_finite()) {
            return Err("nonfinite nuclear charge or position".into());
        }
        for b in &nuclei[..i] {
            let r = (0..3)
                .map(|j| (a.position[j] - b.position[j]).powi(2))
                .sum::<f64>()
                .sqrt();
            if r == 0. {
                return Err("coincident nuclei".into());
            }
            e += a.charge * b.charge / r;
        }
    }
    Ok(e)
}

/// C_j = (1/L) integral cos(j pi x/L) exp(-k|x-X|) dx, x in [0,L].
fn nuclear_moment(j: usize, k: f64, x: f64, length: f64) -> f64 {
    if x < 0. {
        return (k * x).exp() * nuclear_moment(j, k, 0., length);
    }
    if x > length {
        let sign = if j % 2 == 0 { 1. } else { -1. };
        return sign * (-k * (x - length)).exp() * nuclear_moment(j, k, 0., length);
    }
    if j == 0 {
        return -((-k * x).exp_m1() + (-k * (length - x)).exp_m1()) / (k * length);
    }
    let p = j as f64 * PI / length;
    let parity = if j % 2 == 0 { 1. } else { -1. };
    k / length * (2. * (p * x).cos() - (-k * x).exp() - parity * (-k * (length - x)).exp())
        / (k * k + p * p)
}

struct PairMoment {
    a: usize,
    b: usize,
    values: Vec<C>,
}

/// Uncontracted spin-free one-body Hamiltonian. Each angular block of the
/// attraction is Toeplitz minus Hankel in sine space.
pub struct OneBody {
    pub basis: Basis,
    pub channels: Vec<Channel>,
    pub nuclear_energy: f64,
    pairs: Vec<PairMoment>,
    kinetic: Vec<f64>,
    // Fourier collocation on a dealiased grid implements exact sine Galerkin projection.
    grid: usize,
    fft: Arc<dyn Fft<f64>>,
    potentials: Vec<(usize, usize, Vec<C>)>,
}

impl OneBody {
    pub fn new(basis: Basis, nuclei: &[Nucleus]) -> Result<Self, String> {
        basis.validate()?;
        let nuclear_energy = repulsion(nuclei)?;
        let channels = basis.channels();
        let nz = basis.nz;
        let mut pairs = vec![];
        for a in 0..channels.len() {
            for b in 0..=a {
                if channels[a].m == channels[b].m
                    || nuclei
                        .iter()
                        .any(|n| n.position[0] != 0. || n.position[1] != 0.)
                {
                    pairs.push(PairMoment {
                        a,
                        b,
                        values: vec![C::default(); 2 * nz + 1],
                    });
                }
            }
        }
        let radius = nuclei
            .iter()
            .map(|n| n.position[0].hypot(n.position[1]))
            .fold(0., f64::max);
        let rule = basis.quadrature(radius);
        let n_osc =
            basis.n_max + basis.m_min.unsigned_abs().max(basis.m_max.unsigned_abs()) as usize + 1;
        let radial = DMatrix::from_fn(n_osc * n_osc, rule.len(), |r, i| {
            displacement(r / n_osc, r % n_osc, rule[i].0.powi(2) / (2. * basis.b))
        });
        let factors: Vec<_> = pairs
            .iter()
            .map(|p| {
                let (a, c) = (channels[p.a], channels[p.b]);
                let (u, v) = a.circular();
                let (s, t) = c.circular();
                let d = a.m.abs_diff(c.m) as usize;
                let sign = if (u.abs_diff(s) + v.abs_diff(t) - d) % 4 == 0 {
                    1.
                } else {
                    -1.
                };
                (u * n_osc + s, v * n_osc + t, d, sign)
            })
            .collect();
        for nuc in nuclei {
            let [x, y, z] = nuc.position;
            let rho = x.hypot(y);
            let phi = y.atan2(x);
            let max_d = (basis.m_max - basis.m_min) as usize;
            let jn = DMatrix::from_fn(rule.len(), max_d + 1, |i, d| {
                libm::jn(d as i32, rule[i].0 * rho)
            });
            let ff = DMatrix::from_fn(pairs.len(), rule.len(), |p, i| {
                let (u, v, d, sign) = factors[p];
                -nuc.charge * rule[i].1 * sign * radial[(u, i)] * radial[(v, i)] * jn[(i, d)]
            });
            let moments = DMatrix::from_fn(rule.len(), 2 * nz + 1, |i, j| {
                nuclear_moment(j, rule[i].0, z + basis.length * 0.5, basis.length)
            });
            let values = ff * moments;
            for (i, row) in pairs.iter_mut().enumerate() {
                let d = channels[row.b].m - channels[row.a].m;
                let phase = if y == 0. {
                    C::from(if x < 0. && d % 2 != 0 { -1. } else { 1. })
                } else {
                    C::from_polar(1., d as f64 * phi)
                };
                for (j, v) in row.values.iter_mut().enumerate() {
                    *v += phase * values[(i, j)];
                }
            }
        }
        pairs.retain(|r| r.values.iter().any(|&z| z != C::default()));
        let kinetic = channels
            .iter()
            .flat_map(|a| {
                (1..=nz)
                    .map(move |j| a.energy(basis.b) + 0.5 * (j as f64 * PI / basis.length).powi(2))
            })
            .collect();
        let grid = (4 * nz + 1).next_power_of_two();
        let fft: Arc<dyn Fft<f64>> = Arc::new(Radix4::new(grid, FftDirection::Forward));
        let potentials = pairs
            .par_iter()
            .map(|r| {
                let mut v = vec![C::default(); grid];
                for (j, &c) in r.values.iter().enumerate() {
                    v[j] = c;
                    if j > 0 {
                        v[grid - j] = c;
                    }
                }
                fft.process(&mut v);
                v.truncate(grid / 2);
                (r.a, r.b, v)
            })
            .collect();
        Ok(Self {
            basis,
            channels,
            nuclear_energy,
            pairs,
            kinetic,
            grid,
            fft,
            potentials,
        })
    }

    pub fn dimension(&self) -> usize {
        self.kinetic.len()
    }

    /// Spin-free Galerkin matrix, useful for contracting or inspecting small sectors.
    pub fn matrix(&self) -> DMatrix<C> {
        let n = self.basis.nz;
        let mut h = DMatrix::from_diagonal(&DVector::from_iterator(
            self.dimension(),
            self.kinetic.iter().copied().map(C::from),
        ));
        for r in &self.pairs {
            for i in 1..=n {
                for j in 1..=n {
                    let v = r.values[i.abs_diff(j)] - r.values[i + j];
                    h[(r.a * n + i - 1, r.b * n + j - 1)] += v;
                    if r.b != r.a {
                        h[(r.b * n + j - 1, r.a * n + i - 1)] += v.conj();
                    }
                }
            }
        }
        h
    }

    pub fn apply(&self, c: &DVector<C>) -> DVector<C> {
        self.apply_from(c, None)
    }
    fn apply_from(&self, c: &DVector<C>, m: Option<i32>) -> DVector<C> {
        let active = |ch: usize| m.is_none_or(|x| self.channels[ch].m == x);
        let nz = self.basis.nz;
        let stride = self.grid / 2;
        let mut buf = vec![C::default(); self.grid];
        let mut x = vec![C::default(); stride * self.channels.len()];
        let mut y = vec![C::default(); x.len()];
        for (ch, xc) in x.chunks_mut(stride).enumerate() {
            if !active(ch) {
                continue;
            }
            buf.fill(C::default());
            for i in 1..=nz {
                buf[i] = c[ch * nz + i - 1];
                buf[self.grid - i] = -buf[i];
            }
            self.fft.process(&mut buf);
            xc.copy_from_slice(&buf[..stride]);
        }
        for (a, b, v) in &self.potentials {
            let (ia, ib) = (a * stride, b * stride);
            if active(*b) {
                for t in 1..stride {
                    y[ia + t] += v[t] * x[ib + t];
                }
            }
            if a != b && active(*a) {
                for t in 1..stride {
                    y[ib + t] += v[t].conj() * x[ia + t];
                }
            }
        }
        let mut out = c.clone();
        for (ch, yc) in y.chunks(stride).enumerate() {
            buf[0] = C::default();
            buf[stride] = C::default();
            for t in 1..stride {
                buf[t] = yc[t];
                buf[self.grid - t] = -yc[t];
            }
            self.fft.process(&mut buf);
            for i in 1..=nz {
                let j = ch * nz + i - 1;
                out[j] = self.kinetic[j] * c[j] - buf[i] / self.grid as f64;
            }
        }
        out
    }

    /// Lowest spatial eigenpair in the supplied channels. A symmetry-sector seed
    /// may be used when that sector is invariant (for example, axial odd parity).
    pub fn lowest(&self, seed: Option<DVector<C>>, tol: f64) -> Result<Eigenpair, String> {
        davidson(&self.kinetic, seed, tol, |x| self.apply(x))
    }
}

pub struct Eigenpair {
    pub energy: f64,
    pub vector: DVector<C>,
    pub residual: f64,
}

fn davidson(
    diag: &[f64],
    seed: Option<DVector<C>>,
    tol: f64,
    apply: impl Fn(&DVector<C>) -> DVector<C>,
) -> Result<Eigenpair, String> {
    let n = diag.len();
    if n == 0 || !tol.is_finite() || tol <= 0. {
        return Err("invalid eigenproblem".into());
    }
    let min = diag.iter().copied().fold(f64::INFINITY, f64::min);
    let mut next = seed.unwrap_or_else(|| {
        DVector::from_fn(n, |i, _| {
            C::from(((i as f64 + 1.) * 1.754877666).sin() / (1. + diag[i] - min))
        })
    });
    if next.len() != n || !(next.norm() > 0.) {
        return Err("invalid eigenvector seed".into());
    }
    next.unscale_mut(next.norm());
    let mut vs = Vec::<DVector<C>>::new();
    let mut av = Vec::<DVector<C>>::new();
    let mut projected = DMatrix::<C>::zeros(36, 36);
    let mut residual = f64::INFINITY;
    for _ in 0..500 {
        let k = vs.len();
        av.push(apply(&next));
        vs.push(next);
        for i in 0..=k {
            let v = vs[i].dotc(&av[k]);
            projected[(i, k)] = v;
            projected[(k, i)] = v.conj();
        }
        let eig = projected
            .view((0, 0), (k + 1, k + 1))
            .into_owned()
            .symmetric_eigen();
        let (col, &energy) = eig
            .eigenvalues
            .iter()
            .enumerate()
            .min_by(|a, b| a.1.total_cmp(b.1))
            .unwrap();
        let mut x = DVector::<C>::zeros(n);
        let mut ax = x.clone();
        for i in 0..=k {
            let w = eig.eigenvectors[(i, col)];
            x.axpy(w, &vs[i], C::ONE);
            ax.axpy(w, &av[i], C::ONE);
        }
        let mut r = &ax - &x * C::from(energy);
        residual = r.norm();
        if residual < tol {
            return Ok(Eigenpair {
                energy,
                vector: x,
                residual,
            });
        }
        if k + 1 == projected.nrows() {
            vs.clear();
            av.clear();
            vs.push(x);
            av.push(ax);
            projected[(0, 0)] = C::from(energy);
        }
        for (i, v) in r.iter_mut().enumerate() {
            *v /= (diag[i] - energy).abs().max(1e-3);
        }
        for _ in 0..2 {
            for v in &vs {
                let s = v.dotc(&r);
                r.axpy(-s, v, C::ONE);
            }
        }
        let norm = r.norm();
        if !norm.is_finite() || norm < 1e-15 {
            break;
        }
        r.unscale_mut(norm);
        next = r;
    }
    Err(format!("Davidson residual {residual:e} exceeds {tol:e}"))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn hydrogen_lll_reference() {
        let h = OneBody::new(
            Basis {
                b: 1.,
                n_max: 0,
                m_min: 0,
                m_max: 0,
                nz: 80,
                length: 24.,
            },
            &[Nucleus::new(1, [0.; 3])],
        )
        .unwrap();
        let e = h.lowest(None, 1e-9).unwrap().energy - 0.5;
        assert!((e + 0.681609154).abs() < 2e-5, "LLL spin-down H: {e}");
    }
    #[test]
    fn transverse_and_open_box() {
        let g = Channel { n: 0, m: 0 };
        let r = Channel { n: 1, m: 0 };
        let q = 0.83;
        let x = q * q * 0.5;
        assert!((hankel(g, r, q) + x * (-x).exp()).abs() < 1e-14);
        // Independently integrate oscillator wavefunctions in coordinate space.
        for (a, c) in [
            (Channel { n: 1, m: 2 }, Channel { n: 2, m: -1 }),
            (Channel { n: 2, m: -2 }, Channel { n: 0, m: 1 }),
            (r, g),
        ] {
            let mut real_space = 0.;
            for panel in 0..64 {
                for (&node, &w) in GL16_X.iter().zip(&GL16_W) {
                    for sign in [-1., 1.] {
                        let t = panel as f64 + 0.5 + 0.5 * sign * node;
                        let radial = |h: Channel| {
                            let m = h.m.unsigned_abs() as usize;
                            let norm = ((h.n + 1)..=(h.n + m)).fold(1., |x, i| x / i as f64).sqrt();
                            (-0.5 * t).exp()
                                * t.powf(m as f64 / 2.)
                                * norm
                                * crate::landau::assoc_laguerre(h.n, m, t)
                                * if h.n % 2 == 0 { 1. } else { -1. }
                        };
                        real_space += 0.5
                            * w
                            * radial(a)
                            * radial(c)
                            * libm::jn(a.m.abs_diff(c.m) as i32, q * (2. * t).sqrt());
                    }
                }
            }
            assert!((real_space - hankel(a, c, q)).abs() < 1e-12);
        }
        let p = Channel { n: 0, m: 1 };
        assert_eq!(p.energy(10.), 15.);
        assert_eq!(Channel { n: 1, m: -2 }.energy(10.), 15.);
        let cfg = Basis {
            b: 2.,
            n_max: 1,
            m_min: -1,
            m_max: 1,
            nz: 9,
            length: 10.,
        };
        let h = OneBody::new(cfg, &[Nucleus::new(1, [0.2, 0.3, 0.4])]).unwrap();
        let x = DVector::from_fn(h.dimension(), |i, _| {
            C::new((i as f64).cos(), (0.3 * i as f64).sin())
        });
        let dense = h.matrix();
        assert!((&dense - dense.adjoint()).norm() < 1e-12);
        assert!((h.apply(&x) - &dense * &x).norm() < 1e-11);
        let e = h.lowest(None, 1e-9).unwrap();
        assert!((e.energy - dense.symmetric_eigen().eigenvalues.min()).abs() < 1e-10);
    }
    fn spin_down(basis: Basis, nuclei: &[Nucleus]) -> f64 {
        let h = OneBody::new(basis, nuclei).unwrap();
        h.lowest(None, 1e-9).unwrap().energy + h.nuclear_energy - basis.b / 2.
    }
    fn at_ten(n_max: usize, m: i32, nz: usize) -> Basis {
        Basis {
            b: 10.,
            n_max,
            m_min: -m,
            m_max: m,
            nz,
            length: 12.,
        }
    }
    /// A magnetic translation maps the atom on the axis to the atom anywhere
    /// else, so the displaced energy is the same eigenvalue and, in a finite
    /// basis, an upper bound to it.
    #[test]
    fn displaced_atom_keeps_its_energy() {
        // Kravchenko, Liberman and Johansson, spin-down 1s0 at 10 B0.
        let exact = -1.747797163714;
        let on = spin_down(at_ten(7, 0, 60), &[Nucleus::new(1, [0.; 3])]);
        assert!(on > exact && on - exact < 5e-3, "on-axis atom {on}");
        let wide = at_ten(7, 6, 60);
        let (s, c) = 1f64.sin_cos();
        let east = spin_down(wide, &[Nucleus::new(1, [0.4, 0., 0.])]);
        let west = spin_down(wide, &[Nucleus::new(1, [-0.4, 0., 0.])]);
        let turned = spin_down(wide, &[Nucleus::new(1, [0.4 * c, 0.4 * s, 0.])]);
        let lifted = spin_down(wide, &[Nucleus::new(1, [0.4 * c, 0.4 * s, 0.3])]);
        let near = spin_down(wide, &[Nucleus::new(1, [0.2, 0., 0.])]);
        for e in [east, west, turned, lifted, near] {
            assert!(e > exact, "displaced atom {e} is below the exact energy");
            assert!((e - on).abs() < 1e-3, "displaced atom {e}, on-axis {on}");
        }
        assert!((east - west).abs() < 1e-8 && (east - turned).abs() < 1e-8);
        assert!((east - lifted).abs() < 1e-4, "box offset {east} {lifted}");
    }
    /// The same parallel molecule on the axis and moved off it, and the same
    /// perpendicular molecule at two azimuths.
    #[test]
    fn displaced_and_turned_ion_keeps_its_energy() {
        let r = 0.957;
        let pair = |x: f64, y: f64| {
            [
                Nucleus::new(1, [x, y, -r / 2.]),
                Nucleus::new(1, [x, y, r / 2.]),
            ]
        };
        let on = spin_down(at_ten(7, 0, 60), &pair(0., 0.));
        let padded = spin_down(at_ten(7, 6, 60), &pair(0., 0.));
        let moved = spin_down(at_ten(7, 6, 60), &pair(0.25, 0.15));
        assert!((on - padded).abs() < 1e-8, "{on} {padded}");
        assert!((on - moved).abs() < 1e-3, "{on} {moved}");
        // Upper bound from London Gaussians at this separation, see the docs.
        assert!(on > -2.174985 && moved > -2.174985, "{on} {moved}");
        let r = 0.772;
        let across = |phi: f64| {
            let (s, c) = phi.sin_cos();
            [-0.5, 0.5].map(|t| Nucleus::new(1, [t * r * c, t * r * s, 0.]))
        };
        let x = spin_down(at_ten(3, 3, 40), &across(0.));
        let y = spin_down(at_ten(3, 3, 40), &across(PI / 2.));
        let oblique = spin_down(at_ten(3, 3, 40), &across(0.7));
        assert!(
            (x - y).abs() < 1e-8 && (x - oblique).abs() < 1e-8,
            "{x} {y} {oblique}"
        );
    }
    /// The ion tilted by 45 degrees at 10 B0 and R = 0.812. Both comparison
    /// values are upper bounds to the exact energy. This basis improves on the
    /// trial function and, at this size, is 3.7 mEh short of the Gaussians.
    #[test]
    fn tilted_ion_between_two_upper_bounds() {
        let r = 0.812;
        let d = r * 0.5 * (0.5f64).sqrt();
        let nuclei = [-1., 1.].map(|s| Nucleus::new(1, [s * d, 0., s * d]));
        let e = spin_down(at_ten(7, 6, 60), &nuclei);
        let trial_function = -1.98835; // Lopez Vieyra and Turbiner, Table II
        let london_gaussians = -2.009217; // scripts/h2plus_london_gaussians.py
        assert!(e < trial_function, "{e}");
        assert!(e > london_gaussians && e - london_gaussians < 5e-3, "{e}");
    }
}

/// A real meridional orbital of definite azimuth and z parity. Coefficients are
/// grouped by radial index, then by box sine mode.
#[derive(Clone)]
pub struct Orbital {
    pub m: i32,
    pub z_parity: i32,
    pub coefficients: DVector<f64>,
}

fn validate_orbitals(basis: Basis, orbitals: &[Orbital]) -> Result<(), String> {
    if orbitals.is_empty() {
        return Err("empty orbital contraction".into());
    }
    for (i, p) in orbitals.iter().enumerate() {
        if p.m < basis.m_min
            || p.m > basis.m_max
            || p.coefficients.len() != (basis.n_max + 1) * basis.nz
            || !matches!(p.z_parity, -1 | 1)
            || !p.coefficients.iter().enumerate().all(|(j, v)| {
                v.is_finite()
                    && ((if j % basis.nz % 2 == 0 { 1 } else { -1 }) == p.z_parity
                        || v.abs() < 1e-12)
            })
        {
            return Err("invalid meridional orbital".into());
        }
        if (p.coefficients.norm_squared() - 1.).abs() > 1e-9
            || orbitals[..i]
                .iter()
                .any(|q| q.m == p.m && q.coefficients.dot(&p.coefficients).abs() > 1e-9)
        {
            return Err("orbital contraction must be orthonormal".into());
        }
    }
    Ok(())
}

/// Coulomb Sturmians in each (m,z-parity) block of the azimuthally and
/// reflection-averaged reference attraction. Increasing count to the block
/// dimension recovers the entire primitive space. Reference geometry can be
/// kept fixed for smooth variational potential surfaces.
pub fn sturmians(
    basis: Basis,
    reference: &[Nucleus],
    count: usize,
    binding: f64,
) -> Result<Vec<Orbital>, String> {
    if count == 0 || !(binding > 0. && binding.is_finite()) {
        return Err("invalid Sturmian contraction".into());
    }
    basis.validate()?;
    let blocks: Result<Vec<_>, String> = (basis.m_min..=basis.m_max)
        .into_par_iter()
        .map(|m| {
            let h = OneBody::new(
                Basis {
                    m_min: m,
                    m_max: m,
                    ..basis
                },
                reference,
            )?;
            let mut v = h.matrix().map(|z| z.re);
            for (i, &t) in h.kinetic.iter().enumerate() {
                v[(i, i)] -= t;
            }
            let mut out = vec![];
            for parity in [1, -1] {
                let ix: Vec<_> = (0..h.dimension())
                    .filter(|i| {
                        if (i % basis.nz) % 2 == 0 {
                            parity == 1
                        } else {
                            parity == -1
                        }
                    })
                    .collect();
                if ix.is_empty() {
                    continue;
                }
                let w: Vec<_> = ix
                    .iter()
                    .map(|&i| 1. / (h.kinetic[i] - 0.5 * basis.b + binding).sqrt())
                    .collect();
                let mat =
                    DMatrix::from_fn(ix.len(), ix.len(), |i, j| w[i] * v[(ix[i], ix[j])] * w[j]);
                let eig = mat.symmetric_eigen();
                let mut order: Vec<_> = (0..ix.len()).collect();
                order.sort_by(|&i, &j| eig.eigenvalues[i].total_cmp(&eig.eigenvalues[j]));
                let mut orth = vec![];
                for &col in order.iter().take(count) {
                    let mut u = DVector::zeros(h.dimension());
                    for (j, &i) in ix.iter().enumerate() {
                        u[i] = w[j] * eig.eigenvectors[(j, col)];
                    }
                    for s in &orth {
                        let t = u.dot(s);
                        u.axpy(-t, s, 1.);
                    }
                    u.unscale_mut(u.norm());
                    orth.push(u);
                }
                out.extend(orth.into_iter().map(|coefficients| Orbital {
                    m,
                    z_parity: parity,
                    coefficients,
                }));
            }
            Ok(out)
        })
        .collect();
    Ok(blocks?.into_iter().flatten().collect())
}

impl OneBody {
    /// Project onto orbitals returned by sturmians. Only the occupied m block
    /// of each basis vector is touched in the primitive matrix contraction.
    pub fn project(&self, orbitals: &[Orbital]) -> Result<DMatrix<C>, String> {
        validate_orbitals(self.basis, orbitals)?;
        let ns = (self.basis.n_max + 1) * self.basis.nz;
        let co: Vec<_> = orbitals
            .iter()
            .map(|p| p.coefficients.map(C::from))
            .collect();
        let mut h = DMatrix::zeros(orbitals.len(), orbitals.len());
        for (j, p) in orbitals.iter().enumerate() {
            let mut x = DVector::zeros(self.dimension());
            x.rows_mut((p.m - self.basis.m_min) as usize * ns, ns)
                .copy_from(&co[j]);
            let hx = self.apply_from(&x, Some(p.m));
            for (i, r) in orbitals[..=j].iter().enumerate() {
                let v = co[i].dotc(&hx.rows((r.m - self.basis.m_min) as usize * ns, ns));
                h[(i, j)] = v;
                h[(j, i)] = v.conj();
            }
        }
        Ok(h)
    }
}

/// Exact-in-sine-space open-interval convolution of two orbital products.
/// The image correction has just one rank per longitudinal parity.
struct CoulombBlock {
    gram: DMatrix<f64>,
    nuclear: Option<DMatrix<f64>>,
}

pub struct Interaction {
    radius: Option<f64>,
    basis: Basis,
    rule: Vec<(f64, f64)>,
    /// The array order defines the orbital indices of eri, CI and HF.
    pub orbitals: Vec<Orbital>,
    index: Vec<(usize, usize)>,
    blocks: Vec<CoulombBlock>,
}

impl Interaction {
    pub fn new(basis: Basis, orbitals: Vec<Orbital>) -> Result<Self, String> {
        Self::prepare(basis, orbitals, None)
    }

    /// Retain projected transition densities for repeated geometries within
    /// the specified cylindrical radius. This also sizes the Bessel quadrature.
    pub fn for_surface(basis: Basis, orbitals: Vec<Orbital>, radius: f64) -> Result<Self, String> {
        if !(radius >= 0. && radius.is_finite()) {
            return Err("invalid surface radius".into());
        }
        Self::prepare(basis, orbitals, Some(radius))
    }

    fn prepare(basis: Basis, orbitals: Vec<Orbital>, radius: Option<f64>) -> Result<Self, String> {
        basis.validate()?;
        let no = orbitals.len();
        let nr = basis.n_max + 1;
        let nz = basis.nz;
        validate_orbitals(basis, &orbitals)?;
        let rule = basis.quadrature(radius.unwrap_or(0.));
        let nk = rule.len();
        let grid = (4 * nz + 1).next_power_of_two();
        let fft: Arc<dyn Fft<f64>> = Arc::new(Radix4::new(grid, FftDirection::Forward));
        // Values are sqrt(L) times the normalized longitudinal wavefunctions.
        let samples: Vec<Vec<Vec<f64>>> = orbitals
            .iter()
            .map(|p| {
                (0..nr)
                    .map(|n| {
                        let mut v = vec![C::default(); grid];
                        for s in 1..=nz {
                            v[s] = C::new(0., p.coefficients[n * nz + s - 1] / 2f64.sqrt());
                            v[grid - s] = -v[s];
                        }
                        fft.process(&mut v);
                        v.iter().map(|v| v.re).collect()
                    })
                    .collect()
            })
            .collect();
        let mut pairs = vec![vec![]; 2 * (basis.m_max - basis.m_min + 1) as usize];
        let mut index = vec![(0, 0); no * no];
        for p in 0..no {
            for q in 0..=p {
                let group = 2 * orbitals[p].m.abs_diff(orbitals[q].m) as usize
                    + usize::from(orbitals[p].z_parity != orbitals[q].z_parity);
                index[p * no + q] = (group, pairs[group].len());
                index[q * no + p] = index[p * no + q];
                pairs[group].push((p, q));
            }
        }
        // Limit live temporary matrices to one angular/parity block.
        let mut blocks = vec![];
        for (group, pq) in pairs.iter().enumerate() {
            let parity = group % 2;
            let modes: Vec<_> = (parity..=2 * nz).step_by(2).collect();
            let nf = modes.len();
            let factors = DMatrix::from_fn(nf, nk, |s, kidx| {
                let (k, w) = rule[kidx];
                (w * (if modes[s] == 0 { 2. } else { 1. }) * k
                    / (basis.length * (k * k + (modes[s] as f64 * PI / basis.length).powi(2))))
                .sqrt()
            });
            let boundary = DMatrix::from_fn(nf, nk, |s, j| {
                let (k, w) = rule[j];
                let edge = if parity == 0 {
                    -(-k * basis.length).exp_m1()
                } else {
                    1. + (-k * basis.length).exp()
                };
                (2. * w * edge).sqrt() * k
                    / (basis.length * (k * k + (modes[s] as f64 * PI / basis.length).powi(2)))
            });
            // Cache the small radial form-factor matrix shared by all orbital pairs
            // with the same azimuths.
            let mut forms = std::collections::BTreeMap::new();
            for &(p, q) in pq {
                let key = (orbitals[p].m, orbitals[q].m);
                forms.entry(key).or_insert_with(|| {
                    DMatrix::from_fn(nr * nr, nk, |r, j| {
                        hankel(
                            Channel {
                                m: key.0,
                                n: r / nr,
                            },
                            Channel {
                                m: key.1,
                                n: r % nr,
                            },
                            rule[j].0 / basis.b.sqrt(),
                        )
                    })
                });
            }
            let mut bulk = DMatrix::<f64>::zeros(nk * nf, pq.len());
            let mut edges = DMatrix::<f64>::zeros(nk, pq.len());
            if !pq.is_empty() {
                bulk.as_mut_slice()
                    .par_chunks_mut(nk * nf)
                    .zip(edges.as_mut_slice().par_chunks_mut(nk))
                    .zip(pq)
                    .for_each(|((col, edge), &(p, q))| {
                        let mut d = DMatrix::zeros(nf, nr * nr);
                        let mut buf = vec![C::default(); grid];
                        for r in 0..nr * nr {
                            for ((t, &a), &b) in buf
                                .iter_mut()
                                .zip(&samples[p][r / nr])
                                .zip(&samples[q][r % nr])
                            {
                                *t = C::from(a * b);
                            }
                            fft.process(&mut buf);
                            for (s, &v) in modes.iter().enumerate() {
                                d[(s, r)] =
                                    buf[v].re * (if v == 0 { 1. } else { 2. }) / grid as f64;
                            }
                        }
                        let radial = d * &forms[&(orbitals[p].m, orbitals[q].m)];
                        for j in 0..nk {
                            for s in 0..nf {
                                let coeff = radial[(s, j)];
                                col[j * nf + s] = factors[(s, j)] * coeff;
                                edge[j] += boundary[(s, j)] * coeff;
                            }
                        }
                    });
            }
            let gram = bulk.transpose() * &bulk - edges.transpose() * &edges;
            let nuclear = radius.map(|_| {
                for mut col in bulk.column_iter_mut() {
                    for (i, v) in col.as_mut_slice().iter_mut().enumerate() {
                        *v *= rule[i / nf].1 / factors.as_slice()[i];
                    }
                }
                bulk
            });
            blocks.push(CoulombBlock { gram, nuclear });
        }
        Ok(Self {
            basis,
            rule,
            radius,
            orbitals,
            index,
            blocks,
        })
    }

    /// Chemists' (pq|rs) with phase convention of form_factor.
    pub fn eri(&self, p: usize, q: usize, r: usize, s: usize) -> f64 {
        let o = &self.orbitals;
        if o[p].m - o[q].m != o[s].m - o[r].m {
            return 0.;
        }
        let n = o.len();
        let (a, i) = self.index[p * n + q];
        let (b, j) = self.index[r * n + s];
        if a != b {
            0.
        } else {
            self.blocks[a].gram[(i, j)]
        }
    }
}

#[derive(Clone, Copy)]
pub struct Sector {
    pub triplet: bool,
    pub total_m: Option<i32>,
    pub inversion: Option<i32>,
    pub z_parity: Option<i32>,
}

pub struct CiResult {
    /// Includes spin Zeeman and internuclear repulsion.
    pub energy: f64,
    pub residual: f64,
    pub configurations: usize,
}

impl Interaction {
    /// Full CI in the supplied orbital space, in normalized exchange eigenstates.
    /// Specify only symmetries of the nuclear geometry.
    pub fn two_electron_ci(
        &self,
        one: &OneBody,
        sector: Sector,
        tol: f64,
    ) -> Result<CiResult, String> {
        if one.basis != self.basis {
            return Err("one- and two-body primitive bases differ".into());
        }
        let h = one.project(&self.orbitals)?;
        let o = &self.orbitals;
        if [sector.inversion, sector.z_parity]
            .into_iter()
            .flatten()
            .any(|v| v != 1 && v != -1)
        {
            return Err("invalid parity sector".into());
        }
        let tol_sym = 1e-9;
        for p in 0..o.len() {
            for q in 0..p {
                let dm = o[p].m - o[q].m;
                let z = o[p].z_parity * o[q].z_parity;
                if h[(p, q)].norm() > tol_sym
                    && ((sector.total_m.is_some() && dm != 0)
                        || (sector.z_parity.is_some() && z != 1)
                        || (sector.inversion.is_some()
                            && z * if dm % 2 == 0 { 1 } else { -1 } != 1))
                {
                    return Err("requested CI symmetry is broken by the one-body operator".into());
                }
            }
        }
        let mut configs = vec![];
        for p in 0..o.len() {
            for q in 0..=p {
                if sector.triplet && p == q {
                    continue;
                }
                let m = o[p].m + o[q].m;
                let z = o[p].z_parity * o[q].z_parity;
                if sector.total_m.is_some_and(|v| v != m)
                    || sector.z_parity.is_some_and(|v| v != z)
                    || sector
                        .inversion
                        .is_some_and(|v| v != z * if m % 2 == 0 { 1 } else { -1 })
                {
                    continue;
                }
                configs.push((p, q));
            }
        }
        let sol = exchange_adapted_ci(
            &h,
            &configs,
            sector.triplet,
            |p, q, r, s| C::from(self.eri(p, q, r, s)),
            tol,
        )?;
        Ok(CiResult {
            energy: sol.energy
                + one.nuclear_energy
                + if sector.triplet { -one.basis.b } else { 0. },
            residual: sol.residual,
            configurations: configs.len(),
        })
    }
}

/// Isolated-nuclei energies and forces from a fixed Landau/Sturmian UHF basis.
pub struct Surface<'a> {
    interaction: &'a Interaction,
    kinetic: DMatrix<C>,
    maps: Vec<FockBlock>,
    radius: f64,
}
struct FockBlock {
    indices: Vec<(usize, usize)>,
    direct: DMatrix<f64>,
    exchange: DMatrix<f64>,
}
pub struct HfPoint {
    pub energy: f64,
    pub density: DMatrix<C>,
    pub residual: f64,
}

impl<'a> Surface<'a> {
    pub fn new(interaction: &'a Interaction) -> Result<Self, String> {
        if interaction.blocks.iter().any(|b| b.nuclear.is_none()) {
            return Err("use Interaction::for_surface for a geometry series".into());
        }
        let cfg = interaction.basis;
        let o = &interaction.orbitals;
        let kinetic = DMatrix::from_fn(o.len(), o.len(), |p, q| {
            if o[p].m != o[q].m {
                return C::default();
            }
            C::from(
                (0..o[p].coefficients.len())
                    .map(|i| {
                        let t = Channel {
                            n: i / cfg.nz,
                            m: o[p].m,
                        }
                        .energy(cfg.b)
                            + 0.5 * ((i % cfg.nz + 1) as f64 * PI / cfg.length).powi(2);
                        t * o[p].coefficients[i] * o[q].coefficients[i]
                    })
                    .sum::<f64>(),
            )
        });
        let mut groups = std::collections::BTreeMap::<_, Vec<_>>::new();
        for p in 0..o.len() {
            for q in 0..o.len() {
                if o[p].m >= o[q].m {
                    groups
                        .entry((o[p].m - o[q].m, o[p].z_parity * o[q].z_parity))
                        .or_default()
                        .push((p, q));
                }
            }
        }
        let maps = groups
            .into_values()
            .map(|indices| {
                let n = indices.len();
                let direct = DMatrix::from_fn(n, n, |i, j| {
                    let (p, q) = indices[i];
                    let (r, s) = indices[j];
                    interaction.eri(p, q, s, r)
                });
                let exchange = DMatrix::from_fn(n, n, |i, j| {
                    let (p, q) = indices[i];
                    let (r, s) = indices[j];
                    interaction.eri(p, r, s, q)
                });
                FockBlock {
                    indices,
                    direct,
                    exchange,
                }
            })
            .collect();
        Ok(Self {
            interaction,
            kinetic,
            maps,
            radius: interaction.radius.unwrap(),
        })
    }

    pub fn core(&self, nuclei: &[Nucleus]) -> Result<(DMatrix<C>, f64), String> {
        let ints = self.interaction;
        let cfg = ints.basis;
        let enuc = repulsion(nuclei)?;
        let n = ints.orbitals.len();
        let mut h = self.kinetic.clone();
        for nuc in nuclei {
            let [x, y, z] = nuc.position;
            let rho = x.hypot(y);
            let phi = y.atan2(x);
            if rho > self.radius + 1e-12 {
                return Err("nucleus beyond prepared transverse radius".into());
            }
            let moments = DMatrix::from_fn(2 * cfg.nz + 1, ints.rule.len(), |s, i| {
                nuclear_moment(s, ints.rule[i].0, z + cfg.length * 0.5, cfg.length)
            });
            for (group, block) in ints.blocks.iter().enumerate() {
                let d = group / 2;
                let parity = group % 2;
                if d != 0 && rho == 0. {
                    continue;
                }
                let nf = cfg.nz + 1 - parity;
                let table = block.nuclear.as_ref().unwrap();
                let js: Vec<_> = ints
                    .rule
                    .iter()
                    .map(|&(k, _)| -nuc.charge * libm::jn(d as i32, k * rho))
                    .collect();
                let v = DVector::from_fn(nf * ints.rule.len(), |i, _| {
                    js[i / nf] * moments[(2 * (i % nf) + parity, i / nf)]
                });
                let values = table.tr_mul(&v);
                for p in 0..n {
                    for q in 0..=p {
                        let (g, i) = ints.index[p * n + q];
                        if g == group {
                            let phase = C::from_polar(
                                1.,
                                (ints.orbitals[q].m - ints.orbitals[p].m) as f64 * phi,
                            );
                            h[(p, q)] += phase * values[i];
                            h[(q, p)] = h[(p, q)].conj();
                        }
                    }
                }
            }
        }
        Ok((h, enuc))
    }

    /// Unrestricted HF with full complex direct and same-spin exchange blocks.
    pub fn hf(
        &self,
        nuclei: &[Nucleus],
        alpha: usize,
        beta: usize,
        tol: f64,
    ) -> Result<HfPoint, String> {
        self.mean_field(nuclei, alpha, beta, tol, None)
    }

    /// Spin-down KS with the local LLL gas functional and the complete
    /// Landau-basis Hartree potential. Refine all three XC integration axes
    /// with grid_refinement. One electron receives its exact self-interaction cancellation.
    pub fn medin_lai_ks(
        &self,
        nuclei: &[Nucleus],
        electrons: usize,
        correlation: bool,
        grid_refinement: usize,
        tol: f64,
    ) -> Result<HfPoint, String> {
        if electrons <= 1 {
            return self.hf(nuclei, 0, electrons, tol);
        }
        let xc = LocalXc::new(self.interaction, correlation, grid_refinement)?;
        self.mean_field(nuclei, 0, electrons, tol, Some(&xc))
    }

    fn mean_field(
        &self,
        nuclei: &[Nucleus],
        alpha: usize,
        beta: usize,
        tol: f64,
        xc: Option<&LocalXc>,
    ) -> Result<HfPoint, String> {
        let (h, enuc) = self.core(nuclei)?;
        let n = h.nrows();
        if alpha > n || beta > n || !(tol > 0.) {
            return Err("invalid HF occupation or tolerance".into());
        }
        let occupied = |f: &DMatrix<C>, count: usize| {
            if count == 0 {
                return DMatrix::zeros(n, n);
            }
            let e = f.clone().symmetric_eigen();
            let mut order: Vec<_> = (0..n).collect();
            order.sort_by(|&i, &j| e.eigenvalues[i].total_cmp(&e.eigenvalues[j]));
            let c = DMatrix::from_fn(n, count, |i, j| e.eigenvectors[(i, order[j])]);
            &c * c.adjoint()
        };
        let mut pa = occupied(&h, alpha);
        let mut pb = occupied(&h, beta);
        let mut diis = crate::scf::CoupledUhfDiis::new(8);
        let mut last = f64::INFINITY;
        let mut residual = f64::INFINITY;
        for _ in 0..120 {
            let mut fa = h.clone();
            let mut fb = h.clone();
            for b in &self.maps {
                // Pack real and imaginary components as independent columns.
                let da = DMatrix::from_fn(b.indices.len(), 2, |i, j| {
                    let v = pa[b.indices[i]];
                    if j == 0 {
                        v.re
                    } else {
                        v.im
                    }
                });
                let db = DMatrix::from_fn(b.indices.len(), 2, |i, j| {
                    let v = pb[b.indices[i]];
                    if j == 0 {
                        v.re
                    } else {
                        v.im
                    }
                });
                let direct = &b.direct * (&da + &db);
                let (ka, kb) = if xc.is_some() {
                    (direct.clone(), direct)
                } else {
                    (&direct - &b.exchange * da, &direct - &b.exchange * db)
                };
                for (i, &(p, q)) in b.indices.iter().enumerate() {
                    fa[(p, q)] = h[(p, q)] + C::new(ka[(i, 0)], ka[(i, 1)]);
                    fb[(p, q)] = h[(p, q)] + C::new(kb[(i, 0)], kb[(i, 1)]);
                    if self.interaction.orbitals[p].m != self.interaction.orbitals[q].m {
                        fa[(q, p)] = fa[(p, q)].conj();
                        fb[(q, p)] = fb[(p, q)].conj();
                    }
                }
            }
            let mut xc_correction = 0.;
            if let Some(grid) = xc {
                let (e, v) = grid.evaluate(&pb);
                xc_correction = e - 0.5 * crate::scf::trace_prod_re(&pb, &v);
                fb += v;
            }
            let energy = xc_correction
                + 0.5
                    * (crate::scf::trace_prod_re(&pa, &(&fa + &h))
                        + crate::scf::trace_prod_re(&pb, &(&fb + &h)))
                + enuc
                + (alpha as f64 - beta as f64) * 0.5 * self.interaction.basis.b;
            let ea = &fa * &pa - &pa * &fa;
            let eb = &fb * &pb - &pb * &fb;
            let (fa, fb, err) = diis.push_and_extrapolate(&fa, &fb, ea, eb);
            residual = err;
            let na = occupied(&fa, alpha);
            let nb = occupied(&fb, beta);
            let diff = (&na - &pa).norm() + (&nb - &pb).norm();
            if err < tol && diff < tol && (last - energy).abs() < tol * 0.1 {
                return Ok(HfPoint {
                    energy,
                    density: pa + pb,
                    residual: err,
                });
            }
            let mix = if err > 0.1 { 0.45 } else { 0.85 };
            pa = pa * C::from(1. - mix) + na * C::from(mix);
            pb = pb * C::from(1. - mix) + nb * C::from(mix);
            last = energy;
        }
        Err(format!("HF residual {residual:e} after 120 steps"))
    }
}

#[cfg(test)]
mod many_tests {
    use super::*;
    #[test]
    fn open_coulomb_and_spin_sectors() {
        let cfg = Basis {
            b: 3.,
            n_max: 0,
            m_min: -1,
            m_max: 0,
            nz: 2,
            length: 6.,
        };
        let orbs = cfg
            .channels()
            .into_iter()
            .flat_map(|ch| {
                (0..2).map(move |s| Orbital {
                    m: ch.m,
                    z_parity: if s == 0 { 1 } else { -1 },
                    coefficients: DVector::from_fn(2, |i, _| if i == s { 1. } else { 0. }),
                })
            })
            .collect();
        let ints = Interaction::for_surface(cfg, orbs, 0.8).unwrap();
        let points = [Nucleus::new(1, [0.3, -0.4, 0.2])];
        let h = OneBody::new(cfg, &points).unwrap();
        let surface = Surface::new(&ints).unwrap();
        let (core, _) = surface.core(&points).unwrap();
        assert!((core - h.matrix()).norm() < 1e-12);
        assert!(ints.eri(0, 2, 0, 2) == 0.);
        assert!(ints.eri(0, 2, 2, 0) > 0.02);
        // Midpoint double quadrature on the independent legacy LLL exchange kernel.
        let ng = 480;
        let kernel: Vec<_> = (0..ng)
            .map(|d| {
                crate::landau::landau_exchange_kernel(
                    0,
                    1,
                    d as f64 * cfg.length / ng as f64,
                    1. / cfg.b.sqrt(),
                )
            })
            .collect();
        let prob: Vec<_> = (0..ng)
            .map(|i| 2. / ng as f64 * ((i as f64 + 0.5) * PI / ng as f64).sin().powi(2))
            .collect();
        let mut sum = 0.;
        for i in 0..ng {
            for j in 0..ng {
                sum += prob[i] * prob[j] * kernel[i.abs_diff(j)];
            }
        }
        assert!((sum - ints.eri(0, 2, 2, 0)).abs() < 2e-5);
        let hf = surface.hf(&points, 0, 1, 1e-8).unwrap();
        assert!((hf.energy - h.lowest(None, 1e-9).unwrap().energy + cfg.b / 2.).abs() < 1e-9);
        let ci = ints
            .two_electron_ci(
                &h,
                Sector {
                    triplet: true,
                    total_m: None,
                    inversion: None,
                    z_parity: None,
                },
                1e-9,
            )
            .unwrap();
        let hf = surface.hf(&points, 0, 2, 1e-8).unwrap();
        assert!(ci.energy <= hf.energy + 1e-10);
        let grad = surface.gradient(&points, &hf.density).unwrap();
        for j in 0..3 {
            let mut plus = points;
            let mut minus = points;
            plus[0].position[j] += 1e-4;
            minus[0].position[j] -= 1e-4;
            let fd = (surface.hf(&plus, 0, 2, 1e-8).unwrap().energy
                - surface.hf(&minus, 0, 2, 1e-8).unwrap().energy)
                / 2e-4;
            assert!((grad[0][j] - fd).abs() < 1e-7);
        }
        let rotated = [Nucleus::new(1, [0.4, 0.3, 0.2])];
        assert!((surface.hf(&rotated, 0, 2, 1e-8).unwrap().energy - hf.energy).abs() < 1e-10);
    }
    #[test]
    fn local_functional_derivative() {
        for t in [1e-6, 9.9e-5, 1.01e-4, 0.01, 0.1, 1., 8.] {
            let b: f64 = 42.;
            let n = (t * b.powi(3) / (2. * PI.powi(4))).sqrt();
            let delta = 1e-5 * n;
            for corr in [true, false] {
                let f = |x| crate::landau::medin_lai_xc_local(x, b, corr);
                let fd =
                    ((n + delta) * f(n + delta).0 - (n - delta) * f(n - delta).0) / (2. * delta);
                assert!((fd - f(n).1).abs() < 1e-7);
            }
        }
        let cfg = Basis {
            b: 100.,
            n_max: 1,
            m_min: -1,
            m_max: 0,
            nz: 4,
            length: 4.,
        };
        let geom = [Nucleus::new(2, [0.02, 0.03, 0.])];
        let ints =
            Interaction::for_surface(cfg, sturmians(cfg, &geom, 1, 4.).unwrap(), 0.1).unwrap();
        let surface = Surface::new(&ints).unwrap();
        let ks = surface.medin_lai_ks(&geom, 2, true, 1, 1e-6).unwrap();
        let grid = LocalXc::new(&ints, true, 1).unwrap();
        let (exc, v) = grid.evaluate(&ks.density);
        let (plus, _) = grid.evaluate(&(&ks.density * C::from(1.00001)));
        let (minus, _) = grid.evaluate(&(&ks.density * C::from(0.99999)));
        assert!(
            exc < 0.
                && ((plus - minus) / 0.00002 - crate::scf::trace_prod_re(&v, &ks.density)).abs()
                    < 1e-7
        );
    }
}

/// Enrich the even-z meridional space for a perpendicular homonuclear dimer
/// with the gerade and ungerade one-electron states. Retain each azimuthal
/// component separately so the Coulomb selection rule stays explicit.
pub fn add_dimer_orbitals(one: &OneBody, orbitals: &mut Vec<Orbital>) -> Result<(), String> {
    let cfg = one.basis;
    let dim = (cfg.n_max + 1) * cfg.nz;
    for m_parity in [0, 1] {
        let allowed =
            |i: usize| one.channels[i / cfg.nz].m.rem_euclid(2) == m_parity && i % cfg.nz % 2 == 0;
        let seed = DVector::from_fn(one.dimension(), |i, _| {
            if allowed(i) {
                C::from(((i + 1) as f64 * 1.123).sin() / (1. + one.kinetic[i]))
            } else {
                C::default()
            }
        });
        if seed.norm() == 0. {
            continue;
        }
        let eig = davidson(&one.kinetic, Some(seed), 2e-8, |x| {
            let mut y = one.apply(x);
            for (i, t) in y.iter_mut().enumerate() {
                if !allowed(i) {
                    *t = C::default();
                }
            }
            y
        })?;
        for m in cfg.m_min..=cfg.m_max {
            if m.rem_euclid(2) != m_parity {
                continue;
            }
            let block = eig.vector.rows((m - cfg.m_min) as usize * dim, dim);
            let pivot = block
                .iter()
                .max_by(|a, b| a.norm_sqr().total_cmp(&b.norm_sqr()))
                .unwrap();
            if pivot.norm() < 1e-10 {
                continue;
            }
            let phase = pivot.conj() / pivot.norm();
            let mut u = block.map(|v| (v * phase).re);
            for _ in 0..2 {
                for p in orbitals.iter().filter(|p| p.m == m && p.z_parity == 1) {
                    u.axpy(-p.coefficients.dot(&u), &p.coefficients, 1.);
                }
            }
            if u.norm() > 1e-8 {
                u.unscale_mut(u.norm());
                orbitals.push(Orbital {
                    m,
                    z_parity: 1,
                    coefficients: u,
                });
            }
        }
    }
    Ok(())
}

/// Lowest spin-free two-electron eigenpair for normalized exchange-adapted
/// configurations (p >= q, strictly for a triplet), in an orthonormal basis.
pub fn exchange_adapted_ci(
    h: &DMatrix<C>,
    configs: &[(usize, usize)],
    triplet: bool,
    eri: impl Fn(usize, usize, usize, usize) -> C + Sync,
    tol: f64,
) -> Result<Eigenpair, String> {
    let n = configs.len();
    let term = |p, q, r, s| {
        let mut v = eri(p, r, q, s);
        if q == s {
            v += h[(p, r)];
        }
        if p == r {
            v += h[(q, s)];
        }
        v
    };
    let sign = if triplet { -1. } else { 1. };
    // Sparse determinant rows avoid materializing a dense square CI matrix.
    let rows: Vec<_> = configs
        .par_iter()
        .map(|&(p, q)| {
            configs
                .iter()
                .enumerate()
                .filter_map(|(j, &(r, s))| {
                    let scale = ((1 + usize::from(p == q)) * (1 + usize::from(r == s))) as f64;
                    let v = (term(p, q, r, s) + sign * term(p, q, s, r)) / scale.sqrt();
                    (v != C::default()).then_some((j, v))
                })
                .collect::<Vec<_>>()
        })
        .collect();
    let diag = rows
        .iter()
        .enumerate()
        .map(|(i, row)| row.iter().find(|v| v.0 == i).map_or(0., |v| v.1.re))
        .collect::<Vec<_>>();
    let sol = davidson(&diag, None, tol, |x| {
        DVector::from_iterator(
            n,
            rows.iter()
                .map(|row| row.iter().map(|&(i, v)| v * x[i]).sum()),
        )
    })?;
    Ok(sol)
}

impl Surface<'_> {
    /// Hellmann-Feynman nuclear gradient in a fixed contracted space. The
    /// cosine moments include both box endpoints when differentiating in z.
    pub fn gradient(
        &self,
        nuclei: &[Nucleus],
        density: &DMatrix<C>,
    ) -> Result<Vec<[f64; 3]>, String> {
        let ints = self.interaction;
        let cfg = ints.basis;
        repulsion(nuclei)?;
        let o = &ints.orbitals;
        let mut result = vec![[0.; 3]; nuclei.len()];
        for (a, nuc) in nuclei.iter().enumerate() {
            let [x, y, z] = nuc.position;
            let rho = x.hypot(y);
            let phi = y.atan2(x);
            if rho > self.radius + 1e-12 {
                return Err("nucleus beyond prepared transverse radius".into());
            }
            let mut radial = 0.;
            let mut azimuth = 0.;
            let mut axial = 0.;
            let xx = z + cfg.length / 2.;
            let moments = DMatrix::from_fn(2 * cfg.nz + 1, ints.rule.len(), |s, i| {
                nuclear_moment(s, ints.rule[i].0, xx, cfg.length)
            });
            let deriv = DMatrix::from_fn(2 * cfg.nz + 1, ints.rule.len(), |s, i| {
                let k = ints.rule[i].0;
                if xx < 0. {
                    return k * moments[(s, i)];
                }
                if xx > cfg.length {
                    return -k * moments[(s, i)];
                }
                let p = s as f64 * PI / cfg.length;
                let parity = if s % 2 == 0 { 1. } else { -1. };
                k * (-2. * p * (p * xx).sin()
                    + k * ((-k * xx).exp() - parity * (-k * (cfg.length - xx)).exp()))
                    / (cfg.length * (k * k + p * p))
            });
            for (g, block) in ints.blocks.iter().enumerate() {
                let d = (g / 2) as i32;
                let parity = g % 2;
                let nf = cfg.nz + 1 - parity;
                if rho == 0. && d > 1 {
                    continue;
                }
                let table = block.nuclear.as_ref().unwrap();
                let mut w = DMatrix::<f64>::zeros(table.ncols(), 2);
                for p in 0..o.len() {
                    for q in 0..=p {
                        let (group, i) = ints.index[p * o.len() + q];
                        if group != g {
                            continue;
                        }
                        let transfer = o[q].m - o[p].m;
                        let v = density[(q, p)]
                            * C::from_polar(if p == q { 1. } else { 2. }, transfer as f64 * phi);
                        w[(i, 0)] = v.re;
                        w[(i, 1)] = -v.im * transfer as f64;
                    }
                }
                let contracted = table * w;
                for (i, &(k, _)) in ints.rule.iter().enumerate() {
                    let j = libm::jn(d, k * rho);
                    let dj = 0.5 * k * (libm::jn(d - 1, k * rho) - libm::jn(d + 1, k * rho));
                    let j_over_r = if rho > 0. {
                        j / rho
                    } else if d == 1 {
                        k / 2.
                    } else {
                        0.
                    };
                    for s in 0..nf {
                        let mode = 2 * s + parity;
                        let c = contracted[(i * nf + s, 0)];
                        radial -= nuc.charge * c * dj * moments[(mode, i)];
                        azimuth -= nuc.charge
                            * contracted[(i * nf + s, 1)]
                            * j_over_r
                            * moments[(mode, i)];
                        axial -= nuc.charge * c * j * deriv[(mode, i)];
                    }
                }
            }
            result[a] = [
                radial * phi.cos() - azimuth * phi.sin(),
                radial * phi.sin() + azimuth * phi.cos(),
                axial,
            ];
            for (b, other) in nuclei.iter().enumerate() {
                if a == b {
                    continue;
                }
                let dr: [f64; 3] = std::array::from_fn(|j| nuc.position[j] - other.position[j]);
                let dist = dr.iter().map(|v| v * v).sum::<f64>().sqrt();
                for j in 0..3 {
                    result[a][j] -= nuc.charge * other.charge * dr[j] / dist.powi(3);
                }
            }
        }
        Ok(result)
    }
}

impl Surface<'_> {
    /// Direct Hartree energy carried by |delta m|>0 density and population
    /// in channels with radial index n>0, evaluated on the converged density.
    pub fn polarization(&self, density: &DMatrix<C>) -> (f64, f64) {
        let ints = self.interaction;
        let mut azimuthal = 0.;
        for block in &self.maps {
            let &(p, q) = &block.indices[0];
            if ints.orbitals[p].m == ints.orbitals[q].m {
                continue;
            }
            let v = DMatrix::from_fn(block.indices.len(), 2, |i, j| {
                let t = density[block.indices[i]];
                if j == 0 {
                    t.re
                } else {
                    t.im
                }
            });
            azimuthal += v.dot(&(&block.direct * &v));
        }
        let mut occupation = 0.;
        for (p, a) in ints.orbitals.iter().enumerate() {
            for (q, b) in ints.orbitals.iter().enumerate() {
                if a.m == b.m {
                    occupation += density[(p, q)].re
                        * a.coefficients
                            .iter()
                            .zip(b.coefficients.iter())
                            .skip(ints.basis.nz)
                            .map(|(u, v)| u * v)
                            .sum::<f64>();
                }
            }
        }
        (azimuthal, occupation)
    }
}

/// Fully spin-polarized Medin-Lai local energy and its density derivative.
/// Real meridional orbital samples and explicit azimuthal Fourier components
/// avoid storing a three-dimensional quadrature grid for each orbital.
struct LocalXc {
    values: DMatrix<f64>,
    weights: Vec<f64>,
    m: Vec<i32>,
    harmonics: DMatrix<C>,
    table: Vec<(f64, f64)>,
    b: f64,
    corr: bool,
}
impl LocalXc {
    fn new(ints: &Interaction, corr: bool, refine: usize) -> Result<Self, String> {
        if refine == 0 {
            return Err("XC grid refinement must be positive".into());
        }
        let cfg = ints.basis;
        let o = &ints.orbitals;
        let max_d = (cfg.m_max - cfg.m_min) as usize;
        let nphi = (4 * max_d + 8) * refine;
        let harmonics = DMatrix::from_fn(max_d + 1, nphi, |d, j| {
            C::from_polar(1., 2. * PI * (d * j) as f64 / nphi as f64)
        });
        let nlong = 2 * (cfg.nz + 1) * refine;
        let nz = cfg.nz;
        let top = (2.
            * (2 * cfg.n_max + cfg.m_min.unsigned_abs().max(cfg.m_max.unsigned_abs()) as usize + 1)
                as f64)
            .sqrt()
            + 7.;
        let panels = (top.ceil() as usize) * refine;
        let width = top / panels as f64;
        let mut radial = vec![];
        for p in 0..panels {
            for (&q, &w) in GL16_X.iter().zip(&GL16_W) {
                for sign in [-1., 1.] {
                    let u = width * (p as f64 + 0.5 + 0.5 * sign * q);
                    radial.push((
                        u * u,
                        w * width * u * 2. * PI / cfg.b * cfg.length / nlong as f64,
                    ));
                }
            }
        }
        let mut values = DMatrix::zeros(o.len(), nlong * radial.len());
        let mut weights = vec![0.; values.ncols()];
        let sine = DMatrix::from_fn(nz, nlong, |s, z| {
            (2. / cfg.length).sqrt() * ((s + 1) as f64 * PI * (z as f64 + 0.5) / nlong as f64).sin()
        });
        for (p, orb) in o.iter().enumerate() {
            let axial = DMatrix::from_column_slice(nz, cfg.n_max + 1, orb.coefficients.as_slice())
                .transpose()
                * &sine;
            for (r, &(t, w)) in radial.iter().enumerate() {
                for n in 0..=cfg.n_max {
                    let f = displacement(n, n + orb.m.unsigned_abs() as usize, t)
                        * (cfg.b / (2. * PI)).sqrt()
                        * if n % 2 == 0 { 1. } else { -1. };
                    for z in 0..nlong {
                        values[(p, r * nlong + z)] += f * axial[(n, z)];
                        weights[r * nlong + z] = w;
                    }
                }
            }
        }
        let table = (0..=1520)
            .map(|i| {
                let n = (-44. + i as f64 * 0.05).exp();
                let (e, mu) = crate::landau::medin_lai_xc_local(n, cfg.b, corr);
                (e, mu - e)
            })
            .collect();
        Ok(Self {
            values,
            weights,
            m: o.iter().map(|p| p.m).collect(),
            harmonics,
            table,
            b: cfg.b,
            corr,
        })
    }

    fn local(&self, n: f64) -> (f64, f64) {
        if n < 1e-30 {
            return (0., 0.);
        }
        let x = (n.ln() + 44.) / 0.05;
        if !(0. ..(self.table.len() - 1) as f64).contains(&x) {
            return crate::landau::medin_lai_xc_local(n, self.b, self.corr);
        }
        let i = x as usize;
        let t = x - i as f64;
        let (e0, g0) = self.table[i];
        let (e1, g1) = self.table[i + 1];
        let a = 3. * (e1 - e0) - 0.05 * (2. * g0 + g1);
        let b = 2. * (e0 - e1) + 0.05 * (g0 + g1);
        let e = e0 + t * (0.05 * g0 + t * (a + t * b));
        (e, e + g0 + t * (2. * a + 3. * t * b) / 0.05)
    }

    fn evaluate(&self, density: &DMatrix<C>) -> (f64, DMatrix<C>) {
        let no = density.nrows();
        let nd = self.harmonics.nrows();
        let np = self.harmonics.ncols();
        let mut v = DMatrix::zeros(no, no);
        let mut energy = 0.;
        let mut dens = vec![C::default(); nd];
        let mut mu = vec![C::default(); nd];
        for (i, u) in self.values.column_iter().enumerate() {
            dens.fill(C::default());
            mu.fill(C::default());
            for p in 0..no {
                for q in 0..no {
                    let d = self.m[p] - self.m[q];
                    if d >= 0 {
                        dens[d as usize] += density[(p, q)] * (u[p] * u[q]);
                    }
                }
            }
            let w = self.weights[i] / np as f64;
            for j in 0..np {
                let rho = (dens[0].re
                    + 2. * (1..nd)
                        .map(|d| (dens[d] * self.harmonics[(d, j)]).re)
                        .sum::<f64>())
                .max(0.);
                let (e, m) = self.local(rho);
                energy += w * rho * e;
                for (d, coef) in mu.iter_mut().enumerate() {
                    *coef += w * m * self.harmonics[(d, j)];
                }
            }
            for p in 0..no {
                for q in 0..no {
                    let d = self.m[q] - self.m[p];
                    let c = mu[d.unsigned_abs() as usize];
                    v[(p, q)] += if d < 0 { c.conj() } else { c } * (u[p] * u[q]);
                }
            }
        }
        (energy, v)
    }
}
