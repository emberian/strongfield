//! Stationary points (minima and saddles) of a Born-Oppenheimer surface in all 3N
//! Cartesian coordinates, in a uniform magnetic field.
//!
//! In a field the energy is invariant under the three translations (London orbitals)
//! and under rotation about **B** only. The other two rotations are real coordinates
//! with a restoring or a tipping torque. The search therefore works in the orthogonal
//! complement of the exact zero modes, and nothing else is removed unless
//! `freeze_rotation` asks for a fixed-orientation stationary point, in which case the
//! torque that remains at convergence is reported.
//!
//! Gradients and Hessians are central differences of the energy, evaluated in
//! parallel. Saddles are found by partitioned rational-function optimization that
//! follows one Hessian mode uphill, chosen by overlap with the mode followed in the
//! previous step.

use nalgebra::{DMatrix, DVector};
use rayon::prelude::*;

#[derive(Debug, Clone)]
pub struct StationaryOptions {
    pub fd_grad: f64,
    pub fd_hess: f64,
    /// Convergence threshold on the largest projected gradient component (Eh/bohr).
    pub grad_tol: f64,
    pub max_iter: usize,
    pub trust: f64,
    /// Recompute the full finite-difference Hessian every this many steps.
    pub hess_every: usize,
    /// Unit vector of the field, or `None` at zero field (all rotations are zero modes).
    pub field_dir: Option<[f64; 3]>,
    /// Also remove rigid rotations about the centroid from the search space.
    pub freeze_rotation: bool,
    /// Cartesian vector whose Hessian mode is followed uphill; `None` minimizes.
    pub follow: Option<Vec<f64>>,
    /// The energy is invariant under rigid translation (true for London orbitals in a
    /// uniform field): the last atom's derivatives then follow from the others and are
    /// not differenced.
    pub translation_invariant: bool,
}

#[derive(Debug, Clone)]
pub struct StationaryPoint {
    pub coords: Vec<f64>,
    pub energy: f64,
    /// Largest component of the gradient inside the search space.
    pub grad_max: f64,
    /// Gradient norm along each rigid rotation about x, y, z (Eh/rad): the torque.
    pub torque: [f64; 3],
    /// Eigenvalues of the Hessian in the search space, ascending (Eh/bohr^2).
    pub hess_eigs: Vec<f64>,
    /// Fraction of each eigenvector that is rigid rotation (0 = internal, 1 = pure reorientation).
    pub rot_fraction: Vec<f64>,
    /// Number of eigenvalues below `-NEG_TOL`.
    pub index: usize,
    pub hessian: DMatrix<f64>,
    /// Eigenvectors (columns, Cartesian) belonging to `hess_eigs`.
    pub modes: DMatrix<f64>,
    pub iterations: usize,
    pub converged: bool,
    pub n_energy: usize,
    /// (energy, grad_max) after each step.
    pub history: Vec<(f64, f64)>,
}

/// Curvatures below this magnitude are not counted as negative (finite-difference noise).
pub const NEG_TOL: f64 = 2e-6;

fn centroid(x: &[f64]) -> [f64; 3] {
    let n = x.len() / 3;
    let mut c = [0.0; 3];
    for i in 0..n {
        for a in 0..3 {
            c[a] += x[3 * i + a] / n as f64;
        }
    }
    c
}

/// Rigid rotation generator about `axis` through the centroid (not normalized: its
/// length is the lever arm, so a gradient dotted with it is a torque in Eh/rad).
pub fn rotation_generator(x: &[f64], axis: [f64; 3]) -> Vec<f64> {
    let c = centroid(x);
    let n = x.len() / 3;
    let mut v = vec![0.0; x.len()];
    for i in 0..n {
        let r = [x[3 * i] - c[0], x[3 * i + 1] - c[1], x[3 * i + 2] - c[2]];
        v[3 * i] = axis[1] * r[2] - axis[2] * r[1];
        v[3 * i + 1] = axis[2] * r[0] - axis[0] * r[2];
        v[3 * i + 2] = axis[0] * r[1] - axis[1] * r[0];
    }
    v
}

fn gram_schmidt_add(set: &mut Vec<DVector<f64>>, v: Vec<f64>) {
    let mut v = DVector::from_vec(v);
    let n0 = v.norm();
    if n0 < 1e-12 {
        return;
    }
    for _ in 0..2 {
        for b in set.iter() {
            let p = b.dot(&v);
            v -= b * p;
        }
    }
    let n1 = v.norm();
    if n1 > 1e-8 * n0.max(1.0) && n1 > 1e-8 {
        set.push(v / n1);
    }
}

/// Orthonormal bases of (removed directions, search space) at `x`.
fn spaces(x: &[f64], opts: &StationaryOptions) -> (Vec<DVector<f64>>, DMatrix<f64>) {
    let dim = x.len();
    let mut removed: Vec<DVector<f64>> = Vec::new();
    for a in 0..3 {
        let mut t = vec![0.0; dim];
        for i in 0..dim / 3 {
            t[3 * i + a] = 1.0;
        }
        gram_schmidt_add(&mut removed, t);
    }
    let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    match (opts.field_dir, opts.freeze_rotation) {
        (Some(b), false) => gram_schmidt_add(&mut removed, rotation_generator(x, b)),
        _ => {
            for ax in axes {
                gram_schmidt_add(&mut removed, rotation_generator(x, ax));
            }
        }
    }
    let mut p = DMatrix::<f64>::identity(dim, dim);
    for r in &removed {
        p -= r * r.transpose();
    }
    let eig = p.symmetric_eigen();
    let cols: Vec<usize> = (0..dim).filter(|&k| eig.eigenvalues[k] > 0.5).collect();
    let q = DMatrix::from_fn(dim, cols.len(), |i, j| eig.eigenvectors[(i, cols[j])]);
    (removed, q)
}

fn gradient<E>(x: &[f64], h: f64, energy: &E, tinv: bool) -> Result<Vec<f64>, String>
where
    E: Fn(&[f64]) -> Result<f64, String> + Sync,
{
    let dim = x.len();
    let nd = if tinv && dim > 3 { dim - 3 } else { dim };
    let vals: Vec<Result<f64, String>> = (0..2 * nd)
        .into_par_iter()
        .map(|k| {
            let mut y = x.to_vec();
            y[k / 2] += if k % 2 == 0 { h } else { -h };
            energy(&y)
        })
        .collect();
    let mut g = vec![0.0; dim];
    for i in 0..nd {
        g[i] = (vals[2 * i].clone()? - vals[2 * i + 1].clone()?) / (2.0 * h);
    }
    for i in nd..dim {
        g[i] = -(0..nd).filter(|j| j % 3 == i % 3).map(|j| g[j]).sum::<f64>();
    }
    Ok(g)
}

/// Number of energies one `fd_hessian` call costs.
pub fn fd_hessian_cost(dim: usize, tinv: bool) -> usize {
    let nd = if tinv && dim > 3 { dim - 3 } else { dim };
    1 + 2 * nd + 2 * nd * (nd - 1)
}

/// Central-difference energy, gradient and Hessian at `x`. With `tinv` the last atom
/// is not displaced and its rows follow from the translational sum rules
/// `sum_I g_I = 0`, `sum_I H_{I a, J b} = 0`.
pub fn fd_hessian<E>(x: &[f64], h: f64, energy: &E, tinv: bool) -> Result<(f64, Vec<f64>, DMatrix<f64>), String>
where
    E: Fn(&[f64]) -> Result<f64, String> + Sync,
{
    let dim = x.len();
    let nd = if tinv && dim > 3 { dim - 3 } else { dim };
    let mut pts: Vec<Vec<(usize, f64)>> = vec![vec![]];
    for i in 0..nd {
        pts.push(vec![(i, h)]);
        pts.push(vec![(i, -h)]);
    }
    for i in 0..nd {
        for j in (i + 1)..nd {
            for (si, sj) in [(h, h), (h, -h), (-h, h), (-h, -h)] {
                pts.push(vec![(i, si), (j, sj)]);
            }
        }
    }
    let vals: Vec<Result<f64, String>> = pts
        .par_iter()
        .map(|d| {
            let mut y = x.to_vec();
            for &(i, s) in d {
                y[i] += s;
            }
            energy(&y)
        })
        .collect();
    let mut e = Vec::with_capacity(vals.len());
    for v in vals {
        e.push(v?);
    }
    let e0 = e[0];
    let mut g = vec![0.0; dim];
    let mut hess = DMatrix::<f64>::zeros(dim, dim);
    for i in 0..nd {
        let (ep, em) = (e[1 + 2 * i], e[2 + 2 * i]);
        g[i] = (ep - em) / (2.0 * h);
        hess[(i, i)] = (ep - 2.0 * e0 + em) / (h * h);
    }
    let mut k = 1 + 2 * nd;
    for i in 0..nd {
        for j in (i + 1)..nd {
            let v = (e[k] - e[k + 1] - e[k + 2] + e[k + 3]) / (4.0 * h * h);
            hess[(i, j)] = v;
            hess[(j, i)] = v;
            k += 4;
        }
    }
    for i in nd..dim {
        let a = i % 3;
        g[i] = -(0..nd).filter(|j| j % 3 == a).map(|j| g[j]).sum::<f64>();
        // Last atom against displaced atoms.
        for j in 0..nd {
            let v = -(0..nd).filter(|k| k % 3 == a).map(|k| hess[(k, j)]).sum::<f64>();
            hess[(i, j)] = v;
            hess[(j, i)] = v;
        }
    }
    for i in nd..dim {
        for j in nd..dim {
            let b = j % 3;
            hess[(i, j)] = -(0..nd).filter(|k| k % 3 == b).map(|k| hess[(i, k)]).sum::<f64>();
        }
    }
    Ok((e0, g, hess))
}

/// Find a stationary point of `energy` starting from `x0`.
pub fn find_stationary<E>(x0: &[f64], energy: &E, opts: &StationaryOptions) -> Result<StationaryPoint, String>
where
    E: Fn(&[f64]) -> Result<f64, String> + Sync,
{
    let dim = x0.len();
    let mut x = x0.to_vec();
    let mut n_energy = 0usize;
    let tinv = opts.translation_invariant;
    let hess_cost = fd_hessian_cost(dim, tinv);
    let (mut e, g0, mut hess) = fd_hessian(&x, opts.fd_hess, energy, tinv)?;
    n_energy += hess_cost;
    let mut g = DVector::from_vec(g0);
    let mut follow = opts.follow.clone().map(DVector::from_vec);
    let mut history = Vec::new();
    let mut converged = false;
    let mut iterations = 0usize;

    for iter in 0..opts.max_iter {
        let (_removed, q) = spaces(&x, opts);
        let d = q.ncols();
        let gr = q.transpose() * &g;
        let gmax = gr.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        history.push((e, gmax));
        if gmax < opts.grad_tol {
            converged = true;
            break;
        }
        iterations = iter + 1;
        let hr = q.transpose() * &hess * &q;
        let eig = ((&hr + hr.transpose()) * 0.5).symmetric_eigen();
        let mut ord: Vec<usize> = (0..d).collect();
        ord.sort_by(|&a, &b| eig.eigenvalues[a].partial_cmp(&eig.eigenvalues[b]).unwrap());

        // Which reduced mode goes uphill.
        let up = follow.as_ref().map(|f| {
            let fr = q.transpose() * f;
            let mut best = (ord[0], -1.0_f64);
            for &c in &ord {
                let ov = eig.eigenvectors.column(c).dot(&fr).abs();
                if ov > best.1 {
                    best = (c, ov);
                }
            }
            best.0
        });
        let mut step = DVector::<f64>::zeros(d);
        if let Some(c) = up {
            let b0 = eig.eigenvalues[c];
            let v0 = eig.eigenvectors.column(c).into_owned();
            let f0 = v0.dot(&gr);
            let lam = 0.5 * (b0 + (b0 * b0 + 4.0 * f0 * f0).sqrt());
            let den = (b0 - lam).min(-1e-6);
            step += &v0 * (-f0 / den);
            follow = Some(&q * &v0);
        }
        // Rational-function minimization over the remaining modes.
        let rest: Vec<usize> = ord.iter().copied().filter(|&c| Some(c) != up).collect();
        if !rest.is_empty() {
            let m = rest.len();
            let mut aug = DMatrix::<f64>::zeros(m + 1, m + 1);
            for (k, &c) in rest.iter().enumerate() {
                aug[(k, k)] = eig.eigenvalues[c];
                let f = eig.eigenvectors.column(c).dot(&gr);
                aug[(k, m)] = f;
                aug[(m, k)] = f;
            }
            let lam = aug.symmetric_eigen().eigenvalues.iter().copied().fold(f64::INFINITY, f64::min).min(0.0);
            for &c in &rest {
                let vc = eig.eigenvectors.column(c).into_owned();
                let f = vc.dot(&gr);
                let den = (eig.eigenvalues[c] - lam).max(1e-5);
                step += &vc * (-f / den);
            }
        }
        let sn = step.norm();
        if sn > opts.trust {
            step *= opts.trust / sn;
        }
        let dx = &q * &step;
        for i in 0..dim {
            x[i] += dx[i];
        }
        if (iter + 1) % opts.hess_every == 0 {
            let (en, gn, hn) = fd_hessian(&x, opts.fd_hess, energy, tinv)?;
            n_energy += hess_cost;
            e = en;
            g = DVector::from_vec(gn);
            hess = hn;
        } else {
            let en = energy(&x)?;
            let gn = DVector::from_vec(gradient(&x, opts.fd_grad, energy, tinv)?);
            n_energy += 1 + 2 * if tinv { dim - 3 } else { dim };
            // Bofill update (weighted SR1 / Powell-symmetric-Broyden).
            let xi = &gn - &g - &hess * &dx;
            let dx2 = dx.norm_squared();
            let xi2 = xi.norm_squared();
            if dx2 > 1e-18 && xi2 > 1e-26 {
                let dxxi = dx.dot(&xi);
                let phi = dxxi * dxxi / (dx2 * xi2);
                let sr1 = if dxxi.abs() > 1e-12 * (dx2 * xi2).sqrt() {
                    (&xi * xi.transpose()) / dxxi
                } else {
                    DMatrix::zeros(dim, dim)
                };
                let psb = (&xi * dx.transpose() + &dx * xi.transpose()) / dx2
                    - (&dx * dx.transpose()) * (dxxi / (dx2 * dx2));
                hess += sr1 * phi + psb * (1.0 - phi);
            }
            e = en;
            g = gn;
        }
    }

    // Final finite-difference Hessian at the point returned.
    let (e_fin, g_fin, h_fin) = fd_hessian(&x, opts.fd_hess, energy, tinv)?;
    n_energy += hess_cost;
    let g_fin = DVector::from_vec(g_fin);
    let (_removed, q) = spaces(&x, opts);
    let gr = q.transpose() * &g_fin;
    let grad_max = gr.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    if grad_max < opts.grad_tol {
        converged = true;
    }
    let hr = q.transpose() * &h_fin * &q;
    let eig = ((&hr + hr.transpose()) * 0.5).symmetric_eigen();
    let d = q.ncols();
    let mut ord: Vec<usize> = (0..d).collect();
    ord.sort_by(|&a, &b| eig.eigenvalues[a].partial_cmp(&eig.eigenvalues[b]).unwrap());
    let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let mut rot: Vec<DVector<f64>> = Vec::new();
    let mut torque = [0.0; 3];
    for (a, ax) in axes.iter().enumerate() {
        let gen = rotation_generator(&x, *ax);
        torque[a] = DVector::from_vec(gen.clone()).dot(&g_fin);
        gram_schmidt_add(&mut rot, gen);
    }
    let modes = DMatrix::from_fn(dim, d, |i, j| (&q * eig.eigenvectors.column(ord[j]))[i]);
    let hess_eigs: Vec<f64> = ord.iter().map(|&c| eig.eigenvalues[c]).collect();
    let rot_fraction: Vec<f64> = (0..d)
        .map(|j| {
            let v = modes.column(j);
            rot.iter().map(|r| r.dot(&v).powi(2)).sum()
        })
        .collect();
    let index = hess_eigs.iter().filter(|&&v| v < -NEG_TOL).count();
    Ok(StationaryPoint {
        coords: x,
        energy: e_fin,
        grad_max,
        torque,
        hess_eigs,
        rot_fraction,
        index,
        hessian: h_fin,
        modes,
        iterations,
        converged,
        n_energy,
        history,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Three-particle model with a known first-order saddle: symmetric stretch and bend
    /// are stable, the antisymmetric stretch is unstable (quartic-stabilized), and the
    /// end-to-end vector prefers the z axis by 0.05 sin^2(theta), which stands in for
    /// the orientation energy a field gives a molecule. The saddle is collinear along
    /// z with both bonds 1.75.
    fn model(x: &[f64]) -> Result<f64, String> {
        let v = |i: usize, j: usize| [x[3 * j] - x[3 * i], x[3 * j + 1] - x[3 * i + 1], x[3 * j + 2] - x[3 * i + 2]];
        let n = |a: [f64; 3]| (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
        let (a, b, c) = (v(1, 0), v(1, 2), v(0, 2));
        let (r12, r23, r13) = (n(a), n(b), n(c));
        let cos_bend = (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) / (r12 * r23);
        let ez = c[2] / r13;
        Ok(0.15 * (r12 + r23 - 3.5).powi(2) - 0.03 * (r12 - r23).powi(2) + 0.05 * (r12 - r23).powi(4)
            + 0.05 * (1.0 + cos_bend)
            + 0.05 * (1.0 - ez * ez))
    }

    #[test]
    fn finds_an_index_one_saddle_and_rejects_a_tilted_start() {
        let opts = StationaryOptions {
            fd_grad: 1e-4,
            fd_hess: 1e-3,
            grad_tol: 1e-7,
            max_iter: 200,
            trust: 0.1,
            hess_every: 3,
            field_dir: Some([0.0, 0.0, 1.0]),
            freeze_rotation: false,
            follow: Some(vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0]),
            translation_invariant: false,
        };
        // Start tilted 25 degrees from z, slightly bent and asymmetric.
        let (s, c) = (25.0_f64.to_radians().sin(), 25.0_f64.to_radians().cos());
        let x0 = vec![-1.7 * s, 0.03, -1.7 * c, 0.02, -0.02, 0.06, 1.75 * s, 0.0, 1.75 * c];
        let sp = find_stationary(&x0, &model, &opts).unwrap();
        assert!(sp.converged, "history {:?}", sp.history);
        assert_eq!(sp.index, 1, "eigs {:?}", sp.hess_eigs);
        // Collinear along the field: rotation about the field is a null motion, leaving
        // 9 - 3 = 6 modes (antisymmetric and symmetric stretch, two bends, two tilts).
        assert_eq!(sp.hess_eigs.len(), 6);
        // The saddle is symmetric and has turned parallel to z.
        let r12 = ((sp.coords[0] - sp.coords[3]).powi(2) + (sp.coords[1] - sp.coords[4]).powi(2)
            + (sp.coords[2] - sp.coords[5]).powi(2))
        .sqrt();
        let r23 = ((sp.coords[6] - sp.coords[3]).powi(2) + (sp.coords[7] - sp.coords[4]).powi(2)
            + (sp.coords[8] - sp.coords[5]).powi(2))
        .sqrt();
        assert!((r12 - r23).abs() < 1e-4);
        let r13 = ((sp.coords[6] - sp.coords[0]).powi(2) + (sp.coords[7] - sp.coords[1]).powi(2)
            + (sp.coords[8] - sp.coords[2]).powi(2))
        .sqrt();
        assert!(((sp.coords[8] - sp.coords[2]) / r13).abs() > 0.99999);
        // The unstable mode is internal, not a reorientation.
        assert!(sp.rot_fraction[0] < 1e-3);

        // With rotation frozen the same start stays tilted and reports a torque.
        let frozen = StationaryOptions { freeze_rotation: true, ..opts.clone() };
        let sp2 = find_stationary(&x0, &model, &frozen).unwrap();
        assert!(sp2.converged);
        // Three translations and the rigid rotations removed (two of them if the point
        // is exactly collinear, three otherwise).
        assert!(sp2.hess_eigs.len() == 3 || sp2.hess_eigs.len() == 4);
        let tq = (sp2.torque[0].powi(2) + sp2.torque[1].powi(2)).sqrt();
        assert!(tq > 1e-3, "torque {tq}");
        assert!(sp2.energy > sp.energy + 1e-3);
    }

    /// The translation sum rules must reproduce the fully differenced Hessian of a
    /// translation-invariant energy; dropping the sign in the reconstruction fails this.
    #[test]
    fn translation_invariant_differences_match_full_differences() {
        let x = vec![-0.1, 0.05, -1.7, 0.03, -0.02, 0.1, 0.4, 0.1, 1.8];
        let (e1, g1, h1) = fd_hessian(&x, 1e-3, &model, false).unwrap();
        let (e2, g2, h2) = fd_hessian(&x, 1e-3, &model, true).unwrap();
        assert_eq!(e1, e2);
        for i in 0..9 {
            assert!((g1[i] - g2[i]).abs() < 1e-8, "g[{i}] {} vs {}", g1[i], g2[i]);
            for j in 0..9 {
                assert!((h1[(i, j)] - h2[(i, j)]).abs() < 1e-5, "h[{i},{j}] {} vs {}", h1[(i, j)], h2[(i, j)]);
            }
        }
        assert_eq!(fd_hessian_cost(9, true), 73);
    }
}
