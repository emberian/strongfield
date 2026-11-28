//! Block Davidson for the lowest eigenpairs of a large complex Hermitian operator.
//!
//! The solver reports convergence on the residual `||H x - theta x||_2` of the
//! returned vector, recomputed with a fresh application of `H` after the subspace
//! iteration says it is done. The iteration works with `W = H V` carried through
//! restarts by linear combination; the final check does not, so the reported
//! residual is the residual of what is returned.

use crate::linalg::eigh;
use nalgebra::DMatrix;
use num_complex::Complex64;
use rayon::prelude::*;

#[derive(Debug, Clone)]
pub struct DavidsonOptions {
    /// Number of lowest eigenpairs wanted.
    pub n_roots: usize,
    /// Residual 2-norm (in the operator's units) below which a root is converged.
    pub tol: f64,
    pub max_iter: usize,
    pub max_subspace: usize,
}

#[derive(Debug, Clone)]
pub struct DavidsonResult {
    pub values: Vec<f64>,
    pub vectors: Vec<Vec<Complex64>>,
    /// `||H x - theta x||_2` per root, from a fresh application of `H`.
    pub residuals: Vec<f64>,
    pub iterations: usize,
    pub n_matvec: usize,
    pub converged: bool,
    /// Largest subspace residual at each iteration.
    pub history: Vec<f64>,
}

const ZERO: Complex64 = Complex64::new(0.0, 0.0);

fn dot(a: &[Complex64], b: &[Complex64]) -> Complex64 {
    if a.len() < 1 << 15 {
        a.iter().zip(b).fold(ZERO, |s, (x, y)| s + x.conj() * y)
    } else {
        a.par_chunks(1 << 13)
            .zip(b.par_chunks(1 << 13))
            .map(|(ca, cb)| ca.iter().zip(cb).fold(ZERO, |s, (x, y)| s + x.conj() * y))
            .reduce(|| ZERO, |x, y| x + y)
    }
}

fn norm(a: &[Complex64]) -> f64 {
    dot(a, a).re.max(0.0).sqrt()
}

fn axpy(alpha: Complex64, x: &[Complex64], y: &mut [Complex64]) {
    if x.len() < 1 << 15 {
        for (yi, xi) in y.iter_mut().zip(x) {
            *yi += alpha * xi;
        }
    } else {
        y.par_chunks_mut(1 << 13).zip(x.par_chunks(1 << 13)).for_each(|(cy, cx)| {
            for (yi, xi) in cy.iter_mut().zip(cx) {
                *yi += alpha * xi;
            }
        });
    }
}

fn scale(a: &mut [Complex64], s: f64) {
    for z in a.iter_mut() {
        *z *= s;
    }
}

/// Orthogonalize `v` against the orthonormal set `basis` (two passes) and normalize.
/// When `w` is given it receives the same linear operations, so `w = H v` stays true.
/// Returns the norm of `v` after projection, relative to its norm before.
fn orthonormalize(
    v: &mut [Complex64],
    mut w: Option<&mut [Complex64]>,
    basis: &[Vec<Complex64>],
    basis_w: &[Vec<Complex64>],
) -> f64 {
    let n0 = norm(v);
    if n0 == 0.0 {
        return 0.0;
    }
    for _pass in 0..2 {
        for (j, b) in basis.iter().enumerate() {
            let proj = dot(b, v);
            axpy(-proj, b, v);
            if let Some(wv) = w.as_deref_mut() {
                axpy(-proj, &basis_w[j], wv);
            }
        }
    }
    let n1 = norm(v);
    if n1 > 0.0 {
        scale(v, 1.0 / n1);
        if let Some(wv) = w.as_deref_mut() {
            scale(wv, 1.0 / n1);
        }
    }
    n1 / n0
}

/// Lowest `opts.n_roots` eigenpairs of the Hermitian operator `apply` of dimension `n`.
/// `diag` is its diagonal (used as preconditioner). `guesses` seeds the subspace and
/// must hold at least `n_roots` linearly independent vectors.
pub fn davidson_hermitian<F>(
    n: usize,
    apply: F,
    diag: &[f64],
    guesses: Vec<Vec<Complex64>>,
    opts: &DavidsonOptions,
) -> DavidsonResult
where
    F: Fn(&[Complex64]) -> Vec<Complex64>,
{
    let k = opts.n_roots.min(n).max(1);
    let max_sub = opts.max_subspace.max(3 * k + 2).min(n);
    let mut n_matvec = 0usize;
    let mut v: Vec<Vec<Complex64>> = Vec::with_capacity(max_sub + k);
    let mut w: Vec<Vec<Complex64>> = Vec::with_capacity(max_sub + k);
    for mut g in guesses {
        if v.len() >= max_sub {
            break;
        }
        if orthonormalize(&mut g, None, &v, &w) > 1e-10 {
            w.push(apply(&g));
            n_matvec += 1;
            v.push(g);
        }
    }
    assert!(v.len() >= k, "Davidson needs at least n_roots independent guesses");

    let mut history = Vec::new();
    let mut prev_x: Vec<Vec<Complex64>> = Vec::new();
    let mut prev_hx: Vec<Vec<Complex64>> = Vec::new();
    let mut failed_verifications = 0usize;
    let mut stalled_once = false;
    let mut iterations = 0usize;

    // Final answer holders, filled by `finish`.
    let finish = |xs: Vec<Vec<Complex64>>, n_matvec: &mut usize| {
        let mut vals = Vec::with_capacity(xs.len());
        let mut res = Vec::with_capacity(xs.len());
        let mut hxs = Vec::with_capacity(xs.len());
        for x in &xs {
            let hx = apply(x);
            *n_matvec += 1;
            let theta = dot(x, &hx).re;
            let mut r = hx.clone();
            axpy(Complex64::new(-theta, 0.0), x, &mut r);
            vals.push(theta);
            res.push(norm(&r));
            hxs.push(hx);
        }
        (xs, hxs, vals, res)
    };

    loop {
        iterations += 1;
        let m = v.len();
        let mut g = DMatrix::<Complex64>::zeros(m, m);
        for j in 0..m {
            for i in j..m {
                let gij = dot(&v[i], &w[j]);
                let gji = dot(&v[j], &w[i]);
                let h = (gij + gji.conj()) * 0.5;
                g[(i, j)] = h;
                g[(j, i)] = h.conj();
            }
        }
        let eig = eigh(&g);

        let mut xs = Vec::with_capacity(k);
        let mut hxs = Vec::with_capacity(k);
        let mut rs = Vec::with_capacity(k);
        let mut thetas = Vec::with_capacity(k);
        let mut rnorms = Vec::with_capacity(k);
        for r in 0..k {
            let theta = eig.eigenvalues[r];
            let mut x = vec![ZERO; n];
            let mut hx = vec![ZERO; n];
            for s in 0..m {
                let c = eig.eigenvectors[(s, r)];
                axpy(c, &v[s], &mut x);
                axpy(c, &w[s], &mut hx);
            }
            let mut res = hx.clone();
            axpy(Complex64::new(-theta, 0.0), &x, &mut res);
            rnorms.push(norm(&res));
            thetas.push(theta);
            xs.push(x);
            hxs.push(hx);
            rs.push(res);
        }
        let max_res = rnorms.iter().copied().fold(0.0_f64, f64::max);
        history.push(max_res);

        let out_of_budget = iterations >= opts.max_iter;
        if max_res <= opts.tol || out_of_budget {
            // Orthonormalize the Ritz vectors among themselves and recompute H x.
            let mut clean: Vec<Vec<Complex64>> = Vec::with_capacity(k);
            for mut x in xs {
                orthonormalize(&mut x, None, &clean, &[]);
                clean.push(x);
            }
            let (xs, hxs, vals, res) = finish(clean, &mut n_matvec);
            let true_max = res.iter().copied().fold(0.0_f64, f64::max);
            if true_max <= opts.tol || out_of_budget || failed_verifications >= 3 {
                return DavidsonResult {
                    values: vals,
                    vectors: xs,
                    residuals: res,
                    iterations,
                    n_matvec,
                    converged: true_max <= opts.tol,
                    history,
                };
            }
            // The carried W had drifted: restart from the exact pairs.
            failed_verifications += 1;
            v = xs;
            w = hxs;
            prev_x.clear();
            prev_hx.clear();
            continue;
        }

        // Olsen-corrected diagonal preconditioner for each unconverged root.
        let mut corrections = Vec::new();
        for r in 0..k {
            if rnorms[r] <= opts.tol {
                continue;
            }
            let theta = thetas[r];
            let inv = |d: f64| {
                let den = d - theta;
                if den.abs() < 1e-3 {
                    1.0 / 1e-3_f64.copysign(if den >= 0.0 { 1.0 } else { -1.0 })
                } else {
                    1.0 / den
                }
            };
            let x = &xs[r];
            let res = &rs[r];
            let mut num = ZERO;
            let mut den = 0.0_f64;
            for i in 0..n {
                let mi = inv(diag[i]);
                num += x[i].conj() * res[i] * mi;
                den += x[i].norm_sqr() * mi;
            }
            let eps = if den.abs() > 1e-300 { num / den } else { ZERO };
            let t: Vec<Complex64> = (0..n).map(|i| -(res[i] - eps * x[i]) * inv(diag[i])).collect();
            corrections.push(t);
        }

        if v.len() + corrections.len() > max_sub {
            // Thick restart: current Ritz pairs, then the previous iteration's.
            let mut nv: Vec<Vec<Complex64>> = Vec::with_capacity(max_sub + k);
            let mut nw: Vec<Vec<Complex64>> = Vec::with_capacity(max_sub + k);
            let cur = xs.iter().cloned().zip(hxs.iter().cloned());
            let old = prev_x.drain(..).zip(prev_hx.drain(..));
            for (mut x, mut hx) in cur.chain(old) {
                if orthonormalize(&mut x, Some(&mut hx), &nv, &nw) > 1e-6 {
                    nv.push(x);
                    nw.push(hx);
                }
            }
            v = nv;
            w = nw;
        }
        prev_x = xs;
        prev_hx = hxs;

        let mut added = 0usize;
        for mut t in corrections {
            if orthonormalize(&mut t, None, &v, &w) > 1e-9 {
                w.push(apply(&t));
                n_matvec += 1;
                v.push(t);
                added += 1;
            }
        }
        if added == 0 {
            // Every correction was already in the subspace: refresh W exactly once,
            // and stop if that does not unblock the iteration.
            let (xs, hxs, vals, res) = finish(std::mem::take(&mut prev_x), &mut n_matvec);
            prev_hx.clear();
            let true_max = res.iter().copied().fold(0.0_f64, f64::max);
            if stalled_once || true_max <= opts.tol {
                return DavidsonResult {
                    values: vals,
                    vectors: xs,
                    residuals: res,
                    iterations,
                    n_matvec,
                    converged: true_max <= opts.tol,
                    history,
                };
            }
            stalled_once = true;
            v = xs;
            w = hxs;
        }
    }
}

/// `|<x|H y> - <H x|y>| / (||x|| ||H y||)` for two deterministic pseudo-random vectors:
/// zero for a Hermitian operator, and the first thing to look at when Davidson stalls.
pub fn hermiticity_defect<F>(n: usize, apply: F) -> f64
where
    F: Fn(&[Complex64]) -> Vec<Complex64>,
{
    let mk = |seed: u64| -> Vec<Complex64> {
        let mut s = seed;
        let mut next = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        let mut x: Vec<Complex64> = (0..n).map(|_| Complex64::new(next(), next())).collect();
        let nx = norm(&x);
        scale(&mut x, 1.0 / nx);
        x
    };
    let x = mk(0x1234_5678_9ABC_DEF1);
    let y = mk(0x0FED_CBA9_8765_4321);
    let hx = apply(&x);
    let hy = apply(&y);
    (dot(&x, &hy) - dot(&hx, &y)).norm() / norm(&hy).max(1e-300)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn model(n: usize) -> DMatrix<Complex64> {
        // Diagonally dominant Hermitian matrix with a diagonal spanning four decades,
        // like a CI Hamiltonian in an uncontracted basis.
        let mut s = 0xDEAD_BEEF_1234_5678_u64;
        let mut next = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        let mut a = DMatrix::<Complex64>::zeros(n, n);
        for i in 0..n {
            let t = i as f64 / n as f64;
            a[(i, i)] = Complex64::new(-3.0 + 0.02 * i as f64 + 400.0 * t.powi(6), 0.0);
            for j in 0..i {
                if (i - j) < 40 || (i * 7 + j) % 13 == 0 {
                    let z = Complex64::new(next(), next()) * 0.05;
                    a[(i, j)] = z;
                    a[(j, i)] = z.conj();
                }
            }
        }
        a
    }

    fn unit(n: usize, i: usize) -> Vec<Complex64> {
        let mut g = vec![ZERO; n];
        g[i] = Complex64::new(1.0, 0.0);
        g
    }

    #[test]
    fn davidson_matches_dense_and_reports_a_true_residual() {
        let n = 900;
        let a = model(n);
        let diag: Vec<f64> = (0..n).map(|i| a[(i, i)].re).collect();
        let apply = |x: &[Complex64]| -> Vec<Complex64> {
            let xv = nalgebra::DVector::from_column_slice(x);
            (&a * xv).as_slice().to_vec()
        };
        let exact = eigh(&a);
        let opts = DavidsonOptions { n_roots: 3, tol: 1e-9, max_iter: 300, max_subspace: 24 };
        let res = davidson_hermitian(n, apply, &diag, (0..6).map(|i| unit(n, i)).collect(), &opts);
        assert!(res.converged, "history {:?}", res.history);
        for r in 0..3 {
            assert!((res.values[r] - exact.eigenvalues[r]).abs() < 1e-11);
            // The reported residual is the residual of the returned vector.
            let xv = nalgebra::DVector::from_column_slice(&res.vectors[r]);
            let rv = &a * &xv - &xv * Complex64::new(res.values[r], 0.0);
            assert!((rv.norm() - res.residuals[r]).abs() < 1e-12);
            assert!(res.residuals[r] <= 1e-9);
        }
        assert!(hermiticity_defect(n, apply) < 1e-14);
    }

    /// Tooth: an operator that is not Hermitian (one triangle scaled) must not be
    /// reported as converged-and-fine; the defect check sees it.
    #[test]
    fn hermiticity_defect_detects_a_broken_operator() {
        let n = 300;
        let mut a = model(n);
        for i in 0..n {
            for j in 0..i {
                a[(i, j)] *= 1.0 + 1e-6;
            }
        }
        let apply = |x: &[Complex64]| -> Vec<Complex64> {
            let xv = nalgebra::DVector::from_column_slice(x);
            (&a * xv).as_slice().to_vec()
        };
        assert!(hermiticity_defect(n, apply) > 1e-10);
    }

    /// A budget too small to converge must come back `converged = false` with the
    /// residual it actually reached.
    #[test]
    fn davidson_out_of_budget_says_so() {
        let n = 900;
        let a = model(n);
        let diag: Vec<f64> = (0..n).map(|i| a[(i, i)].re).collect();
        let apply = |x: &[Complex64]| -> Vec<Complex64> {
            let xv = nalgebra::DVector::from_column_slice(x);
            (&a * xv).as_slice().to_vec()
        };
        let opts = DavidsonOptions { n_roots: 1, tol: 1e-12, max_iter: 3, max_subspace: 12 };
        let res = davidson_hermitian(n, apply, &diag, vec![unit(n, 0)], &opts);
        assert!(!res.converged);
        assert!(res.residuals[0] > 1e-12);
    }
}
