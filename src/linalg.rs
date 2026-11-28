//! Dense Hermitian eigendecomposition through `faer`.
//!
//! Every complex Hermitian eigenproblem in the crate goes through [`eigh`]. The
//! returned struct has the same field names as nalgebra's `SymmetricEigen`, with one
//! guarantee nalgebra does not give: eigenvalues are in non-decreasing order and
//! column `j` of `eigenvectors` belongs to `eigenvalues[j]`.

use faer::{Mat, Side};
use nalgebra::{DMatrix, DVector};
use num_complex::Complex64;

pub struct Eigh {
    pub eigenvalues: DVector<f64>,
    pub eigenvectors: DMatrix<Complex64>,
}

/// Eigendecomposition of a complex Hermitian matrix. Only the lower triangle is read.
pub fn eigh(a: &DMatrix<Complex64>) -> Eigh {
    let n = a.nrows();
    assert_eq!(n, a.ncols(), "eigh needs a square matrix");
    if n == 0 {
        return Eigh { eigenvalues: DVector::zeros(0), eigenvectors: DMatrix::zeros(0, 0) };
    }
    let m = Mat::<Complex64>::from_fn(n, n, |i, j| a[(i, j)]);
    let evd = m
        .self_adjoint_eigen(Side::Lower)
        .expect("Hermitian eigendecomposition did not converge");
    let u = evd.U();
    let s = evd.S().column_vector();
    let eigenvalues = DVector::from_fn(n, |i, _| s[i].re);
    let eigenvectors = DMatrix::from_fn(n, n, |i, j| u[(i, j)]);
    Eigh { eigenvalues, eigenvectors }
}

/// Largest of `||A V - V diag(w)||_max` and `||V^dagger V - 1||_max`: the two numbers
/// that say whether a claimed eigendecomposition of `a` is one.
pub fn eigh_defect(a: &DMatrix<Complex64>, w: &DVector<f64>, v: &DMatrix<Complex64>) -> f64 {
    let n = a.nrows();
    let av = a * v;
    let mut worst = 0.0_f64;
    for j in 0..n {
        for i in 0..n {
            worst = worst.max((av[(i, j)] - v[(i, j)] * w[j]).norm());
        }
    }
    let g = v.adjoint() * v;
    for i in 0..n {
        for j in 0..n {
            let target = if i == j { 1.0 } else { 0.0 };
            worst = worst.max((g[(i, j)] - Complex64::new(target, 0.0)).norm());
        }
    }
    worst
}

#[cfg(test)]
mod tests {
    use super::*;

    fn test_matrix(n: usize, spread: f64) -> DMatrix<Complex64> {
        // Deterministic Hermitian matrix with a wide diagonal and clustered eigenvalues,
        // the shape a Davidson subspace or a Fock matrix in a diffuse basis has.
        let mut state = 0x9E37_79B9_7F4A_7C15_u64;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        let mut a = DMatrix::<Complex64>::zeros(n, n);
        for i in 0..n {
            a[(i, i)] = Complex64::new(spread * ((i / 3) as f64) + 1e-9 * next(), 0.0);
            for j in 0..i {
                let z = Complex64::new(next(), next()) * 0.3;
                a[(i, j)] = z;
                a[(j, i)] = z.conj();
            }
        }
        a
    }

    #[test]
    fn eigh_is_an_eigendecomposition_and_is_sorted() {
        for &(n, spread) in &[(1usize, 1.0), (7, 0.0), (64, 2.5), (150, 40.0)] {
            let a = test_matrix(n, spread);
            let e = eigh(&a);
            let scale = a.iter().map(|z| z.norm()).fold(1.0_f64, f64::max);
            let defect = eigh_defect(&a, &e.eigenvalues, &e.eigenvectors);
            assert!(defect < 2e-13 * scale * (n as f64), "n={n}: defect {defect:e}");
            for j in 1..n {
                assert!(e.eigenvalues[j] >= e.eigenvalues[j - 1]);
            }
        }
    }

    /// Records what nalgebra's complex `symmetric_eigen` does on the same matrices, so
    /// the reason for routing through faer is a measurement and not a preference.
    #[test]
    fn nalgebra_complex_hermitian_defect_is_reported() {
        for &(n, spread) in &[(64usize, 2.5), (150, 40.0)] {
            let a = test_matrix(n, spread);
            let scale = a.iter().map(|z| z.norm()).fold(1.0_f64, f64::max);
            let f = eigh(&a);
            let na = a.clone().symmetric_eigen();
            let d_faer = eigh_defect(&a, &f.eigenvalues, &f.eigenvectors) / scale;
            let d_na = eigh_defect(&a, &na.eigenvalues, &na.eigenvectors) / scale;
            println!("n={n} spread={spread}: relative defect faer {d_faer:.2e}, nalgebra {d_na:.2e}");
        }
    }
}
