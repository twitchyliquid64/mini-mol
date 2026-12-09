//! The eigenvectors of a small symmetric matrix.

/// Calculates the eigenvalues and eigenvectors of a symmetric matrix by
/// the Jacobi method.
///
/// Returns the eigenvalues and a matrix of eigenvectors. Column `i` of
/// the matrix is the eigenvector of eigenvalue `i`. Each Jacobi rotation
/// acts on two axes and sets one off-diagonal entry to zero. The
/// rotations repeat until the off-diagonal entries are negligible, for
/// at most 64 sweeps.
pub(crate) fn eigenvectors<const N: usize>(mut a: [[f64; N]; N]) -> ([f64; N], [[f64; N]; N]) {
    // This matrix holds the eigenvectors as columns. It is the product of
    // all rotations so far.
    let mut vectors = [[0.0; N]; N];
    for (i, row) in vectors.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    let size: f64 = a.iter().flatten().map(|x| x * x).sum();
    for _sweep in 0..64 {
        let off: f64 = (0..N)
            .flat_map(|p| (p + 1..N).map(move |q| (p, q)))
            .map(|(p, q)| a[p][q] * a[p][q])
            .sum();
        // Stop if the off-diagonal entries are negligible or a value is NaN.
        if off <= size * 1e-30 || off.is_nan() || size.is_nan() {
            break;
        }
        for p in 0..N {
            for q in p + 1..N {
                if a[p][q] == 0.0 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = theta.signum() / (theta.abs() + theta.hypot(1.0));
                let cos = 1.0 / t.hypot(1.0);
                let sin = t * cos;
                for row in &mut a {
                    let (kp, kq) = (row[p], row[q]);
                    row[p] = cos * kp - sin * kq;
                    row[q] = sin * kp + cos * kq;
                }
                let (row_p, row_q) = (a[p], a[q]);
                a[p] = std::array::from_fn(|k| cos * row_p[k] - sin * row_q[k]);
                a[q] = std::array::from_fn(|k| sin * row_p[k] + cos * row_q[k]);
                for row in &mut vectors {
                    let (vp, vq) = (row[p], row[q]);
                    row[p] = cos * vp - sin * vq;
                    row[q] = sin * vp + cos * vq;
                }
            }
        }
    }
    (std::array::from_fn(|i| a[i][i]), vectors)
}
