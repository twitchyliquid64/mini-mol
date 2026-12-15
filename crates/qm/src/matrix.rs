//! Square matrices, with the operations that the SCF calculation needs.

use std::ops::{Index, IndexMut};

/// A square matrix of `f64`, indexed by `(row, column)`.
///
/// ```
/// use mm_qm::Matrix;
///
/// let mut matrix = Matrix::from_fn(2, |row, column| (10 * row + column) as f64);
/// matrix[(0, 0)] = 5.0;
/// assert_eq!((matrix[(0, 0)], matrix[(1, 0)], matrix.side()), (5.0, 10.0, 2));
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct Matrix {
    side: usize,
    values: Vec<f64>,
}

impl Matrix {
    /// Returns a matrix of zeros with `side` rows and `side` columns.
    pub fn zeros(side: usize) -> Matrix {
        Matrix {
            side,
            values: vec![0.0; side * side],
        }
    }

    /// Returns a matrix with `side` rows and `side` columns. Each element
    /// is `value` of its row and its column.
    pub fn from_fn(side: usize, mut value: impl FnMut(usize, usize) -> f64) -> Matrix {
        let mut matrix = Matrix::zeros(side);
        for row in 0..side {
            for column in 0..side {
                matrix[(row, column)] = value(row, column);
            }
        }
        matrix
    }

    /// Returns the number of rows, which is also the number of columns.
    pub fn side(&self) -> usize {
        self.side
    }

    pub(crate) fn values(&self) -> &[f64] {
        &self.values
    }

    pub(crate) fn transposed(&self) -> Matrix {
        Matrix::from_fn(self.side, |row, column| self[(column, row)])
    }

    pub(crate) fn times(&self, other: &Matrix) -> Matrix {
        let side = self.side;
        let mut product = Matrix::zeros(side);
        for row in 0..side {
            for k in 0..side {
                let left = self[(row, k)];
                if left == 0.0 {
                    continue;
                }
                for column in 0..side {
                    product[(row, column)] += left * other[(k, column)];
                }
            }
        }
        product
    }

    /// Returns the sum of the products of corresponding elements of `self`
    /// and `other`.
    pub(crate) fn dot(&self, other: &Matrix) -> f64 {
        self.values
            .iter()
            .zip(&other.values)
            .map(|(a, b)| a * b)
            .sum()
    }

    /// Returns the eigenvalues of a symmetric matrix in ascending order,
    /// and a matrix whose column `k` is the eigenvector of eigenvalue `k`.
    ///
    /// Uses the Jacobi method. Each rotation of two axes makes one
    /// off-diagonal element zero. The rotations repeat until all
    /// off-diagonal elements are negligible. This is slower than a linear
    /// algebra library, and accurate to rounding error.
    pub(crate) fn eigen(&self) -> (Vec<f64>, Matrix) {
        let side = self.side;
        let mut a = self.clone();
        let mut vectors = Matrix::from_fn(side, |row, column| f64::from(row == column));
        for _sweep in 0..100 {
            let off: f64 = (0..side)
                .flat_map(|row| (0..row).map(move |column| (row, column)))
                .map(|at| a[at] * a[at])
                .sum();
            let scale: f64 = (0..side).map(|i| a[(i, i)] * a[(i, i)]).sum();
            if off <= 1e-30 * scale.max(f64::MIN_POSITIVE) {
                break;
            }
            for p in 0..side {
                for q in p + 1..side {
                    if a[(p, q)] == 0.0 {
                        continue;
                    }
                    let theta = (a[(q, q)] - a[(p, p)]) / (2.0 * a[(p, q)]);
                    let t = theta.signum() / (theta.abs() + theta.hypot(1.0));
                    let c = 1.0 / t.hypot(1.0);
                    let s = t * c;
                    for k in 0..side {
                        let (kp, kq) = (a[(k, p)], a[(k, q)]);
                        a[(k, p)] = c * kp - s * kq;
                        a[(k, q)] = s * kp + c * kq;
                    }
                    for k in 0..side {
                        let (pk, qk) = (a[(p, k)], a[(q, k)]);
                        a[(p, k)] = c * pk - s * qk;
                        a[(q, k)] = s * pk + c * qk;
                    }
                    for k in 0..side {
                        let (kp, kq) = (vectors[(k, p)], vectors[(k, q)]);
                        vectors[(k, p)] = c * kp - s * kq;
                        vectors[(k, q)] = s * kp + c * kq;
                    }
                }
            }
        }
        let mut order: Vec<usize> = (0..side).collect();
        order.sort_by(|&i, &j| a[(i, i)].total_cmp(&a[(j, j)]));
        let values = order.iter().map(|&i| a[(i, i)]).collect();
        let sorted = Matrix::from_fn(side, |row, column| vectors[(row, order[column])]);
        (values, sorted)
    }
}

impl Index<(usize, usize)> for Matrix {
    type Output = f64;

    fn index(&self, (row, column): (usize, usize)) -> &f64 {
        &self.values[row * self.side + column]
    }
}

impl IndexMut<(usize, usize)> for Matrix {
    fn index_mut(&mut self, (row, column): (usize, usize)) -> &mut f64 {
        &mut self.values[row * self.side + column]
    }
}

/// Solves `a x = b` for `x` by Gaussian elimination with partial pivoting.
/// `a` has `b.len()` rows of `b.len()` values each.
///
/// Returns `None` if `a` is singular to rounding error.
pub(crate) fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for column in 0..n {
        let pivot =
            (column..n).max_by(|&i, &j| a[i][column].abs().total_cmp(&a[j][column].abs()))?;
        if a[pivot][column].abs() < 1e-14 {
            return None;
        }
        a.swap(column, pivot);
        b.swap(column, pivot);
        for row in column + 1..n {
            let factor = a[row][column] / a[column][column];
            let pivot_row = a[column].clone();
            for (value, pivot) in a[row].iter_mut().zip(pivot_row).skip(column) {
                *value -= factor * pivot;
            }
            b[row] -= factor * b[column];
        }
    }
    let mut x = vec![0.0; n];
    for row in (0..n).rev() {
        let rest: f64 = (row + 1..n).map(|k| a[row][k] * x[k]).sum();
        x[row] = (b[row] - rest) / a[row][row];
    }
    Some(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn eigenvectors_rebuild_the_matrix() {
        let side = 6;
        let m = Matrix::from_fn(side, |row, column| {
            let (lo, hi) = (row.min(column) as f64, row.max(column) as f64);
            (lo * 1.7 - hi * 0.6).sin() + if row == column { 2.0 } else { 0.0 }
        });
        let (values, vectors) = m.eigen();
        assert!(values.windows(2).all(|pair| pair[0] <= pair[1]));
        let diagonal = Matrix::from_fn(side, |row, column| match row == column {
            true => values[row],
            false => 0.0,
        });
        let rebuilt = vectors.times(&diagonal).times(&vectors.transposed());
        let identity = vectors.transposed().times(&vectors);
        for row in 0..side {
            for column in 0..side {
                assert!((rebuilt[(row, column)] - m[(row, column)]).abs() < 1e-12);
                let expected = f64::from(row == column);
                assert!((identity[(row, column)] - expected).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn solve_returns_the_solution_or_none_for_a_singular_matrix() {
        let a = vec![
            vec![0.0, 2.0, 1.0],
            vec![1.0, 1.0, 0.0],
            vec![3.0, 0.0, -1.0],
        ];
        let x = solve(a, vec![7.0, 3.0, 0.0]).unwrap();
        for (value, expected) in x.iter().zip([1.0, 2.0, 3.0]) {
            assert!((value - expected).abs() < 1e-12);
        }
        let singular = vec![vec![1.0, 2.0], vec![2.0, 4.0]];
        assert_eq!(solve(singular, vec![1.0, 2.0]), None);
    }
}
