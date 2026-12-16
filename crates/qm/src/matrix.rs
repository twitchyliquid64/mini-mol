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
    /// Householder reflections first make the matrix tridiagonal. The
    /// implicit QL method with shifts then finds the eigenvalues of the
    /// tridiagonal matrix. The time increases as the cube of the side. The
    /// result is accurate to rounding error. The method is that of the
    /// EISPACK routines `tred2` and `tql2`.
    pub(crate) fn eigen(&self) -> (Vec<f64>, Matrix) {
        let side = self.side;
        if side == 0 {
            return (Vec::new(), Matrix::zeros(0));
        }
        let mut vectors = self.clone();
        let (diagonal, off) = tridiagonal(&mut vectors);
        let values = ql(diagonal, off, &mut vectors);
        // Sort the eigenvalues, and the columns with them.
        let mut order: Vec<usize> = (0..side).collect();
        order.sort_by(|&i, &j| values[i].total_cmp(&values[j]));
        let sorted = Matrix::from_fn(side, |row, column| vectors[(row, order[column])]);
        (order.iter().map(|&i| values[i]).collect(), sorted)
    }
}

// The two functions below follow the published algorithms, which use
// indices into the rows and columns throughout.

/// Reduces the symmetric matrix `v` to a tridiagonal matrix by Householder
/// reflections. Returns the diagonal and the off-diagonal elements of the
/// tridiagonal matrix: element `i` of the second vector is the element
/// between rows `i - 1` and `i`, and element 0 is zero. Replaces `v` with
/// the orthogonal matrix of the reflections.
#[allow(clippy::needless_range_loop)] // The algorithm uses indices into rows and columns.
fn tridiagonal(v: &mut Matrix) -> (Vec<f64>, Vec<f64>) {
    let n = v.side;
    let mut d: Vec<f64> = (0..n).map(|j| v[(n - 1, j)]).collect();
    let mut e = vec![0.0; n];
    for i in (1..n).rev() {
        let scale: f64 = d[..i].iter().map(|x| x.abs()).sum();
        let mut h = 0.0;
        if scale == 0.0 {
            e[i] = d[i - 1];
            for j in 0..i {
                d[j] = v[(i - 1, j)];
                v[(i, j)] = 0.0;
                v[(j, i)] = 0.0;
            }
        } else {
            for k in 0..i {
                d[k] /= scale;
                h += d[k] * d[k];
            }
            let f = d[i - 1];
            let g = if f > 0.0 { -h.sqrt() } else { h.sqrt() };
            e[i] = scale * g;
            h -= f * g;
            d[i - 1] = f - g;
            e[..i].fill(0.0);
            for j in 0..i {
                let f = d[j];
                v[(j, i)] = f;
                let mut g = e[j] + v[(j, j)] * f;
                for k in j + 1..i {
                    g += v[(k, j)] * d[k];
                    e[k] += v[(k, j)] * f;
                }
                e[j] = g;
            }
            let mut f = 0.0;
            for j in 0..i {
                e[j] /= h;
                f += e[j] * d[j];
            }
            let hh = f / (h + h);
            for j in 0..i {
                e[j] -= hh * d[j];
            }
            for j in 0..i {
                let (f, g) = (d[j], e[j]);
                for k in j..i {
                    v[(k, j)] -= f * e[k] + g * d[k];
                }
                d[j] = v[(i - 1, j)];
                v[(i, j)] = 0.0;
            }
        }
        d[i] = h;
    }
    // Accumulate the reflections.
    for i in 0..n - 1 {
        v[(n - 1, i)] = v[(i, i)];
        v[(i, i)] = 1.0;
        let h = d[i + 1];
        if h != 0.0 {
            for k in 0..=i {
                d[k] = v[(k, i + 1)] / h;
            }
            for j in 0..=i {
                let g: f64 = (0..=i).map(|k| v[(k, i + 1)] * v[(k, j)]).sum();
                for k in 0..=i {
                    v[(k, j)] -= g * d[k];
                }
            }
        }
        for k in 0..=i {
            v[(k, i + 1)] = 0.0;
        }
    }
    for j in 0..n {
        d[j] = v[(n - 1, j)];
        v[(n - 1, j)] = 0.0;
    }
    v[(n - 1, n - 1)] = 1.0;
    e[0] = 0.0;
    (d, e)
}

/// The largest number of QL iterations for one eigenvalue. EISPACK `tql2`
/// uses a limit of 30, so a finite matrix does not reach this limit. The
/// limit stops the method for a matrix with a value that is not finite,
/// because a NaN never satisfies the convergence test.
const QL_ROUNDS: usize = 60;

/// Returns the eigenvalues of the symmetric tridiagonal matrix with the
/// diagonal `d` and the off-diagonal elements `e`, as [`tridiagonal`]
/// returns them, by the implicit QL method. Multiplies `v` by the
/// rotations, so that the columns of `v` become the eigenvectors. The
/// eigenvalues are not sorted.
///
/// If an eigenvalue does not converge in [`QL_ROUNDS`] iterations, the
/// method continues with the next eigenvalue. The result is then not
/// accurate. This happens only for a matrix with a value that is not
/// finite.
#[allow(clippy::needless_range_loop)] // The algorithm uses indices into rows and columns.
fn ql(mut d: Vec<f64>, mut e: Vec<f64>, v: &mut Matrix) -> Vec<f64> {
    let n = d.len();
    e.rotate_left(1);
    e[n - 1] = 0.0;
    let mut shift = 0.0;
    let mut largest = 0.0_f64;
    for l in 0..n {
        largest = largest.max(d[l].abs() + e[l].abs());
        // The first negligible off-diagonal element at or after l. The
        // last element is zero for a finite matrix. For a matrix that is
        // not finite, the rotations can make it NaN, so use it anyway.
        let m = (l..n)
            .find(|&m| e[m].abs() <= f64::EPSILON * largest)
            .unwrap_or(n - 1);
        if m > l {
            for _ in 0..QL_ROUNDS {
                let g = d[l];
                let mut p = (d[l + 1] - g) / (2.0 * e[l]);
                let r = p.hypot(1.0).copysign(p);
                d[l] = e[l] / (p + r);
                d[l + 1] = e[l] * (p + r);
                let dl1 = d[l + 1];
                let h = g - d[l];
                for x in &mut d[l + 2..] {
                    *x -= h;
                }
                shift += h;
                p = d[m];
                let (mut c, mut c2, mut c3) = (1.0, 1.0, 1.0);
                let el1 = e[l + 1];
                let (mut s, mut s2) = (0.0, 0.0);
                for i in (l..m).rev() {
                    c3 = c2;
                    c2 = c;
                    s2 = s;
                    let g = c * e[i];
                    let h = c * p;
                    let r = p.hypot(e[i]);
                    e[i + 1] = s * r;
                    s = e[i] / r;
                    c = p / r;
                    p = c * d[i] - s * g;
                    d[i + 1] = h + s * (c * g + s * d[i]);
                    for k in 0..n {
                        let h = v[(k, i + 1)];
                        v[(k, i + 1)] = s * v[(k, i)] + c * h;
                        v[(k, i)] = c * v[(k, i)] - s * h;
                    }
                }
                p = -s * s2 * c3 * el1 * e[l] / dl1;
                e[l] = s * p;
                d[l] = c * p;
                if e[l].abs() <= f64::EPSILON * largest {
                    break;
                }
            }
        }
        d[l] += shift;
        e[l] = 0.0;
    }
    d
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

    /// Asserts that the eigenvalues of `m` are in ascending order, that
    /// the eigenvectors are orthonormal, and that they rebuild `m`.
    fn assert_eigen(m: &Matrix) {
        let side = m.side();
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
    fn eigenvectors_rebuild_the_matrix() {
        for side in [1, 2, 6, 40] {
            assert_eigen(&Matrix::from_fn(side, |row, column| {
                let (lo, hi) = (row.min(column) as f64, row.max(column) as f64);
                (lo * 1.7 - hi * 0.6).sin() + if row == column { 2.0 } else { 0.0 }
            }));
        }
    }

    #[test]
    fn degenerate_and_diagonal_matrices_have_orthonormal_eigenvectors() {
        // All off-diagonal elements are 1: one eigenvalue is 5 and four
        // are 0.
        let ones = Matrix::from_fn(5, |_, _| 1.0);
        assert_eigen(&ones);
        let (values, _) = ones.eigen();
        assert!(values[..4].iter().all(|v| v.abs() < 1e-12));
        assert!((values[4] - 5.0).abs() < 1e-12);
        let diagonal = Matrix::from_fn(4, |row, column| match row == column {
            true => [3.0, -1.0, 2.0, -1.0][row],
            false => 0.0,
        });
        assert_eigen(&diagonal);
        assert_eq!(diagonal.eigen().0, [-1.0, -1.0, 2.0, 3.0]);
        assert_eq!(Matrix::zeros(0).eigen().0, Vec::<f64>::new());
    }

    #[test]
    fn eigen_returns_for_a_matrix_that_is_not_finite() {
        // A NaN never satisfies the convergence test of the QL method.
        // The limit of the iterations stops the method.
        let matrix = Matrix::from_fn(3, |row, column| match row == column {
            true => f64::NAN,
            false => 1.0,
        });
        let (values, _) = matrix.eigen();
        assert_eq!(values.len(), 3);
        assert!(values.iter().any(|value| value.is_nan()));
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
