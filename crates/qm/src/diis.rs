//! Pulay's direct inversion in the iterative subspace (DIIS) for vectors.

use std::collections::VecDeque;

use crate::matrix::solve;

/// The last vectors of an iteration and the error of each vector.
///
/// An iteration that converges slowly gives a sequence of vectors with
/// errors that decrease slowly. DIIS finds the linear combination of the
/// last errors with the smallest length, with weights that sum to one. The
/// same combination of the vectors is a better estimate of the limit.
pub(crate) struct Diis {
    /// The maximum number of vectors.
    capacity: usize,
    /// Each vector and its error. The last entry is the newest.
    history: VecDeque<(Vec<f64>, Vec<f64>)>,
}

impl Diis {
    /// Returns an empty history that keeps at most `capacity` vectors.
    pub(crate) fn new(capacity: usize) -> Diis {
        Diis {
            capacity,
            history: VecDeque::with_capacity(capacity),
        }
    }

    /// Adds `vector` and its `error` to the history, and returns the
    /// combination of the vectors of the history with the smallest
    /// combined error.
    ///
    /// Returns `vector` if the errors are too nearly linearly dependent to
    /// solve for the combination. The history then keeps only `vector`.
    pub(crate) fn extrapolate(&mut self, vector: Vec<f64>, error: Vec<f64>) -> Vec<f64> {
        if self.history.len() == self.capacity {
            self.history.pop_front();
        }
        self.history.push_back((vector, error));
        let n = self.history.len();
        let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
        // The products of the errors decrease as the iteration converges.
        // Divide them by the largest squared length, so that the limit of
        // `solve` for a singular matrix does not depend on their size. The
        // weights do not change.
        let scale = self
            .history
            .iter()
            .map(|(_, error)| dot(error, error))
            .fold(f64::MIN_POSITIVE, f64::max);
        // The equations of the weights, with a Lagrange multiplier for the
        // condition that the weights sum to one.
        let rows: Vec<Vec<f64>> = self
            .history
            .iter()
            .map(|(_, first)| {
                self.history
                    .iter()
                    .map(|(_, second)| dot(first, second) / scale)
                    .chain([-1.0])
                    .collect()
            })
            .chain([[vec![-1.0; n], vec![0.0]].concat()])
            .collect();
        let right = [vec![0.0; n], vec![-1.0]].concat();
        match solve(rows, right) {
            Some(weights) => {
                let length = self.history[0].0.len();
                self.history.iter().zip(&weights).fold(
                    vec![0.0; length],
                    |mut sum, ((vector, _), weight)| {
                        sum.iter_mut()
                            .zip(vector)
                            .for_each(|(value, added)| *value += weight * added);
                        sum
                    },
                )
            }
            None => {
                let newest = self
                    .history
                    .pop_back()
                    .expect("the history has the vector of this call");
                self.history.clear();
                let vector = newest.0.clone();
                self.history.push_back(newest);
                vector
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn two_vectors_with_opposite_errors_give_their_mean() {
        let mut diis = Diis::new(4);
        assert_eq!(diis.extrapolate(vec![1.0, 0.0], vec![1.0, 0.0]), [1.0, 0.0]);
        let found = diis.extrapolate(vec![3.0, 4.0], vec![-1.0, 0.0]);
        assert!((found[0] - 2.0).abs() < 1e-12 && (found[1] - 2.0).abs() < 1e-12);
    }

    #[test]
    fn dependent_errors_return_the_new_vector() {
        let mut diis = Diis::new(4);
        diis.extrapolate(vec![1.0], vec![0.0]);
        assert_eq!(diis.extrapolate(vec![5.0], vec![0.0]), [5.0]);
    }
}
