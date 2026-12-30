//! Dense tensors, and the contraction of two tensors.
//!
//! The coupled-cluster equations are sums of products of tensors with two
//! and four indices. [`contract`] calculates one such sum as a matrix
//! product.

use std::borrow::Cow;
use std::num::NonZeroUsize;
use std::thread;

use faer::linalg::matmul::matmul;
use faer::{Accum, MatMut, MatRef, Par};

/// Returns the number of threads that a calculation can use. It is 1 on a
/// target that cannot start a thread, such as WebAssembly.
pub(crate) fn threads() -> usize {
    thread::available_parallelism().map_or(1, NonZeroUsize::get)
}

/// Returns how a matrix product of faer runs: on all processors.
#[cfg(not(target_family = "wasm"))]
pub(crate) fn parallelism() -> Par {
    Par::rayon(0)
}

/// Returns how a matrix product of faer runs: on this thread, because
/// WebAssembly cannot start a thread.
#[cfg(target_family = "wasm")]
pub(crate) fn parallelism() -> Par {
    Par::Seq
}

/// A dense tensor of `f64`. The values are in row-major order: the last
/// index is the fastest.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Tensor {
    /// The number of values of each index.
    shape: Vec<usize>,
    values: Vec<f64>,
}

impl Tensor {
    /// Returns a tensor of zeros with `shape`.
    pub(crate) fn zeros(shape: &[usize]) -> Tensor {
        Tensor {
            shape: shape.to_vec(),
            values: vec![0.0; shape.iter().product()],
        }
    }

    /// Returns the tensor with `shape` and `values` in row-major order.
    ///
    /// # Panics
    ///
    /// Panics if the length of `values` is not the product of `shape`.
    pub(crate) fn new(shape: &[usize], values: Vec<f64>) -> Tensor {
        assert_eq!(
            shape.iter().product::<usize>(),
            values.len(),
            "the values do not fill the shape {shape:?}"
        );
        Tensor {
            shape: shape.to_vec(),
            values,
        }
    }

    /// Returns the number of values of each index.
    pub(crate) fn shape(&self) -> &[usize] {
        &self.shape
    }

    /// Returns the values in row-major order.
    pub(crate) fn values(&self) -> &[f64] {
        &self.values
    }

    /// Returns the values in row-major order.
    pub(crate) fn values_mut(&mut self) -> &mut [f64] {
        &mut self.values
    }

    /// Returns the values of the tensor.
    pub(crate) fn into_values(self) -> Vec<f64> {
        self.values
    }

    /// Adds `factor` times `other` to the tensor.
    ///
    /// # Panics
    ///
    /// Panics if the two tensors have different shapes.
    pub(crate) fn add_scaled(&mut self, factor: f64, other: &Tensor) {
        assert_eq!(self.shape, other.shape, "the shapes differ");
        self.values
            .iter_mut()
            .zip(&other.values)
            .for_each(|(value, added)| *value += factor * added);
    }

    /// Returns the tensor plus `factor` times `other`.
    pub(crate) fn plus(mut self, factor: f64, other: &Tensor) -> Tensor {
        self.add_scaled(factor, other);
        self
    }

    /// Returns the tensor with each value divided by the value of `other`
    /// at the same indices.
    ///
    /// # Panics
    ///
    /// Panics if the two tensors have different shapes.
    pub(crate) fn divided_by(mut self, other: &Tensor) -> Tensor {
        assert_eq!(self.shape, other.shape, "the shapes differ");
        self.values
            .iter_mut()
            .zip(&other.values)
            .for_each(|(value, divisor)| *value /= divisor);
        self
    }

    /// Returns the sum of the products of the values of the two tensors at
    /// the same indices.
    ///
    /// # Panics
    ///
    /// Panics if the two tensors have different shapes.
    pub(crate) fn dot(&self, other: &Tensor) -> f64 {
        assert_eq!(self.shape, other.shape, "the shapes differ");
        self.values
            .iter()
            .zip(&other.values)
            .map(|(a, b)| a * b)
            .sum()
    }

    /// Returns the tensor with its indices in another order. Index `k` of
    /// the result is index `axes[k]` of `self`.
    ///
    /// # Panics
    ///
    /// Panics if `axes` is not a permutation of the indices.
    pub(crate) fn permuted(&self, axes: &[usize]) -> Tensor {
        let rank = self.shape.len();
        assert!(
            axes.len() == rank && (0..rank).all(|axis| axes.contains(&axis)),
            "{axes:?} is not a permutation of {rank} indices"
        );
        let Some((&inner, outer)) = axes.split_last() else {
            return self.clone();
        };
        // The distance in `self.values` between two values that differ by
        // one in each index.
        let strides: Vec<usize> = (0..rank)
            .map(|axis| self.shape[axis + 1..].iter().product())
            .collect();
        let shape: Vec<usize> = axes.iter().map(|&axis| self.shape[axis]).collect();
        // For each outer index of the result: the number of outer positions
        // for one step of the index, its size, and its stride in `self`.
        let steps: Vec<(usize, usize, usize)> = outer
            .iter()
            .enumerate()
            .map(|(k, &axis)| {
                let period = shape[k + 1..rank - 1].iter().product();
                (period, shape[k], strides[axis])
            })
            .collect();
        let (inner_size, inner_stride) = (shape[rank - 1], strides[inner]);
        let rows: usize = shape[..rank - 1].iter().product();
        let mut values = Vec::with_capacity(self.values.len());
        for row in 0..rows {
            let start: usize = steps
                .iter()
                .map(|&(period, size, stride)| row / period % size * stride)
                .sum();
            values.extend((0..inner_size).map(|k| self.values[start + k * inner_stride]));
        }
        Tensor { shape, values }
    }

    /// Returns the tensor with each value multiplied by `factor`.
    pub(crate) fn scaled(mut self, factor: f64) -> Tensor {
        self.values.iter_mut().for_each(|value| *value *= factor);
        self
    }

    /// Returns the tensor plus [`permuted`](Self::permuted) with `axes`.
    pub(crate) fn plus_permuted(&self, axes: &[usize]) -> Tensor {
        self.clone().plus(1.0, &self.permuted(axes))
    }

    /// Returns the tensor minus [`permuted`](Self::permuted) with `axes`.
    /// If `axes` exchanges two indices, the result is antisymmetric in
    /// these indices.
    pub(crate) fn minus_permuted(&self, axes: &[usize]) -> Tensor {
        self.clone().plus(-1.0, &self.permuted(axes))
    }
}

/// Returns the position of each of `labels` in `all`.
///
/// # Panics
///
/// Panics if a label is not in `all`.
fn positions(labels: &[u8], all: &[u8]) -> Vec<usize> {
    labels
        .iter()
        .map(|label| {
            all.iter()
                .position(|other| other == label)
                .expect("each label of the output is a label of an input")
        })
        .collect()
}

/// Returns `tensor` with its indices in the order `axes`. Does not copy
/// the tensor if the order does not change.
fn ordered<'a>(tensor: &'a Tensor, axes: &[usize]) -> Cow<'a, Tensor> {
    match axes.iter().enumerate().all(|(k, &axis)| k == axis) {
        true => Cow::Borrowed(tensor),
        false => Cow::Owned(tensor.permuted(axes)),
    }
}

/// Returns the contraction of `a` and `b` that `spec` describes, in the
/// notation of `einsum`: `"ijef,abef->ijab"`.
///
/// `spec` gives one letter to each index of `a`, of `b` and of the result.
/// A letter that `a` and `b` share is a summed index: the result is the
/// sum over its values of the products of the values of `a` and `b`. Each
/// other letter is an index of the result.
///
/// The function moves the summed indices of `a` to the end and those of
/// `b` to the start. The contraction is then one matrix product.
///
/// # Panics
///
/// Panics if `spec` does not describe a contraction of `a` and `b`: if it
/// does not have the form above, if a tensor has a letter twice, if the
/// number of letters is not the number of indices, if a summed index is in
/// the result, or if the two sizes of a summed index differ.
pub(crate) fn contract(spec: &str, a: &Tensor, b: &Tensor) -> Tensor {
    let (inputs, out) = spec
        .split_once("->")
        .expect("a contraction has an output after `->`");
    let (first, second) = inputs
        .split_once(',')
        .expect("a contraction has two inputs");
    let (first, second, out) = (first.as_bytes(), second.as_bytes(), out.as_bytes());
    assert!(
        first.len() == a.shape.len() && second.len() == b.shape.len(),
        "`{spec}` does not agree with the shapes {:?} and {:?}",
        a.shape,
        b.shape
    );
    let (summed, kept_first): (Vec<u8>, Vec<u8>) =
        first.iter().partition(|label| second.contains(label));
    let kept_second: Vec<u8> = second
        .iter()
        .copied()
        .filter(|label| !summed.contains(label))
        .collect();
    let kept = [kept_first.as_slice(), &kept_second].concat();
    assert!(
        out.len() == kept.len(),
        "`{spec}` has a summed index in the output, or an index twice"
    );

    let left = ordered(
        a,
        &positions(&[kept_first.as_slice(), &summed].concat(), first),
    );
    let right = ordered(
        b,
        &positions(&[summed.as_slice(), &kept_second].concat(), second),
    );
    let (left_shape, left_summed) = left.shape.split_at(kept_first.len());
    let (right_summed, right_shape) = right.shape.split_at(summed.len());
    assert_eq!(
        left_summed, right_summed,
        "the sizes of the summed indices of `{spec}` differ"
    );
    let shape = [left_shape, right_shape].concat();
    let rows: usize = left_shape.iter().product();
    let columns: usize = right_shape.iter().product();
    let inner: usize = left_summed.iter().product();
    let mut values = vec![0.0; rows * columns];
    // A matrix with no rows or no columns has no values to calculate.
    if rows * columns * inner > 0 {
        matmul(
            MatMut::from_row_major_slice_mut(&mut values, rows, columns),
            Accum::Replace,
            MatRef::from_row_major_slice(&left.values, rows, inner),
            MatRef::from_row_major_slice(&right.values, inner, columns),
            1.0,
            parallelism(),
        );
    }
    let product = Tensor { shape, values };
    let axes = positions(out, &kept);
    match ordered(&product, &axes) {
        Cow::Borrowed(_) => product,
        Cow::Owned(permuted) => permuted,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Returns a tensor with `shape` and a different value at each
    /// position.
    fn numbered(shape: &[usize], seed: f64) -> Tensor {
        let count = shape.iter().product::<usize>();
        Tensor::new(shape, (0..count).map(|k| (seed + k as f64).sin()).collect())
    }

    /// Returns the value of `tensor` at `index`.
    fn at(tensor: &Tensor, index: &[usize]) -> f64 {
        let offset = index
            .iter()
            .zip(tensor.shape())
            .fold(0, |offset, (i, size)| offset * size + i);
        tensor.values()[offset]
    }

    #[test]
    fn permuted_moves_each_value_to_its_new_indices() {
        let tensor = numbered(&[2, 3, 4], 0.0);
        let permuted = tensor.permuted(&[2, 0, 1]);
        assert_eq!(permuted.shape(), &[4, 2, 3]);
        for i in 0..2 {
            for j in 0..3 {
                for k in 0..4 {
                    assert_eq!(at(&permuted, &[k, i, j]), at(&tensor, &[i, j, k]));
                }
            }
        }
    }

    #[test]
    fn minus_permuted_is_antisymmetric_in_the_exchanged_indices() {
        let tensor = numbered(&[3, 3, 2], 1.0).minus_permuted(&[1, 0, 2]);
        assert_eq!(at(&tensor, &[1, 2, 0]), -at(&tensor, &[2, 1, 0]));
        assert_eq!(at(&tensor, &[1, 1, 1]), 0.0);
    }

    #[test]
    fn contract_sums_over_the_shared_indices() {
        let a = numbered(&[2, 3, 4, 5], 0.0);
        let b = numbered(&[5, 6, 3], 2.0);
        let found = contract("iejf,fae->jai", &a, &b);
        assert_eq!(found.shape(), &[4, 6, 2]);
        for i in 0..2 {
            for j in 0..4 {
                for c in 0..6 {
                    let expected: f64 = (0..3)
                        .flat_map(|e| (0..5).map(move |f| (e, f)))
                        .map(|(e, f)| at(&a, &[i, e, j, f]) * at(&b, &[f, c, e]))
                        .sum();
                    assert!((at(&found, &[j, c, i]) - expected).abs() < 1e-12);
                }
            }
        }
    }

    #[test]
    fn contract_with_no_shared_index_is_the_outer_product() {
        let a = numbered(&[2, 3], 0.0);
        let b = numbered(&[4], 1.0);
        let found = contract("ia,j->jia", &a, &b);
        assert_eq!(at(&found, &[3, 1, 2]), at(&a, &[1, 2]) * at(&b, &[3]));
    }

    #[test]
    fn contract_of_an_empty_tensor_is_empty_or_zero() {
        let a = Tensor::zeros(&[0, 3]);
        let b = numbered(&[3, 2], 0.0);
        assert_eq!(contract("ie,ea->ia", &a, &b), Tensor::zeros(&[0, 2]));
        assert_eq!(
            contract("ie,fi->ef", &a, &Tensor::zeros(&[2, 0])).values(),
            &[0.0; 6]
        );
    }
}
