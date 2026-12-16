//! Spherical basis functions as linear combinations of Cartesian basis
//! functions.
//!
//! A shell of angular momentum `l` has `(l + 1)(l + 2) / 2` Cartesian
//! functions `x^i y^j z^k R(r)` with `i + j + k = l`. For `l` of 2 or more,
//! some combinations of these functions have a lower angular momentum: the
//! sum of the xx, yy and zz functions is `r² R(r)`, an s function. A
//! spherical shell has only the `2l + 1` functions whose angular part is a
//! real solid harmonic `S_lm(x, y, z)`. A solid harmonic is a homogeneous
//! polynomial of degree `l` with a Laplacian of zero.
//!
//! [`Transform`] gives each basis function as a combination of the
//! normalised Cartesian functions of [`GaussianIntegrals`]. The integrals
//! are calculated over the Cartesian functions and then transformed.
//!
//! [`GaussianIntegrals`]: crate::GaussianIntegrals

use std::borrow::Cow;
use std::collections::BTreeMap;

use crate::gaussian::{odd_factorial, powers};
use crate::matrix::Matrix;

/// A polynomial in x, y and z: the coefficient of each monomial, keyed by
/// the powers of x, y and z.
type Polynomial = BTreeMap<[usize; 3], f64>;

/// Returns the sum of the terms. Terms with the same powers are added.
fn sum(terms: impl IntoIterator<Item = ([usize; 3], f64)>) -> Polynomial {
    terms
        .into_iter()
        .fold(Polynomial::new(), |mut polynomial, (powers, value)| {
            *polynomial.entry(powers).or_insert(0.0) += value;
            polynomial
        })
}

/// Returns the terms of `polynomial` times `scale` times the coordinate
/// `axis` (0 for x, 1 for y, 2 for z).
fn times_axis(
    polynomial: &Polynomial,
    axis: usize,
    scale: f64,
) -> impl Iterator<Item = ([usize; 3], f64)> + '_ {
    polynomial.iter().map(move |(&powers, &value)| {
        let mut powers = powers;
        powers[axis] += 1;
        (powers, scale * value)
    })
}

/// Returns the terms of `polynomial` times `scale` times `r² = x² + y² + z²`.
fn times_r_squared(
    polynomial: &Polynomial,
    scale: f64,
) -> impl Iterator<Item = ([usize; 3], f64)> + '_ {
    (0..3).flat_map(move |axis| {
        polynomial.iter().map(move |(&powers, &value)| {
            let mut powers = powers;
            powers[axis] += 2;
            (powers, scale * value)
        })
    })
}

/// Returns the real solid harmonics `S_lm` of degree `l`, in the order
/// `m = -l, ..., l`.
///
/// The recurrences are those of Helgaker, Jørgensen and Olsen, Molecular
/// Electronic-Structure Theory (2000), equations 6.4.70 to 6.4.72. The
/// normalisation of the polynomials does not matter here, because
/// [`coefficients`] normalises each function.
fn solid_harmonics(l: usize) -> Vec<Polynomial> {
    let first = vec![sum([([0, 0, 0], 1.0)])];
    let (_, last) = (0..l).fold((Vec::new(), first), |(lower, current), n| {
        // `lower` has degree n - 1 and `current` has degree n. The result
        // has degree n + 1. Index m + n in `current` is S_nm.
        let at = |m: isize| &current[(m + n as isize) as usize];
        let n_float = n as f64;
        // The two harmonics of the highest |m|, from S_nn and S_n(-n).
        // For n = 0, S_nn and S_n(-n) are the same harmonic, so the
        // equations use it once (`further` is zero) and multiply the value
        // under the square root by 2.
        let edge =
            (if n == 0 { 2.0 } else { 1.0 } * (2.0 * n_float + 1.0) / (2.0 * n_float + 2.0)).sqrt();
        let further = if n == 0 { 0.0 } else { 1.0 };
        let top = n as isize;
        let lowest =
            sum(times_axis(at(top), 1, edge).chain(times_axis(at(-top), 0, further * edge)));
        let highest =
            sum(times_axis(at(top), 0, edge).chain(times_axis(at(-top), 1, -further * edge)));
        let middle = (-top..=top).map(|m| {
            let m_float = m as f64;
            let scale = 1.0 / ((n_float + m_float + 1.0) * (n_float - m_float + 1.0)).sqrt();
            let below = ((n_float + m_float) * (n_float - m_float)).sqrt();
            // S_(n-1)m exists only for |m| < n. Otherwise its factor is zero.
            let below_terms = (m.abs() < top)
                .then(|| &lower[(m + top - 1) as usize])
                .into_iter()
                .flat_map(move |polynomial| times_r_squared(polynomial, -below * scale));
            sum(times_axis(at(m), 2, (2.0 * n_float + 1.0) * scale).chain(below_terms))
        });
        let next = std::iter::once(lowest)
            .chain(middle)
            .chain(std::iter::once(highest))
            .collect();
        (current, next)
    });
    last
}

/// Returns the integral of `x^p y^q z^r R(r)²` over all space, divided by
/// a factor that depends only on `p + q + r` and on `R`. The result is
/// `(p - 1)!! (q - 1)!! (r - 1)!!`, because the integral of `x^(2n)` times a
/// Gaussian along one axis is proportional to `(2n - 1)!!`. The result is
/// zero if a power is odd.
fn moment([p, q, r]: [usize; 3]) -> f64 {
    if p % 2 == 1 || q % 2 == 1 || r % 2 == 1 {
        0.0
    } else {
        [p, q, r].iter().map(|&n| odd_factorial(n / 2)).product()
    }
}

/// Returns the spherical functions of a shell of angular momentum `l`, in
/// the order `m = -l, ..., l`. Each function is a list of terms: the index
/// of a Cartesian function of the shell, in the order of
/// [`powers`], and its coefficient.
///
/// The Cartesian functions are each normalised, as in
/// [`functions`](crate::gaussian::functions). The integral of the square
/// of `x^i y^j z^k R(r)` is `(2i - 1)!! (2j - 1)!! (2k - 1)!!` times a
/// factor that depends only on `l` and on `R`. Each spherical function is
/// normalised with these integrals.
pub(crate) fn coefficients(l: usize) -> Vec<Vec<(usize, f64)>> {
    let order: Vec<[usize; 3]> = powers(l).collect();
    solid_harmonics(l)
        .iter()
        .map(|polynomial| {
            let terms: Vec<([usize; 3], f64)> = polynomial
                .iter()
                .filter(|&(_, &value)| value != 0.0)
                .map(|(&powers, &value)| (powers, value))
                .collect();
            let square: f64 = terms
                .iter()
                .flat_map(|a| terms.iter().map(move |b| (a, b)))
                .map(|((a, u), (b, v))| u * v * moment([0, 1, 2].map(|k| a[k] + b[k])))
                .sum();
            terms
                .iter()
                .map(|(powers, value)| {
                    let index = order
                        .iter()
                        .position(|known| known == powers)
                        .expect("a solid harmonic of degree l has only monomials of degree l");
                    (
                        index,
                        value * moment(powers.map(|n| 2 * n)).sqrt() / square.sqrt(),
                    )
                })
                .collect()
        })
        .collect()
}

/// The transform from the Cartesian functions of a molecule to its basis
/// functions.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Transform {
    /// Each basis function is one Cartesian function.
    Identity,
    /// Each basis function is a linear combination of the Cartesian
    /// functions of one shell.
    Combinations {
        /// The number of Cartesian functions.
        cartesian: usize,
        /// For each basis function, the index and the coefficient of each
        /// Cartesian function in it.
        columns: Vec<Vec<(usize, f64)>>,
    },
}

impl Transform {
    /// Returns the number of basis functions, for `cartesian` Cartesian
    /// functions.
    pub(crate) fn size(&self, cartesian: usize) -> usize {
        match self {
            Transform::Identity => cartesian,
            Transform::Combinations { columns, .. } => columns.len(),
        }
    }

    /// Returns the index of a Cartesian function in basis function
    /// `function`.
    pub(crate) fn first_cartesian(&self, function: usize) -> usize {
        match self {
            Transform::Identity => function,
            Transform::Combinations { columns, .. } => columns[function][0].0,
        }
    }

    /// Returns the matrix over the basis functions of a matrix over the
    /// Cartesian functions: `Tᵀ M T`.
    pub(crate) fn to_basis(&self, cartesian: Matrix) -> Matrix {
        match self {
            Transform::Identity => cartesian,
            Transform::Combinations { columns, .. } => Matrix::from_fn(columns.len(), |k, l| {
                let cartesian = &cartesian;
                columns[k]
                    .iter()
                    .flat_map(|&(i, a)| {
                        columns[l]
                            .iter()
                            .map(move |&(j, b)| a * b * cartesian[(i, j)])
                    })
                    .sum()
            }),
        }
    }

    /// Returns the matrix over the Cartesian functions of a matrix over the
    /// basis functions: `T D Tᵀ`. A density matrix over the basis
    /// functions gives the same density as this matrix over the Cartesian
    /// functions.
    pub(crate) fn to_cartesian<'a>(&self, basis: &'a Matrix) -> Cow<'a, Matrix> {
        match self {
            Transform::Identity => Cow::Borrowed(basis),
            Transform::Combinations { cartesian, columns } => {
                let mut result = Matrix::zeros(*cartesian);
                for (k, first) in columns.iter().enumerate() {
                    for (l, second) in columns.iter().enumerate() {
                        let value = basis[(k, l)];
                        for &(i, a) in first {
                            for &(j, b) in second {
                                result[(i, j)] += a * b * value;
                            }
                        }
                    }
                }
                Cow::Owned(result)
            }
        }
    }

    /// Returns the coefficient of each Cartesian function of a linear
    /// combination of the basis functions: `T c`.
    pub(crate) fn expand(&self, coefficients: &[f64]) -> Vec<f64> {
        match self {
            Transform::Identity => coefficients.to_vec(),
            Transform::Combinations { cartesian, columns } => {
                let mut result = vec![0.0; *cartesian];
                for (&value, column) in coefficients.iter().zip(columns) {
                    for &(i, a) in column {
                        result[i] += a * value;
                    }
                }
                result
            }
        }
    }

    /// Writes the value of each basis function to `values`, from the value
    /// of each Cartesian function in `cartesian`.
    pub(crate) fn combine(&self, cartesian: &[f64], values: &mut [f64]) {
        match self {
            Transform::Identity => values.copy_from_slice(cartesian),
            Transform::Combinations { columns, .. } => {
                for (value, column) in values.iter_mut().zip(columns) {
                    *value = column.iter().map(|&(i, a)| a * cartesian[i]).sum();
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Returns the Laplacian of `polynomial`.
    fn laplacian(polynomial: &Polynomial) -> Polynomial {
        sum(polynomial.iter().flat_map(|(&powers, &value)| {
            (0..3)
                .filter(move |&axis| powers[axis] >= 2)
                .map(move |axis| {
                    let mut lower = powers;
                    lower[axis] -= 2;
                    let n = powers[axis] as f64;
                    (lower, n * (n - 1.0) * value)
                })
        }))
    }

    #[test]
    fn a_solid_harmonic_has_a_laplacian_of_zero() {
        for l in 0..=4 {
            let harmonics = solid_harmonics(l);
            assert_eq!(harmonics.len(), 2 * l + 1);
            for harmonic in &harmonics {
                assert!(
                    harmonic
                        .keys()
                        .all(|powers| powers.iter().sum::<usize>() == l)
                );
                let rest = laplacian(harmonic);
                assert!(
                    rest.values().all(|value| value.abs() < 1e-12),
                    "{l}: {rest:?}"
                );
            }
        }
    }

    #[test]
    fn the_d_functions_are_the_known_combinations() {
        // m = 0 is (3z² - r²) / 2, and m = 2 is √3 (x² - y²) / 2. Index 0
        // is xx, 3 is yy and 5 is zz.
        let d = coefficients(2);
        let zero = &d[2];
        let ratio = |of: usize, to: usize| {
            let find = |index| zero.iter().find(|&&(i, _)| i == index).unwrap().1;
            find(of) / find(to)
        };
        assert!((ratio(0, 5) - -0.5).abs() < 1e-12);
        assert!((ratio(3, 5) - -0.5).abs() < 1e-12);
        let two: Vec<usize> = d[4].iter().map(|&(i, _)| i).collect();
        assert_eq!(two, [3, 0]);
    }
}
