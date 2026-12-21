//! The balance of a reaction: the coefficients that conserve each element
//! and the charge.
//!
//! Each species is one column of a matrix. Each element is one row, and the
//! charge is one more row. A cell has the number of atoms of the element in
//! one molecule of the species, or the charge of the molecule. The cells of
//! the products are negative. A set of coefficients balances the reaction
//! if the matrix times the coefficients is zero. The coefficients are
//! therefore a vector of the null space of the matrix. They are unique, up
//! to a factor, if the null space has the dimension 1.
//!
//! The arithmetic is exact: each number is a ratio of two integers.

use std::collections::BTreeSet;

use mm_core::{Element, Formula};
use thiserror::Error;

use crate::{Coefficient, Species};

/// The reason that [`Reaction::balanced`](crate::Reaction::balanced) finds
/// no coefficients.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum BalanceError {
    /// A reactant or a product has a wildcard atom. A wildcard atom has no
    /// element, so the number of atoms of each element is not known.
    #[error("a species has a wildcard atom")]
    Wildcard,
    /// No positive coefficients conserve each element and the charge. The
    /// reaction loses or gains an element or charge, or a balance needs a
    /// species on the other side of the reaction or without it.
    #[error("no positive coefficients conserve each element and the charge")]
    NoBalance,
    /// The conservation of each element and of the charge does not fix the
    /// ratios of the coefficients: the equations have two or more
    /// independent solutions. Two equal species in one role have this
    /// result. The balancer does not examine if a solution has only
    /// positive coefficients.
    #[error("the coefficients are not unique")]
    NotUnique,
    /// An integer of the calculation is too large for an `i128`, or a
    /// coefficient is too large for a `u32`.
    #[error("a coefficient is too large")]
    Overflow,
}

/// A rational number in its lowest terms, with a positive denominator.
///
/// Each operation returns `None` if an integer overflows.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Ratio {
    numerator: i128,
    denominator: i128,
}

impl Ratio {
    const ZERO: Ratio = Ratio::integer(0);
    const ONE: Ratio = Ratio::integer(1);

    const fn integer(value: i128) -> Ratio {
        Ratio {
            numerator: value,
            denominator: 1,
        }
    }

    /// Returns `numerator / denominator` in its lowest terms, or `None` if
    /// `denominator` is 0.
    fn new(numerator: i128, denominator: i128) -> Option<Ratio> {
        if denominator == 0 {
            return None;
        }
        let divisor = gcd(numerator, denominator);
        let sign = denominator.signum();
        Some(Ratio {
            numerator: sign.checked_mul(numerator / divisor)?,
            denominator: sign.checked_mul(denominator / divisor)?,
        })
    }

    fn is_zero(self) -> bool {
        self.numerator == 0
    }

    fn times(self, other: Ratio) -> Option<Ratio> {
        Ratio::new(
            self.numerator.checked_mul(other.numerator)?,
            self.denominator.checked_mul(other.denominator)?,
        )
    }

    fn minus(self, other: Ratio) -> Option<Ratio> {
        let left = self.numerator.checked_mul(other.denominator)?;
        let right = other.numerator.checked_mul(self.denominator)?;
        Ratio::new(
            left.checked_sub(right)?,
            self.denominator.checked_mul(other.denominator)?,
        )
    }

    fn divided_by(self, other: Ratio) -> Option<Ratio> {
        Ratio::new(
            self.numerator.checked_mul(other.denominator)?,
            self.denominator.checked_mul(other.numerator)?,
        )
    }
}

/// Returns the greatest common divisor of `a` and `b`, which is positive,
/// or 1 if both are 0.
fn gcd(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.unsigned_abs(), b.unsigned_abs());
    while b != 0 {
        (a, b) = (b, a % b);
    }
    // The divisor of two `i128` values fits in an `i128`, except for the
    // divisor 2¹²⁷ of two values of `i128::MIN`. The counts of atoms are
    // far from that value.
    i128::try_from(a.max(1)).unwrap_or(1)
}

/// The formula of each species, with the sign of its side: positive for a
/// reactant and negative for a product.
fn columns(reactants: &[Species], products: &[Species]) -> Option<Vec<(i128, Formula)>> {
    let side = |species: &[Species], sign: i128| -> Vec<(i128, Formula)> {
        species
            .iter()
            .map(|species| (sign, species.molecule().formula()))
            .collect()
    };
    let columns: Vec<(i128, Formula)> = side(reactants, 1)
        .into_iter()
        .chain(side(products, -1))
        .collect();
    columns
        .iter()
        .all(|(_, formula)| formula.wildcards() == 0)
        .then_some(columns)
}

/// Returns the rows of the matrix: one for each element of `columns`, then
/// one for the charge.
fn matrix(columns: &[(i128, Formula)]) -> Vec<Vec<Ratio>> {
    let elements: BTreeSet<Element> = columns
        .iter()
        .flat_map(|(_, formula)| formula.iter().map(|(element, _)| element))
        .collect();
    let row = |count: &dyn Fn(&Formula) -> i128| -> Vec<Ratio> {
        columns
            .iter()
            .map(|(sign, formula)| Ratio::integer(sign * count(formula)))
            .collect()
    };
    elements
        .into_iter()
        .map(|element| row(&|formula| i128::from(formula.count(element))))
        .chain([row(&|formula| i128::from(formula.charge()))])
        .collect()
}

/// Returns the reduced row echelon form of `rows`, and the column of the
/// pivot of each of its first rows. Returns `None` if an integer overflows.
fn reduced(rows: Vec<Vec<Ratio>>, width: usize) -> Option<(Vec<Vec<Ratio>>, Vec<usize>)> {
    (0..width).try_fold((rows, Vec::new()), |(mut rows, mut pivots), column| {
        let done = pivots.len();
        let Some(found) = rows
            .iter()
            .enumerate()
            .skip(done)
            .find(|(_, row)| !row[column].is_zero())
            .map(|(index, _)| index)
        else {
            return Some((rows, pivots));
        };
        rows.swap(done, found);
        let pivot = rows[done][column];
        let scaled: Vec<Ratio> = rows[done]
            .iter()
            .map(|cell| cell.divided_by(pivot))
            .collect::<Option<_>>()?;
        let rows: Vec<Vec<Ratio>> = rows
            .into_iter()
            .enumerate()
            .map(|(index, row)| {
                if index == done {
                    return Some(scaled.clone());
                }
                let factor = row[column];
                row.iter()
                    .zip(&scaled)
                    .map(|(cell, pivot)| cell.minus(factor.times(*pivot)?))
                    .collect()
            })
            .collect::<Option<_>>()?;
        pivots.push(column);
        Some((rows, pivots))
    })
}

/// Returns the smallest positive integer coefficients of `reactants` and of
/// `products` that conserve each element and the charge.
///
/// # Errors
///
/// - [`BalanceError::Wildcard`] if a species has a wildcard atom.
/// - [`BalanceError::NoBalance`] if the null space of the matrix has the
///   dimension 0, or if it has the dimension 1 and a coefficient of its
///   vector is not positive.
/// - [`BalanceError::NotUnique`] if the null space of the matrix has a
///   dimension above 1.
/// - [`BalanceError::Overflow`] if an integer overflows.
pub(crate) fn coefficients(
    reactants: &[Species],
    products: &[Species],
) -> Result<(Vec<Coefficient>, Vec<Coefficient>), BalanceError> {
    let columns = columns(reactants, products).ok_or(BalanceError::Wildcard)?;
    let width = columns.len();
    let (rows, pivots) = reduced(matrix(&columns), width).ok_or(BalanceError::Overflow)?;
    // The null space has one dimension for each column with no pivot.
    let mut free = (0..width).filter(|column| !pivots.contains(column));
    let free = match (free.next(), free.next()) {
        (None, _) => return Err(BalanceError::NoBalance),
        (Some(_), Some(_)) => return Err(BalanceError::NotUnique),
        (Some(free), None) => free,
    };
    // With the free coefficient set to 1, the row of each pivot gives the
    // coefficient of the column of the pivot.
    let solution: Vec<Ratio> = (0..width)
        .map(|column| {
            pivots
                .iter()
                .position(|&pivot| pivot == column)
                .map_or(Some(Ratio::ONE), |row| Ratio::ZERO.minus(rows[row][free]))
        })
        .collect::<Option<_>>()
        .ok_or(BalanceError::Overflow)?;
    if solution.iter().any(|value| value.numerator <= 0) {
        return Err(BalanceError::NoBalance);
    }
    let multiple = solution
        .iter()
        .try_fold(1i128, |multiple, value| {
            (multiple / gcd(multiple, value.denominator)).checked_mul(value.denominator)
        })
        .ok_or(BalanceError::Overflow)?;
    let integers: Vec<i128> = solution
        .iter()
        .map(|value| (multiple / value.denominator).checked_mul(value.numerator))
        .collect::<Option<_>>()
        .ok_or(BalanceError::Overflow)?;
    let divisor = integers
        .iter()
        .fold(0, |divisor, &value| gcd(divisor, value));
    // Each integer is positive, so a coefficient is `None` only if it is
    // too large for a `u32`.
    let mut found = integers.into_iter().map(|value| {
        u32::try_from(value / divisor)
            .ok()
            .and_then(Coefficient::new)
            .ok_or(BalanceError::Overflow)
    });
    let of_reactants = found
        .by_ref()
        .take(reactants.len())
        .collect::<Result<_, _>>()?;
    let of_products = found.collect::<Result<_, _>>()?;
    Ok((of_reactants, of_products))
}

/// Returns `true` if `reactants` and `products` have the same number of
/// atoms of each element and the same charge, with their coefficients.
/// Returns `false` if a species has a wildcard atom.
pub(crate) fn is_balanced(reactants: &[Species], products: &[Species]) -> bool {
    let Some(columns) = columns(reactants, products) else {
        return false;
    };
    let amounts: Vec<Ratio> = reactants
        .iter()
        .chain(products)
        .map(|species| Ratio::integer(i128::from(species.coefficient().get())))
        .collect();
    matrix(&columns).iter().all(|row| {
        row.iter()
            .zip(&amounts)
            .try_fold(Ratio::ZERO, |sum, (cell, amount)| {
                // `minus` of a negative product is a sum.
                sum.minus(Ratio::ZERO.minus(cell.times(*amount)?)?)
            })
            .is_some_and(Ratio::is_zero)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_ratio_is_in_its_lowest_terms_with_a_positive_denominator() {
        assert_eq!(Ratio::new(6, -4), Ratio::new(-3, 2));
        assert_eq!(Ratio::new(0, -7), Some(Ratio::ZERO));
        assert_eq!(Ratio::new(1, 0), None);
    }

    #[test]
    fn the_arithmetic_of_ratios_is_exact() {
        let third = Ratio::new(1, 3).unwrap();
        let half = Ratio::new(1, 2).unwrap();
        assert_eq!(half.minus(third), Ratio::new(1, 6));
        assert_eq!(half.times(third), Ratio::new(1, 6));
        assert_eq!(half.divided_by(third), Ratio::new(3, 2));
        assert_eq!(half.divided_by(Ratio::ZERO), None);
    }

    #[test]
    fn an_overflow_gives_no_ratio() {
        let large = Ratio::integer(i128::MAX);
        assert_eq!(large.times(Ratio::integer(2)), None);
    }
}
