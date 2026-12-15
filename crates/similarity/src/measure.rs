//! The similarity measures: Tanimoto, Dice and Tversky.
//!
//! The results agree with RDKit's `DataStructs` functions, also for empty
//! fingerprints. For two bit fingerprints, `x` is the number of bits that
//! are set in both, and `y` and `z` are the numbers of bits that are set in
//! each. For two count fingerprints, `y` and `z` are the sums of the counts,
//! and `x` is the sum of the smaller count of each code.

use crate::{BitFingerprint, CountFingerprint, SimilarityError};

/// The weights of a Tversky similarity: `x / (α·y + β·z + (1 − α − β)·x)`.
///
/// Both weights are in the range 0 to 1, as RDKit requires. With α = β = 1
/// the measure is Tanimoto. With α = β = 0.5 it is Dice.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Tversky {
    alpha: f64,
    beta: f64,
}

impl Tversky {
    /// Returns the weights `alpha` of the first fingerprint and `beta` of
    /// the second.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::TverskyWeight`] if a weight is not in the
    /// range 0 to 1.
    pub fn new(alpha: f64, beta: f64) -> Result<Tversky, SimilarityError> {
        [alpha, beta]
            .into_iter()
            .find(|weight| !(0.0..=1.0).contains(weight))
            .map_or(Ok(Tversky { alpha, beta }), |weight| {
                Err(SimilarityError::TverskyWeight(weight))
            })
    }

    /// Returns the weight of the first fingerprint.
    pub fn alpha(self) -> f64 {
        self.alpha
    }

    /// Returns the weight of the second fingerprint.
    pub fn beta(self) -> f64 {
        self.beta
    }
}

/// A similarity measure.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Measure {
    /// `x / (y + z − x)`.
    Tanimoto,
    /// `2x / (y + z)`.
    Dice,
    /// The Tversky similarity with the given weights.
    Tversky(Tversky),
}

impl Measure {
    /// Returns the similarity of two bit fingerprints.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::SizeMismatch`] if the sizes differ.
    pub fn bits(self, a: &BitFingerprint, b: &BitFingerprint) -> Result<f64, SimilarityError> {
        let common = a.count_common(b)?;
        Ok(self.from_bit_counts(common, a.count(), b.count()))
    }

    /// Returns the similarity of two count fingerprints.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::CountSizeMismatch`] if one fingerprint is
    /// folded and the other is not, or if the two sizes differ.
    pub fn counts(
        self,
        a: &CountFingerprint,
        b: &CountFingerprint,
    ) -> Result<f64, SimilarityError> {
        let (y, z, x) = a.sums(b)?;
        // RDKit's `SparseIntVect` functions return 0 for a denominator
        // close to 0.
        let ratio = |numerator: f64, denominator: f64| {
            if denominator.abs() < 1e-6 {
                0.0
            } else {
                numerator / denominator
            }
        };
        Ok(match self {
            Measure::Tanimoto => ratio(x, y + z - x),
            Measure::Dice => ratio(2.0 * x, y + z),
            Measure::Tversky(Tversky { alpha, beta }) => {
                ratio(x, alpha * y + beta * z + (1.0 - alpha - beta) * x)
            }
        })
    }

    /// Returns the similarity from the number of common bits and the
    /// number of bits that are set in each fingerprint, as RDKit's
    /// `BitOps` functions calculate it.
    pub fn from_bit_counts(self, common: u32, a: u32, b: u32) -> f64 {
        let (x, y, z) = (f64::from(common), f64::from(a), f64::from(b));
        match self {
            Measure::Tanimoto if a + b == 0 => 0.0,
            Measure::Tanimoto => x / (y + z - x),
            Measure::Dice if a + b == 0 => 0.0,
            Measure::Dice => 2.0 * x / (y + z),
            Measure::Tversky(_) if a == 0 || b == 0 => 0.0,
            Measure::Tversky(Tversky { alpha, beta }) => {
                let denominator = alpha * y + beta * z + (1.0 - alpha - beta) * x;
                if denominator == 0.0 {
                    1.0
                } else {
                    x / denominator
                }
            }
        }
    }
}

/// Returns the Tanimoto similarity of two bit fingerprints, as RDKit's
/// `TanimotoSimilarity`. Two empty fingerprints have a similarity of 0.
///
/// ```
/// use mm_similarity::{BitFingerprint, tanimoto};
///
/// let a = BitFingerprint::from_bits(8, [0, 1, 2])?;
/// let b = BitFingerprint::from_bits(8, [1, 2, 3])?;
/// assert_eq!(tanimoto(&a, &b)?, 0.5);
/// # Ok::<(), mm_similarity::SimilarityError>(())
/// ```
///
/// # Errors
///
/// Returns [`SimilarityError::SizeMismatch`] if the sizes differ.
pub fn tanimoto(a: &BitFingerprint, b: &BitFingerprint) -> Result<f64, SimilarityError> {
    Measure::Tanimoto.bits(a, b)
}

/// Returns the Dice similarity of two bit fingerprints, as RDKit's
/// `DiceSimilarity`. Two empty fingerprints have a similarity of 0.
///
/// # Errors
///
/// Returns [`SimilarityError::SizeMismatch`] if the sizes differ.
pub fn dice(a: &BitFingerprint, b: &BitFingerprint) -> Result<f64, SimilarityError> {
    Measure::Dice.bits(a, b)
}

/// Returns the Tversky similarity of two bit fingerprints, as RDKit's
/// `TverskySimilarity`. If either fingerprint is empty, the similarity is 0.
///
/// # Errors
///
/// Returns [`SimilarityError::SizeMismatch`] if the sizes differ.
pub fn tversky(
    a: &BitFingerprint,
    b: &BitFingerprint,
    weights: Tversky,
) -> Result<f64, SimilarityError> {
    Measure::Tversky(weights).bits(a, b)
}

/// Returns the Tanimoto similarity of two count fingerprints, as RDKit's
/// `TanimotoSimilarity` for a `SparseIntVect`.
///
/// # Errors
///
/// Returns [`SimilarityError::CountSizeMismatch`] if the sizes differ.
pub fn count_tanimoto(a: &CountFingerprint, b: &CountFingerprint) -> Result<f64, SimilarityError> {
    Measure::Tanimoto.counts(a, b)
}

/// Returns the Dice similarity of two count fingerprints, as RDKit's
/// `DiceSimilarity` for a `SparseIntVect`.
///
/// # Errors
///
/// Returns [`SimilarityError::CountSizeMismatch`] if the sizes differ.
pub fn count_dice(a: &CountFingerprint, b: &CountFingerprint) -> Result<f64, SimilarityError> {
    Measure::Dice.counts(a, b)
}

/// Returns the Tversky similarity of two count fingerprints, as RDKit's
/// `TverskySimilarity` for a `SparseIntVect`.
///
/// # Errors
///
/// Returns [`SimilarityError::CountSizeMismatch`] if the sizes differ.
pub fn count_tversky(
    a: &CountFingerprint,
    b: &CountFingerprint,
    weights: Tversky,
) -> Result<f64, SimilarityError> {
    Measure::Tversky(weights).counts(a, b)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn empty() -> BitFingerprint {
        BitFingerprint::new(64).unwrap()
    }

    #[test]
    fn empty_fingerprints_have_a_similarity_of_zero() {
        let weights = Tversky::new(0.3, 0.7).unwrap();
        assert_eq!(tanimoto(&empty(), &empty()), Ok(0.0));
        assert_eq!(dice(&empty(), &empty()), Ok(0.0));
        assert_eq!(tversky(&empty(), &empty(), weights), Ok(0.0));
        let none = CountFingerprint::sparse([]);
        assert_eq!(count_tanimoto(&none, &none), Ok(0.0));
    }

    #[test]
    fn different_sizes_do_not_compare() {
        let other = BitFingerprint::new(32).unwrap();
        assert_eq!(
            tanimoto(&empty(), &other),
            Err(SimilarityError::SizeMismatch {
                left: 64,
                right: 32
            })
        );
        let folded = CountFingerprint::folded(8, []).unwrap();
        assert!(count_dice(&folded, &CountFingerprint::sparse([])).is_err());
    }

    #[test]
    fn tversky_weights_must_be_in_range() {
        assert_eq!(
            Tversky::new(1.5, 0.0),
            Err(SimilarityError::TverskyWeight(1.5))
        );
        assert!(Tversky::new(f64::NAN, 0.0).is_err());
    }

    #[test]
    fn tversky_with_unit_weights_is_tanimoto() {
        let a = BitFingerprint::from_bits(16, [1, 2, 3, 9]).unwrap();
        let b = BitFingerprint::from_bits(16, [2, 3, 4]).unwrap();
        let unit = Tversky::new(1.0, 1.0).unwrap();
        assert_eq!(tversky(&a, &b, unit), tanimoto(&a, &b));
        assert_eq!(tanimoto(&a, &b), Ok(2.0 / 5.0));
        assert_eq!(dice(&a, &b), Ok(4.0 / 7.0));
    }

    #[test]
    fn count_tanimoto_uses_the_smaller_count() {
        let a = CountFingerprint::sparse([(1, 2), (2, 1)]);
        let b = CountFingerprint::sparse([(1, 1), (3, 1)]);
        assert_eq!(count_tanimoto(&a, &b), Ok(1.0 / 4.0));
        assert_eq!(count_dice(&a, &b), Ok(2.0 / 5.0));
    }
}
