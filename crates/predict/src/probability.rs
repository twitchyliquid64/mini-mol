//! [`Probability`]: the probability of a product, from 0 to 1.

use std::fmt;

use crate::share::Share;

/// The probability that a product is the recorded product of a patent
/// reaction, from 0 to 1 inclusive. It is not a yield.
///
/// ```
/// use mm_predict::Probability;
///
/// assert_eq!(Probability::new(0.25).map(Probability::value), Some(0.25));
/// assert_eq!(Probability::new(1.5), None);
/// assert_eq!(format!("{:.2}", Probability::new(0.875).unwrap()), "0.88");
/// ```
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Probability(f64);

impl Probability {
    /// Returns the probability `value`, or `None` if `value` is not from 0
    /// to 1. NaN is not from 0 to 1.
    ///
    /// ```
    /// use mm_predict::Probability;
    ///
    /// assert!(Probability::new(1.0).is_some());
    /// assert!(Probability::new(f64::NAN).is_none());
    /// ```
    pub const fn new(value: f64) -> Option<Probability> {
        if value >= 0.0 && value <= 1.0 {
            Some(Probability(value))
        } else {
            None
        }
    }

    /// Returns the probability as a number from 0 to 1.
    ///
    /// ```
    /// use mm_predict::Probability;
    ///
    /// assert_eq!(Probability::new(0.5).unwrap().value(), 0.5);
    /// ```
    pub const fn value(self) -> f64 {
        self.0
    }

    /// Returns the probability of the opposite: 1 minus the probability.
    ///
    /// ```
    /// use mm_predict::Probability;
    ///
    /// assert_eq!(Probability::new(0.75).unwrap().complement().value(), 0.25);
    /// ```
    pub fn complement(self) -> Probability {
        Probability(1.0 - self.0)
    }

    /// Returns the probability times `share`: the probability of one
    /// outcome, if `self` is the probability of all the outcomes that
    /// divide the share.
    ///
    /// ```
    /// use mm_predict::{Probability, Share};
    ///
    /// let listed = Probability::new(0.5).unwrap();
    /// assert_eq!(listed.of_share(Share::new(0.5).unwrap()).value(), 0.25);
    /// ```
    pub fn of_share(self, share: Share) -> Probability {
        Probability(self.0 * share.value())
    }
}

impl fmt::Display for Probability {
    /// Writes the probability as a number from 0 to 1. The precision of the
    /// formatter applies, as for an `f64`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(&self.0, f)
    }
}
