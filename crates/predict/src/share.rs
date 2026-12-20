//! [`Share`]: a fraction of a product, from 0 to 1.

use std::fmt;
use std::str::FromStr;

use thiserror::Error;

/// A fraction of the product of a flask, from 0 to 1 inclusive.
///
/// ```
/// use mm_predict::Share;
///
/// assert_eq!(Share::new(0.25).map(Share::value), Some(0.25));
/// assert_eq!(Share::new(1.5), None);
/// assert_eq!("0.5".parse::<Share>().unwrap().value(), 0.5);
/// assert!("half".parse::<Share>().is_err());
/// ```
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Share(f64);

impl Share {
    /// No part of the product.
    pub const ZERO: Share = Share(0.0);
    /// All of the product.
    pub const ONE: Share = Share(1.0);
    /// The share below which a flask is ambiguous and makes no claim
    /// ([`Predicted::claim`](crate::Predicted::claim)). `mm rxn predict` and
    /// the wasm report use it too. On the held-out reactions of the
    /// patents, 0.6 and 0.75 give the same precision, and 0.6 keeps more
    /// right claims.
    pub const AMBIGUOUS: Share = Share(0.6);

    /// Returns the share `value`, or `None` if `value` is not from 0 to 1.
    /// NaN is not from 0 to 1.
    pub fn new(value: f64) -> Option<Share> {
        (0.0..=1.0).contains(&value).then_some(Share(value))
    }

    /// Returns the share as a number from 0 to 1.
    pub fn value(self) -> f64 {
        self.0
    }
}

impl fmt::Display for Share {
    /// Writes the share as a number from 0 to 1. The precision of the
    /// formatter applies, as for an `f64`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(&self.0, f)
    }
}

/// The reason that a text is not a [`Share`].
#[derive(Debug, Clone, PartialEq, Error)]
pub enum InvalidShare {
    /// The text is not a number.
    #[error("{text} is not a number: {source}")]
    NotANumber {
        /// The text.
        text: String,
        /// The error of the number parser.
        source: std::num::ParseFloatError,
    },
    /// The number is not from 0 to 1.
    #[error("the share must be from 0 to 1, and {value} is not")]
    OutOfRange {
        /// The number.
        value: f64,
    },
}

impl FromStr for Share {
    type Err = InvalidShare;

    fn from_str(text: &str) -> Result<Share, InvalidShare> {
        let value: f64 = text.parse().map_err(|source| InvalidShare::NotANumber {
            text: text.to_owned(),
            source,
        })?;
        Share::new(value).ok_or(InvalidShare::OutOfRange { value })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_share_is_a_number_from_0_to_1() {
        assert_eq!("0".parse::<Share>(), Ok(Share::ZERO));
        assert_eq!("1".parse::<Share>(), Ok(Share::ONE));
        assert!("-0.1".parse::<Share>().is_err());
        assert!("NaN".parse::<Share>().is_err());
        assert!(Share::new(f64::INFINITY).is_none());
    }

    #[test]
    fn the_precision_of_the_formatter_applies() {
        let share = Share::new(0.12345).unwrap();
        assert_eq!(format!("{share:.2}"), "0.12");
    }
}
