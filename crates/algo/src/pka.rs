//! The pKa of an acid: [`Pka`].

use std::fmt;

/// The pKa of an acid: the negative decimal logarithm of its acid
/// dissociation constant. For a base, it is the pKa of the conjugate acid.
///
/// The value is finite. A lower pKa means a stronger acid.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Pka(f64);

impl Pka {
    /// Returns the pKa with `value`, or `None` if `value` is not finite.
    pub const fn new(value: f64) -> Option<Pka> {
        if value.is_finite() {
            Some(Pka(value))
        } else {
            None
        }
    }

    /// Returns the value of the pKa.
    pub const fn value(self) -> f64 {
        self.0
    }
}

impl fmt::Display for Pka {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:.1}", self.0)
    }
}
