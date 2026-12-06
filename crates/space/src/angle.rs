//! Angles with an explicit unit.

use std::f64::consts::PI;
use std::ops::{Add, Neg, Sub};

/// An angle.
///
/// The constructors and accessors name the unit (radians or degrees), so
/// a value in one unit cannot be used as a value in the other.
///
/// ```
/// use mm_space::Angle;
///
/// let right = Angle::from_degrees(90.0);
/// assert_eq!(right.radians(), std::f64::consts::FRAC_PI_2);
/// assert!(right < Angle::from_radians(2.0));
/// ```
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Default)]
pub struct Angle {
    radians: f64,
}

impl Angle {
    pub const ZERO: Angle = Angle::from_radians(0.0);
    /// A straight angle: 180°, or π radians.
    pub const STRAIGHT: Angle = Angle::from_radians(PI);

    pub const fn from_radians(radians: f64) -> Angle {
        Angle { radians }
    }

    pub const fn from_degrees(degrees: f64) -> Angle {
        Angle::from_radians(degrees * (PI / 180.0))
    }

    pub const fn radians(self) -> f64 {
        self.radians
    }

    pub const fn degrees(self) -> f64 {
        self.radians * (180.0 / PI)
    }

    /// Returns the absolute value of the angle.
    pub const fn abs(self) -> Angle {
        Angle::from_radians(self.radians.abs())
    }

    pub fn sin(self) -> f64 {
        self.radians.sin()
    }

    pub fn cos(self) -> f64 {
        self.radians.cos()
    }
}

impl Add for Angle {
    type Output = Angle;

    fn add(self, other: Angle) -> Angle {
        Angle::from_radians(self.radians + other.radians)
    }
}

impl Sub for Angle {
    type Output = Angle;

    fn sub(self, other: Angle) -> Angle {
        Angle::from_radians(self.radians - other.radians)
    }
}

impl Neg for Angle {
    type Output = Angle;

    fn neg(self) -> Angle {
        Angle::from_radians(-self.radians)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn degrees_and_radians() {
        assert_eq!(Angle::from_degrees(180.0), Angle::STRAIGHT);
        assert_eq!(Angle::STRAIGHT.degrees(), 180.0);
        assert!((Angle::from_degrees(60.0).cos() - 0.5).abs() < 1e-12);
        assert_eq!((-Angle::from_degrees(30.0)).abs().degrees().round(), 30.0);
        let sum = Angle::from_degrees(30.0) + Angle::from_degrees(60.0) - Angle::from_degrees(45.0);
        assert!((sum.degrees() - 45.0).abs() < 1e-12);
    }
}
