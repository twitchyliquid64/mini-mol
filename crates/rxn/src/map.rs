//! The number of an atom map: [`MapNumber`].

use std::num::NonZeroU32;

/// The number of an atom map, as in `[C:1]`.
///
/// A reactant atom and a product atom with the same map number are the
/// same atom before and after the reaction. The number is not zero: the
/// class `:0` of a SMILES means that the atom has no map.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct MapNumber(NonZeroU32);

impl MapNumber {
    /// Returns the map number `number`, or `None` if `number` is zero.
    pub fn new(number: u32) -> Option<MapNumber> {
        NonZeroU32::new(number).map(MapNumber)
    }

    /// Returns the number.
    pub fn get(self) -> u32 {
        self.0.get()
    }
}

impl std::fmt::Display for MapNumber {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.0.fmt(f)
    }
}
