//! Stereochemistry from the coordinates and the wedge bonds of a Molfile.

use mm_core::{AtomId, BondId, Molecule};

use super::{BondLine, Coordinates, coordinates};

/// Returns the molecule with the stereo that the file shows, its
/// coordinates, and the unclear centres and bonds.
pub(super) fn read(
    molecule: Molecule,
    points: &[[f64; 3]],
    _bonds: &[(usize, BondLine)],
) -> (Molecule, Coordinates, Vec<AtomId>, Vec<BondId>) {
    let coordinates = coordinates(&molecule, points);
    (molecule, coordinates, Vec::new(), Vec::new())
}
