//! Counts of the visible faults of a layout, as a measure of its quality.

use mm_core::{AtomMap, BondId, Molecule};

use crate::faults;
use crate::wedges::{Wedge, drawn_winding};
use crate::{BOND_LENGTH, Layout, Point};

/// The distance, in bond lengths, below which two atoms count as too
/// close.
pub const TOO_CLOSE: f64 = 0.6;

/// The distance, in bond lengths, below which an atom counts as lying on
/// a bond that it is not part of.
pub const ON_BOND: f64 = 0.3;

/// The largest deviation of a bond length from [`BOND_LENGTH`], as a
/// fraction of [`BOND_LENGTH`], before the bond counts as uneven.
pub const LENGTH_TOLERANCE: f64 = 0.1;

/// The number of faults of each kind in a layout.
///
/// A layout with no faults is [clean](Quality::is_clean). The counts cover
/// only the faults that can be measured. A clean layout can still look
/// poor, but a layout with faults has visible defects.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct Quality {
    /// The number of pairs of bonds that cross. Bonds that share an atom
    /// do not count.
    pub crossings: usize,
    /// The number of pairs of atoms nearer than [`TOO_CLOSE`].
    pub close_atoms: usize,
    /// The number of bonds more than [`LENGTH_TOLERANCE`] longer or shorter
    /// than [`BOND_LENGTH`].
    pub uneven_bonds: usize,
    /// The number of pairs of atoms across a double bond with specified
    /// geometry that are drawn with the opposite geometry (cis for trans,
    /// or trans for cis).
    pub wrong_geometry: usize,
    /// The number of tetrahedral centres with a specified configuration
    /// that the wedges show inverted or do not show.
    pub wrong_chirality: usize,
    /// The number of atoms nearer than [`ON_BOND`] to a bond that they are
    /// not part of. Such an atom appears to be on the bond.
    pub atoms_on_bonds: usize,
    /// The number of atoms with exactly two bonds that are drawn within
    /// 15° of a straight line. Atoms with linear geometry, such as the
    /// carbons of an alkyne, do not count. A counted atom is not visible,
    /// because its two bonds look like one long bond.
    pub hidden_atoms: usize,
}

impl Quality {
    /// Counts the faults of `layout`.
    pub fn of(layout: &Layout<'_>) -> Quality {
        let coordinates = layout.coordinates();
        Quality::measure(layout.molecule(), &coordinates.points, &coordinates.wedges)
    }

    /// Counts the faults of a drawing of `molecule` with each atom at its
    /// position in `points` and with `wedges`, which must be sorted by
    /// bond.
    pub(crate) fn measure(
        molecule: &Molecule,
        points: &AtomMap<Point>,
        wedges: &[(BondId, Wedge)],
    ) -> Quality {
        let bonds = faults::bonds_of(molecule);
        let placed = points.values();
        Quality {
            crossings: faults::crossings(placed, &bonds),
            close_atoms: faults::close_pairs(placed, TOO_CLOSE * BOND_LENGTH),
            uneven_bonds: faults::uneven_bonds(placed, &bonds, LENGTH_TOLERANCE),
            wrong_geometry: faults::wrong_geometry(molecule, points),
            wrong_chirality: molecule
                .stereocentres()
                .iter()
                .filter(|centre| {
                    drawn_winding(molecule, centre, points, wedges) != Some(centre.winding())
                })
                .count(),
            atoms_on_bonds: faults::atoms_on_bonds(placed, &bonds, ON_BOND * BOND_LENGTH),
            hidden_atoms: faults::hidden_atoms(molecule, points),
        }
    }

    /// Returns whether every count is zero.
    pub fn is_clean(&self) -> bool {
        *self == Quality::default()
    }

    /// Returns whether every count is less than or equal to the same count
    /// in `other`.
    pub fn no_worse_than(&self, other: &Quality) -> bool {
        self.crossings <= other.crossings
            && self.close_atoms <= other.close_atoms
            && self.uneven_bonds <= other.uneven_bonds
            && self.wrong_geometry <= other.wrong_geometry
            && self.wrong_chirality <= other.wrong_chirality
            && self.atoms_on_bonds <= other.atoms_on_bonds
            && self.hidden_atoms <= other.hidden_atoms
    }
}

/// Lists each fault that has a non-zero count, with its count: for
/// example, `2 crossings, 1 close atom pair`. A clean layout is written
/// as `clean`.
impl std::fmt::Display for Quality {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let faults: Vec<String> = [
            (self.crossings, "crossing", "crossings"),
            (self.close_atoms, "close atom pair", "close atom pairs"),
            (self.uneven_bonds, "uneven bond", "uneven bonds"),
            (self.wrong_geometry, "wrong cis/trans", "wrong cis/trans"),
            (
                self.wrong_chirality,
                "wrong or unshown centre",
                "wrong or unshown centres",
            ),
            (self.atoms_on_bonds, "atom on a bond", "atoms on bonds"),
            (self.hidden_atoms, "hidden atom", "hidden atoms"),
        ]
        .into_iter()
        .filter(|&(n, _, _)| n > 0)
        .map(|(n, one, many)| format!("{n} {}", if n == 1 { one } else { many }))
        .collect();
        if faults.is_empty() {
            f.write_str("clean")
        } else {
            f.write_str(&faults.join(", "))
        }
    }
}
