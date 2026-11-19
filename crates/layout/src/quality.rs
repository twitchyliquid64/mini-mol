//! How good a layout looks, measured: what a chemist would object to on
//! sight, counted.

use mm_core::{AtomMap, BondId, Molecule};

use crate::faults;
use crate::wedges::{Wedge, drawn_winding};
use crate::{BOND_LENGTH, Layout, Point};

/// Atoms nearer than this, in bond lengths, count as too close.
pub const TOO_CLOSE: f64 = 0.6;

/// Atoms nearer than this to a bond they are not on, in bond lengths, look
/// as if they were on it.
pub const ON_BOND: f64 = 0.3;

/// How far a bond can be from [`BOND_LENGTH`], as a
/// fraction of it, before it counts as stretched or squashed.
pub const BOND_TOLERANCE: f64 = 0.1;

/// The faults of a layout, each counted. A layout with none is
/// [clean](Quality::is_clean).
///
/// These are what can be measured, not everything that matters: a clean
/// layout can still be ugly, but one with faults is wrong to the eye.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct Quality {
    /// Pairs of bonds that cross, other than at an atom they share.
    pub crossings: usize,
    /// Pairs of atoms nearer than [`TOO_CLOSE`].
    pub close_atoms: usize,
    /// Bonds more than [`BOND_TOLERANCE`] longer or shorter than
    /// [`BOND_LENGTH`].
    pub uneven_bonds: usize,
    /// Pairs of atoms across a double bond whose geometry is stated, drawn
    /// cis where it is trans or trans where it is cis.
    pub wrong_geometry: usize,
    /// Tetrahedral centres whose stated handedness the wedges do not show:
    /// shown the wrong way round, or not at all.
    pub wrong_chirality: usize,
    /// Atoms nearer than [`ON_BOND`] to a bond they are not on, which reads
    /// as if they were on it.
    pub atoms_on_bonds: usize,
    /// Atoms with two bonds drawn within 15° of a straight line, other
    /// than those that hold their bonds so, as the carbons of an alkyne
    /// do. Such an atom cannot be seen: its two bonds read as one long one.
    pub hidden_atoms: usize,
}

impl Quality {
    /// The faults of `layout`, made for `molecule`.
    ///
    /// # Panics
    ///
    /// If `layout` does not [fit](Layout::fits) `molecule`.
    pub fn of(molecule: &Molecule, layout: &Layout) -> Quality {
        assert!(layout.fits(molecule), "the layout is not for this molecule");
        Quality::measure(molecule, &layout.points, &layout.wedges)
    }

    /// The faults of a drawing of `molecule` with each atom where `points`
    /// has it and `wedges`, sorted by bond.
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
            uneven_bonds: faults::uneven_bonds(placed, &bonds, BOND_TOLERANCE),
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

    /// Whether there is nothing to object to.
    pub fn is_clean(&self) -> bool {
        *self == Quality::default()
    }

    /// Whether this is no worse than `other` on every count.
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

/// Each fault with its count, the ones there are none of left out:
/// `2 crossings, 1 close atom pair`. A clean layout is `clean`.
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
