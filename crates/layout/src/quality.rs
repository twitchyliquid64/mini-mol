//! How good a layout looks, measured: what a chemist would object to on
//! sight, counted.

use mm_core::{Geometry, Molecule};

use crate::rings::crosses;
use crate::{Layout, Point};

/// Atoms nearer than this, in bond lengths, count as too close.
pub const TOO_CLOSE: f64 = 0.6;

/// How far a bond can be from [`BOND_LENGTH`](crate::BOND_LENGTH), as a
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
    /// [`BOND_LENGTH`](crate::BOND_LENGTH).
    pub uneven_bonds: usize,
    /// Pairs of atoms across a double bond whose geometry is stated, drawn
    /// cis where it is trans or trans where it is cis.
    pub wrong_geometry: usize,
    /// Tetrahedral centres whose stated handedness the wedges do not show:
    /// shown the wrong way round, or not at all.
    pub wrong_chirality: usize,
}

impl Quality {
    /// The faults of `layout`, made for `molecule`.
    ///
    /// # Panics
    ///
    /// If `layout` does not [fit](Layout::fits) `molecule`.
    pub fn of(molecule: &Molecule, layout: &Layout) -> Quality {
        assert!(layout.fits(molecule), "the layout is not for this molecule");
        let points: Vec<Point> = layout.iter().map(|(_, p)| p).collect();
        let lines: Vec<_> = molecule.bonds().iter().map(|b| b.atoms()).collect();

        let mut quality = Quality::default();
        for (i, &(a, b)) in lines.iter().enumerate() {
            let (p, q) = (layout.position(a), layout.position(b));
            if ((p.distance(q) - crate::BOND_LENGTH) / crate::BOND_LENGTH).abs() > BOND_TOLERANCE {
                quality.uneven_bonds += 1;
            }
            for &(c, d) in &lines[i + 1..] {
                if ![c, d].contains(&a)
                    && ![c, d].contains(&b)
                    && crosses((p, q), (layout.position(c), layout.position(d)))
                {
                    quality.crossings += 1;
                }
            }
        }
        for (i, p) in points.iter().enumerate() {
            quality.close_atoms += points[i + 1..]
                .iter()
                .filter(|q| p.distance(**q) < TOO_CLOSE * crate::BOND_LENGTH)
                .count();
        }
        for (i, bond) in molecule.bonds().iter().enumerate() {
            if bond.stereo().is_none() {
                continue;
            }
            let (a, b) = bond.atoms();
            let id = molecule
                .bond_between(a, b)
                .expect("a bond joins its own atoms");
            debug_assert_eq!(id.index(), i);
            let (pa, axis) = (layout.position(a), layout.position(b) - layout.position(a));
            for (x, _) in molecule.atom(a).neighbours().filter(|(n, _)| n.id() != b) {
                for (y, _) in molecule.atom(b).neighbours().filter(|(n, _)| n.id() != a) {
                    let Some(stated) = molecule.geometry(id, x.id(), y.id()) else {
                        continue;
                    };
                    let side_x = axis.cross(layout.position(x.id()) - pa);
                    let side_y = axis.cross(layout.position(y.id()) - pa);
                    if (side_x * side_y > 0.0) != (stated == Geometry::Cis) {
                        quality.wrong_geometry += 1;
                    }
                }
            }
        }
        quality.wrong_chirality = molecule
            .stereocentres()
            .iter()
            .filter(|centre| layout.drawn_winding(molecule, centre) != Some(centre.winding()))
            .count();
        quality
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
