//! Solid and hashed wedge bonds, which show the configuration of a
//! tetrahedral centre in a drawing.
//!
//! The narrow end of a wedge is at the centre. From the centre, a solid
//! wedge points towards the viewer and a hashed wedge points away from
//! the viewer. Every bond without a wedge lies in the plane of the page.
//! Each centre gets one wedge, chosen so that the drawing shows the
//! [`Winding`] that the molecule specifies for the centre.

use mm_core::{AtomId, AtomMap, BondId, BondOrder, Molecule, Neighbour, Tetrahedral, Winding};

use crate::Point;

/// The direction in which a wedge bond leaves the plane of the page, from
/// its narrow end.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum WedgeStyle {
    /// Towards the viewer: drawn as a filled wedge.
    Solid,
    /// Away from the viewer: drawn as a hashed wedge.
    Hashed,
}

impl WedgeStyle {
    pub const fn reversed(self) -> WedgeStyle {
        match self {
            WedgeStyle::Solid => WedgeStyle::Hashed,
            WedgeStyle::Hashed => WedgeStyle::Solid,
        }
    }

    /// Returns the out-of-plane displacement of the wide end of the bond.
    /// Towards the viewer is positive.
    pub(crate) fn depth(self) -> f64 {
        match self {
            WedgeStyle::Solid => 1.0,
            WedgeStyle::Hashed => -1.0,
        }
    }
}

/// A solid or hashed wedge on a bond.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Wedge {
    pub style: WedgeStyle,
    /// The atom at the narrow end, which is the tetrahedral centre the
    /// wedge describes.
    pub narrow: AtomId,
}

/// The priority of a bond as the wedge bond of a centre. A lower score is
/// better.
///
/// The fields, in order: whether the neighbour is another stereocentre,
/// whether the bond is in a ring, whether the neighbour has other bonds,
/// the degree of the neighbour, and the negated magnitude of the signed
/// volume, in steps of 0.01.
type Score = (u32, u32, u32, usize, i64);

/// The magnitude of the signed volume of the neighbours of a centre below
/// which the drawing is too flat to show a configuration.
const FLAT: f64 = 0.05;

/// Chooses a wedge for each tetrahedral centre of `mol` that has a
/// specified configuration and that the drawing can show, with each atom
/// at its position in `points`. The result is sorted by bond.
pub(crate) fn choose(mol: &Molecule, points: &AtomMap<Point>) -> Vec<(BondId, Wedge)> {
    let centres = mol.stereocentres();
    let is_centre = |atom: AtomId| mol.atom(atom).stereo().is_some();
    let mut chosen: Vec<(BondId, Wedge)> = Vec::new();

    for centre in centres {
        let c = centre.centre();
        // Score each bond from the centre that can carry its wedge, and
        // keep the best. A lower score is better.
        let mut best: Option<(Score, BondId, Wedge)> = None;
        for (bond, neighbour) in mol.atom(c).bonds() {
            let (id, n) = (bond.id(), neighbour.id());
            if chosen.iter().any(|(b, _)| *b == id) || bond.order() != BondOrder::Single {
                continue;
            }
            // Find which style shows the stated winding, and how clearly.
            let solid = Wedge {
                style: WedgeStyle::Solid,
                narrow: c,
            };
            let Some(volume) = signed_volume(centre, points, |atom| {
                if atom == n { solid.style.depth() } else { 0.0 }
            }) else {
                continue;
            };
            if volume.abs() < FLAT {
                continue;
            }
            let drawn = winding(volume);
            let wedge = if drawn == centre.winding() {
                solid
            } else {
                Wedge {
                    style: WedgeStyle::Hashed,
                    narrow: c,
                }
            };
            let score = (
                // A wide end at another centre seems to belong to that centre.
                u32::from(is_centre(n)),
                u32::from(bond.is_in_ring()),
                // A wedge to a terminal atom, as in a methyl, is clearest.
                u32::from(neighbour.degree() > 1),
                neighbour.degree(),
                // Then prefer the largest 3D volume. The volume is rounded
                // to steps, so near-ties go to the lower bond id.
                -((volume.abs() * 100.0) as i64),
            );
            if best.as_ref().is_none_or(|(s, b, _)| (score, id) < (*s, *b)) {
                best = Some((score, id, wedge));
            }
        }
        if let Some((_, id, wedge)) = best {
            chosen.push((id, wedge));
        }
    }
    chosen.sort_by_key(|&(id, _)| id);
    chosen
}

/// Returns the wedge on bond `id` in `wedges`, which must be sorted by
/// bond.
pub(crate) fn wedge_on(wedges: &[(BondId, Wedge)], id: BondId) -> Option<Wedge> {
    wedges
        .binary_search_by_key(&id, |&(bond, _)| bond)
        .ok()
        .map(|i| wedges[i].1)
}

/// Returns the configuration that the drawing shows for `centre`, with
/// each atom at its position in `points` and with `wedges`, which must be
/// sorted by bond.
///
/// Returns `None` if the drawing shows no configuration: the centre has
/// no wedge, or the geometry with its wedge is too flat.
pub(crate) fn drawn_winding(
    mol: &Molecule,
    centre: &Tetrahedral,
    points: &AtomMap<Point>,
    wedges: &[(BondId, Wedge)],
) -> Option<Winding> {
    let c = centre.centre();
    let depth = |atom: AtomId| {
        let id = mol.bond_between(c, atom).expect("neighbours are bonded");
        match wedge_on(wedges, id.id()) {
            // Only a wedge with its narrow end at this centre counts.
            Some(wedge) if wedge.narrow == c => wedge.style.depth(),
            _ => 0.0,
        }
    };
    let volume = signed_volume(centre, points, depth)?;
    (volume.abs() >= FLAT).then(|| winding(volume))
}

/// Returns the winding that corresponds to the sign of a signed volume.
fn winding(volume: f64) -> Winding {
    if volume > 0.0 {
        Winding::Anticlockwise
    } else {
        Winding::Clockwise
    }
}

/// Returns the signed volume of the four neighbours of the centre, in the
/// order of [`Tetrahedral::neighbours`], at the 3D positions that the
/// drawing implies.
///
/// Each neighbour atom is at unit distance from the centre in the drawn
/// 2D direction, with a z coordinate of `depth` for that atom. The volume
/// is positive when the last three neighbours are anticlockwise as seen
/// from the first.
///
/// An implicit hydrogen or a lone pair is not drawn. Its direction is
/// the negated sum of the directions of the other three neighbours.
/// Returns `None` if two or more neighbours are not drawn, or if a
/// neighbour atom is at the same position as the centre.
fn signed_volume(
    centre: &Tetrahedral,
    points: &AtomMap<Point>,
    depth: impl Fn(AtomId) -> f64,
) -> Option<f64> {
    let c = centre.centre();
    let here = points[c];
    let mut vectors = [[0.0f64; 3]; 4];
    let mut unplaced = None;
    for (slot, neighbour) in centre.neighbours().into_iter().enumerate() {
        match neighbour {
            Neighbour::Atom(atom) => {
                let step = points[atom] - here;
                let length = step.length();
                if length < 1e-9 {
                    return None;
                }
                vectors[slot] = [step.x / length, step.y / length, depth(atom)];
            }
            Neighbour::Hydrogen | Neighbour::LonePair => {
                if unplaced.replace(slot).is_some() {
                    return None;
                }
            }
        }
    }
    if let Some(slot) = unplaced {
        let mut away = [0.0; 3];
        for (i, v) in vectors.iter().enumerate() {
            if i != slot {
                for axis in 0..3 {
                    away[axis] -= v[axis];
                }
            }
        }
        vectors[slot] = away;
    }

    // The sign of this triple product shows on which side of the plane
    // through v1, v2 and v3 the vector v0 lies.
    let [v0, v1, v2, v3] = vectors;
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let (a, b, d) = (sub(v2, v1), sub(v3, v1), sub(v0, v1));
    let normal = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    Some(normal[0] * d[0] + normal[1] * d[1] + normal[2] * d[2])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_solid_wedge_gives_the_chirality_seen_from_above_the_page() {
        // F[C@](Cl)(Br)I: seen from F, Cl, Br and I are anticlockwise.
        let mol = mm_parse::smiles::parse("F[C@](Cl)(Br)I")
            .unwrap()
            .into_molecule();
        let centre = mol.stereocentres()[0];
        assert_eq!(centre.winding(), Winding::Anticlockwise);

        // On the page, Cl, Br and I are anticlockwise around the carbon, and
        // the fluorine points towards the viewer. A viewer above the page sees
        // this order, so the drawing shows the stated chirality.
        let points: AtomMap<Point> = AtomMap::from(vec![
            Point::unit(300f64.to_radians()),
            Point::default(),
            Point::unit(0.0),
            Point::unit(120f64.to_radians()),
            Point::unit(240f64.to_radians()),
        ]);
        let (c, f) = (centre.centre(), mol.atoms().next().unwrap().id());
        let bond = mol.bond_between(c, f).unwrap().id();
        let towards = [(
            bond,
            Wedge {
                style: WedgeStyle::Solid,
                narrow: c,
            },
        )];
        let away = [(
            bond,
            Wedge {
                style: WedgeStyle::Hashed,
                narrow: c,
            },
        )];
        assert_eq!(
            drawn_winding(&mol, &centre, &points, &towards),
            Some(Winding::Anticlockwise)
        );
        assert_eq!(
            drawn_winding(&mol, &centre, &points, &away),
            Some(Winding::Clockwise)
        );
        assert_eq!(drawn_winding(&mol, &centre, &points, &[]), None);
        // A wedge with its wide end at this centre shows nothing about it.
        let wrong_end = [(
            bond,
            Wedge {
                style: WedgeStyle::Solid,
                narrow: f,
            },
        )];
        assert_eq!(drawn_winding(&mol, &centre, &points, &wrong_end), None);
    }

    #[test]
    fn the_wedge_of_a_centre_with_an_implicit_hydrogen_shows_its_chirality() {
        // L-alanine, N[C@@H](C)C(=O)O: seen from N, the hydrogen, methyl and
        // carboxyl are clockwise.
        let mol = mm_parse::smiles::parse("N[C@@H](C)C(=O)O")
            .unwrap()
            .into_molecule();
        let centre = mol.stereocentres()[0];
        let points = crate::assemble::assemble(&mol);
        let wedges = choose(&mol, &points);
        assert_eq!(wedges.len(), 1);
        assert_eq!(
            drawn_winding(&mol, &centre, &points, &wedges),
            Some(centre.winding())
        );
    }
}
