//! Wedged and hashed bonds: how a drawing shows the handedness of a
//! tetrahedral centre.
//!
//! A wedge is read from its narrow end: the bond leaves the centre towards
//! the viewer if solid, away if hashed, and every bond not wedged lies in
//! the page. Each centre gets one wedge, chosen so that reading the drawing
//! back gives the centre's stated [`Winding`].

use mm_core::{AtomId, AtomMap, BondId, BondOrder, Molecule, Neighbour, Tetrahedral, Winding};

use crate::Point;

/// Which way a wedged bond leaves the page, read from its narrow end.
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

    /// How far out of the page the bond goes: towards the viewer is
    /// positive.
    fn depth(self) -> f64 {
        match self {
            WedgeStyle::Solid => 1.0,
            WedgeStyle::Hashed => -1.0,
        }
    }
}

/// A wedged or hashed bond.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Wedge {
    pub style: WedgeStyle,
    /// The atom at the narrow end, which is the tetrahedral centre the
    /// wedge describes.
    pub narrow: AtomId,
}

/// How a bond suits carrying a centre's wedge, lower first: whether its far
/// end is another centre, whether it is on a ring, whether its far end has
/// bonds of its own and how many, and then how plainly it shows the centre.
type Score = (u32, u32, u32, usize, i64);

/// How much smaller than this the signed volume of a centre's neighbours
/// can be before the drawing is too flat to read a handedness from.
const FLAT: f64 = 0.05;

/// A wedge for each stated tetrahedral centre of `mol` that can be shown,
/// with each atom where `points` has it. Sorted by bond.
pub(crate) fn choose(mol: &Molecule, points: &AtomMap<Point>) -> Vec<(BondId, Wedge)> {
    let centres = mol.stereocentres();
    let is_centre = |atom: AtomId| mol.atom(atom).stereo().is_some();
    let mut chosen: Vec<(BondId, Wedge)> = Vec::new();

    for centre in centres {
        let c = centre.centre();
        // Every bond from the centre that could carry its wedge, best
        // first. Each is scored: lower is better.
        let mut best: Option<(Score, BondId, Wedge)> = None;
        for (bond, neighbour) in mol.atom(c).bonds() {
            let (id, n) = (bond.id(), neighbour.id());
            if chosen.iter().any(|(b, _)| *b == id) || bond.order() != BondOrder::Single {
                continue;
            }
            // Which style shows the stated winding, and how plainly.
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
                // The wide end at another centre reads as a wedge for it.
                u32::from(is_centre(n)),
                u32::from(bond.is_in_ring()),
                // A wedge to the end of a chain, as to a methyl, is plainest.
                u32::from(neighbour.degree() > 1),
                neighbour.degree(),
                // Then the plainest in 3D: the largest volume, in steps
                // so that near-ties go to the lower id.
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

/// The wedge on bond `id` among `wedges`, which are sorted by bond.
pub(crate) fn wedge_on(wedges: &[(BondId, Wedge)], id: BondId) -> Option<Wedge> {
    wedges
        .binary_search_by_key(&id, |&(bond, _)| bond)
        .ok()
        .map(|i| wedges[i].1)
}

/// The handedness `centre` is drawn with, at `points` and with `wedges`
/// (sorted by bond), or `None` if the drawing does not show one: no wedge
/// at it, or one that leaves it flat.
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
            // Only the narrow end says anything.
            Some(wedge) if wedge.narrow == c => wedge.style.depth(),
            _ => 0.0,
        }
    };
    let volume = signed_volume(centre, points, depth)?;
    (volume.abs() >= FLAT).then(|| winding(volume))
}

/// The winding a signed volume means.
fn winding(volume: f64) -> Winding {
    if volume > 0.0 {
        Winding::Anticlockwise
    } else {
        Winding::Clockwise
    }
}

/// The signed volume of the centre's four neighbours, in the order of
/// [`Tetrahedral::neighbours`], as the drawing puts them in space: each
/// atom a bond's length from the centre in the direction drawn, raised out
/// of the page by `depth`. Positive when the last three run anticlockwise
/// seen from the first.
///
/// A hydrogen or lone pair, which is not drawn, is taken to point away
/// from the other three. `None` if two or more are not drawn.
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

    // From the first: the triple product of the steps to the other three.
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
    fn a_wedge_towards_the_viewer_reads_as_seen_from_above() {
        // F[C@](Cl)(Br)I: from the fluorine, Cl, Br and I run anticlockwise.
        let mol = mm_parse::smiles::parse("F[C@](Cl)(Br)I")
            .unwrap()
            .into_molecule();
        let centre = mol.stereocentres()[0];
        assert_eq!(centre.winding(), Winding::Anticlockwise);

        // Cl, Br and I anticlockwise round the carbon on the page, and the
        // fluorine towards the viewer: someone above the page sees it as
        // drawn, so this is the stated handedness.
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
        // A wedge read from its wide end says nothing about this centre.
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
    fn an_unseen_hydrogen_points_away_from_the_rest() {
        // L-alanine, N[C@@H](C)C(=O)O: from N, the hydrogen, methyl and
        // carboxyl run clockwise.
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
