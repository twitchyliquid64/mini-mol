//! Drawings of common cages and ring skeletons, made the way a chemist
//! draws them, for ring systems that laying out ring by ring would draw
//! badly or the wrong way up.
//!
//! A template is matched to a ring system by its bonds alone, whatever the
//! elements and bond orders, so the tropane template draws cocaine and
//! atropine, and the steroid template draws cholesterol and estradiol
//! alike. Where a skeleton can be drawn more than one way, each way is a
//! pose; each pose is offered under every symmetry of the skeleton, and
//! mirrored where that is allowed, and the one that suits the molecule's
//! substituents best is chosen once the whole molecule is laid out.

use std::collections::BTreeMap;

use mm_core::{AtomId, Molecule, RingSystem};

use crate::Point;

/// A skeleton, and the ways to draw it.
struct Template {
    /// The bonds of the skeleton, between its atoms by number.
    bonds: &'static [(usize, usize)],
    /// Each way to draw it: a point for each atom by number, one bond long
    /// or near it, the right way up.
    poses: &'static [&'static [(f64, f64)]],
    /// Whether it may also be drawn mirrored left to right. A skeleton
    /// with a textbook pose may not: a steroid has ring A on the left, and
    /// a morphinan its nitrogen on the right, whichever enantiomer it is.
    mirror: bool,
}

/// Bicyclo[2.2.1]heptane: norbornane, camphor, borneol. Atoms 0 and 3 are
/// the bridgeheads, 6 the one-atom bridge.
const NORBORNANE: Template = Template {
    bonds: &[
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 4),
        (4, 5),
        (5, 0),
        (0, 6),
        (6, 3),
    ],
    poses: &[
        // In perspective: the one-atom bridge on top, one two-atom bridge
        // in front and the other behind, inside the outline and drawn
        // short, as it is further off.
        &[
            (-0.800, 0.000),
            (-0.540, -1.000),
            (0.540, -1.000),
            (0.800, 0.000),
            (0.320, -0.420),
            (-0.320, -0.420),
            (0.000, 0.620),
        ],
        // From above: a hexagon with the one-atom bridge across it, for
        // when that bridge has nothing on it and both others do.
        &[
            (-0.932, 0.040),
            (-0.546, 1.073),
            (0.540, 1.073),
            (0.925, 0.040),
            (0.540, -0.993),
            (-0.546, -0.993),
            (0.000, 0.360),
        ],
    ],
    mirror: true,
};

/// Bicyclo[3.2.1]octane: tropane, cocaine, atropine. Atoms 0 and 4 are
/// the bridgeheads, 7 the one-atom bridge (tropane's nitrogen).
const TROPANE: Template = Template {
    bonds: &[
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 4),
        (4, 5),
        (5, 6),
        (6, 0),
        (0, 7),
        (7, 4),
    ],
    poses: &[
        // In perspective: the six-membered ring as a hexagon with the
        // one-atom bridge at its top, and the two-atom bridge behind,
        // inside it.
        &[
            (-0.991, 0.517),
            (-0.987, -0.556),
            (0.000, -0.991),
            (0.976, -0.555),
            (0.979, 0.518),
            (0.457, -0.249),
            (-0.468, -0.249),
            (0.000, 0.929),
        ],
        // The seven-membered ring as the outline and the one-atom bridge
        // inside, for when it has nothing on it.
        &[
            (-0.900, 0.200),
            (-1.000, -0.700),
            (0.000, -1.150),
            (1.000, -0.700),
            (0.900, 0.200),
            (0.500, 1.050),
            (-0.500, 1.050),
            (0.000, 0.300),
        ],
    ],
    mirror: true,
};

/// Bicyclo[2.2.2]octane: quinuclidine, DABCO. Atoms 0 and 1 are the
/// bridgeheads; each bridge is two atoms.
const BICYCLOOCTANE: Template = Template {
    bonds: &[
        (0, 2),
        (2, 3),
        (3, 1),
        (0, 4),
        (4, 5),
        (5, 1),
        (0, 6),
        (6, 7),
        (7, 1),
    ],
    poses: &[
        // In perspective: two bridges make a hexagon standing on a corner,
        // and the third is behind them, inside it, drawn short.
        &[
            (0.000, 1.150),
            (0.000, -1.150),
            (-0.870, 0.550),
            (-0.870, -0.550),
            (0.870, 0.550),
            (0.870, -0.550),
            (0.250, 0.380),
            (0.250, -0.380),
        ],
        // The same lying down, the bridge behind raised above the middle.
        &[
            (-1.150, 0.000),
            (1.150, 0.000),
            (-0.550, -0.870),
            (0.550, -0.870),
            (-0.550, 0.870),
            (0.550, 0.870),
            (-0.380, 0.250),
            (0.380, 0.250),
        ],
    ],
    mirror: true,
};

/// Adamantane: amantadine, memantine. Atoms 0 to 3 are the bridgeheads,
/// 4 to 9 the atoms between them. Drawn as in textbooks, looking along a
/// bond-free diagonal, so the two bonds furthest back cross: every flat
/// drawing without that crossing hides atoms half-way along straight lines
/// and reads as a cube.
const ADAMANTANE: Template = Template {
    bonds: &[
        (0, 4),
        (0, 6),
        (0, 8),
        (1, 4),
        (1, 7),
        (1, 9),
        (2, 5),
        (2, 6),
        (2, 9),
        (3, 5),
        (3, 7),
        (3, 8),
    ],
    poses: &[&[
        (-0.479, 0.676),
        (0.479, 0.676),
        (-0.882, -0.768),
        (0.882, -0.768),
        (0.000, 1.456),
        (0.000, -1.400),
        (-1.346, 0.024),
        (1.346, 0.024),
        (0.354, -0.021),
        (-0.354, -0.021),
    ]],
    mirror: true,
};

/// 4,5-Epoxymorphinan: morphine, codeine, heroin, oxycodone, naloxone.
/// Drawn as in textbooks, the aromatic ring at the top, the oxygen bridge
/// on the left and the nitrogen on the right. The bridge to the nitrogen
/// crosses one bond: with the nitrogen's substituent outside, no flat
/// drawing of this skeleton can avoid it.
///
/// Atom 0 is the bridging oxygen, 1 the nitrogen, 2 the quaternary C13.
const EPOXYMORPHINAN: Template = Template {
    bonds: &[
        (0, 5),
        (0, 13),
        (1, 4),
        (1, 9),
        (2, 3),
        (2, 5),
        (2, 6),
        (2, 7),
        (3, 4),
        (3, 12),
        (4, 8),
        (5, 11),
        (6, 9),
        (7, 10),
        (7, 13),
        (8, 10),
        (10, 15),
        (11, 14),
        (12, 14),
        (13, 16),
        (15, 17),
        (16, 17),
    ],
    poses: &[MORPHINAN_POINTS],
    mirror: false,
};

/// Morphinan, without the oxygen bridge: dextromethorphan, levorphanol.
/// The same drawing as [`EPOXYMORPHINAN`], less its atom 0.
const MORPHINAN: Template = Template {
    bonds: &[
        (0, 3),
        (0, 8),
        (1, 2),
        (1, 4),
        (1, 5),
        (1, 6),
        (2, 3),
        (2, 11),
        (3, 7),
        (4, 10),
        (5, 8),
        (6, 9),
        (6, 12),
        (7, 9),
        (9, 14),
        (10, 13),
        (11, 13),
        (12, 15),
        (14, 16),
        (15, 16),
    ],
    poses: &[MORPHINAN_POINTS.split_at(1).1],
    mirror: false,
};

const MORPHINAN_POINTS: &[(f64, f64)] = &[
    (-1.680, 0.030),
    (2.124, -1.093),
    (-0.395, -0.474),
    (0.472, -0.975),
    (1.339, -0.474),
    (-1.262, -0.975),
    (0.597, -0.052),
    (-0.395, 0.527),
    (1.339, 0.527),
    (1.974, -0.104),
    (0.472, 1.028),
    (-1.262, -1.976),
    (0.472, -1.976),
    (-1.262, 1.028),
    (-0.395, -2.476),
    (0.472, 2.029),
    (-1.262, 2.029),
    (-0.395, 2.529),
];

/// Gonane, the steroid skeleton, in its textbook pose: rings A and B side
/// by side, C up to the right of B and D to the right of C, so the whole
/// rises to the right. Laid out ring by ring it comes out the same shape
/// but levelled; the template keeps it tilted, as it is always drawn. Its
/// rings are regular polygons, so its points are given in full.
const STEROID: Template = Template {
    bonds: &[
        (0, 1),
        (0, 5),
        (0, 7),
        (1, 2),
        (2, 3),
        (3, 4),
        (4, 5),
        (5, 8),
        (6, 7),
        (6, 9),
        (6, 13),
        (7, 12),
        (8, 9),
        (10, 11),
        (10, 13),
        (10, 16),
        (11, 12),
        (13, 14),
        (14, 15),
        (15, 16),
    ],
    poses: &[&[
        (0.866025403784439, 0.5),
        (0.0, 1.0),
        (-0.866025403784439, 0.5),
        (-0.866025403784439, -0.5),
        (0.0, -1.0),
        (0.866025403784439, -0.5),
        (2.598076211353316, 0.5),
        (1.732050807568877, 1.0),
        (1.732050807568877, -1.0),
        (2.598076211353316, -0.5),
        (3.464101615137755, 2.0),
        (2.598076211353316, 2.5),
        (1.732050807568877, 2.0),
        (3.464101615137755, 1.0),
        (4.415158131432908, 0.690983005625053),
        (5.00294338372538, 1.5),
        (4.415158131432908, 2.309016994374947),
    ]],
    mirror: false,
};

const TEMPLATES: &[Template] = &[
    NORBORNANE,
    TROPANE,
    BICYCLOOCTANE,
    ADAMANTANE,
    EPOXYMORPHINAN,
    MORPHINAN,
    STEROID,
];

/// The most ways of mapping a template onto a system that are tried. The
/// templates' skeletons have few symmetries, so this is never reached.
const MAX_MAPPINGS: usize = 48;

/// Every way to draw `system` from a template: a point for each of its
/// atoms, in the template's frame, the template's first pose unmirrored
/// first. Empty if no template has its skeleton.
pub(crate) fn drawings(mol: &Molecule, system: &RingSystem) -> Vec<BTreeMap<AtomId, Point>> {
    let atoms = system.atoms();
    let index: BTreeMap<AtomId, usize> = atoms.iter().enumerate().map(|(i, &a)| (a, i)).collect();
    let mut adjacent = vec![vec![false; atoms.len()]; atoms.len()];
    for &id in system.bonds() {
        let (a, b) = mol.bond(id).atoms();
        let (a, b) = (index[&a], index[&b]);
        adjacent[a][b] = true;
        adjacent[b][a] = true;
    }

    let mut drawings: Vec<BTreeMap<AtomId, Point>> = Vec::new();
    for template in TEMPLATES {
        let mappings = mappings(template, &adjacent);
        for pose in template.poses {
            let sides: &[f64] = if template.mirror {
                &[1.0, -1.0]
            } else {
                &[1.0]
            };
            for &side in sides {
                for mapping in &mappings {
                    let drawing: BTreeMap<AtomId, Point> = mapping
                        .iter()
                        .enumerate()
                        .map(|(t, &s)| {
                            let (x, y) = pose[t];
                            (atoms[s], Point::new(x * side, y))
                        })
                        .collect();
                    // A symmetric pose comes out the same under some
                    // mappings: keep one of each.
                    let same = |other: &BTreeMap<AtomId, Point>| {
                        other.iter().all(|(a, p)| p.distance(drawing[a]) < 1e-6)
                    };
                    if !drawings.iter().any(same) {
                        drawings.push(drawing);
                    }
                }
            }
        }
    }
    drawings
}

/// Every way to map `template`'s atoms one to one onto the atoms of a
/// system whose bonds are `adjacent`, bonds onto bonds: entry `t` of a
/// mapping is the system atom template atom `t` goes to.
fn mappings(template: &Template, adjacent: &[Vec<bool>]) -> Vec<Vec<usize>> {
    let n = adjacent.len();
    let size = template
        .bonds
        .iter()
        .map(|&(a, b)| a.max(b) + 1)
        .max()
        .unwrap_or(0);
    let system_bonds = adjacent.iter().flatten().filter(|&&b| b).count() / 2;
    if size != n || template.bonds.len() != system_bonds {
        return Vec::new();
    }
    let mut linked = vec![vec![false; n]; n];
    for &(a, b) in template.bonds {
        linked[a][b] = true;
        linked[b][a] = true;
    }
    let degree = |rows: &[Vec<bool>], i: usize| rows[i].iter().filter(|&&b| b).count();
    let wanted: Vec<usize> = (0..n).map(|i| degree(&linked, i)).collect();
    let have: Vec<usize> = (0..n).map(|i| degree(adjacent, i)).collect();
    let mut sorted_wanted = wanted.clone();
    let mut sorted_have = have.clone();
    sorted_wanted.sort_unstable();
    sorted_have.sort_unstable();
    if sorted_wanted != sorted_have {
        return Vec::new();
    }

    // Template atoms in the order a search outwards from atom 0 meets
    // them, so each after the first has a neighbour mapped before it.
    let mut order = vec![0];
    let mut seen = vec![false; n];
    seen[0] = true;
    let mut next = 0;
    while next < order.len() {
        for j in 0..n {
            if linked[order[next]][j] && !seen[j] {
                seen[j] = true;
                order.push(j);
            }
        }
        next += 1;
    }
    if order.len() != n {
        return Vec::new();
    }

    let mut found = Vec::new();
    let mut image = vec![usize::MAX; n];
    let mut used = vec![false; n];
    extend(
        &order, 0, &linked, adjacent, &wanted, &have, &mut image, &mut used, &mut found,
    );
    found
}

/// Maps `order[k..]` in every way that agrees with what is mapped already.
#[allow(clippy::too_many_arguments)]
fn extend(
    order: &[usize],
    k: usize,
    linked: &[Vec<bool>],
    adjacent: &[Vec<bool>],
    wanted: &[usize],
    have: &[usize],
    image: &mut [usize],
    used: &mut [bool],
    found: &mut Vec<Vec<usize>>,
) {
    if found.len() >= MAX_MAPPINGS {
        return;
    }
    let Some(&t) = order.get(k) else {
        found.push(image.to_vec());
        return;
    };
    for s in 0..adjacent.len() {
        if used[s] || have[s] != wanted[t] {
            continue;
        }
        let fits = order[..k]
            .iter()
            .all(|&u| linked[t][u] == adjacent[s][image[u]]);
        if !fits {
            continue;
        }
        image[t] = s;
        used[s] = true;
        extend(
            order,
            k + 1,
            linked,
            adjacent,
            wanted,
            have,
            image,
            used,
            found,
        );
        used[s] = false;
        image[t] = usize::MAX;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every template's poses have a point for each atom, bonds near one
    /// long, and atoms apart.
    #[test]
    fn templates_are_well_formed() {
        for template in TEMPLATES {
            let n = template
                .bonds
                .iter()
                .map(|&(a, b)| a.max(b) + 1)
                .max()
                .unwrap();
            for pose in template.poses {
                assert_eq!(pose.len(), n);
                let p = |i: usize| Point::new(pose[i].0, pose[i].1);
                for &(a, b) in template.bonds {
                    let length = p(a).distance(p(b));
                    assert!((0.6..1.4).contains(&length), "a bond {length} long");
                }
                for i in 0..n {
                    for j in i + 1..n {
                        assert!(p(i).distance(p(j)) > crate::TOO_CLOSE);
                    }
                }
            }
        }
    }
}
