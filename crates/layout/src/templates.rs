//! Template drawings of common cages and ring skeletons, in their
//! conventional form.
//!
//! The templates cover ring systems that the ring-by-ring layout draws
//! poorly or in an unconventional orientation.
//!
//! A template is matched to a ring system by connectivity only. Elements
//! and bond orders are ignored. The tropane template therefore applies to
//! cocaine and atropine, and the steroid template applies to cholesterol
//! and estradiol. If a skeleton has more than one conventional drawing,
//! each drawing is a pose. Each pose is tried under every symmetry of the
//! skeleton, and also mirrored if the template permits it. The candidate
//! that best fits the substituents is selected after the whole molecule
//! is laid out.

use crate::Point;
use crate::frame::Frame;

/// A skeleton and its poses.
struct Template {
    /// The bonds of the skeleton, as pairs of atom numbers.
    bonds: &'static [(usize, usize)],
    /// The poses. Each pose holds one point for each atom, indexed by atom
    /// number, in the conventional orientation. Bond lengths are equal or
    /// close to one.
    poses: &'static [&'static [(f64, f64)]],
    /// Whether the mirror image in the y axis is also a valid drawing. It
    /// is not valid for a skeleton with a fixed textbook orientation. For
    /// example, a steroid has ring A on the left and a morphinan has its
    /// nitrogen on the right, for either enantiomer.
    mirror: bool,
}

/// Bicyclo[2.2.1]heptane: norbornane, camphor, borneol. Atoms 0 and 3 are
/// the bridgeheads. Atom 6 is the one-atom bridge.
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
        // Perspective view: the one-atom bridge is on top. One two-atom
        // bridge is in front. The other is behind, inside the outline, and
        // drawn short because it is further away.
        &[
            (-0.800, 0.000),
            (-0.540, -1.000),
            (0.540, -1.000),
            (0.800, 0.000),
            (0.320, -0.420),
            (-0.320, -0.420),
            (0.000, 0.620),
        ],
        // View from above: a hexagon with the one-atom bridge across it.
        // Use it when that bridge has no substituents and both others do.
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
/// the bridgeheads. Atom 7 is the one-atom bridge (the nitrogen of
/// tropane).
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
        // Perspective view: the six-membered ring is a hexagon with the
        // one-atom bridge at its top. The two-atom bridge is behind,
        // inside the hexagon.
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
        // The seven-membered ring is the outline, with the one-atom bridge
        // inside. Use it when that bridge has no substituents.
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
/// bridgeheads. Each bridge has two atoms.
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
        // Perspective view: two bridges make a hexagon that stands on a
        // corner. The third is behind them, inside the hexagon, and short.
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
        // This pose shows the same cage on its side. The back bridge is
        // above the middle.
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

/// Cubane. Atoms 0 to 3 are one face, in order around it. Atoms 4 to 7
/// are the face behind it, and each is bonded to the atom with a number
/// lower by four.
///
/// The pose is the usual drawing of a cube: one square behind another
/// and offset to the side. Two bonds of the back face therefore cross two
/// bonds of the front face. The planar alternative, a square inside a
/// square, does not look like a cube and encloses four of the atoms.
const CUBANE: Template = Template {
    bonds: &[
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ],
    poses: &[&[
        (-0.75, -0.71),
        (0.25, -0.71),
        (0.25, 0.29),
        (-0.75, 0.29),
        (-0.25, -0.29),
        (0.75, -0.29),
        (0.75, 0.71),
        (-0.25, 0.71),
    ]],
    mirror: false,
};

/// Adamantane: amantadine, memantine. Atoms 0 to 3 are the bridgeheads,
/// and atoms 4 to 9 are the atoms between them.
///
/// The pose is the textbook drawing, viewed along a diagonal that has no
/// bond, so the two bonds at the back cross. Every 2D drawing without
/// that crossing hides atoms at the midpoints of straight lines and looks
/// like a cube.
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
        (0.410, 0.050),
        (-0.410, 0.050),
    ]],
    mirror: true,
};

/// 4,5-Epoxymorphinan: morphine, codeine, heroin, oxycodone, naloxone.
///
/// The pose is the textbook drawing, with the aromatic ring at the top,
/// the oxygen bridge on the left and the nitrogen on the right. The
/// bridge to the nitrogen crosses one bond. No 2D drawing of this
/// skeleton with the substituent of the nitrogen on the outside avoids
/// that crossing.
///
/// Atom 0 is the bridging oxygen. Atom 1 is the nitrogen. Atom 2 is the
/// quaternary carbon C13.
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
/// The pose is that of [`EPOXYMORPHINAN`] without its atom 0.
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

/// Gonane, the steroid skeleton, in its textbook pose.
///
/// Rings A and B are side by side, ring C is above and to the right of
/// B, and ring D is to the right of C, so the skeleton rises to the
/// right. The ring-by-ring layout gives the same drawing but rotates it
/// so that its longest axis is horizontal. The template keeps the
/// conventional tilt. The rings are regular polygons, so the coordinates
/// are given to full precision.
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
    CUBANE,
    EPOXYMORPHINAN,
    MORPHINAN,
    STEROID,
];

/// The maximum number of mappings of a template onto a system that are
/// tried. The template skeletons have few symmetries, so this limit is
/// never reached.
const MAX_MAPPINGS: usize = 48;

/// Returns every drawing of the system of `frame` that a template gives.
///
/// Each drawing holds one point for each atom of the system, indexed by
/// atom number, in the coordinate frame of the template. The first pose
/// of the template, not mirrored, comes first. If no template matches
/// the skeleton, the result is empty.
pub(crate) fn drawings(frame: &Frame) -> Vec<Vec<Point>> {
    let n = frame.len();
    let mut drawings: Vec<Vec<Point>> = Vec::new();
    for template in TEMPLATES {
        let mappings = mappings(template, frame);
        for pose in template.poses {
            let mirrors: &[bool] = if template.mirror {
                &[false, true]
            } else {
                &[false]
            };
            for &mirror in mirrors {
                for mapping in &mappings {
                    let mut drawing = vec![Point::default(); n];
                    for (t, &s) in mapping.iter().enumerate() {
                        let point = Point::new(pose[t].0, pose[t].1);
                        drawing[s] = if mirror { point.mirrored() } else { point };
                    }
                    // A symmetric pose gives the same drawing for some
                    // mappings. Keep only one of each.
                    let same = |other: &Vec<Point>| {
                        other
                            .iter()
                            .zip(&drawing)
                            .all(|(p, q)| p.distance(*q) < 1e-6)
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

/// Returns every one-to-one mapping of the atoms of `template` onto the
/// atoms of the system of `frame` that maps bonds onto bonds.
///
/// Entry `t` of a mapping is the number of the system atom that template
/// atom `t` maps to.
fn mappings(template: &Template, frame: &Frame) -> Vec<Vec<usize>> {
    frame
        .system
        .skeleton_mappings(frame.mol, template.bonds, MAX_MAPPINGS)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Checks that each pose of each template has a point for each atom,
    /// bond lengths near one, and no atoms too close together.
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
