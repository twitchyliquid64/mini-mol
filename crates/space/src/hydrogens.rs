//! Explicit hydrogens with positions. A force field needs them, and most
//! structure files omit them.
//!
//! A molecule holds a hydrogen either as an explicit atom or as an
//! implicit hydrogen: a count on the atom it is bonded to. A conformer
//! has no positions for implicit hydrogens. That is sufficient to find
//! clashes between the explicit atoms and to draw them. It is not
//! sufficient to calculate an energy, because every hydrogen contributes
//! to the energy.
//!
//! [`AllAtom`] is a conformer that is guaranteed to have no implicit
//! hydrogens: each hydrogen is an atom with a position. [`add_hydrogens`]
//! converts a conformer that has implicit hydrogens. It puts each
//! hydrogen in a bond direction that agrees with the hybridisation of
//! its parent atom.

use std::f64::consts::PI;
use std::ops::{Deref, Range};

use mm_core::{
    Atom, AtomId, AtomRef, BondOrder, CheckedMolecule, Element, Hybridisation, Hydrogens, Molecule,
    MoleculeBuilder, Neighbour, UnknownHydrogens,
};
use thiserror::Error;

use crate::lengths::length_to_hydrogen;
use crate::{Conformer, ConformerError, Grid, Point3, Positions, Vec3};

/// A conformer in which every hydrogen is explicit: the
/// [`hydrogens`](Atom::hydrogens) field of every atom is `Some(0)`.
///
/// A function that needs the position of every hydrogen takes this
/// type. The constructor makes the check, so such a function cannot
/// receive a molecule that has implicit hydrogens or an unknown hydrogen
/// count.
///
/// ```
/// use mm_space::{AllAtom, Conformer, Point3, Positions, add_hydrogens};
///
/// // Water parsed from SMILES: one atom with two implicit hydrogens.
/// let water = mm_parse::smiles::molecule("O").unwrap();
/// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
/// let conformer = Conformer::new(&water, &positions).unwrap();
/// assert!(AllAtom::new(conformer).is_err());
///
/// let with_hydrogens = add_hydrogens(conformer).unwrap();
/// let all = with_hydrogens.all_atom();
/// assert_eq!(all.molecule().len(), 3);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AllAtom<'a> {
    conformer: Conformer<'a>,
    /// The molecule of the conformer. Every count is zero, so it is
    /// checked.
    molecule: &'a CheckedMolecule,
}

/// The error for a conformer that is not all-atom. The listed atoms have
/// implicit hydrogens or an unknown hydrogen count.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("{} atoms have hydrogens that are not atoms of the molecule", atoms.len())]
pub struct HydrogensNotAtoms {
    /// The atoms, in order of atom id.
    pub atoms: Vec<AtomId>,
}

impl<'a> AllAtom<'a> {
    /// Wraps `conformer` if every hydrogen of its molecule is explicit.
    ///
    /// # Errors
    ///
    /// Returns [`HydrogensNotAtoms`] if an atom has implicit hydrogens or
    /// an unknown hydrogen count. The error lists every such atom.
    pub fn new(conformer: Conformer<'a>) -> Result<AllAtom<'a>, HydrogensNotAtoms> {
        let atoms: Vec<AtomId> = conformer
            .molecule()
            .atoms()
            .filter(|atom| atom.hydrogens != Some(0))
            .map(|atom| atom.id())
            .collect();
        match atoms.is_empty() {
            true => Ok(AllAtom::checked(conformer)),
            false => Err(HydrogensNotAtoms { atoms }),
        }
    }

    /// Wraps `conformer`, whose atoms each have a hydrogen count of zero.
    fn checked(conformer: Conformer<'a>) -> AllAtom<'a> {
        let molecule = conformer
            .molecule()
            .as_checked()
            .expect("every atom has a hydrogen count of zero");
        AllAtom {
            conformer,
            molecule,
        }
    }

    /// Makes an all-atom conformer of the same molecule with its atoms at
    /// `positions`. Use this for positions that a minimisation or a
    /// simulation returns.
    ///
    /// The molecule does not change, so every hydrogen is still explicit
    /// and that check is not done again.
    ///
    /// # Errors
    ///
    /// Returns the errors of [`Conformer::new`]: the number of positions
    /// is not equal to the number of atoms, or the positions do not agree
    /// with the stereochemistry of the molecule.
    ///
    /// # Examples
    ///
    /// ```
    /// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
    ///
    /// let water = mm_parse::smiles::molecule("O").unwrap();
    /// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
    /// let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
    ///
    /// let points = [[0.0, 0.0, 0.1], [0.8, 0.6, 0.0], [-0.8, 0.6, 0.0]];
    /// let moved = Positions::from_points(points.map(Point3::from)).unwrap();
    /// let all_atom = water.all_atom().with_positions(&moved).unwrap();
    /// assert_eq!(all_atom.position(water.molecule().atoms().next().unwrap().id()).z, 0.1);
    /// ```
    pub fn with_positions(&self, positions: &'a Positions) -> Result<AllAtom<'a>, ConformerError> {
        self.conformer
            .with_positions(positions)
            .map(|conformer| AllAtom {
                conformer,
                molecule: self.molecule,
            })
    }

    /// Returns the conformer.
    pub fn conformer(&self) -> Conformer<'a> {
        self.conformer
    }

    /// Returns the molecule. Every atom has a hydrogen count of zero, so
    /// the molecule is checked.
    pub fn molecule(&self) -> &'a CheckedMolecule {
        self.molecule
    }
}

impl<'a> Deref for AllAtom<'a> {
    type Target = Conformer<'a>;

    fn deref(&self) -> &Conformer<'a> {
        &self.conformer
    }
}

/// A molecule in which every hydrogen is explicit, with a position for
/// every atom. This is the return type of [`add_hydrogens`].
#[derive(Debug, Clone, PartialEq)]
pub struct WithHydrogens {
    molecule: Molecule,
    positions: Positions,
}

impl WithHydrogens {
    /// Returns the molecule. The original atoms and bonds keep their ids.
    /// The new hydrogens follow them, and the hydrogens of one parent atom
    /// are consecutive.
    pub fn molecule(&self) -> &Molecule {
        &self.molecule
    }

    /// Returns the position of each atom. The original atoms keep their
    /// positions.
    pub fn positions(&self) -> &Positions {
        &self.positions
    }

    /// Returns the molecule and the positions.
    pub fn into_parts(self) -> (Molecule, Positions) {
        (self.molecule, self.positions)
    }

    /// Returns the molecule and its positions as an [`AllAtom`]
    /// conformer.
    pub fn all_atom(&self) -> AllAtom<'_> {
        let conformer = Conformer::new(&self.molecule, &self.positions)
            .expect("hydrogens were placed to show the stereo stated");
        AllAtom::checked(conformer)
    }
}

/// Converts each implicit hydrogen of `conformer` to an explicit atom
/// with a position.
///
/// The function puts each hydrogen in the direction of a bond from its
/// parent atom, given the bonds that the atom already has. On a
/// tetrahedral atom with three bonds, the hydrogen is opposite the
/// three. On a trigonal atom, the hydrogen is in the plane. If the
/// geometry leaves a torsion free, as for a methyl or hydroxyl group,
/// the hydrogens are staggered relative to the bonds of the neighbouring
/// atom. If that rotation puts a hydrogen too near another atom, the
/// function uses the rotation about the bond with the smallest overlap.
/// It compares the new hydrogens with the atoms of the conformer and with
/// the hydrogens that it added before. The geometry of an atom comes
/// from [`AtomRef::hybridisation`], so an amide nitrogen is planar. The
/// bond lengths come from [`bond_length`](crate::bond_length).
///
/// The positions are reasonable but not optimised. The function does
/// not rotate a hydroxyl group to make a hydrogen bond. It does not move
/// a hydrogen whose direction the other bonds of its atom fix, for
/// example on a CH₂ group, even if that hydrogen is too near another
/// atom. Use energy minimisation to refine the positions.
///
/// The function keeps the stereochemistry. If a stereocentre has an
/// implicit hydrogen, the new hydrogen atom takes its place in the
/// configuration.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the hydrogen count of an atom is
/// unknown, because the number of hydrogens to add is then undefined.
pub fn add_hydrogens(conformer: Conformer<'_>) -> Result<WithHydrogens, UnknownHydrogens> {
    let molecule = conformer.molecule();
    molecule.check_hydrogens()?;

    // An append to an empty builder keeps the id of every atom and bond.
    let mut builder = MoleculeBuilder::new();
    builder.append(molecule, |atom| {
        Some(Atom {
            hydrogens: Some(0),
            ..*atom
        })
    });
    let grid = Grid::new(conformer.positions());
    let mut points: Vec<Point3> = conformer.as_slice().to_vec();
    // The range in `points` of the hydrogens added to each atom so far,
    // by atom index.
    let mut placed: Vec<Range<usize>> = Vec::with_capacity(molecule.len());
    for atom in molecule.atoms() {
        let count = usize::from(atom.hydrogens.expect("checked"));
        let at = conformer.position(atom.id());
        let length = length_to_hydrogen(conformer.element(atom.id()));
        let choices: Vec<Vec<Point3>> = directions(conformer, atom)
            .into_iter()
            .map(|set| {
                set.into_iter()
                    .take(count)
                    .map(|direction| at + direction * length)
                    .collect()
            })
            .collect();
        // With one choice there is nothing to compare, so skip the search.
        let others = match choices.len() {
            1 => Vec::new(),
            _ => obstacles(atom, &grid, &points, &placed),
        };
        // `min_by` returns the first of equal choices, so the staggered
        // choice wins if no choice overlaps.
        let chosen = choices
            .into_iter()
            .min_by(|a, b| overlap(a, &others).total_cmp(&overlap(b, &others)))
            .expect("directions returns at least one choice");
        let start = points.len();
        let mut added = Vec::with_capacity(count);
        for point in chosen {
            let hydrogen = builder.add_atom(Atom {
                hydrogens: Some(0),
                ..Atom::from(Element::Hydrogen)
            });
            builder
                .add_bond(atom.id(), hydrogen, BondOrder::Single)
                .expect("a new atom, bonded once");
            points.push(point);
            added.push(hydrogen);
        }
        placed.push(start..points.len());
        // The copy has no implicit hydrogens, so the stereocentre now has a
        // lone pair in place of its implicit hydrogen. Replace that
        // neighbour with the new hydrogen atom.
        if let (Some(centre), &[hydrogen]) = (atom.stereo(), &added[..]) {
            let neighbours = centre.neighbours().map(|neighbour| match neighbour {
                Neighbour::Hydrogen => Neighbour::Atom(hydrogen),
                other => other,
            });
            builder
                .set_tetrahedral(atom.id(), neighbours, centre.winding())
                .expect("the centre's neighbours, with its hydrogen now an atom");
        }
    }
    let molecule = builder
        .build(Hydrogens::AsStated)
        .expect("a molecule that was built before, with hydrogens bonded on");
    let positions = Positions::from_points(points)
        .unwrap_or_else(|e| unreachable!("a finite step from a finite point: {e}"));
    Ok(WithHydrogens {
        molecule,
        positions,
    })
}

/// The distance in ångströms below which a new hydrogen overlaps an atom
/// that is not a hydrogen. It is less than the sum of the van der Waals
/// radii (2.8 Å for H and C), because a hydrogen is about 2.7 Å from the
/// carbon atoms three bonds away in a staggered chain.
const CONTACT_WITH_HEAVY: f64 = 2.4;

/// The distance in ångströms below which a new hydrogen overlaps another
/// hydrogen. Two hydrogens three bonds apart in a staggered chain are
/// about 2.5 Å apart.
const CONTACT_WITH_HYDROGEN: f64 = 2.0;

/// The distance in ångströms around an atom in which [`obstacles`]
/// searches. A hydrogen on the atom is at most about 1.5 Å from the atom,
/// and a hydrogen on another atom is at most about 1.5 Å from that atom,
/// so a contact of [`CONTACT_WITH_HEAVY`] is within this distance.
const SEARCH: f64 = 5.5;

/// Returns the points that a new hydrogen on `atom` must not overlap, with
/// the contact distance for each: the atoms near `atom`, except `atom`
/// and its neighbours, and the hydrogens already added to the atoms near
/// `atom`.
///
/// The neighbours are not obstacles, because their distance to a new
/// hydrogen is the same for each rotation about the bond. Their
/// hydrogens are obstacles, so that the new hydrogens are staggered
/// relative to them.
fn obstacles(
    atom: AtomRef<'_>,
    grid: &Grid,
    points: &[Point3],
    placed: &[Range<usize>],
) -> Vec<(Point3, f64)> {
    let at = points[atom.id().index()];
    grid.within(at, SEARCH)
        .filter(|near| near.atom != atom.id())
        .flat_map(|near| {
            let bonded = atom.neighbours().any(|n| n.id() == near.atom);
            let heavy = (!bonded).then_some((near.position, CONTACT_WITH_HEAVY));
            let hydrogens = placed
                .get(near.atom.index())
                .cloned()
                .unwrap_or_default()
                .map(|index| (points[index], CONTACT_WITH_HYDROGEN));
            heavy.into_iter().chain(hydrogens)
        })
        .collect()
}

/// Returns the overlap of the hydrogens at `points` with `obstacles`: the
/// sum of the squares of the distances by which each pair is closer than
/// its contact distance. The value is 0 if no pair is too close.
fn overlap(points: &[Point3], obstacles: &[(Point3, f64)]) -> f64 {
    points
        .iter()
        .flat_map(|point| {
            obstacles
                .iter()
                .map(move |&(other, contact)| (contact - point.distance(other)).max(0.0).powi(2))
        })
        .sum()
}

/// The angle between two bonds of a tetrahedral atom, in radians
/// (109.47°).
const TETRAHEDRAL: f64 = 1.910_633_236_249_018_7;

/// The angle in radians between two rotations of a methyl, amino or
/// hydroxyl group that [`directions`] offers (30°).
const ROTOR_STEP: f64 = PI / 6.0;

/// Returns the choices of bond directions for the implicit hydrogens of
/// `atom`, as unit vectors. Each choice has at least as many directions
/// as the atom has implicit hydrogens.
///
/// There is one choice, unless the atom has one bond to another atom.
/// The hydrogens can then turn about that bond. The first choice is
/// staggered relative to a bond of the neighbour. The other choices are
/// rotations of it about the bond: in steps of 30° for a tetrahedral
/// atom, and by 180° for a trigonal atom, so that its hydrogens stay in
/// the plane of the neighbour.
fn directions(conformer: Conformer<'_>, atom: AtomRef<'_>) -> Vec<Vec<Vec3>> {
    let count = usize::from(atom.hydrogens.unwrap_or(0));
    if count == 0 {
        return vec![Vec::new()];
    }
    let at = conformer.position(atom.id());
    let unit = |from: Point3, to: Point3| (to - from).direction().map(Vec3::from);
    let bonds: Vec<Vec3> = atom
        .neighbours()
        .filter_map(|neighbour| unit(at, conformer.position(neighbour.id())))
        .collect();
    // The number of positions around the atom for bonds and lone pairs.
    // With no known hybridisation, use the number of bonds and hydrogens.
    let places = match atom.hybridisation() {
        Some(Hybridisation::Sp) => 2,
        Some(Hybridisation::Sp2) => 3,
        Some(Hybridisation::Sp3) => 4,
        Some(Hybridisation::S) | None => (bonds.len() + count).clamp(2, 4),
    };
    let angle = match places {
        2 => PI,
        3 => 2.0 * PI / 3.0,
        _ => TETRAHEDRAL,
    };

    match bonds[..] {
        [] => vec![alone(places)],
        [bond] => {
            // In a view along the bond, put the first hydrogen opposite
            // a bond of the neighbour.
            let neighbour = atom.neighbours().next().expect("one bond");
            let from = conformer.position(neighbour.id());
            let beyond = neighbour
                .neighbours()
                .filter(|other| other.id() != atom.id())
                .filter_map(|other| unit(from, conformer.position(other.id())))
                .find_map(|other| across(other, bond));
            let side = match beyond {
                Some(beyond) => -beyond,
                None => any_across(bond),
            };
            let other = bond.cross(side);
            let turns = if places == 3 { 2 } else { 3 };
            let rotations = match places {
                2 => 1,
                3 => 2,
                _ => 12,
            };
            (0..rotations)
                .map(|r| {
                    let offset = match places {
                        3 => PI * f64::from(r),
                        _ => ROTOR_STEP * f64::from(r),
                    };
                    (0..turns)
                        .map(|i| {
                            let turn = 2.0 * PI * f64::from(i) / f64::from(turns) + offset;
                            bond * angle.cos()
                                + (side * turn.cos() + other * turn.sin()) * angle.sin()
                        })
                        .collect()
                })
                .collect()
        }
        [a, b] if places == 4 => {
            // Put one hydrogen on each side of the plane of the two
            // bonds, tilted away from the bonds.
            let away = unit_or(-(a + b), any_across(a));
            let up = unit_or(a.cross(b), any_across(away));
            let lean = TETRAHEDRAL / 2.0;
            vec![vec![
                away * lean.cos() + up * lean.sin(),
                away * lean.cos() - up * lean.sin(),
            ]]
        }
        _ => {
            // Point opposite the sum of the bonds. If the sum is zero,
            // point out of the plane of the bonds.
            let sum = bonds.iter().fold(Vec3::ZERO, |sum, &bond| sum + bond);
            let flat = bonds[0].cross(bonds[1]);
            let first = unit_or(-sum, unit_or(flat, any_across(bonds[0])));
            vec![vec![first, -first]]
        }
    }
}

/// Returns the directions for the hydrogens of an atom that has no other
/// bonds: the vertices of a tetrahedron, of a triangle, or the two ends
/// of a line.
fn alone(places: usize) -> Vec<Vec3> {
    let third = 1.0 / 3f64.sqrt();
    match places {
        2 => vec![Vec3::new(1.0, 0.0, 0.0), Vec3::new(-1.0, 0.0, 0.0)],
        3 => (0..3)
            .map(|i| {
                let turn = 2.0 * PI * f64::from(i) / 3.0;
                Vec3::new(turn.cos(), turn.sin(), 0.0)
            })
            .collect(),
        _ => [
            [1.0, 1.0, 1.0],
            [1.0, -1.0, -1.0],
            [-1.0, 1.0, -1.0],
            [-1.0, -1.0, 1.0],
        ]
        .map(|corner| Vec3::from(corner) * third)
        .to_vec(),
    }
}

/// Returns the component of `vector` perpendicular to `axis`, as a unit
/// vector. `axis` must be a unit vector. Returns `None` if `vector` is
/// parallel to the axis.
fn across(vector: Vec3, axis: Vec3) -> Option<Vec3> {
    let across = vector - axis * vector.dot(axis);
    (across.length() > 1e-6).then(|| across / across.length())
}

/// Returns an arbitrary unit vector perpendicular to `axis`.
fn any_across(axis: Vec3) -> Vec3 {
    across(Vec3::new(1.0, 0.0, 0.0), axis)
        .or_else(|| across(Vec3::new(0.0, 1.0, 0.0), axis))
        .expect("no axis lies along both x and y")
}

/// Returns `vector` scaled to unit length, or `otherwise` if its length
/// is less than 1e-6.
fn unit_or(vector: Vec3, otherwise: Vec3) -> Vec3 {
    match vector.length() > 1e-6 {
        true => vector / vector.length(),
        false => otherwise,
    }
}
