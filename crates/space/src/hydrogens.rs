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
use std::ops::Deref;

use mm_core::{
    Atom, AtomId, AtomRef, BondOrder, Element, Hybridisation, Hydrogens, Molecule, MoleculeBuilder,
    Neighbour, UnknownHydrogens,
};
use thiserror::Error;

use crate::{Conformer, Point3, Positions, Vec3};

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
/// let water = mm_parse::smiles::parse("O").unwrap().into_molecule();
/// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
/// let conformer = Conformer::new(&water, &positions).unwrap();
/// assert!(AllAtom::new(conformer).is_err());
///
/// let with_hydrogens = add_hydrogens(conformer).unwrap();
/// let all = with_hydrogens.all_atom();
/// assert_eq!(all.molecule().len(), 3);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AllAtom<'a>(Conformer<'a>);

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
            true => Ok(AllAtom(conformer)),
            false => Err(HydrogensNotAtoms { atoms }),
        }
    }

    /// Returns the conformer.
    pub fn conformer(&self) -> Conformer<'a> {
        self.0
    }
}

impl<'a> Deref for AllAtom<'a> {
    type Target = Conformer<'a>;

    fn deref(&self) -> &Conformer<'a> {
        &self.0
    }
}

/// A molecule in which every hydrogen is explicit, with a position for
/// every atom. This is the return type of [`add_hydrogens`].
#[derive(Debug, Clone, PartialEq)]
pub struct WithHydrogens {
    /// The molecule. The original atoms and bonds keep their ids. The
    /// new hydrogens follow them, and the hydrogens of one parent atom
    /// are consecutive.
    pub molecule: Molecule,
    /// The position of each atom. The original atoms keep their
    /// positions.
    pub positions: Positions,
}

impl WithHydrogens {
    /// Returns the molecule and its positions as an [`AllAtom`]
    /// conformer.
    pub fn all_atom(&self) -> AllAtom<'_> {
        let conformer = Conformer::new(&self.molecule, &self.positions)
            .expect("hydrogens were placed to show the stereo stated");
        AllAtom(conformer)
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
/// atom. The geometry of an atom comes from [`AtomRef::hybridisation`],
/// so an amide nitrogen is planar. The bond lengths are standard values
/// for boron, carbon, nitrogen, oxygen, phosphorus and sulfur, and the
/// sum of the covalent radii for other elements.
///
/// The positions are reasonable but not optimised. The function does
/// not rotate a hydroxyl group to make a hydrogen bond, and it does not
/// check for clashes between hydrogens of different atoms. Use energy
/// minimisation to refine the positions.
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
    let mut points: Vec<Point3> = conformer.as_slice().to_vec();
    for atom in molecule.atoms() {
        let count = usize::from(atom.hydrogens.expect("checked"));
        let at = conformer.position(atom.id());
        let length = bond_length(atom.element);
        let mut added = Vec::with_capacity(count);
        for direction in directions(conformer, atom).into_iter().take(count) {
            let hydrogen = builder.add_atom(Atom {
                hydrogens: Some(0),
                ..Atom::from(Element::Hydrogen)
            });
            builder
                .add_bond(atom.id(), hydrogen, BondOrder::Single)
                .expect("a new atom, bonded once");
            points.push(at + direction * length);
            added.push(hydrogen);
        }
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

/// Returns the length of a bond from `element` to hydrogen, in
/// ångströms.
fn bond_length(element: Element) -> f64 {
    match element {
        Element::Carbon => 1.09,
        Element::Nitrogen => 1.01,
        Element::Oxygen => 0.96,
        Element::Sulfur => 1.34,
        Element::Phosphorus => 1.42,
        Element::Boron => 1.19,
        other => other.covalent_radius() + Element::Hydrogen.covalent_radius(),
    }
}

/// The angle between two bonds of a tetrahedral atom, in radians
/// (109.47°).
const TETRAHEDRAL: f64 = 1.910_633_236_249_018_7;

/// Returns the bond directions for the implicit hydrogens of `atom`, as
/// unit vectors. The result has at least as many directions as the atom
/// has implicit hydrogens.
fn directions(conformer: Conformer<'_>, atom: AtomRef<'_>) -> Vec<Vec3> {
    let count = usize::from(atom.hydrogens.unwrap_or(0));
    if count == 0 {
        return Vec::new();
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
        [] => alone(places),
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
            (0..turns)
                .map(|i| {
                    let turn = 2.0 * PI * f64::from(i) / f64::from(turns);
                    bond * angle.cos() + (side * turn.cos() + other * turn.sin()) * angle.sin()
                })
                .collect()
        }
        [a, b] if places == 4 => {
            // Put one hydrogen on each side of the plane of the two
            // bonds, tilted away from the bonds.
            let away = unit_or(-(a + b), any_across(a));
            let up = unit_or(a.cross(b), any_across(away));
            let lean = TETRAHEDRAL / 2.0;
            vec![
                away * lean.cos() + up * lean.sin(),
                away * lean.cos() - up * lean.sin(),
            ]
        }
        _ => {
            // Point opposite the sum of the bonds. If the sum is zero,
            // point out of the plane of the bonds.
            let sum = bonds.iter().fold(Vec3::ZERO, |sum, &bond| sum + bond);
            let flat = bonds[0].cross(bonds[1]);
            let first = unit_or(-sum, unit_or(flat, any_across(bonds[0])));
            vec![first, -first]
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
