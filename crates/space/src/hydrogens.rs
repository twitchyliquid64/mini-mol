//! Hydrogens as atoms with places: what a force field needs, and what
//! most files leave out.
//!
//! A molecule may hold a hydrogen as an atom or as a count on the atom
//! that bears it, and a conformer of one that counts them says nothing
//! of where they are. That is enough to look for clashes between the
//! atoms that are there and to draw them. It is not enough to work out
//! an energy, where every hydrogen pushes and is pushed.
//!
//! [`AllAtom`] is a conformer known to count no hydrogens: each is an
//! atom, with a position. [`add_hydrogens`] makes one of a conformer that
//! does count them, putting each where its atom's hybridisation says a
//! bond should point.

use std::f64::consts::PI;
use std::ops::Deref;

use mm_core::{
    Atom, AtomId, AtomRef, BondOrder, Element, Hybridisation, Hydrogens, Molecule, MoleculeBuilder,
    Neighbour, UnknownHydrogens,
};
use thiserror::Error;

use crate::{Conformer, Point3, Positions, Vec3};

/// A conformer in which every hydrogen is an atom: no atom's
/// [`hydrogens`](Atom::hydrogens) is anything but `Some(0)`.
///
/// What needs each hydrogen's place takes one of these, so that a
/// molecule with hydrogens only counted, or not known, cannot be handed
/// to it by mistake.
///
/// ```
/// use mm_space::{AllAtom, Conformer, Point3, Positions, add_hydrogens};
///
/// // Water as SMILES writes it, one atom with two hydrogens counted.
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

/// A conformer is not all-atom: these atoms have hydrogens that are
/// counted and not atoms, or a count that is not known.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("{} atoms have hydrogens that are not atoms of the molecule", atoms.len())]
pub struct HydrogensNotAtoms {
    /// In order of atom.
    pub atoms: Vec<AtomId>,
}

impl<'a> AllAtom<'a> {
    /// `conformer`, if every hydrogen of its molecule is an atom.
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

    /// The conformer this is.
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

/// A molecule with each hydrogen an atom, and a place for every atom:
/// what [`add_hydrogens`] gives.
#[derive(Debug, Clone, PartialEq)]
pub struct WithHydrogens {
    /// The molecule. The atoms and bonds it had keep their ids, and the
    /// new hydrogens come after them, each atom's together.
    pub molecule: Molecule,
    /// Where each atom is: the old ones where they were.
    pub positions: Positions,
}

impl WithHydrogens {
    /// The molecule in its shape, known to have every hydrogen as an
    /// atom.
    pub fn all_atom(&self) -> AllAtom<'_> {
        let conformer = Conformer::new(&self.molecule, &self.positions)
            .expect("hydrogens were placed to show the stereo stated");
        AllAtom(conformer)
    }
}

/// Makes each counted hydrogen of `conformer` an atom, and gives it a
/// place.
///
/// A hydrogen goes where a bond from its atom should point, given the
/// bonds the atom already has: opposite the other three on a tetrahedral
/// atom, in the plane on a trigonal one. Where that leaves a choice, as
/// the turn of a methyl or a hydroxyl, it is staggered against the bonds
/// of the atom next door. Which geometry an atom has comes from
/// [`AtomRef::hybridisation`], so an amide's nitrogen is flat. Bond
/// lengths are the usual ones.
///
/// The places are sound but not refined: a hydroxyl is not turned to
/// find a hydrogen bond, and nothing checks that two hydrogens of
/// different atoms are not in each other's way. Minimising the energy is
/// what settles them.
///
/// Stereo is kept: a centre whose hydrogen was counted has it as an
/// atom, on the side it was taken to be.
///
/// Fails if any atom's hydrogens are not known, since there is then no
/// saying how many to add.
pub fn add_hydrogens(conformer: Conformer<'_>) -> Result<WithHydrogens, UnknownHydrogens> {
    let molecule = conformer.molecule();
    molecule.check_hydrogens()?;

    // Copied whole into an empty builder, every atom and bond keeps its id.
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
        // The copy took the centre's hydrogen for a lone pair, there
        // being no hydrogen counted any more. It is this atom.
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

/// How far a hydrogen is from an atom of `element`, in ångströms.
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

/// The angle between two bonds of a tetrahedral atom.
const TETRAHEDRAL: f64 = 1.910_633_236_249_018_7;

/// The directions in which `atom`'s counted hydrogens go, as vectors of
/// length one: at least as many as it has.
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
    // How many places there are round the atom, for bonds and lone
    // pairs: where there is no telling, as many as it has bonds.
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
            // Turned to stand opposite a bond of the neighbour, seen
            // along the bond between the two.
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
            // Either side of the plane of the two bonds, leaning away
            // from them.
            let away = unit_or(-(a + b), any_across(a));
            let up = unit_or(a.cross(b), any_across(away));
            let lean = TETRAHEDRAL / 2.0;
            vec![
                away * lean.cos() + up * lean.sin(),
                away * lean.cos() - up * lean.sin(),
            ]
        }
        _ => {
            // Opposite all the bonds there are. If they pull evenly,
            // out of their plane.
            let sum = bonds.iter().fold(Vec3::ZERO, |sum, &bond| sum + bond);
            let flat = bonds[0].cross(bonds[1]);
            let first = unit_or(-sum, unit_or(flat, any_across(bonds[0])));
            vec![first, -first]
        }
    }
}

/// Directions for the hydrogens of an atom with no other bonds: the
/// corners of a tetrahedron, a triangle or a line.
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

/// The part of `vector` that is across `axis`, made length one. `None`
/// if `vector` lies along the axis.
fn across(vector: Vec3, axis: Vec3) -> Option<Vec3> {
    let across = vector - axis * vector.dot(axis);
    (across.length() > 1e-6).then(|| across / across.length())
}

/// Some direction across `axis`.
fn any_across(axis: Vec3) -> Vec3 {
    across(Vec3::new(1.0, 0.0, 0.0), axis)
        .or_else(|| across(Vec3::new(0.0, 1.0, 0.0), axis))
        .expect("no axis lies along both x and y")
}

/// `vector` made length one, or `otherwise` if it has no length.
fn unit_or(vector: Vec3, otherwise: Vec3) -> Vec3 {
    match vector.length() > 1e-6 {
        true => vector / vector.length(),
        false => otherwise,
    }
}
