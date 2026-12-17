//! The Universal Force Field of Rappé, Casewit, Colwell, Goddard and
//! Skiff (J. Am. Chem. Soc. 114, 10024, 1992).
//!
//! UFF has parameters for every element. It derives them by rule from a
//! small set of values for each atom type (126 in the paper, 127 in the
//! RDKit table that this module uses), so it can describe
//! any molecule. It is not accurate: a force field made for proteins or
//! for drug-like molecules gives better results for those. Use UFF to
//! clean up a geometry, to see how a molecule moves, or when no more
//! specific force field has the parameters.
//!
//! The energy is a sum of five kinds of term:
//!
//! - **bonds**: a harmonic term for each bond about its natural length.
//!   The natural length comes from the radii of the two atoms, the bond
//!   order and the electronegativities of the atoms.
//! - **angles**: a term for each pair of bonds of one atom, about the
//!   natural angle of its atom type.
//! - **torsions**: terms for each bond between two atoms that are each
//!   sp² or sp³.
//! - **inversions**: terms that keep an sp² carbon, nitrogen or oxygen
//!   with three neighbours in the plane of those neighbours, and keep a
//!   phosphorus, arsenic, antimony or bismuth with three neighbours
//!   pyramidal.
//! - **van der Waals**: a Lennard-Jones 12-6 term for each pair of atoms
//!   that are not bonded to each other or to a common atom.
//!
//! There is no electrostatic term. UFF was designed for use with charges
//! from the QEq scheme of its authors, but it is commonly used without
//! charges, as it is here.
//!
//! The rules follow the RDKit implementation of the paper. This module
//! and RDKit give the same energy, to within rounding, if they give
//! every atom the same type. They differ in two places:
//!
//! - The choice of the sp² atoms that are part of a conjugated system
//!   (type `C_R` in place of `C_2`). This module decides it from
//!   [`AtomRef::hybridisation`](mm_core::AtomRef).
//! - The angles at sp² atoms in rings of three and four atoms, for
//!   which RDKit has special terms.

use std::convert::Infallible;
mod params;

use mm_core::{Aromaticity, AtomId, AtomMap, AtomRef, BondOrder, BondRef, Element, Hybridisation};
use mm_space::{AllAtom, Point3, Vec3};
use thiserror::Error;

use self::params::{ROWS, Row};
use crate::Potential;
pub use crate::neighbours::Contacts;
use crate::neighbours::{FixedPairs, Neighbours};
use crate::nonbonded::{LennardJones, NonBonded, PairTerm};
use crate::potential::UNDEFINED;

/// The Universal Force Field energy of a molecule: every term, with its
/// parameters assigned.
///
/// [`Uff::assign`] makes one. It returns an error if an atom has no
/// parameters, so a missing parameter is an error before a simulation
/// starts and cannot cause an incorrect energy.
///
/// Two bonded atoms at the same position have an undefined force, so the
/// forces on them are NaN. Two atoms at the same position with a van der
/// Waals term also have an infinite energy.
///
/// The type parameter `N` is the neighbour list that selects the pairs
/// of atoms with a van der Waals term. The default, [`FixedPairs`], is
/// correct for a small molecule. For a large molecule, use a
/// [`VerletList`](crate::VerletList), which has only the pairs within a
/// cutoff and updates them as the atoms move:
///
/// ```
/// use mm_sim::{Cutoff, Exclusions, Limits, Uff, VerletList, minimise};
/// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
///
/// let decane = mm_parse::smiles::molecule("CCCCCCCCCC").unwrap();
/// let guess = mm_layout::layout(&decane).to_3d_guess().unwrap();
/// let decane = add_hydrogens(Conformer::new(&decane, &guess).unwrap()).unwrap();
///
/// let cutoff = Cutoff::new(8.0, 10.0).unwrap();
/// let list = VerletList::new(Exclusions::of(decane.molecule()), cutoff);
/// let mut uff = Uff::assign_over(decane.all_atom(), list).unwrap();
/// let settled = minimise(&mut uff, decane.positions(), Limits::default()).unwrap();
/// assert!(settled.converged);
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct Uff<N = FixedPairs> {
    types: AtomMap<&'static str>,
    bonded: Bonded,
    van_der_waals: NonBonded<LennardJones, N>,
}

/// The terms of [`Uff`] that depend on the bonds: the bond, angle,
/// torsion and inversion terms, as a [`Potential`].
///
/// [`Uff::into_parts`] returns one. Use it to combine the bonded terms
/// of UFF with different non-bonded terms.
#[derive(Debug, Clone, PartialEq)]
pub struct Bonded {
    atoms: usize,
    bonds: Vec<Stretch>,
    angles: Vec<Bend>,
    torsions: Vec<Torsion>,
    inversions: Vec<Inversion>,
}

/// The error for atoms that the force field has no parameters for.
///
/// UFF has parameters for every element, so the cause is an atom whose
/// environment matches none of the atom types of its element. Examples
/// are a carbon with five bonds, and a carbon whose hybridisation is
/// undetermined.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("the force field has no parameters for {} of the atoms", atoms.len())]
pub struct Unparameterised {
    /// The atoms, in order of atom id.
    pub atoms: Vec<AtomId>,
}

/// An energy divided by kind of term, in kcal/mol.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Energy {
    pub bonds: f64,
    pub angles: f64,
    pub torsions: f64,
    pub inversions: f64,
    pub van_der_waals: f64,
}

impl Energy {
    /// Returns the sum of the terms.
    pub fn total(&self) -> f64 {
        self.bonds + self.angles + self.torsions + self.inversions + self.van_der_waals
    }
}

impl Uff<FixedPairs> {
    /// Assigns the parameters for a molecule, with a van der Waals term
    /// for [every pair](Contacts::All) of atoms.
    ///
    /// Takes an [`AllAtom`] because every hydrogen has its own terms.
    /// The function does not use the coordinates of the conformer: the
    /// parameters depend only on the molecule.
    ///
    /// # Errors
    ///
    /// Returns [`Unparameterised`] if an atom matches no UFF atom type.
    /// The error lists every such atom.
    pub fn assign(all_atom: AllAtom<'_>) -> Result<Uff, Unparameterised> {
        Uff::assign_with(all_atom, Contacts::All)
    }

    /// Assigns the parameters for a molecule, with van der Waals terms
    /// for the pairs of atoms that `contacts` selects.
    ///
    /// With [`Contacts::Within`], the function selects the pairs from
    /// the coordinates of `all_atom`.
    ///
    /// # Errors
    ///
    /// Returns [`Unparameterised`] if an atom matches no UFF atom type.
    /// The error lists every such atom.
    pub fn assign_with(all_atom: AllAtom<'_>, contacts: Contacts) -> Result<Uff, Unparameterised> {
        Uff::assign_over(all_atom, contacts.pairs(all_atom))
    }
}

impl<N: Neighbours> Uff<N> {
    /// Assigns the parameters for a molecule, with van der Waals terms
    /// for the pairs of atoms in `neighbours`.
    ///
    /// # Errors
    ///
    /// Returns [`Unparameterised`] if an atom matches no UFF atom type.
    /// The error lists every such atom.
    ///
    /// # Panics
    ///
    /// Panics if `neighbours` is not for the number of atoms of the
    /// molecule.
    pub fn assign_over(all_atom: AllAtom<'_>, neighbours: N) -> Result<Uff<N>, Unparameterised> {
        let (types, bonded, van_der_waals) = assign(all_atom)?;
        Ok(Uff {
            types,
            bonded,
            van_der_waals: van_der_waals.over(neighbours),
        })
    }

    /// Returns the same force field with van der Waals terms for the
    /// pairs of atoms in `neighbours`.
    ///
    /// # Panics
    ///
    /// Panics if `neighbours` is not for the number of atoms of this
    /// force field.
    pub fn with_neighbours<M: Neighbours>(self, neighbours: M) -> Uff<M> {
        Uff {
            types: self.types,
            bonded: self.bonded,
            van_der_waals: self.van_der_waals.into_parts().0.over(neighbours),
        }
    }

    /// Returns the neighbour list of the van der Waals terms.
    pub fn neighbours(&self) -> &N {
        self.van_der_waals.neighbours()
    }

    /// Returns the bonded terms and the van der Waals terms as two
    /// potentials. Their sum is this force field.
    ///
    /// Use this to replace or extend one of the two. For example, a
    /// tuple of the [`LennardJones`] term and a
    /// [`Coulomb`](crate::Coulomb) term is a pair term that uses one
    /// neighbour list for both.
    pub fn into_parts(self) -> (Bonded, NonBonded<LennardJones, N>) {
        (self.bonded, self.van_der_waals)
    }

    /// Returns the UFF atom type assigned to each atom, for example
    /// `C_3`, `N_R` or `H_`.
    pub fn types(&self) -> &AtomMap<&'static str> {
        &self.types
    }

    /// Returns the energy with the atoms at `positions`, divided by kind
    /// of term.
    ///
    /// # Panics
    ///
    /// Panics if the length of `positions` is not equal to the number of
    /// atoms of this force field.
    pub fn terms(&mut self, positions: &[Point3]) -> Energy {
        let Ok(van_der_waals) = self.van_der_waals.energy(positions);
        Energy {
            van_der_waals,
            ..self.bonded.evaluate(positions, None)
        }
    }
}

impl Bonded {
    /// Returns the energy with the atoms at `at`, divided by kind of
    /// term. The van der Waals energy is zero. If `forces` is not
    /// `None`, adds the force on each atom to it.
    fn evaluate(&self, at: &[Point3], mut forces: Option<&mut [Vec3]>) -> Energy {
        assert_eq!(at.len(), self.atoms, "positions for other atoms");
        if let Some(forces) = &forces {
            assert_eq!(forces.len(), at.len(), "forces for other atoms");
        }
        let mut push = |atom: usize, force: Vec3| {
            if let Some(forces) = &mut forces {
                forces[atom] += force;
            }
        };
        let mut energy = Energy::default();

        for term in &self.bonds {
            let step = at[term.b] - at[term.a];
            let length = step.length();
            let stretch = length - term.rest;
            energy.bonds += 0.5 * term.k * stretch * stretch;
            if length > 0.0 {
                let pull = step * (term.k * stretch / length);
                push(term.a, pull);
                push(term.b, -pull);
            } else {
                // Two bonded atoms at the same position have no bond
                // direction, so the force on them is undefined.
                push(term.a, UNDEFINED);
                push(term.b, UNDEFINED);
            }
        }

        for term in &self.angles {
            let (a, c) = (at[term.a] - at[term.vertex], at[term.c] - at[term.vertex]);
            let (la, lc) = (a.length(), c.length());
            if la == 0.0 || lc == 0.0 {
                continue;
            }
            let (a, c) = (a / la, c / lc);
            let cos = a.dot(c).clamp(-1.0, 1.0);
            let (value, slope) = term.shape.at(cos);
            energy.angles += term.k * value;
            let slope = term.k * slope;
            let on_a = (c - a * cos) * (-slope / la);
            let on_c = (a - c * cos) * (-slope / lc);
            push(term.a, on_a);
            push(term.c, on_c);
            push(term.vertex, -(on_a + on_c));
        }

        for term in &self.torsions {
            let [p1, p2, p3, p4] = term.atoms.map(|i| at[i]);
            let (a, b, d) = (p1 - p2, p3 - p2, p4 - p3);
            let c = -b;
            let Some((cos, on_t, on_u)) = cos_between(a.cross(b), c.cross(d)) else {
                continue;
            };
            let (wave, slope) = cos_multiple(term.order, cos);
            energy.torsions += 0.5 * term.v * (1.0 - term.cos_term * wave);
            let slope = -0.5 * term.v * term.cos_term * slope;
            // The gradient of the cosine for each of the four vectors.
            let (ga, gb) = (b.cross(on_t), on_t.cross(a));
            let (gc, gd) = (d.cross(on_u), on_u.cross(c));
            push(term.atoms[0], ga * -slope);
            push(term.atoms[1], (gc - ga - gb) * -slope);
            push(term.atoms[2], (gb - gc - gd) * -slope);
            push(term.atoms[3], gd * -slope);
        }

        for term in &self.inversions {
            let centre = at[term.centre];
            let [a, b, axis] = [term.plane[0], term.plane[1], term.axis].map(|i| at[i] - centre);
            let Some((cos, on_normal, on_axis)) = cos_between(a.cross(b), axis) else {
                continue;
            };
            // The sine of the angle to the plane's normal is the cosine
            // of the angle to the plane.
            let sin = (1.0 - cos * cos).max(0.0).sqrt();
            let value = term.c0 + term.c1 * sin + term.c2 * (2.0 * sin * sin - 1.0);
            energy.inversions += term.k * value;
            if sin < 1e-8 {
                continue;
            }
            let slope = term.k * (term.c1 + 4.0 * term.c2 * sin) * (-cos / sin);
            let (ga, gb) = (b.cross(on_normal), on_normal.cross(a));
            push(term.plane[0], ga * -slope);
            push(term.plane[1], gb * -slope);
            push(term.axis, on_axis * -slope);
            push(term.centre, (ga + gb + on_axis) * slope);
        }
        energy
    }
}

impl<N: Neighbours> Potential for Uff<N> {
    type Error = Infallible;

    fn atoms(&self) -> usize {
        self.types.len()
    }

    fn add_forces(&mut self, positions: &[Point3], forces: &mut [Vec3]) -> Result<f64, Infallible> {
        let bonded = self.bonded.evaluate(positions, Some(forces));
        let Ok(van_der_waals) = self.van_der_waals.add_forces(positions, forces);
        Ok(Energy {
            van_der_waals,
            ..bonded
        }
        .total())
    }

    fn energy(&mut self, positions: &[Point3]) -> Result<f64, Infallible> {
        Ok(self.terms(positions).total())
    }
}

impl Potential for Bonded {
    type Error = Infallible;

    fn atoms(&self) -> usize {
        self.atoms
    }

    fn add_forces(&mut self, positions: &[Point3], forces: &mut [Vec3]) -> Result<f64, Infallible> {
        Ok(self.evaluate(positions, Some(forces)).total())
    }

    fn energy(&mut self, positions: &[Point3]) -> Result<f64, Infallible> {
        Ok(self.evaluate(positions, None).total())
    }
}

/// Returns the cosine of the angle between `t` and `u`, and its gradient
/// with respect to each vector. Returns `None` if the length of either
/// vector is less than 1e-10.
fn cos_between(t: Vec3, u: Vec3) -> Option<(f64, Vec3, Vec3)> {
    let (lt, lu) = (t.length(), u.length());
    if lt < 1e-10 || lu < 1e-10 {
        return None;
    }
    let (t, u) = (t / lt, u / lu);
    let cos = t.dot(u).clamp(-1.0, 1.0);
    Some((cos, (u - t * cos) / lt, (t - u * cos) / lu))
}

/// Returns the cosine of `n` times an angle, calculated from the cosine
/// `c` of the angle, and its derivative with respect to `c`.
fn cos_multiple(n: u8, c: f64) -> (f64, f64) {
    let c2 = c * c;
    match n {
        1 => (c, 1.0),
        2 => (2.0 * c2 - 1.0, 4.0 * c),
        3 => (4.0 * c2 * c - 3.0 * c, 12.0 * c2 - 3.0),
        4 => (8.0 * c2 * c2 - 8.0 * c2 + 1.0, 32.0 * c2 * c - 16.0 * c),
        6 => (
            32.0 * c2 * c2 * c2 - 48.0 * c2 * c2 + 18.0 * c2 - 1.0,
            192.0 * c2 * c2 * c - 192.0 * c2 * c + 36.0 * c,
        ),
        _ => unreachable!("no term has this order"),
    }
}

/// A harmonic bond-stretch term.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Stretch {
    a: usize,
    b: usize,
    k: f64,
    rest: f64,
}

/// An angle-bend term for two bonds of one atom.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Bend {
    a: usize,
    vertex: usize,
    c: usize,
    k: f64,
    shape: BendShape,
}

/// The functional form of an angle-bend term.
#[derive(Debug, Clone, Copy, PartialEq)]
enum BendShape {
    /// A term for any natural angle: three terms of a Fourier series,
    /// with coefficients that put the minimum at that angle.
    General { c0: f64, c1: f64, c2: f64 },
    /// A term for the angles of a regular coordination geometry.
    /// `Regular(n)` has its minimum at 180° for n = 1, 120° for n = 3 and
    /// 90° for n = 4.
    Regular(u8),
}

impl BendShape {
    /// Returns the energy divided by the force constant at the cosine
    /// `cos`, and its derivative with respect to `cos`.
    fn at(self, cos: f64) -> (f64, f64) {
        match self {
            BendShape::General { c0, c1, c2 } => (
                c0 + c1 * cos + c2 * (2.0 * cos * cos - 1.0),
                c1 + 4.0 * c2 * cos,
            ),
            BendShape::Regular(1) => (1.0 + cos, 1.0),
            BendShape::Regular(n) => {
                let (wave, slope) = cos_multiple(n, cos);
                let scale = 1.0 / f64::from(n * n);
                ((1.0 - wave) * scale, -slope * scale)
            }
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct Torsion {
    atoms: [usize; 4],
    v: f64,
    order: u8,
    /// The cosine of `order` times the angle of minimum energy: 1 or
    /// -1.
    cos_term: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct Inversion {
    centre: usize,
    /// Two of the neighbours of the centre. With the centre, they define
    /// the plane.
    plane: [usize; 2],
    /// The third neighbour. The term depends on the angle between its
    /// bond and the plane.
    axis: usize,
    k: f64,
    c0: f64,
    c1: f64,
    c2: f64,
}

/// The coordination geometry of a UFF atom type.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Shape {
    Linear,
    Trigonal,
    Tetrahedral,
    Other,
}

fn shape(row: &Row) -> Shape {
    match row.label.as_bytes() {
        [_, _, b'1'] => Shape::Linear,
        [_, _, b'2' | b'R'] => Shape::Trigonal,
        [_, _, b'3', ..] => Shape::Tetrahedral,
        _ => Shape::Other,
    }
}

fn row(label: &str) -> Option<&'static Row> {
    ROWS.iter().find(|row| row.label == label)
}

/// Returns the element of an atom type. The element symbol is the first
/// two characters of the label, without the underscore that pads a
/// one-letter symbol.
fn element_of(row: &Row) -> Option<Element> {
    Element::from_symbol(row.label.get(..2)?.trim_end_matches('_'))
}

fn is_flat(atom: AtomRef<'_>) -> bool {
    matches!(
        atom.hybridisation(),
        Some(Hybridisation::Sp2 | Hybridisation::Sp)
    )
}

/// Returns the atom type of each atom, or an error that lists the atoms
/// that have none.
fn types(all_atom: AllAtom<'_>) -> Result<Vec<&'static Row>, Unparameterised> {
    let molecule = all_atom.molecule();
    // An atom is in a conjugated system if it is planar and has a single
    // bond to another planar atom. An atom with a multiple bond to such an
    // atom is also conjugated.
    let beside_flat = AtomMap::from_fn(molecule, |id| {
        let atom = molecule.atom(id);
        is_flat(atom)
            && atom
                .bonds()
                .any(|(bond, other)| bond.order() == BondOrder::Single && is_flat(other))
    });
    let conjugated = |atom: AtomRef<'_>| {
        atom.in_aromatic_ring(Aromaticity::default())
            || beside_flat[atom.id()]
            || atom
                .bonds()
                .any(|(bond, other)| bond.order() != BondOrder::Single && beside_flat[other.id()])
    };

    let mut rows = Vec::with_capacity(molecule.len());
    let mut without = Vec::new();
    for atom in molecule.atoms() {
        let symbol = atom.symbol();
        let by_shape = || {
            let suffix = match atom.hybridisation()? {
                Hybridisation::Sp => "1",
                Hybridisation::Sp2 if conjugated(atom) => "R",
                Hybridisation::Sp2 => "2",
                Hybridisation::Sp3 => "3",
                Hybridisation::S => return None,
            };
            // Boron has no type for a conjugated or linear atom. Use B_2.
            row(&format!("{symbol}_{suffix}")).or_else(|| row(&format!("{symbol}_2")))
        };
        let found = match atom.element() {
            Some(Element::Hydrogen) => row("H_"),
            Some(Element::Carbon | Element::Nitrogen | Element::Oxygen | Element::Boron) => {
                by_shape()
            }
            Some(Element::Sulfur) => match atom.hybridisation() {
                Some(Hybridisation::Sp2) if conjugated(atom) => row("S_R"),
                Some(Hybridisation::Sp2) => row("S_2"),
                _ => match atom.bond_sum() {
                    0..=2 => row("S_3+2"),
                    3..=4 => row("S_3+4"),
                    _ => row("S_3+6"),
                },
            },
            Some(Element::Phosphorus) => match atom.bond_sum() {
                0..=3 => row("P_3+3"),
                _ => row("P_3+5"),
            },
            // For any other element, use its first type. Most of these
            // elements have only one type. A metal can have one type for
            // each coordination geometry.
            Some(element) => ROWS.iter().find(|row| element_of(row) == Some(element)),
            // A wildcard atom has no type. An all-atom conformer has no
            // wildcard atom, so this arm does not occur.
            None => None,
        };
        match found {
            Some(row) => rows.push(row),
            None => without.push(atom.id()),
        }
    }
    match without.is_empty() {
        true => Ok(rows),
        false => Err(Unparameterised { atoms: without }),
    }
}

/// The scale factor of the UFF bond-order correction to a bond length.
const LAMBDA: f64 = 0.1332;
/// The Coulomb constant in kcal·Å/mol, with the value that the UFF force
/// constants use.
const G: f64 = 332.06;
/// The bond order that UFF gives to the C–N bond of an amide.
const AMIDE: f64 = 1.41;

/// Returns the bond order that UFF uses. A bond in an aromatic ring has
/// order 1.5, and the C–N bond of an amide has order 1.41.
///
/// The ring is aromatic by [`Aromaticity::default`], not by the mark of
/// the source. A Kekulé form and an aromatic form of one molecule
/// therefore get the same parameters.
fn order(bond: BondRef<'_>) -> f64 {
    if bond.in_aromatic_ring(Aromaticity::default()) {
        return 1.5;
    }
    let (a, b) = bond.ends();
    let amide = |carbon: AtomRef<'_>, nitrogen: AtomRef<'_>| {
        carbon.is(Element::Carbon)
            && nitrogen.is(Element::Nitrogen)
            && is_flat(nitrogen)
            && carbon
                .bonds()
                .any(|(bond, other)| bond.order() == BondOrder::Double && other.is(Element::Oxygen))
    };
    if bond.order() == BondOrder::Single && (amide(a, b) || amide(b, a)) {
        return AMIDE;
    }
    f64::from(bond.order().valence())
}

/// Returns the natural length of a bond of order `order` between atoms
/// of two types, in ångströms.
fn rest_length(order: f64, a: &Row, b: &Row) -> f64 {
    let for_order = -LAMBDA * (a.r1 + b.r1) * order.ln();
    let difference = a.xi.sqrt() - b.xi.sqrt();
    let for_electronegativity = a.r1 * b.r1 * difference * difference / (a.xi * a.r1 + b.xi * b.r1);
    a.r1 + b.r1 + for_order - for_electronegativity
}

/// Returns the UFF torsional barrier for a bond between two sp² atoms,
/// in kcal/mol.
fn flat_barrier(order: f64, a: &Row, b: &Row) -> f64 {
    5.0 * (a.u1 * b.u1).sqrt() * (1.0 + 4.18 * order.ln())
}

fn is_chalcogen(row: &Row) -> bool {
    element_of(row).is_some_and(|element| element.group().number() == 16)
}

/// Returns the atom type of each atom, the bonded terms and the van der
/// Waals pair term of a molecule.
fn assign(
    all_atom: AllAtom<'_>,
) -> Result<(AtomMap<&'static str>, Bonded, LennardJones), Unparameterised> {
    let molecule = all_atom.molecule();
    let rows = types(all_atom)?;
    let of = |atom: AtomRef<'_>| rows[atom.id().index()];
    let i = |atom: AtomRef<'_>| atom.id().index();

    let bonds = molecule
        .bonds()
        .map(|bond| {
            let (a, b) = bond.ends();
            let rest = rest_length(order(bond), of(a), of(b));
            Stretch {
                a: i(a),
                b: i(b),
                k: 2.0 * G * of(a).z1 * of(b).z1 / rest.powi(3),
                rest,
            }
        })
        .collect();

    let mut angles = Vec::new();
    for vertex in molecule.atoms() {
        let row = of(vertex);
        let in_small_ring = vertex.rings().any(|ring| ring.atoms().len() <= 4);
        let around: Vec<_> = vertex.bonds().collect();
        for (n, &(bond_a, a)) in around.iter().enumerate() {
            for &(bond_c, c) in &around[n + 1..] {
                let theta = row.theta0.to_radians();
                let (r_a, r_c) = (
                    rest_length(order(bond_a), of(a), row),
                    rest_length(order(bond_c), row, of(c)),
                );
                let across = (r_a * r_a + r_c * r_c - 2.0 * r_a * r_c * theta.cos()).sqrt();
                let k = 2.0 * G / (r_a * r_c) * of(a).z1 * of(c).z1 / across.powi(5)
                    * (r_a * r_c)
                    * (3.0 * r_a * r_c * (1.0 - theta.cos().powi(2))
                        - across * across * theta.cos());
                let shape = match shape(row) {
                    Shape::Linear => BendShape::Regular(1),
                    Shape::Trigonal if !in_small_ring => BendShape::Regular(3),
                    Shape::Other if row.theta0 == 90.0 => BendShape::Regular(4),
                    Shape::Other if row.theta0 == 180.0 => BendShape::Regular(1),
                    _ => {
                        let c2 = 1.0 / (4.0 * theta.sin().powi(2));
                        BendShape::General {
                            c0: c2 * (2.0 * theta.cos().powi(2) + 1.0),
                            c1: -4.0 * c2 * theta.cos(),
                            c2,
                        }
                    }
                };
                angles.push(Bend {
                    a: i(a),
                    vertex: i(vertex),
                    c: i(c),
                    k,
                    shape,
                });
            }
        }
    }

    let mut torsions = Vec::new();
    for bond in molecule.bonds() {
        let (b, c) = bond.ends();
        let (row_b, row_c) = (of(b), of(c));
        let turns = |shape| matches!(shape, Shape::Trigonal | Shape::Tetrahedral);
        if !turns(shape(row_b)) || !turns(shape(row_c)) {
            continue;
        }
        let order = order(bond);
        let from = torsions.len();
        for a in b.neighbours().filter(|a| a.id() != c.id()) {
            for d in c
                .neighbours()
                .filter(|d| d.id() != b.id() && d.id() != a.id())
            {
                let end_is_flat =
                    shape(of(a)) == Shape::Trigonal || shape(of(d)) == Shape::Trigonal;
                let (v, n, cos_term) = match (shape(row_b), shape(row_c)) {
                    (Shape::Tetrahedral, Shape::Tetrahedral) => {
                        if order == 1.0 && is_chalcogen(row_b) && is_chalcogen(row_c) {
                            // Two atoms with lone pairs, as in a peroxide or a
                            // disulfide, prefer a torsion of 90°.
                            let barrier = |row: &Row| -> f64 {
                                match element_of(row) {
                                    Some(Element::Oxygen) => 2.0,
                                    _ => 6.8,
                                }
                            };
                            ((barrier(row_b) * barrier(row_c)).sqrt(), 2, -1.0)
                        } else {
                            ((row_b.v1 * row_c.v1).sqrt(), 3, -1.0)
                        }
                    }
                    (Shape::Trigonal, Shape::Trigonal) => {
                        (flat_barrier(order, row_b, row_c), 2, 1.0)
                    }
                    (shape_b, _) => {
                        let (flat, tetrahedral) = match shape_b {
                            Shape::Trigonal => (row_b, row_c),
                            _ => (row_c, row_b),
                        };
                        if order == 1.0 && is_chalcogen(tetrahedral) && !is_chalcogen(flat) {
                            (flat_barrier(order, row_b, row_c), 2, -1.0)
                        } else if order == 1.0 && end_is_flat {
                            (2.0, 3, -1.0)
                        } else {
                            (1.0, 6, 1.0)
                        }
                    }
                };
                torsions.push(Torsion {
                    atoms: [i(a), i(b), i(c), i(d)],
                    v,
                    order: n,
                    cos_term,
                });
            }
        }
        // The barrier belongs to the bond. Divide it among all
        // torsions about the bond.
        let count = (torsions.len() - from) as f64;
        for torsion in &mut torsions[from..] {
            torsion.v /= count;
        }
    }

    let mut inversions = Vec::new();
    for centre in molecule.atoms() {
        if centre.degree() != 3 {
            continue;
        }
        let flat = matches!(
            centre.element(),
            Some(Element::Carbon | Element::Nitrogen | Element::Oxygen)
        );
        let (k, c0, c1, c2) = if flat {
            if shape(of(centre)) != Shape::Trigonal {
                continue;
            }
            let carbonyl = centre.is(Element::Carbon)
                && centre
                    .neighbours()
                    .any(|n| n.is(Element::Oxygen) && shape(of(n)) == Shape::Trigonal);
            (if carbonyl { 50.0 } else { 6.0 }, 1.0, -1.0, 0.0)
        } else {
            // The equilibrium inversion angle, in degrees.
            let out: f64 = match centre.element() {
                Some(Element::Phosphorus) => 84.4339,
                Some(Element::Arsenic) => 86.9735,
                Some(Element::Antimony) => 87.7047,
                Some(Element::Bismuth) => 90.0,
                _ => continue,
            };
            let out = out.to_radians();
            let c1 = -4.0 * out.cos();
            let c0 = -(c1 * out.cos() + (2.0 * out).cos());
            (22.0 / (c0 + c1 + 1.0), c0, c1, 1.0)
        };
        let around: Vec<usize> = centre.neighbours().map(i).collect();
        for turn in 0..3 {
            inversions.push(Inversion {
                centre: i(centre),
                plane: [around[turn], around[(turn + 1) % 3]],
                axis: around[(turn + 2) % 3],
                // There is one term for each neighbour as the axis.
                k: k / 3.0,
                c0,
                c1,
                c2,
            });
        }
    }

    let bonded = Bonded {
        atoms: rows.len(),
        bonds,
        angles,
        torsions,
        inversions,
    };
    let van_der_waals = LennardJones::new(rows.iter().map(|row| (row.x1, row.d1)));
    Ok((
        rows.iter().map(|row| row.label).collect(),
        bonded,
        van_der_waals,
    ))
}
