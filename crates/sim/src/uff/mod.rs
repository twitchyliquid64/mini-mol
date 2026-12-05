//! The Universal Force Field of Rappé, Casewit, Colwell, Goddard and
//! Skiff (J. Am. Chem. Soc. 114, 10024, 1992).
//!
//! UFF has parameters for every element, worked out from a few numbers
//! for each of 126 atom types by rules, so there is no molecule it has
//! nothing to say about. It is not accurate, and a force field made for
//! proteins or for drug-like molecules does better on those. It is what
//! to reach for to tidy a shape, to see how a molecule moves, and where
//! nothing more particular has the parameters.
//!
//! The energy is a sum of five kinds of term:
//!
//! - **bonds**, each a spring about its natural length, which comes from
//!   the two atoms' radii, the bond's order and their electronegativities;
//! - **angles** between two bonds of one atom, about the angle its type
//!   prefers;
//! - **torsions** about a bond between two atoms that are each sp² or sp³;
//! - **inversions**, which keep an sp² atom in the plane of its three
//!   neighbours, and a phosphorus out of it;
//! - **van der Waals** contacts, a Lennard-Jones 12-6 term between every
//!   two atoms not bonded to each other or to a common atom.
//!
//! There is no electrostatic term. UFF was made to be used with charges
//! from its authors' QEq scheme and is commonly used with none, which is
//! what this does.
//!
//! The rules follow RDKit's reading of the paper, and the two give the
//! same energy to within rounding wherever they give an atom the same
//! type. They differ where the types do: in which sp² atoms count as
//! part of a conjugated system (type `C_R` and not `C_2`), which here is
//! decided from [`AtomRef::hybridisation`](mm_core::AtomRef), and in
//! angles at sp² atoms in rings of three and four, which RDKit treats
//! with terms of its own.

mod params;

use mm_core::{AtomId, AtomMap, AtomRef, BondOrder, BondRef, Element, Hybridisation};
use mm_space::{AllAtom, Grid, Point3, Vec3};
use thiserror::Error;

use self::params::{ROWS, Row};
use crate::Potential;

/// A molecule's energy under the Universal Force Field: every term, with
/// its parameters worked out.
///
/// Made by [`Uff::assign`], which fails if any atom has no parameters, so
/// that is found before the first step and not as a wrong energy.
#[derive(Debug, Clone, PartialEq)]
pub struct Uff {
    types: AtomMap<&'static str>,
    bonds: Vec<Stretch>,
    angles: Vec<Bend>,
    torsions: Vec<Torsion>,
    inversions: Vec<Inversion>,
    contacts: Vec<Contact>,
}

/// Which pairs of atoms have a van der Waals term.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum Contacts {
    /// Every pair. Right for a molecule; for `n` atoms there are about
    /// `n²/2`, which for a protein is too many.
    #[default]
    All,
    /// The pairs within this many ångströms of each other in the
    /// conformer the parameters are assigned for. The list is made once:
    /// atoms that start further apart and come together later do not see
    /// each other, so make it generous, or assign again as things move.
    Within(f64),
}

/// Atoms the force field has no parameters for.
///
/// UFF covers every element, so this is an atom whose surroundings are
/// not any of its element's types: a carbon with five bonds, or one
/// whose hybridisation cannot be told.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("the force field has no parameters for {} of the atoms", atoms.len())]
pub struct Unparameterised {
    /// In order of atom.
    pub atoms: Vec<AtomId>,
}

/// An energy by the kind of term it comes from, in kcal/mol.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Energy {
    pub bonds: f64,
    pub angles: f64,
    pub torsions: f64,
    pub inversions: f64,
    pub van_der_waals: f64,
}

impl Energy {
    /// The sum of the terms.
    pub fn total(&self) -> f64 {
        self.bonds + self.angles + self.torsions + self.inversions + self.van_der_waals
    }
}

impl Uff {
    /// Works out the parameters for a molecule, with a van der Waals
    /// term between [every pair](Contacts::All) of atoms.
    ///
    /// It takes an [`AllAtom`] because every hydrogen has terms of its
    /// own. The conformer's shape is not otherwise used: the parameters
    /// are the molecule's, whatever shape it is in.
    pub fn assign(all_atom: AllAtom<'_>) -> Result<Uff, Unparameterised> {
        Uff::assign_with(all_atom, Contacts::All)
    }

    /// Works out the parameters for a molecule, with van der Waals terms
    /// between the pairs `contacts` says.
    pub fn assign_with(all_atom: AllAtom<'_>, contacts: Contacts) -> Result<Uff, Unparameterised> {
        assign(all_atom, contacts)
    }

    /// The UFF type given to each atom: `C_3`, `N_R`, `H_`.
    pub fn types(&self) -> &AtomMap<&'static str> {
        &self.types
    }

    /// The energy with the atoms at `positions`, by kind of term.
    ///
    /// # Panics
    ///
    /// If `positions` is not for as many atoms as this.
    pub fn terms(&self, positions: &[Point3]) -> Energy {
        self.evaluate(positions, None)
    }

    fn evaluate(&self, at: &[Point3], mut forces: Option<&mut [Vec3]>) -> Energy {
        assert_eq!(at.len(), self.types.len(), "positions for other atoms");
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
            // How the cosine changes with each of the four vectors.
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

        for term in &self.contacts {
            let step = at[term.b] - at[term.a];
            let squared = step.length_squared();
            if squared == 0.0 {
                continue;
            }
            let sixth = (term.distance * term.distance / squared).powi(3);
            energy.van_der_waals += term.depth * (sixth * sixth - 2.0 * sixth);
            // The slope of the energy along the line between the two,
            // over the distance.
            let slope = -12.0 * term.depth * (sixth * sixth - sixth) / squared;
            push(term.a, step * slope);
            push(term.b, step * -slope);
        }
        energy
    }
}

impl Potential for Uff {
    fn atoms(&self) -> usize {
        self.types.len()
    }

    fn add_forces(&self, positions: &[Point3], forces: &mut [Vec3]) -> f64 {
        self.evaluate(positions, Some(forces)).total()
    }

    fn energy(&self, positions: &[Point3]) -> f64 {
        self.evaluate(positions, None).total()
    }
}

/// The cosine of the angle between `t` and `u`, and how it changes with
/// each. `None` if either has no length.
fn cos_between(t: Vec3, u: Vec3) -> Option<(f64, Vec3, Vec3)> {
    let (lt, lu) = (t.length(), u.length());
    if lt < 1e-10 || lu < 1e-10 {
        return None;
    }
    let (t, u) = (t / lt, u / lu);
    let cos = t.dot(u).clamp(-1.0, 1.0);
    Some((cos, (u - t * cos) / lt, (t - u * cos) / lu))
}

/// The cosine of `n` times an angle, from the cosine of the angle, and
/// how fast it changes with that cosine.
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

/// A bond as a spring.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Stretch {
    a: usize,
    b: usize,
    k: f64,
    rest: f64,
}

/// The angle between two bonds of one atom.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Bend {
    a: usize,
    vertex: usize,
    c: usize,
    k: f64,
    shape: BendShape,
}

/// How an angle's energy depends on it.
#[derive(Debug, Clone, Copy, PartialEq)]
enum BendShape {
    /// About any angle: three terms of a Fourier series, chosen to have
    /// their minimum there.
    General { c0: f64, c1: f64, c2: f64 },
    /// About the angles of a regular shape: 180° for 1, 120° for 3, 90°
    /// for 4.
    Regular(u8),
}

impl BendShape {
    /// The energy over the force constant at this cosine, and its slope.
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
    /// The cosine of the order times the angle the term is lowest at,
    /// less a half turn: 1 or -1.
    cos_term: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct Inversion {
    centre: usize,
    /// Two of the centre's neighbours, which with it make the plane.
    plane: [usize; 2],
    /// The third, whose bond is measured against that plane.
    axis: usize,
    k: f64,
    c0: f64,
    c1: f64,
    c2: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct Contact {
    a: usize,
    b: usize,
    /// Where the energy is lowest.
    distance: f64,
    depth: f64,
}

/// The geometry a UFF type has.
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

/// The element a type is of: its label's first two letters, less the
/// underscore that pads a symbol of one.
fn element_of(row: &Row) -> Option<Element> {
    Element::from_symbol(row.label.get(..2)?.trim_end_matches('_'))
}

fn is_flat(atom: AtomRef<'_>) -> bool {
    matches!(
        atom.hybridisation(),
        Some(Hybridisation::Sp2 | Hybridisation::Sp)
    )
}

/// The type of each atom, or the atoms that have none.
fn types(all_atom: AllAtom<'_>) -> Result<Vec<&'static Row>, Unparameterised> {
    let molecule = all_atom.molecule();
    // An atom is in a conjugated system if it is flat and bonded, not by
    // its double bond, to another flat atom; or doubly bonded to one
    // that is.
    let beside_flat = AtomMap::from_fn(molecule, |id| {
        let atom = molecule.atom(id);
        is_flat(atom)
            && atom
                .bonds()
                .any(|(bond, other)| bond.order() == BondOrder::Single && is_flat(other))
    });
    let conjugated = |atom: AtomRef<'_>| {
        atom.is_aromatic()
            || beside_flat[atom.id()]
            || atom
                .bonds()
                .any(|(bond, other)| bond.order() != BondOrder::Single && beside_flat[other.id()])
    };

    let mut rows = Vec::with_capacity(molecule.len());
    let mut without = Vec::new();
    for atom in molecule.atoms() {
        let symbol = atom.element.symbol();
        let by_shape = || {
            let suffix = match atom.hybridisation()? {
                Hybridisation::Sp => "1",
                Hybridisation::Sp2 if conjugated(atom) => "R",
                Hybridisation::Sp2 => "2",
                Hybridisation::Sp3 => "3",
                Hybridisation::S => return None,
            };
            // Boron has no type of its own for a conjugated or a linear atom.
            row(&format!("{symbol}_{suffix}")).or_else(|| row(&format!("{symbol}_2")))
        };
        let found = match atom.element {
            Element::Hydrogen => row("H_"),
            Element::Carbon | Element::Nitrogen | Element::Oxygen | Element::Boron => by_shape(),
            Element::Sulfur => match atom.hybridisation() {
                Some(Hybridisation::Sp2) if conjugated(atom) => row("S_R"),
                Some(Hybridisation::Sp2) => row("S_2"),
                _ => match atom.bond_sum() {
                    0..=2 => row("S_3+2"),
                    3..=4 => row("S_3+4"),
                    _ => row("S_3+6"),
                },
            },
            Element::Phosphorus => match atom.bond_sum() {
                0..=3 => row("P_3+3"),
                _ => row("P_3+5"),
            },
            // One type, or the first of several that differ in the shape
            // they give a metal's bonds.
            element => ROWS.iter().find(|row| element_of(row) == Some(element)),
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

/// Scales UFF's correction of a bond's length for its order.
const LAMBDA: f64 = 0.1332;
/// Coulomb's constant in kcal Å/mol, as UFF's force constants use it.
const G: f64 = 332.06;
/// The order UFF gives the C-N bond of an amide.
const AMIDE: f64 = 1.41;

/// A bond's order as UFF counts it: an aromatic bond is one and a half.
fn order(bond: BondRef<'_>) -> f64 {
    if bond.is_aromatic() {
        return 1.5;
    }
    let (a, b) = bond.ends();
    let amide = |carbon: AtomRef<'_>, nitrogen: AtomRef<'_>| {
        carbon.element == Element::Carbon
            && nitrogen.element == Element::Nitrogen
            && is_flat(nitrogen)
            && carbon.bonds().any(|(bond, other)| {
                bond.order() == BondOrder::Double && other.element == Element::Oxygen
            })
    };
    if bond.order() == BondOrder::Single && (amide(a, b) || amide(b, a)) {
        return AMIDE;
    }
    f64::from(bond.order().valence())
}

/// The natural length of a bond between atoms of two types.
fn rest_length(order: f64, a: &Row, b: &Row) -> f64 {
    let for_order = -LAMBDA * (a.r1 + b.r1) * order.ln();
    let difference = a.xi.sqrt() - b.xi.sqrt();
    let for_electronegativity = a.r1 * b.r1 * difference * difference / (a.xi * a.r1 + b.xi * b.r1);
    a.r1 + b.r1 + for_order - for_electronegativity
}

/// UFF's torsional constant for a bond between two sp² atoms.
fn flat_barrier(order: f64, a: &Row, b: &Row) -> f64 {
    5.0 * (a.u1 * b.u1).sqrt() * (1.0 + 4.18 * order.ln())
}

fn is_chalcogen(row: &Row) -> bool {
    element_of(row).is_some_and(|element| element.group().number() == 16)
}

fn assign(all_atom: AllAtom<'_>, contacts: Contacts) -> Result<Uff, Unparameterised> {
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
                            // Two lone-pair atoms, as in a peroxide or a
                            // disulfide, stand at right angles.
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
        // The barrier is the bond's, shared among the ways round it.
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
            centre.element,
            Element::Carbon | Element::Nitrogen | Element::Oxygen
        );
        let (k, c0, c1, c2) = if flat {
            if shape(of(centre)) != Shape::Trigonal {
                continue;
            }
            let carbonyl = centre.element == Element::Carbon
                && centre
                    .neighbours()
                    .any(|n| n.element == Element::Oxygen && shape(of(n)) == Shape::Trigonal);
            (if carbonyl { 50.0 } else { 6.0 }, 1.0, -1.0, 0.0)
        } else {
            // How far out of its neighbours' plane the atom sits.
            let out: f64 = match centre.element {
                Element::Phosphorus => 84.4339,
                Element::Arsenic => 86.9735,
                Element::Antimony => 87.7047,
                Element::Bismuth => 90.0,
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
                // One term for each neighbour as the axis.
                k: k / 3.0,
                c0,
                c1,
                c2,
            });
        }
    }

    // Atoms bonded to each other or to a common atom have no contact term.
    let ids: Vec<AtomId> = molecule.atoms().map(|atom| atom.id()).collect();
    let near = |a: usize, b: usize| {
        let (a, b) = (molecule.atom(ids[a]), molecule.atom(ids[b]));
        a.neighbours()
            .any(|n| n.id() == b.id() || n.neighbours().any(|m| m.id() == b.id()))
    };
    let contact = |a: usize, b: usize| Contact {
        a,
        b,
        distance: (rows[a].x1 * rows[b].x1).sqrt(),
        depth: (rows[a].d1 * rows[b].d1).sqrt(),
    };
    let count = molecule.len();
    let contacts = match contacts {
        Contacts::All => (0..count)
            .flat_map(|a| (a + 1..count).map(move |b| (a, b)))
            .filter(|&(a, b)| !near(a, b))
            .map(|(a, b)| contact(a, b))
            .collect(),
        Contacts::Within(reach) => Grid::new(all_atom.positions())
            .pairs_within(reach)
            .into_iter()
            .map(|(a, b, _)| (a.index(), b.index()))
            .filter(|&(a, b)| !near(a, b))
            .map(|(a, b)| contact(a, b))
            .collect(),
    };

    Ok(Uff {
        types: rows.iter().map(|row| row.label).collect(),
        bonds,
        angles,
        torsions,
        inversions,
        contacts,
    })
}
