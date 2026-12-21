//! Reference molecules with coordinates, and the UFF energy that RDKit
//! calculates for each.

#![allow(dead_code)]

use mm_core::{AromaticOrder, Atom, BondOrder, Element, Hydrogens, Molecule, MoleculeBuilder};
use mm_space::{AllAtom, Conformer, Point3, Positions, Vec3};

/// One molecule of the reference data. Every hydrogen is an explicit
/// atom. RDKit made the coordinates and calculated the UFF energy and its
/// gradient at them.
pub struct Reference {
    pub smiles: String,
    pub molecule: Molecule,
    pub positions: Positions,
    /// The UFF energy from RDKit, in kcal/mol.
    pub energy: f64,
    /// The gradient of the energy with respect to the position of each
    /// atom, in kcal/mol/Å. It is the negative of the force.
    pub gradient: Vec<Vec3>,
}

/// Every molecule of `tests/data/uff_reference.txt`.
pub fn references() -> Vec<Reference> {
    let text = include_str!("../data/uff_reference.txt");
    let mut all = Vec::new();
    let mut lines = text.lines().peekable();
    while let Some(header) = lines.next() {
        let fields: Vec<&str> = header.split_whitespace().collect();
        let ["molecule", smiles, atoms, bonds, energy] = fields[..] else {
            panic!("not a molecule: {header}")
        };
        let number = |text: &str| text.parse::<f64>().unwrap();
        let mut builder = MoleculeBuilder::new();
        let (mut ids, mut points, mut gradient) = (Vec::new(), Vec::new(), Vec::new());
        for _ in 0..atoms.parse().unwrap() {
            let fields: Vec<&str> = lines.next().unwrap().split_whitespace().collect();
            let ["atom", symbol, charge, x, y, z, gx, gy, gz] = fields[..] else {
                panic!("not an atom")
            };
            ids.push(builder.add_atom(Atom {
                kind: Element::from_symbol(symbol).unwrap().into(),
                charge: charge.parse().unwrap(),
                isotope: None,
                hydrogens: Some(0),
            }));
            points.push(Point3::new(number(x), number(y), number(z)));
            gradient.push(Vec3::new(number(gx), number(gy), number(gz)));
        }
        for _ in 0..bonds.parse().unwrap() {
            let fields: Vec<&str> = lines.next().unwrap().split_whitespace().collect();
            let ["bond", a, b, order, aromatic] = fields[..] else {
                panic!("not a bond")
            };
            let (a, b) = (
                ids[a.parse::<usize>().unwrap()],
                ids[b.parse::<usize>().unwrap()],
            );
            match (order, aromatic) {
                ("1", "0") => builder.add_bond(a, b, BondOrder::Single),
                ("2", "0") => builder.add_bond(a, b, BondOrder::Double),
                ("3", "0") => builder.add_bond(a, b, BondOrder::Triple),
                ("1", "1") => builder.add_aromatic_bond(a, b, AromaticOrder::Single),
                ("2", "1") => builder.add_aromatic_bond(a, b, AromaticOrder::Double),
                _ => panic!("no such bond"),
            }
            .unwrap();
        }
        all.push(Reference {
            smiles: smiles.to_owned(),
            molecule: builder.build(Hydrogens::AsStated).unwrap(),
            positions: Positions::from_points(points).unwrap(),
            energy: number(energy),
            gradient,
        });
    }
    all
}

/// Returns the molecule of the reference data with the SMILES `smiles`.
pub fn reference(smiles: &str) -> Reference {
    references()
        .into_iter()
        .find(|reference| reference.smiles == smiles)
        .unwrap_or_else(|| panic!("{smiles} is not in the reference data"))
}

/// Returns the all-atom view of a reference molecule at its coordinates.
pub fn all_atom(reference: &Reference) -> AllAtom<'_> {
    let conformer = Conformer::new(&reference.molecule, &reference.positions).unwrap();
    AllAtom::new(conformer).unwrap()
}
