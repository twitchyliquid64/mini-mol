//! Small real molecules, built through the public API and checked against what
//! a chemist knows about them.

use std::collections::{BTreeMap, VecDeque};

use mm_core::{Atom, AtomId, BondOrder, Element, Molecule, MoleculeBuilder};

/// Water with its hydrogens as atoms of their own: H-O-H.
fn water_explicit() -> Molecule {
    let mut b = MoleculeBuilder::new();
    let o = b.add_atom(Element::Oxygen);
    let h1 = b.add_atom(Element::Hydrogen);
    let h2 = b.add_atom(Element::Hydrogen);
    b.add_bond(o, h1, BondOrder::Single).unwrap();
    b.add_bond(o, h2, BondOrder::Single).unwrap();
    b.build().unwrap()
}

/// Water as one oxygen holding its two hydrogens as a count.
fn water_implicit() -> Molecule {
    let mut b = MoleculeBuilder::new();
    b.add_atom(Atom {
        hydrogens: Some(2),
        ..Atom::new(Element::Oxygen)
    });
    b.build().unwrap()
}

/// An atom of `element` holding `hydrogens` hydrogens as a count.
fn with_h(element: Element, hydrogens: u8) -> Atom {
    Atom {
        hydrogens: Some(hydrogens),
        ..Atom::new(element)
    }
}

/// Glycine, the simplest amino acid: H2N-CH2-C(=O)-OH. Returns the molecule
/// and its atoms by role.
fn glycine() -> (Molecule, Glycine) {
    let mut b = MoleculeBuilder::new();
    let ids = Glycine {
        amine_n: b.add_atom(with_h(Element::Nitrogen, 2)),
        alpha_c: b.add_atom(with_h(Element::Carbon, 2)),
        carboxyl_c: b.add_atom(with_h(Element::Carbon, 0)),
        carbonyl_o: b.add_atom(with_h(Element::Oxygen, 0)),
        hydroxyl_o: b.add_atom(with_h(Element::Oxygen, 1)),
    };
    b.add_bond(ids.amine_n, ids.alpha_c, BondOrder::Single)
        .unwrap();
    b.add_bond(ids.alpha_c, ids.carboxyl_c, BondOrder::Single)
        .unwrap();
    b.add_bond(ids.carboxyl_c, ids.carbonyl_o, BondOrder::Double)
        .unwrap();
    b.add_bond(ids.carboxyl_c, ids.hydroxyl_o, BondOrder::Single)
        .unwrap();
    (b.build().unwrap(), ids)
}

struct Glycine {
    amine_n: AtomId,
    alpha_c: AtomId,
    carboxyl_c: AtomId,
    carbonyl_o: AtomId,
    hydroxyl_o: AtomId,
}

/// Cyclohexane, C6H12: six CH2 groups in a ring.
fn cyclohexane() -> Molecule {
    let mut b = MoleculeBuilder::new();
    let ring: Vec<_> = (0..6)
        .map(|_| b.add_atom(with_h(Element::Carbon, 2)))
        .collect();
    for i in 0..6 {
        b.add_bond(ring[i], ring[(i + 1) % 6], BondOrder::Single)
            .unwrap();
    }
    b.build().unwrap()
}

/// Element counts, folding counted hydrogens in with hydrogen atoms.
fn formula(mol: &Molecule) -> BTreeMap<Element, u32> {
    let mut counts = BTreeMap::new();
    for atom in mol.atoms() {
        *counts.entry(atom.element).or_default() += 1;
        if let Some(h) = atom.hydrogens.filter(|&h| h > 0) {
            *counts.entry(Element::Hydrogen).or_default() += u32::from(h);
        }
    }
    counts
}

fn molecular_weight(mol: &Molecule) -> f64 {
    formula(mol)
        .iter()
        .map(|(element, &n)| element.atomic_weight() * f64::from(n))
        .sum()
}

/// The atoms reachable from `start`, breadth first.
fn walk(mol: &Molecule, start: AtomId) -> Vec<AtomId> {
    let mut seen = vec![start];
    let mut queue = VecDeque::from([start]);
    while let Some(id) = queue.pop_front() {
        for (next, _) in mol.atom(id).neighbours() {
            if !seen.contains(&next.id()) {
                seen.push(next.id());
                queue.push_back(next.id());
            }
        }
    }
    seen
}

#[test]
fn water_is_h2o_either_way() {
    let explicit = water_explicit();
    let implicit = water_implicit();
    let h2o = BTreeMap::from([(Element::Hydrogen, 2), (Element::Oxygen, 1)]);

    assert_eq!(explicit.len(), 3);
    assert_eq!(explicit.bonds().len(), 2);
    assert_eq!(implicit.len(), 1);
    assert!(implicit.bonds().is_empty());

    assert_eq!(formula(&explicit), h2o);
    assert_eq!(formula(&implicit), h2o);
    assert!((molecular_weight(&explicit) - 18.015).abs() < 0.001);
}

#[test]
fn water_oxygen_is_bonded_to_both_hydrogens() {
    let mol = water_explicit();
    let oxygen = mol.atoms().find(|a| a.element == Element::Oxygen).unwrap();
    assert_eq!(oxygen.degree(), 2);
    assert_eq!(oxygen.bond_sum(), 2);
    assert!(
        oxygen
            .neighbours()
            .all(|(atom, bond)| atom.element == Element::Hydrogen
                && bond.order() == BondOrder::Single)
    );
}

#[test]
fn glycine_formula_and_weight() {
    let (mol, _) = glycine();
    assert_eq!(
        formula(&mol),
        BTreeMap::from([
            (Element::Hydrogen, 5),
            (Element::Carbon, 2),
            (Element::Nitrogen, 1),
            (Element::Oxygen, 2),
        ])
    );
    // 75.07 g/mol (C2H5NO2).
    assert!((molecular_weight(&mol) - 75.067).abs() < 0.01);
}

#[test]
fn glycine_hydrogens_fill_each_atom_to_a_normal_valence() {
    // The hydrogens were written in by hand; check they are what the valence
    // table would have inferred.
    let (mol, _) = glycine();
    for atom in mol.atoms() {
        let total = atom.bond_sum() + atom.hydrogens.unwrap();
        assert!(
            atom.element.normal_valences().contains(&total),
            "{:?} has valence {total}",
            atom.element
        );
    }
}

#[test]
fn glycine_hydrogens_are_inferred_from_the_skeleton() {
    // The same skeleton with every hydrogen count left unknown comes out
    // with the counts written by hand in `glycine()`.
    let (expected, _) = glycine();
    let mut b = MoleculeBuilder::new();
    for atom in expected.atoms() {
        b.add_atom(atom.element);
    }
    for bond in expected.bonds() {
        let (x, y) = bond.atoms();
        b.add_bond(x, y, bond.order()).unwrap();
    }
    let inferred = b.build().unwrap();
    assert!(inferred.atoms().all(|a| a.hydrogens.is_none()));
    assert_eq!(inferred.infer_hydrogens(), expected);
}

#[test]
fn water_with_explicit_hydrogen_atoms_gets_no_more() {
    let mol = water_explicit().infer_hydrogens();
    let oxygen = mol.atoms().find(|a| a.element == Element::Oxygen).unwrap();
    assert_eq!(oxygen.hydrogens, Some(0));
    // The hydrogen atoms are full: one bond each, nothing more to add.
    assert!(mol.atoms().all(|a| a.hydrogens == Some(0)));
    assert_eq!(formula(&mol)[&Element::Hydrogen], 2);
}

#[test]
fn glycine_backbone_bonds() {
    let (mol, g) = glycine();

    let carboxyl = mol.atom(g.carboxyl_c);
    assert_eq!(carboxyl.degree(), 3);
    assert_eq!(carboxyl.bond_sum(), 4);

    // The carbonyl oxygen is double bonded, the hydroxyl single.
    let order_to = |id| {
        carboxyl
            .neighbours()
            .find(|(atom, _)| atom.id() == id)
            .map(|(_, bond)| bond.order())
    };
    assert_eq!(order_to(g.carbonyl_o), Some(BondOrder::Double));
    assert_eq!(order_to(g.hydroxyl_o), Some(BondOrder::Single));
    assert_eq!(order_to(g.amine_n), None, "N is on the alpha carbon");

    let alpha_neighbours: Vec<_> = mol
        .atom(g.alpha_c)
        .neighbours()
        .map(|(atom, _)| atom.element)
        .collect();
    assert_eq!(alpha_neighbours, [Element::Nitrogen, Element::Carbon]);
}

#[test]
fn walking_glycine_from_the_nitrogen_reaches_every_atom() {
    let (mol, g) = glycine();
    let order = walk(&mol, g.amine_n);
    assert_eq!(order.len(), mol.len());
    // Breadth first along a chain: N, then alpha C, then the carboxyl C,
    // then its two oxygens.
    assert_eq!(&order[..3], [g.amine_n, g.alpha_c, g.carboxyl_c]);
}

#[test]
fn cyclohexane_is_one_ring() {
    let mol = cyclohexane();
    assert_eq!(walk(&mol, mol.atoms().next().unwrap().id()).len(), 6);
    assert!(mol.atoms().all(|a| a.degree() == 2));
    // Rings in a connected graph = bonds - atoms + 1.
    assert_eq!(mol.bonds().len() + 1 - mol.len(), 1);
    assert_eq!(
        formula(&mol),
        BTreeMap::from([(Element::Hydrogen, 12), (Element::Carbon, 6)])
    );
}
