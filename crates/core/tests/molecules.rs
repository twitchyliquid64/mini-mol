//! Small real molecules, built through the public API and checked against
//! known chemical data.

use std::collections::{BTreeMap, VecDeque};

use mm_core::{Atom, AtomId, BondOrder, Element, Hydrogens, Molecule, MoleculeBuilder};

/// Water with its hydrogens as atoms of their own: H-O-H.
fn water_explicit() -> Molecule {
    let mut b = MoleculeBuilder::new();
    let o = b.add_atom(Element::Oxygen);
    let h1 = b.add_atom(Element::Hydrogen);
    let h2 = b.add_atom(Element::Hydrogen);
    b.add_bond(o, h1, BondOrder::Single).unwrap();
    b.add_bond(o, h2, BondOrder::Single).unwrap();
    b.build(Hydrogens::AsStated).unwrap()
}

/// Water as one oxygen holding its two hydrogens as a count.
fn water_implicit() -> Molecule {
    let mut b = MoleculeBuilder::new();
    b.add_atom(Atom {
        hydrogens: Some(2),
        ..Atom::new(Element::Oxygen)
    });
    b.build(Hydrogens::AsStated).unwrap()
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
    (b.build(Hydrogens::AsStated).unwrap(), ids)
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
    b.build(Hydrogens::AsStated).unwrap()
}

/// Returns the formula as a count for each element.
fn formula(mol: &Molecule) -> BTreeMap<Element, u32> {
    mol.formula().iter().collect()
}

fn molecular_weight(mol: &Molecule) -> f64 {
    mol.formula().weight()
}

/// Returns the atoms that can be reached from `start`, in breadth-first
/// order.
fn walk(mol: &Molecule, start: AtomId) -> Vec<AtomId> {
    let mut seen = vec![start];
    let mut queue = VecDeque::from([start]);
    while let Some(id) = queue.pop_front() {
        for next in mol.atom(id).neighbours() {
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
    assert_eq!(implicit.bonds().len(), 0);

    assert_eq!(formula(&explicit), h2o);
    assert_eq!(formula(&implicit), h2o);
    assert!((molecular_weight(&explicit) - 18.015).abs() < 0.001);
}

#[test]
fn water_oxygen_is_bonded_to_both_hydrogens() {
    let mol = water_explicit();
    let oxygen = mol.atoms().find(|a| a.is(Element::Oxygen)).unwrap();
    assert_eq!(oxygen.degree(), 2);
    assert_eq!(oxygen.bond_sum(), 2);
    assert!(
        oxygen
            .bonds()
            .all(|(bond, atom)| atom.is(Element::Hydrogen) && bond.order() == BondOrder::Single)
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
    // The hydrogens are set by hand. Check that they agree with the valence
    // table.
    let (mol, _) = glycine();
    for atom in mol.atoms() {
        let total = atom.bond_sum() + atom.hydrogens.unwrap();
        assert!(
            atom.element().unwrap().normal_valences().contains(&total),
            "{:?} has valence {total}",
            atom.element().unwrap()
        );
    }
}

#[test]
fn glycine_hydrogens_are_inferred_from_the_skeleton() {
    // Inference on the same skeleton with unknown hydrogen counts gives
    // the counts that `glycine()` sets by hand.
    let (expected, _) = glycine();
    let mut b = MoleculeBuilder::new();
    for atom in expected.atoms() {
        b.add_atom(atom.element().unwrap());
    }
    for bond in expected.bonds() {
        let (x, y) = bond.atoms();
        b.add_bond(x, y, bond.order()).unwrap();
    }
    let inferred = b.build(Hydrogens::AsStated).unwrap();
    assert!(inferred.atoms().all(|a| a.hydrogens.is_none()));
    assert_eq!(inferred.infer_hydrogens(), expected);
}

#[test]
fn water_with_explicit_hydrogen_atoms_gets_no_more() {
    let mol = water_explicit().infer_hydrogens();
    let oxygen = mol.atoms().find(|a| a.is(Element::Oxygen)).unwrap();
    assert_eq!(oxygen.hydrogens, Some(0));
    // Each hydrogen atom has one bond, so it gets no implicit hydrogens.
    assert!(mol.atoms().all(|a| a.hydrogens == Some(0)));
    assert_eq!(formula(&mol)[&Element::Hydrogen], 2);
}

#[test]
fn glycine_backbone_bonds() {
    let (mol, g) = glycine();

    let carboxyl = mol.atom(g.carboxyl_c);
    assert_eq!(carboxyl.degree(), 3);
    assert_eq!(carboxyl.bond_sum(), 4);

    // The carbonyl oxygen has a double bond. The hydroxyl has a single bond.
    let order_to = |id| {
        carboxyl
            .bonds()
            .find(|(_, atom)| atom.id() == id)
            .map(|(bond, _)| bond.order())
    };
    assert_eq!(order_to(g.carbonyl_o), Some(BondOrder::Double));
    assert_eq!(order_to(g.hydroxyl_o), Some(BondOrder::Single));
    assert_eq!(order_to(g.amine_n), None, "N is on the alpha carbon");

    let alpha_neighbours: Vec<_> = mol
        .atom(g.alpha_c)
        .neighbours()
        .map(|atom| atom.element().unwrap())
        .collect();
    assert_eq!(alpha_neighbours, [Element::Nitrogen, Element::Carbon]);
}

#[test]
fn walking_glycine_from_the_nitrogen_reaches_every_atom() {
    let (mol, g) = glycine();
    let order = walk(&mol, g.amine_n);
    assert_eq!(order.len(), mol.len());
    // Breadth-first order along the chain: N, alpha C, carboxyl C, then the
    // two oxygens.
    assert_eq!(&order[..3], [g.amine_n, g.alpha_c, g.carboxyl_c]);
}

#[test]
fn cyclohexane_is_one_ring() {
    let mol = cyclohexane();
    assert_eq!(walk(&mol, mol.atoms().next().unwrap().id()).len(), 6);
    assert!(mol.atoms().all(|a| a.degree() == 2));
    // The cycle rank of a connected graph is bonds - atoms + 1.
    assert_eq!(mol.bonds().len() + 1 - mol.len(), 1);
    assert_eq!(
        formula(&mol),
        BTreeMap::from([(Element::Hydrogen, 12), (Element::Carbon, 6)])
    );
}

/// Methanol with its hydrogens as atoms of their own. Returns the molecule,
/// the carbon and the oxygen.
fn methanol_explicit() -> (Molecule, AtomId, AtomId) {
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(with_h(Element::Carbon, 0));
    let o = b.add_atom(with_h(Element::Oxygen, 0));
    b.add_bond(c, o, BondOrder::Single).unwrap();
    for heavy in [c, c, c, o] {
        let h = b.add_atom(with_h(Element::Hydrogen, 0));
        b.add_bond(heavy, h, BondOrder::Single).unwrap();
    }
    (b.build(Hydrogens::AsStated).unwrap(), c, o)
}

#[test]
fn heavy_neighbours_leave_out_hydrogen_atoms() {
    let (mol, c, o) = methanol_explicit();
    let heavy = |id| -> Vec<AtomId> { mol.atom(id).heavy_neighbours().map(|a| a.id()).collect() };
    assert_eq!(heavy(c), [o]);
    assert_eq!(heavy(o), [c]);
    assert_eq!(mol.atom(c).neighbours().count(), 4);
}

#[test]
fn the_formula_of_an_ion_keeps_its_charge() {
    // Acetate, CH3-C(=O)-O⁻.
    let mut b = MoleculeBuilder::new();
    let methyl = b.add_atom(with_h(Element::Carbon, 3));
    let carboxyl = b.add_atom(with_h(Element::Carbon, 0));
    let carbonyl = b.add_atom(with_h(Element::Oxygen, 0));
    let oxide = b.add_atom(Atom {
        charge: -1,
        ..with_h(Element::Oxygen, 0)
    });
    b.add_bond(methyl, carboxyl, BondOrder::Single).unwrap();
    b.add_bond(carboxyl, carbonyl, BondOrder::Double).unwrap();
    b.add_bond(carboxyl, oxide, BondOrder::Single).unwrap();
    let formula = b.build(Hydrogens::AsStated).unwrap().formula();
    // The written formula does not show the charge.
    assert_eq!(formula.to_string(), "C2H3O2");
    assert_eq!(formula.charge(), -1);
}

/// The skeleton of methanol, C-O, with unknown hydrogen counts.
fn methanol_skeleton() -> Molecule {
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Element::Carbon);
    let o = b.add_atom(Element::Oxygen);
    b.add_bond(c, o, BondOrder::Single).unwrap();
    b.build(Hydrogens::AsStated).unwrap()
}

#[test]
fn an_unknown_hydrogen_count_adds_no_hydrogens_to_the_formula() {
    let skeleton = methanol_skeleton();
    assert!(skeleton.atoms().all(|a| a.hydrogens.is_none()));
    assert_eq!(skeleton.formula().to_string(), "CO");
}

#[test]
fn functions_that_need_hydrogen_counts_refuse_unknown_counts() {
    let skeleton = methanol_skeleton();
    assert!(skeleton.check_hydrogens().is_err());
    assert!(skeleton.possible_stereo().is_err());
    assert!(skeleton.effective_stereo().is_err());
    assert!(skeleton.canonical_ranking().is_err());
    assert!(skeleton.canonical_form().is_err());
    let methanol = skeleton.infer_hydrogens();
    assert!(methanol.check_hydrogens().is_ok());
    assert!(methanol.canonical_ranking().is_ok());
}

#[test]
fn an_unknown_hydrogen_count_matches_only_an_unknown_count() {
    let skeleton = methanol_skeleton();
    assert!(skeleton.is_same_molecule(&methanol_skeleton()));
    assert!(!skeleton.is_same_molecule(&methanol_skeleton().infer_hydrogens()));
}

#[test]
fn a_wildcard_gets_no_inferred_hydrogens() {
    let mut b = MoleculeBuilder::new();
    let star = b.add_atom(Atom {
        hydrogens: None,
        ..Atom::wildcard()
    });
    let carbon = b.add_atom(Element::Carbon);
    b.add_bond(star, carbon, BondOrder::Single).unwrap();
    let molecule = b.build(Hydrogens::Infer).unwrap();
    assert_eq!(molecule.atom(star).hydrogens, Some(0));
    assert_eq!(molecule.atom(carbon).hydrogens, Some(3));
    assert_eq!(molecule.atom(star).lone_pairs(), None);
    assert_eq!(molecule.atom(star).hybridisation(), None);
}

#[test]
fn a_formula_does_not_count_a_wildcard() {
    let mut b = MoleculeBuilder::new();
    let star = b.add_atom(Atom::wildcard());
    let oxygen = b.add_atom(Element::Oxygen);
    b.add_bond(star, oxygen, BondOrder::Single).unwrap();
    let molecule = b.build(Hydrogens::Infer).unwrap();
    assert_eq!(molecule.formula().to_string(), "HO*");
    assert_eq!(molecule.formula().wildcards(), 1);
}
