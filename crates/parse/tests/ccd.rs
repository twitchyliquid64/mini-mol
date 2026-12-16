//! Real components, as downloaded from the RCSB, read into molecules.

use std::collections::BTreeMap;

use mm_core::{BondOrder, Element, Huckel, Molecule};
use mm_parse::{ccd, cif};

const GLY: &str = include_str!("data/GLY.cif");
const HOH: &str = include_str!("data/HOH.cif");
const CL: &str = include_str!("data/CL.cif");
const BNZ: &str = include_str!("data/BNZ.cif");

fn component(input: &str) -> ccd::Component {
    let mut components = ccd::parse(input).unwrap();
    assert_eq!(components.len(), 1);
    components.remove(0)
}

/// Element counts by uppercase symbol, the way `_chem_comp.formula` writes
/// them: every hydrogen in a CCD molecule is an atom of its own.
fn counts(mol: &Molecule) -> BTreeMap<String, u32> {
    let mut counts = BTreeMap::new();
    for atom in mol.atoms() {
        *counts
            .entry(atom.symbol().to_ascii_uppercase())
            .or_default() += 1;
    }
    counts
}

/// `_chem_comp.formula`, such as `"C2 H5 N O2"`, as counts by symbol.
fn stated_formula(input: &str) -> BTreeMap<String, u32> {
    let block = cif::parse(input).unwrap().remove(0);
    let row = block.category("chem_comp").unwrap().rows().next().unwrap();
    let formula = row.get("formula").unwrap().as_text().unwrap();
    formula
        .split_whitespace()
        .map(|term| {
            let split = term
                .find(|c: char| c.is_ascii_digit())
                .unwrap_or(term.len());
            let n = term[split..].parse().unwrap_or(1);
            (term[..split].to_ascii_uppercase(), n)
        })
        .collect()
}

#[test]
fn every_fixture_matches_its_stated_formula() {
    for input in [GLY, HOH, CL, BNZ] {
        let component = component(input);
        assert_eq!(
            counts(component.molecule()),
            stated_formula(input),
            "{}",
            component.id()
        );
    }
}

#[test]
fn glycine() {
    let gly = component(GLY);
    assert_eq!(gly.id(), "GLY");
    assert_eq!(gly.name(), Some("GLYCINE"));

    let mol = gly.molecule();
    assert_eq!(mol.len(), 10);
    assert_eq!(mol.bonds().len(), 9);
    assert!(mol.atoms().all(|a| a.hydrogens == Some(0) && a.charge == 0));

    // Find the carboxyl carbon by its PDB name. It has a double bond to O and
    // a single bond to OXT.
    let c = mol.atom(gly.atom("C").unwrap());
    assert_eq!(c.element().unwrap(), Element::Carbon);
    let mut neighbours: Vec<_> = c
        .bonds()
        .map(|(bond, atom)| (gly.atom_name(atom.id()), bond.order()))
        .collect();
    neighbours.sort();
    assert_eq!(
        neighbours,
        [
            ("CA", BondOrder::Single),
            ("O", BondOrder::Double),
            ("OXT", BondOrder::Single),
        ]
    );

    // Every heavy atom has a normal valence when its hydrogen atoms count.
    for atom in mol.atoms().filter(|a| !a.is(Element::Hydrogen)) {
        assert!(
            atom.element()
                .unwrap()
                .normal_valences()
                .contains(&atom.bond_sum()),
            "{}",
            gly.atom_name(atom.id())
        );
    }
    assert_eq!(gly.atom("NOPE"), None);
}

#[test]
fn water() {
    let hoh = component(HOH);
    let o = hoh.molecule().atom(hoh.atom("O").unwrap());
    assert_eq!(o.degree(), 2);
    assert!(o.neighbours().all(|a| a.is(Element::Hydrogen)));
}

#[test]
fn chloride_is_one_charged_atom_with_no_bonds() {
    // The file gives its single atom as plain items, not as a loop. It has
    // no bond category.
    let cl = component(CL);
    assert_eq!(cl.name(), Some("CHLORIDE ION"));
    let mol = cl.molecule();
    assert_eq!(mol.len(), 1);
    assert_eq!(mol.bonds().len(), 0);
    let atom = mol.atom(cl.atom("CL").unwrap());
    assert_eq!(atom.element().unwrap(), Element::Chlorine);
    assert_eq!(atom.charge, -1);
}

#[test]
fn benzene_is_a_kekule_ring() {
    let bnz = component(BNZ);
    let mol = bnz.molecule();
    let carbons: Vec<_> = mol.atoms().filter(|a| a.is(Element::Carbon)).collect();
    assert_eq!(carbons.len(), 6);
    for c in &carbons {
        // Two ring neighbours and a hydrogen. One of the ring bonds is double.
        assert_eq!(c.degree(), 3);
        assert_eq!(c.bond_sum(), 4);
    }
    let doubles = mol
        .bonds()
        .filter(|b| b.order() == BondOrder::Double)
        .count();
    assert_eq!(doubles, 3);

    // There is one ring. The CCD flags it aromatic, and Hückel's rule agrees.
    let [ring] = mol.rings() else {
        panic!("{} rings", mol.rings().len())
    };
    assert_eq!(ring.len(), 6);
    assert!(ring.is_stated_aromatic());
    assert_eq!(ring.huckel(), Huckel::Aromatic);
    // The C-H bonds are not flagged.
    let aromatic = mol.bonds().filter(|b| b.is_stated_aromatic()).count();
    assert_eq!(aromatic, 6);
}

#[test]
fn arom_bonds_get_a_kekule_form() {
    // Replace the orders `SING` and `DOUB` of the ring bonds of benzene with
    // `AROM`.
    let text = [" DOUB Y ", " SING Y "]
        .iter()
        .fold(BNZ.to_owned(), |text, order| {
            text.replace(order, " AROM Y ")
        });
    assert_eq!(text.matches(" AROM Y ").count(), 6);
    let mol = component(&text).into_molecule();
    let ring: Vec<_> = mol.bonds().filter(|b| b.is_stated_aromatic()).collect();
    assert_eq!(ring.len(), 6);
    let doubles = ring
        .iter()
        .filter(|b| b.order() == BondOrder::Double)
        .count();
    assert_eq!(doubles, 3);
    assert!(
        mol.atoms()
            .all(|a| a.bond_sum() == 4 || a.is(Element::Hydrogen))
    );
}

#[test]
fn several_components_in_one_file() {
    let all = [GLY, HOH, CL, BNZ].concat();
    let ids: Vec<_> = ccd::components(&all)
        .map(|c| c.unwrap().id().to_owned())
        .collect();
    assert_eq!(ids, ["GLY", "HOH", "CL", "BNZ"]);
}

#[test]
fn a_component_names_its_atoms_as_a_numbering() {
    let gly = component(GLY);
    let locants = gly.locants();
    assert_eq!(locants.len(), gly.molecule().len());
    for atom in gly.molecule().atoms() {
        let name = gly.atom_name(atom.id());
        assert_eq!(locants.label(atom.id()), Some(name));
        assert_eq!(locants.atom(name), Some(atom.id()));
    }
    assert_eq!(locants.atom("CA"), gly.atom("CA"));
}

#[test]
fn a_component_marks_its_leaving_atoms() {
    let gly = component(GLY);
    let leaving: Vec<&str> = gly
        .molecule()
        .atoms()
        .filter(|atom| gly.leaves(atom.id()))
        .map(|atom| gly.atom_name(atom.id()))
        .collect();
    // These atoms form the water lost when a peptide bond forms on each side.
    assert_eq!(leaving, ["OXT", "H2", "HXT"]);
    // Water has no leaving atoms.
    let water = component(HOH);
    assert!(
        water
            .molecule()
            .atoms()
            .all(|atom| !water.leaves(atom.id()))
    );
}
