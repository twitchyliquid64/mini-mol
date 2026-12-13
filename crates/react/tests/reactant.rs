//! `Reactant::new` and the results that it keeps.

use mm_core::{BondOrder, Element, Hydrogens, MoleculeBuilder};
use mm_parse::smiles;
use mm_react::{Reactant, reactive_sites};

#[test]
fn unknown_hydrogen_counts_are_an_error() {
    // C–O can be methanol, half of dimethyl ether or a methoxide. The
    // hydrogen counts decide which.
    let mut b = MoleculeBuilder::new();
    let carbon = b.add_atom(Element::Carbon);
    let oxygen = b.add_atom(Element::Oxygen);
    b.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
    let skeleton = b.clone().build(Hydrogens::AsStated).unwrap();
    assert_eq!(
        Reactant::new(&skeleton).unwrap_err().atoms(),
        [carbon, oxygen]
    );

    let methanol = b.build(Hydrogens::Infer).unwrap();
    assert!(!reactive_sites(&Reactant::new(&methanol).unwrap()).is_empty());
}

#[test]
fn the_shared_results_describe_the_molecule() {
    let mol = smiles::parse("C=CC(=O)O").unwrap().into_molecule();
    let reactant = Reactant::new(&mol).unwrap();
    assert!(std::ptr::eq(reactant.molecule(), &mol));
    assert_eq!(reactant.pi_systems().len(), 1);
    assert_eq!(reactant.groups().len(), 2);
    assert_eq!(reactant.symmetry().ranks().len(), mol.len());
}
