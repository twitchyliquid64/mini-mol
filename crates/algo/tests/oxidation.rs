//! `oxidation_states`, on molecules read from SMILES.

use mm_algo::oxidation_states;
use mm_core::{Hydrogens, MoleculeBuilder};
use mm_parse::smiles;

/// The oxidation state of each atom of `input`, in order of atom id.
fn states(input: &str) -> Vec<i8> {
    let mol = smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule();
    oxidation_states(&mol)
        .unwrap()
        .iter()
        .map(|(_, state)| *state)
        .collect()
}

#[test]
fn carbon_in_its_common_oxidation_states() {
    for (input, expected) in [
        // Methane, methanol, formaldehyde, formic acid, carbon dioxide.
        ("C", vec![-4]),
        ("CO", vec![-2, -2]),
        ("C=O", vec![0, -2]),
        ("OC=O", vec![-2, 2, -2]),
        ("O=C=O", vec![-2, 4, -2]),
        // Acetic acid.
        ("CC(=O)O", vec![-3, 3, -2, -2]),
        // Carbon tetrachloride.
        ("ClC(Cl)(Cl)Cl", vec![-1, 4, -1, -1, -1]),
    ] {
        assert_eq!(states(input), expected, "{input}");
    }
}

#[test]
fn a_bond_between_two_atoms_of_one_element_adds_nothing() {
    // Ethane, hydrogen peroxide, molecular hydrogen.
    assert_eq!(states("CC"), [-3, -3]);
    assert_eq!(states("OO"), [-1, -1]);
    assert_eq!(states("[H][H]"), [0, 0]);
}

#[test]
fn heteroatoms_in_their_common_oxidation_states() {
    for (input, expected) in [
        ("O", vec![-2]),
        ("N", vec![-3]),
        // Sulfate, sulfuric acid and hydrogen sulfide.
        ("[O-]S(=O)(=O)[O-]", vec![-2, 6, -2, -2, -2]),
        ("OS(=O)(=O)O", vec![-2, 6, -2, -2, -2]),
        ("S", vec![-2]),
        // Dimethyl sulfoxide.
        ("CS(C)=O", vec![-2, 0, -2, -2]),
        // Nitric acid, in its charged and its uncharged form.
        ("O[N+](=O)[O-]", vec![-2, 5, -2, -2]),
        ("ON(=O)=O", vec![-2, 5, -2, -2]),
        // Phosphine. Hydrogen (2.20) is more electronegative than phosphorus
        // (2.19), so phosphorus is +3. The rule that hydrogen is +1 with a
        // nonmetal gives -3.
        ("P", vec![3]),
        // Borane and sodium hydride.
        ("B", vec![3]),
        ("[NaH]", vec![1]),
        // Ions with no bond.
        ("[Na+]", vec![1]),
        ("[Cl-]", vec![-1]),
        ("[Fe+3]", vec![3]),
    ] {
        assert_eq!(states(input), expected, "{input}");
    }
}

#[test]
fn an_explicit_hydrogen_atom_gives_the_same_result_as_an_implicit_one() {
    assert_eq!(states("[H]C([H])([H])[H]"), [1, -4, 1, 1, 1]);
    assert_eq!(states("[H]O[H]"), [1, -2, 1]);
}

#[test]
fn the_states_of_a_neutral_molecule_add_up_to_zero() {
    for input in [
        "CC(=O)Oc1ccccc1C(=O)O",
        "c1ccncc1",
        "CS(=O)(=O)N",
        "NC(N)=O",
    ] {
        let with_hydrogens: i32 = states(input).iter().map(|&s| i32::from(s)).sum();
        let mol = smiles::parse(input).unwrap().into_molecule();
        let hydrogens: i32 = mol
            .atoms()
            .map(|atom| i32::from(atom.hydrogens.unwrap()))
            .sum();
        // Each implicit hydrogen is +1, and is not in the map.
        assert_eq!(with_hydrogens + hydrogens, 0, "{input}");
    }
}

#[test]
fn an_unknown_hydrogen_count_is_an_error() {
    let mut b = MoleculeBuilder::new();
    b.add_atom(mm_core::Element::Carbon);
    let mol = b.build(Hydrogens::AsStated).unwrap();
    assert!(oxidation_states(&mol).is_err());
}
