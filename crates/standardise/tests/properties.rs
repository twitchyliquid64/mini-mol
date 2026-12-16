//! Tests of properties that every operation has, on the inputs of the
//! RDKit table.

mod common;

use common::{apply, parse, rows};
use mm_core::{Hydrogens, MoleculeBuilder};
use mm_parse::smiles;
use mm_standardise::{StandardiseOptions, largest_fragment, remove_fragments};

/// An input for which `cleanup` and `fragment_parent` give a different
/// molecule when they are applied again. `Cleanup` of RDKit does the same.
///
/// The metal disconnection gives a propyl anion, and a ketone with two
/// alpha carbons gives it a proton. The anion of the ketone then matches a
/// weaker acid of the list than the other alpha carbon does. Each new
/// application moves the proton from one alpha carbon to the other.
const MOVES_AGAIN: &str = "CCCCCCCCCCCCCCCCCC(=O)CC(=C)C(=O)O[V](=O)(OC(C)C)C(C)C";

#[test]
fn every_operation_is_idempotent() {
    let moves_again = |operation: &str, input: &str| {
        input == MOVES_AGAIN && matches!(operation, "cleanup" | "fragment_parent")
    };
    for (operation, input, _) in
        rows().filter(|&(operation, input, _)| !moves_again(operation, input))
    {
        let once = apply(operation, &parse(input));
        let twice = apply(operation, &once);
        assert!(
            twice.is_same_molecule(&once),
            "{operation} {input}: {} then {}",
            smiles::write(&once),
            smiles::write(&twice)
        );
    }
}

#[test]
fn every_operation_gives_the_same_molecule_for_a_renumbered_input() {
    for (operation, input, _) in rows() {
        let molecule = parse(input);
        // The canonical form has the same atoms in another order.
        let renumbered = molecule.canonical_form().into_checked();
        let expected = apply(operation, &molecule);
        let got = apply(operation, &renumbered);
        assert!(
            got.is_same_molecule(&expected),
            "{operation} {input}: {} and {}",
            smiles::write(&expected),
            smiles::write(&got)
        );
    }
}

#[test]
fn hydrogen_atoms_and_hydrogen_counts_give_the_same_result() {
    let counts = parse("[NH4+].CC(=O)[O-]");
    let atoms = parse("[H][N+]([H])([H])[H].[H]C([H])([H])C(=O)[O-]");
    let expected = parse("CC(=O)[O-]");
    for molecule in [&counts, &atoms] {
        let kept = remove_fragments(molecule);
        assert_eq!(kept.len(), 4);
        assert!(kept.is_same_molecule(&expected));
        let largest = largest_fragment(molecule, StandardiseOptions::default());
        assert_eq!(largest.len(), 4);
        assert!(largest.is_same_molecule(&expected));
    }
}

#[test]
fn an_empty_molecule_gives_an_empty_molecule() {
    let empty = MoleculeBuilder::new()
        .build_checked(Hydrogens::AsStated)
        .unwrap();
    assert!(remove_fragments(&empty).is_empty());
    let largest = largest_fragment(&empty, StandardiseOptions::default());
    assert!(largest.is_empty());
}
