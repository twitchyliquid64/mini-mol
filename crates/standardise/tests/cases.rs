//! Tests of single cases that the RDKit table does not cover.

mod common;

use common::parse;
use mm_parse::smiles;
use mm_standardise::{
    FragmentSize, StandardiseOptions, canonical_tautomer, largest_fragment, normalise,
    super_parent, tautomer_score, tautomers,
};

#[test]
fn heavy_atoms_select_the_component_with_more_heavy_atoms() {
    // Pentane has 5 heavy atoms and 17 atoms. Oxalic acid has 6 heavy
    // atoms and 8 atoms.
    let molecule = parse("CCCCC.OC(=O)C(=O)O");
    let all = largest_fragment(&molecule, StandardiseOptions::default()).unwrap();
    assert!(
        all.is_same_molecule(&parse("CCCCC")),
        "{}",
        smiles::write(&all)
    );
    let heavy = StandardiseOptions {
        fragment_size: FragmentSize::HeavyAtoms,
        ..StandardiseOptions::default()
    };
    let heavy = largest_fragment(&molecule, heavy).unwrap();
    assert!(
        heavy.is_same_molecule(&parse("OC(=O)C(=O)O")),
        "{}",
        smiles::write(&heavy)
    );
}

#[test]
fn the_super_parent_of_a_zwitterion_with_hydrogen_atoms_is_the_neutral_molecule() {
    let glycine = parse("[H][N+]([H])([H])C([H])([H])C(=O)[O-]");
    let parent = super_parent(&glycine, StandardiseOptions::default()).unwrap();
    assert!(
        parent.is_same_molecule(&parse("NCC(=O)O")),
        "{}",
        smiles::write(&parent)
    );
}

#[test]
fn the_canonical_tautomer_of_a_molecule_with_hydrogen_atoms_is_the_pyridone() {
    let hydroxypyridine = parse("[H]Oc1c([H])c([H])c([H])c([H])n1");
    let canonical = canonical_tautomer(&hydroxypyridine, StandardiseOptions::default()).unwrap();
    assert!(
        canonical.is_same_molecule(&parse("O=c1cccc[nH]1")),
        "{}",
        smiles::write(&canonical)
    );
}

#[test]
fn each_score_belongs_to_the_tautomer_at_the_same_position() {
    let found = tautomers(&parse("Oc1ccccn1"), StandardiseOptions::default()).unwrap();
    assert_eq!(found.scores().len(), found.molecules().len());
    for (tautomer, &score) in found.molecules().iter().zip(found.scores()) {
        assert_eq!(tautomer_score(tautomer).unwrap(), score);
    }
    let highest = found.scores().iter().max().unwrap();
    assert_eq!(tautomer_score(found.canonical()).unwrap(), *highest);
}

#[test]
fn the_super_parent_of_a_deuterated_molecule_has_no_deuterium() {
    let deuterated = parse("[2H]C([2H])([2H])Oc1ccccc1");
    let parent = super_parent(&deuterated, StandardiseOptions::default()).unwrap();
    assert!(
        parent.is_same_molecule(&parse("COc1ccccc1")),
        "{}",
        smiles::write(&parent)
    );
}

#[test]
fn normalise_changes_each_component() {
    // The nitro group and the sulfone are in different components.
    let molecule = parse("CN(=O)=O.C[S+2]([O-])([O-])C");
    let normal = normalise(&molecule, StandardiseOptions::default()).unwrap();
    assert!(
        normal.is_same_molecule(&parse("C[N+](=O)[O-].CS(C)(=O)=O")),
        "{}",
        smiles::write(&normal)
    );
    // The components keep the order of their atoms.
    let symbols: Vec<&str> = normal.atoms().map(|atom| atom.symbol()).collect();
    assert_eq!(symbols, ["C", "N", "O", "O", "C", "S", "O", "O", "C"]);
}

#[test]
fn normalise_keeps_an_aromatic_ring_aromatic() {
    // The rule moves the charges out of the ring. The ring needs a new
    // Kekulé form to stay aromatic.
    let molecule = parse("[n-]1c(=[N+](C)C)cccc1");
    let normal = normalise(&molecule, StandardiseOptions::default()).unwrap();
    assert_eq!(
        smiles::write_canonical(normal.as_checked().unwrap()),
        smiles::write_canonical(&smiles::molecule("CN(C)c1ccccn1").unwrap())
    );
}
