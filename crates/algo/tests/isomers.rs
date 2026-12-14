//! `relation` and `is_meso`, on molecules read from SMILES.

use mm_algo::{CentreLabel, Relation, cip_labels, is_meso, relation};
use mm_core::{Hydrogens, Molecule, MoleculeBuilder};
use mm_parse::smiles;

use Relation::*;

fn read(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

fn related(a: &str, b: &str) -> Relation {
    relation(&read(a), &read(b)).unwrap()
}

/// (2R,3R)-tartaric acid, written in two atom orders.
const RR: &str = "OC(=O)[C@H](O)[C@@H](O)C(=O)O";
const RR_AGAIN: &str = "O[C@@H](C(=O)O)[C@@H](O)C(=O)O";
/// (2S,3S)-tartaric acid.
const SS: &str = "OC(=O)[C@@H](O)[C@H](O)C(=O)O";
/// Meso-tartaric acid, (2R,3S), written in two atom orders.
const MESO: &str = "OC(=O)[C@@H](O)[C@@H](O)C(=O)O";
const MESO_AGAIN: &str = "O[C@H](C(=O)O)[C@@H](O)C(=O)O";

#[test]
fn the_tartaric_acids_have_the_expected_labels() {
    let labels = |input: &str| -> Vec<CentreLabel> {
        let mol = read(input);
        let labels = cip_labels(&mol).unwrap();
        mol.atoms()
            .filter_map(|atom| labels.centre(atom.id()))
            .collect()
    };
    assert_eq!(labels(RR), [CentreLabel::R, CentreLabel::R]);
    assert_eq!(labels(RR_AGAIN), [CentreLabel::R, CentreLabel::R]);
    assert_eq!(labels(SS), [CentreLabel::S, CentreLabel::S]);
    let mut meso = labels(MESO);
    meso.sort_by_key(|label| label.to_string());
    assert_eq!(meso, [CentreLabel::R, CentreLabel::S]);
}

#[test]
fn tartaric_acids() {
    assert_eq!(related(RR, RR_AGAIN), Identical);
    assert_eq!(related(RR, SS), Enantiomers);
    assert_eq!(related(RR, MESO), Diastereomers);
    assert_eq!(related(SS, MESO), Diastereomers);
    assert_eq!(related(MESO, MESO_AGAIN), Identical);
}

#[test]
fn meso_tartaric_acid_is_meso() {
    assert!(is_meso(&read(MESO)).unwrap());
    assert!(is_meso(&read(MESO_AGAIN)).unwrap());
    assert!(!is_meso(&read(RR)).unwrap());
    assert!(!is_meso(&read(SS)).unwrap());
    // With no stated centre, the molecule is not meso.
    assert!(!is_meso(&read("OC(=O)C(O)C(O)C(=O)O")).unwrap());
}

#[test]
fn cis_1_2_dimethylcyclohexane_is_meso_and_trans_is_not() {
    // The cis isomer is (1R,2S). The trans isomer is (1S,2S).
    let cis = "C[C@H]1CCCC[C@H]1C";
    let trans = "C[C@H]1CCCC[C@@H]1C";
    assert!(is_meso(&read(cis)).unwrap());
    assert!(!is_meso(&read(trans)).unwrap());
    assert_eq!(related(cis, trans), Diastereomers);
}

#[test]
fn a_centre_that_gives_no_stereoisomer_is_not_meso() {
    // The two methyl groups make both configurations the same molecule.
    assert!(!is_meso(&read("C[C@H](C)O")).unwrap());
    assert_eq!(related("C[C@H](C)O", "CC(C)O"), Identical);
    assert_eq!(related("C[C@H](C)O", "C[C@@H](C)O"), Identical);
}

#[test]
fn alanine_enantiomers() {
    assert_eq!(related("N[C@@H](C)C(=O)O", "N[C@H](C)C(=O)O"), Enantiomers);
    assert_eq!(related("N[C@@H](C)C(=O)O", "C[C@H](N)C(=O)O"), Identical);
}

#[test]
fn double_bond_geometry_gives_diastereomers() {
    assert_eq!(related("C/C=C/C", "C/C=C\\C"), Diastereomers);
    assert_eq!(related("C/C=C/C", "C\\C=C\\C"), Identical);
}

#[test]
fn the_mirror_image_keeps_the_geometry_of_a_double_bond() {
    // (R,E) and (S,E) are enantiomers. (R,E) and (S,Z) are diastereomers.
    let r_e = "C/C=C/[C@H](O)CC";
    let s_e = "C/C=C/[C@@H](O)CC";
    let s_z = "C/C=C\\[C@@H](O)CC";
    assert_eq!(related(r_e, s_e), Enantiomers);
    assert_eq!(related(r_e, s_z), Diastereomers);
}

#[test]
fn a_centre_that_is_not_stated_is_compared_as_written() {
    // (R)-lactic acid and lactic acid with no stated centre.
    assert_eq!(related("C[C@@H](O)C(=O)O", "CC(O)C(=O)O"), Diastereomers);
}

#[test]
fn constitutional_isomers() {
    assert_eq!(related("CCCC", "CC(C)C"), ConstitutionalIsomers);
    assert_eq!(related("CCO", "COC"), ConstitutionalIsomers);
    // Tautomers: acetone and its enol.
    assert_eq!(related("CC(C)=O", "CC(O)=C"), ConstitutionalIsomers);
    // A molecule with a stated centre and a molecule with no centre can be
    // constitutional isomers.
    assert_eq!(related("C[C@@H](O)CC", "CCCCO"), ConstitutionalIsomers);
}

#[test]
fn a_different_formula_charge_or_isotope_is_unrelated() {
    assert_eq!(related("CCO", "CO"), Unrelated);
    assert_eq!(related("CC(=O)O", "CC(=O)[O-]"), Unrelated);
    assert_eq!(related("C[NH3+]", "C[NH2+]C"), Unrelated);
    assert_eq!(related("CC", "C[13CH3]"), Unrelated);
}

#[test]
fn the_kekule_form_and_explicit_hydrogens_do_not_matter() {
    assert_eq!(related("c1ccccc1O", "OC1=CC=CC=C1"), Identical);
    assert_eq!(related("[H]C([H])([H])O", "CO"), Identical);
}

#[test]
fn an_unknown_hydrogen_count_is_an_error() {
    let mut b = MoleculeBuilder::new();
    b.add_atom(mm_core::Element::Carbon);
    let unknown = b.build(Hydrogens::AsStated).unwrap();
    assert!(relation(&unknown, &read("C")).is_err());
    assert!(relation(&read("C"), &unknown).is_err());
    assert!(is_meso(&unknown).is_err());
}
