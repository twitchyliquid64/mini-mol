//! The chirality of the carbon of a substitution: an SN2 substitution
//! inverts it, and a substitution through a carbocation removes it.

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_predict::{Flask, PredictOptions, RuleSet, predict};

/// Returns the rule and the canonical SMILES of the main product of the
/// first prediction of the molecules `inputs`.
fn first(inputs: &[&str]) -> (&'static str, String) {
    let molecules: Vec<CheckedMolecule> = inputs
        .iter()
        .map(|input| smiles::molecule(input).unwrap())
        .collect();
    let flask = Flask::new(&molecules, []);
    let predicted = predict(&flask, RuleSet::standard(), PredictOptions::default());
    let first = predicted
        .predictions
        .first()
        .unwrap_or_else(|| panic!("no prediction of {inputs:?}"));
    (
        first.rule,
        smiles::write_canonical(first.reaction.products()[0].molecule()),
    )
}

fn canonical(input: &str) -> String {
    smiles::write_canonical(&smiles::molecule(input).unwrap())
}

#[test]
fn an_sn2_substitution_inverts_its_carbon() {
    // (S)-2-Bromobutane and the hydrosulfide ion give (R)-butane-2-thiol.
    assert_eq!(
        first(&["C[C@H](Br)CC", "[Na+].[SH-]"]),
        ("SN2 substitution", canonical("C[C@@H](S)CC"))
    );
    assert_eq!(
        first(&["C[C@@H](Br)CC", "[Na+].[SH-]"]),
        ("SN2 substitution", canonical("C[C@H](S)CC"))
    );
}

#[test]
fn an_sn2_substitution_keeps_the_other_centres() {
    assert_eq!(
        first(&["BrC[C@H](C)CC", "[Na+].[SH-]"]),
        ("SN2 substitution", canonical("SC[C@H](C)CC"))
    );
}

#[test]
fn an_amine_alkylation_inverts_its_carbon() {
    assert_eq!(
        first(&["C[C@H](Br)CC", "CN"]),
        ("amine alkylation", canonical("C[C@@H](NC)CC"))
    );
}

#[test]
fn phosphorus_tribromide_inverts_the_carbon_of_an_alcohol() {
    assert_eq!(
        first(&["C[C@H](O)CC", "BrP(Br)Br"]),
        (
            "alkyl halide from an alcohol and SOCl2 or PX",
            canonical("C[C@@H](Br)CC")
        )
    );
}

#[test]
fn a_hydrogen_halide_removes_the_chirality_of_the_carbon_of_an_alcohol() {
    assert_eq!(
        first(&["C[C@H](O)CC", "Br"]),
        ("alkyl halide from an alcohol and HX", canonical("CC(Br)CC"))
    );
}

#[test]
fn menthyl_chloride_gives_only_the_alkene_with_an_anti_periplanar_hydrogen() {
    // In menthyl chloride the chlorine is trans to the isopropyl group. The
    // hydrogen on the carbon with the isopropyl group is therefore cis to
    // the chlorine, and an E2 elimination cannot remove it. The product is
    // 2-menthene, which is the less substituted alkene.
    assert_eq!(
        first(&["C[C@@H]1CC[C@H]([C@@H](C1)Cl)C(C)C", "CC[O-].[Na+]"]),
        ("E2 elimination", canonical("CC(C)[C@H]1C=C[C@H](C)CC1"))
    );
}

#[test]
fn neomenthyl_chloride_gives_the_more_substituted_alkene() {
    // In neomenthyl chloride that hydrogen is trans to the chlorine. The
    // main product is 3-menthene, which is the more substituted alkene.
    assert_eq!(
        first(&["C[C@@H]1CC[C@H]([C@H](C1)Cl)C(C)C", "CC[O-].[Na+]"]),
        ("E2 elimination", canonical("CC(C)C1=CC[C@H](C)CC1"))
    );
}
