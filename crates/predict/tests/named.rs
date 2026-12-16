//! Tests of the table of named reactions: each retrosynthetic transform
//! and its forward rule give each other's molecules back. The textbook
//! reactions with no retrosynthetic transform are in `cases.rs`.

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_predict::{Flask, NAMED_REACTIONS, NamedReaction, PredictOptions, RuleSet, predict};

/// Each named reaction with a retrosynthetic transform, an example
/// product, and the usual reactants of that product.
const CASES: &[(&str, &str, &str)] = &[
    ("amide coupling", "CC(=O)NCc1ccccc1", "CC(=O)O.NCc1ccccc1"),
    ("Steglich esterification", "CC(=O)OCC", "CC(=O)O.CCO"),
    (
        "sulfonamide formation",
        "Cc1ccc(S(=O)(=O)NC)cc1",
        "CN.Cc1ccc(S(=O)(=O)Cl)cc1",
    ),
    (
        "Suzuki coupling",
        "c1ccc(-c2ccncc2)cc1",
        "Brc1ccccc1.OB(O)c1ccncc1",
    ),
    ("Sonogashira coupling", "C(#Cc1ccccc1)C", "C#CC.Ic1ccccc1"),
    (
        "Buchwald–Hartwig amination",
        "c1ccc(N2CCOCC2)cc1",
        "Brc1ccccc1.C1COCCN1",
    ),
    ("reductive amination", "CN(C)Cc1ccccc1", "CNC.O=Cc1ccccc1"),
    (
        "Williamson ether synthesis",
        "c1ccccc1OCC",
        "CCBr.Oc1ccccc1",
    ),
    (
        "CuAAC click reaction",
        "Cn1cc(-c2ccccc2)nn1",
        "C#Cc1ccccc1.CN=[N+]=[N-]",
    ),
    ("ester hydrolysis", "CC(=O)O", "COC(C)=O"),
    ("Boc deprotection", "NCc1ccccc1", "CC(C)(C)OC(=O)NCc1ccccc1"),
    ("carbonyl reduction", "CC(O)c1ccccc1", "CC(=O)c1ccccc1"),
    ("nitro reduction", "Nc1ccccc1", "O=[N+]([O-])c1ccccc1"),
];

fn named(name: &str) -> &'static NamedReaction {
    NAMED_REACTIONS
        .iter()
        .find(|named| named.name == name)
        .unwrap()
}

fn molecules(input: &str) -> Vec<CheckedMolecule> {
    input
        .split('.')
        .map(|part| smiles::molecule(part).unwrap())
        .collect()
}

/// Returns the sorted canonical SMILES of `molecules`, joined with dots.
fn key<'a>(molecules: impl IntoIterator<Item = &'a CheckedMolecule>) -> String {
    let mut keys: Vec<String> = molecules.into_iter().map(smiles::write_canonical).collect();
    keys.sort();
    keys.join(".")
}

#[test]
fn each_named_reaction_has_a_case() {
    let routed: Vec<&NamedReaction> = NAMED_REACTIONS
        .iter()
        .filter(|named| named.retro.is_some())
        .collect();
    assert_eq!(CASES.len(), routed.len());
    for named in routed {
        assert!(
            CASES.iter().any(|case| case.0 == named.name),
            "{}",
            named.name
        );
    }
}

#[test]
fn each_retrosynthetic_transform_gives_the_usual_reactants() {
    for &(name, product, reactants) in CASES {
        let product = smiles::molecule(product).unwrap();
        let found: Vec<String> = named(name)
            .retro_transform()
            .unwrap()
            .run(&[&product])
            .unwrap()
            .map(|outcome| key(outcome.reaction().products().iter().map(|s| s.molecule())))
            .collect();
        let expected = key(&molecules(reactants));
        assert!(found.contains(&expected), "{name}: {found:?}");
    }
}

#[test]
fn each_forward_rule_gives_the_product_back() {
    for &(name, product, reactants) in CASES {
        let reactants = molecules(reactants);
        let refs: Vec<&CheckedMolecule> = reactants.iter().collect();
        let found: Vec<String> = named(name)
            .rule()
            .forward()
            .run_unordered(&refs)
            .map(|outcome| key(outcome.reaction().products().iter().map(|s| s.molecule())))
            .collect();
        let expected = key(&molecules(product));
        assert!(found.contains(&expected), "{name}: {found:?}");
    }
}

/// Returns the canonical products that `predict` gives for `reactants`
/// with the drawn reagents of `named`, or with no reagents.
fn predicted(named: &NamedReaction, reactants: &str, with_reagents: bool) -> Vec<String> {
    let reactants = molecules(reactants);
    let refs: Vec<&CheckedMolecule> = reactants.iter().collect();
    let reagents: Vec<CheckedMolecule> = named
        .reagents
        .iter()
        .filter(|_| with_reagents)
        .filter_map(|reagent| reagent.smiles)
        .map(|input| smiles::molecule(input).unwrap())
        .collect();
    let reagent_refs: Vec<&CheckedMolecule> = reagents.iter().collect();
    let flask = Flask {
        molecules: &refs,
        reagents: &reagent_refs,
        conditions: Default::default(),
    };
    predict(
        &flask,
        &RuleSet::standard(),
        PredictOptions { min_share: 0.0 },
    )
    .iter()
    .map(|p| key(p.reaction.products().iter().map(|s| s.molecule())))
    .collect()
}

#[test]
fn the_usual_reagents_give_the_product() {
    for &(name, product, reactants) in CASES {
        let found = predicted(named(name), reactants, true);
        let expected = key(&molecules(product));
        assert!(found.contains(&expected), "{name}: {found:?}");
    }
}

#[test]
fn a_rule_that_needs_a_reagent_does_not_run_without_it() {
    for &(name, product, reactants) in CASES {
        let named = named(name);
        if named.needs.is_empty() {
            continue;
        }
        let found = predicted(named, reactants, false);
        let expected = key(&molecules(product));
        assert!(!found.contains(&expected), "{name}: {found:?}");
    }
}

#[test]
fn each_reagent_with_a_smiles_is_a_molecule() {
    for named in NAMED_REACTIONS {
        for reagent in named.reagents {
            if let Some(input) = reagent.smiles {
                assert!(smiles::molecule(input).is_ok(), "{}", reagent.name);
            }
        }
    }
}
