//! Tests of the table of named reactions: each retrosynthetic transform
//! and its forward rule give each other's molecules back. The textbook
//! reactions with no retrosynthetic transform are in `cases.rs`.

use std::collections::HashSet;

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_predict::{
    Flask, NAMED_REACTIONS, NamedReaction, PredictOptions, Rule, RuleSet, Share, predict,
};
use mm_rxn::Species;

/// Each named reaction with a retrosynthetic transform, an example
/// product, and the usual reactants of that product. A reaction has one
/// case for each of its retrosynthetic templates, in the same order.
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
    (
        "Williamson ether synthesis from an alcohol",
        "C1CCCCC1OCc1ccccc1",
        "BrCc1ccccc1.OC1CCCCC1",
    ),
    (
        "Williamson ether synthesis from an alcohol",
        "COCCc1ccccc1",
        "CI.OCCc1ccccc1",
    ),
    ("Mitsunobu reaction", "CC(C)Oc1ccccc1", "CC(C)O.Oc1ccccc1"),
    (
        "Mitsunobu reaction",
        "CCCN1C(=O)c2ccccc2C1=O",
        "CCCO.O=C1NC(=O)c2ccccc12",
    ),
    (
        "Wittig reaction",
        "C=C1CCCCC1",
        "O=C1CCCCC1.C[P+](c1ccccc1)(c1ccccc1)c1ccccc1",
    ),
    (
        "Wittig reaction",
        "CC=C1CCCCC1",
        "O=C1CCCCC1.CC[P+](c1ccccc1)(c1ccccc1)c1ccccc1",
    ),
    (
        "Horner–Wadsworth–Emmons reaction",
        "COC(=O)/C=C/C(C)C",
        "CC(C)C=O.CCOP(=O)(CC(=O)OC)OCC",
    ),
    (
        "Heck reaction",
        "COC(=O)/C=C/c1ccccc1",
        "Brc1ccccc1.C=CC(=O)OC",
    ),
    (
        "phosphonium salt formation",
        "CC[P+](c1ccccc1)(c1ccccc1)c1ccccc1",
        "CCBr.P(c1ccccc1)(c1ccccc1)c1ccccc1",
    ),
    (
        "phosphonium salt formation",
        "C[P+](c1ccccc1)(c1ccccc1)c1ccccc1",
        "CI.P(c1ccccc1)(c1ccccc1)c1ccccc1",
    ),
    (
        "phthalimide cleavage",
        "NCCc1ccccc1",
        "O=C1c2ccccc2C(=O)N1CCc1ccccc1",
    ),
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

/// Returns the canonical SMILES of the main product: the first product.
/// The other products are by-products, such as water.
fn main_product(products: &[Species]) -> String {
    smiles::write_canonical(products[0].molecule())
}

#[test]
fn each_retrosynthetic_template_has_a_case() {
    for named in NAMED_REACTIONS {
        let cases: Vec<_> = CASES.iter().filter(|case| case.0 == named.name).collect();
        assert_eq!(cases.len(), named.retro.len(), "{}", named.name);
        for (transform, (name, product, _)) in named.retro_transforms().zip(cases) {
            let product = smiles::molecule(product).unwrap();
            assert!(
                transform.run(&[&product]).unwrap().next().is_some(),
                "{name}"
            );
        }
    }
}

#[test]
fn each_retrosynthetic_transform_gives_the_usual_reactants() {
    for &(name, product, reactants) in CASES {
        let product = smiles::molecule(product).unwrap();
        let found: Vec<String> = named(name)
            .retro_transforms()
            .flat_map(|transform| {
                transform
                    .run(&[&product])
                    .unwrap()
                    .map(|outcome| key(outcome.reaction().products().iter().map(|s| s.molecule())))
                    .collect::<Vec<_>>()
            })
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
            .map(|outcome| main_product(outcome.reaction().products()))
            .collect();
        let expected = key(&molecules(product));
        assert!(found.contains(&expected), "{name}: {found:?}");
    }
}

/// Returns the canonical products that `predict` gives for `reactants`
/// with the drawn reagents of `named`, or with no reagents.
fn predicted(named: &NamedReaction, reactants: &str, with_reagents: bool) -> Vec<String> {
    let reactants = molecules(reactants);
    let reagents: Vec<CheckedMolecule> = named
        .reagents
        .iter()
        .filter(|_| with_reagents)
        .filter_map(|reagent| reagent.smiles)
        .map(|input| smiles::molecule(input).unwrap())
        .collect();
    let flask = Flask::new(&reactants, &reagents);
    predict(
        &flask,
        RuleSet::standard(),
        PredictOptions {
            min_share: Share::ZERO,
        },
    )
    .predictions
    .iter()
    .map(|p| main_product(p.reaction.products()))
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
fn each_usual_solvent_is_in_the_table_of_solvents() {
    for named in NAMED_REACTIONS {
        // `usual_solvent` panics if the name is not in the table.
        assert_eq!(named.usual_solvent().is_some(), named.solvent.is_some());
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

#[test]
fn each_forward_template_states_every_product() {
    // Each atom of a reactant template has a class that is in a product
    // template, so no atom of a molecule is lost: a leaving group is a
    // product, such as the water of an amide coupling.
    for rule in RuleSet::standard().iter().filter_map(Rule::as_template) {
        let forward = rule.forward();
        let in_products: HashSet<u32> = forward
            .products()
            .iter()
            .flat_map(|template| {
                template
                    .atoms()
                    .filter_map(|atom| template.atom_class(atom))
                    .collect::<Vec<_>>()
            })
            .collect();
        for template in forward.reactants() {
            for atom in template.atoms() {
                assert!(
                    template
                        .atom_class(atom)
                        .is_some_and(|class| in_products.contains(&class)),
                    "{}: an atom of a reactant template is not in a product",
                    rule.name()
                );
            }
        }
    }
}
