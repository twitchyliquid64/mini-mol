//! Tests of the retrosynthetic steps of the named reactions: the bonds that
//! a template breaks, the bonds that it must not break, the stereo of a
//! step, and routes with more than one reaction. `named.rs` has one product
//! for each template.

mod common;

use common::{canonical, molecule};
use mm_predict::{
    Flask, NamedReaction, NamedSteps, PredictOptions, PredictedCost, RuleSet, predict,
};
use mm_rxn::{Cost, Route, RouteOptions, RouteStep, StepCost, StepSource, Stock};

const WILLIAMSON: &str = "Williamson ether synthesis from an alcohol";
const MITSUNOBU: &str = "Mitsunobu reaction";
const WITTIG: &str = "Wittig reaction";
const HWE: &str = "Horner–Wadsworth–Emmons reaction";
const HECK: &str = "Heck reaction";
const PHOSPHONIUM: &str = "phosphonium salt formation";
const PHTHALIMIDE: &str = "phthalimide cleavage";
const LACTAM: &str = "phthalimide cleavage to a lactam";
const PPH3: &str = "P(c1ccccc1)(c1ccccc1)c1ccccc1";

/// Returns the steps of the named reaction `name` that make `target`.
fn steps(name: &str, target: &str) -> Vec<RouteStep> {
    NamedSteps::new()
        .steps(&molecule(target))
        .into_iter()
        .filter(|step| step.label() == Some(name))
        .collect()
}

/// Returns the sorted canonical SMILES of the reactants of `step`.
fn reactants(step: &RouteStep) -> Vec<String> {
    let mut found: Vec<String> = step
        .reaction
        .reactants()
        .iter()
        .map(|species| species.canonical_smiles())
        .collect();
    found.sort();
    found
}

/// Returns the sorted canonical SMILES of `inputs`.
fn sorted(inputs: &[&str]) -> Vec<String> {
    let mut found: Vec<String> = inputs.iter().map(|input| canonical(input)).collect();
    found.sort();
    found
}

/// Returns the reactants of each step of `name` that makes `target` and that
/// the prediction confirms.
fn confirmed(name: &str, target: &str) -> Vec<Vec<String>> {
    let model = PredictedCost::standard();
    steps(name, target)
        .iter()
        .filter(|step| model.cost(step).is_some())
        .map(reactants)
        .collect()
}

/// Returns the routes to `target` from the molecules of `stock`.
fn routes(target: &str, stock: &[&str]) -> Vec<Route> {
    let stock: Vec<_> = stock.iter().map(|input| molecule(input)).collect();
    mm_rxn::routes_with_cost(
        &molecule(target),
        &NamedSteps::new(),
        &PredictedCost::standard(),
        &Stock::from_molecules(&stock),
        RouteOptions::default(),
    )
}

/// Returns the sorted names of the reactions of `route`.
fn names(route: &Route) -> Vec<&str> {
    let mut found: Vec<&str> = route
        .steps()
        .iter()
        .filter_map(|step| step.label())
        .collect();
    found.sort_unstable();
    found
}

#[test]
fn a_mitsunobu_step_starts_from_the_opposite_enantiomer_of_the_alcohol() {
    for (ether, alcohol) in [
        ("CC[C@H](C)Oc1ccccc1", "CC[C@@H](C)O"),
        ("CC[C@@H](C)Oc1ccccc1", "CC[C@H](C)O"),
    ] {
        assert_eq!(
            confirmed(MITSUNOBU, ether),
            [sorted(&[alcohol, "Oc1ccccc1"])],
            "{ether}"
        );
    }
}

#[test]
fn a_mitsunobu_step_keeps_the_centres_that_do_not_react() {
    assert_eq!(
        confirmed(MITSUNOBU, "C[C@H](F)C[C@H](C)N1C(=O)CCC1=O"),
        [sorted(&["C[C@H](F)C[C@@H](C)O", "O=C1CCC(=O)N1"])]
    );
}

#[test]
fn an_aryl_ether_of_a_primary_alcohol_comes_from_the_williamson_synthesis() {
    assert!(steps(MITSUNOBU, "CCOc1ccccc1").is_empty());
    assert_eq!(
        confirmed("Williamson ether synthesis", "CCOc1ccccc1"),
        [sorted(&["CCBr", "Oc1ccccc1"])]
    );
}

#[test]
fn an_e_alkene_and_an_alkene_with_no_geometry_have_the_same_step() {
    let expected = [sorted(&["O=Cc1ccccc1", "CCOP(=O)(CC(=O)OC)OCC"])];
    assert_eq!(confirmed(HWE, "COC(=O)/C=C/c1ccccc1"), expected);
    assert_eq!(confirmed(HWE, "COC(=O)C=Cc1ccccc1"), expected);
    let expected = [sorted(&["Brc1ccccc1", "C=CC(=O)OC"])];
    assert_eq!(confirmed(HECK, "COC(=O)/C=C/c1ccccc1"), expected);
    assert_eq!(confirmed(HECK, "COC(=O)C=Cc1ccccc1"), expected);
}

#[test]
fn a_z_alkene_has_no_confirmed_step() {
    // Both reactions make the E alkene.
    let target = "COC(=O)/C=C\\c1ccccc1";
    assert!(confirmed(HWE, target).is_empty());
    assert!(confirmed(HECK, target).is_empty());
}

#[test]
fn a_wittig_step_with_an_unknown_geometry_is_not_confirmed() {
    // The rule does not predict E or Z, so it makes only an alkene that
    // states neither.
    assert_eq!(confirmed(WITTIG, "CCC=CC1CCCCC1").len(), 2);
    assert!(confirmed(WITTIG, "CC/C=C/C1CCCCC1").is_empty());
    assert!(confirmed(WITTIG, "CC/C=C\\C1CCCCC1").is_empty());
}

#[test]
fn another_double_bond_of_the_target_keeps_its_geometry() {
    let cation = "C[P+](c1ccccc1)(c1ccccc1)c1ccccc1";
    assert_eq!(
        confirmed(WITTIG, "C=C(C)CC/C=C\\CC"),
        [sorted(&["CC(=O)CC/C=C\\CC", cation])]
    );
}

#[test]
fn a_methyl_ether_comes_from_iodomethane() {
    // Methanol and an alkyl bromide is not a step.
    assert_eq!(confirmed(WILLIAMSON, "COCCCC"), [sorted(&["CI", "CCCCO"])]);
    assert_eq!(
        confirmed(WILLIAMSON, "COC1CCCCC1"),
        [sorted(&["CI", "OC1CCCCC1"])]
    );
}

#[test]
fn a_hindered_ether_has_the_halide_on_the_primary_carbon() {
    assert_eq!(
        confirmed(WILLIAMSON, "CC(C)(C)OCc1ccccc1"),
        [sorted(&["BrCc1ccccc1", "CC(C)(C)O"])]
    );
}

#[test]
fn each_ether_of_a_target_has_its_own_step() {
    assert_eq!(
        confirmed(WILLIAMSON, "COCCCCOC1CCCC1").len(),
        2,
        "iodomethane, and the bromide of the chain"
    );
}

#[test]
fn a_bond_that_the_reaction_does_not_make_is_not_broken() {
    for (name, target, why) in [
        (WILLIAMSON, "C1CCOC1", "a ring ether"),
        (WILLIAMSON, "CC(=O)OCC", "an ester"),
        (WILLIAMSON, "CCOCOCC", "an acetal"),
        (WILLIAMSON, "CC(C)OC(C)C", "two secondary carbons"),
        (
            WILLIAMSON,
            "CC(C)OCCc1ccccc1",
            "a bromide that gives a styrene",
        ),
        (WILLIAMSON, "CC(C)OCC(=O)OC", "a carbon next to a C=O"),
        (WILLIAMSON, "COc1ccccc1", "an aryl ether"),
        (MITSUNOBU, "CC(C)(C)Oc1ccccc1", "a tertiary carbon"),
        (MITSUNOBU, "c1ccc(Oc2ccccc2)cc1", "a diaryl ether"),
        (MITSUNOBU, "C1CCc2ccccc2O1", "a ring ether"),
        (MITSUNOBU, "O=C1CCC(=O)N1", "an imide with a hydrogen"),
        (MITSUNOBU, "CC(C)NC(C)=O", "an amide"),
        (WITTIG, "C1=CCCCC1", "a ring double bond"),
        (WITTIG, "C=CC(=O)OC", "an acrylate"),
        (WITTIG, "COC(=O)/C=C/c1ccccc1", "a cinnamate"),
        (WITTIG, "C=COCC", "an enol ether"),
        (WITTIG, "CC(C)=C(C)C", "a tetrasubstituted alkene"),
        (HWE, "OC(=O)/C=C/c1ccccc1", "a free acid"),
        (HWE, "O=C/C=C/c1ccccc1", "an aldehyde"),
        (HWE, "O=C1C=Cc2ccccc2O1", "a ring double bond"),
        (HWE, "COC(=O)/C=C/C(=O)OC", "a second C=O on the aldehyde"),
        (HWE, "CC/C=C/CC", "no group that stabilises the carbanion"),
        (
            HECK,
            "CC/C=C/c1ccccc1",
            "an alkene with no activating group",
        ),
        (HECK, "COC(=O)C=C(C)c1ccccc1", "a trisubstituted alkene"),
        (HECK, "O=C1C=Cc2ccccc2O1", "a ring double bond"),
        (HECK, "COC(=O)CCc1ccccc1", "a single bond"),
        (PHTHALIMIDE, "CC(C)(C)N", "a tertiary carbon"),
        (PHTHALIMIDE, "CNCc1ccccc1", "a secondary amine"),
        (PHTHALIMIDE, "N[C@@H](C)C(=O)O", "an amino acid"),
        (
            PHTHALIMIDE,
            "NC1C(=O)N2CCS[C@H]12",
            "the amine of a β-lactam",
        ),
        (PHTHALIMIDE, "Nc1ccccc1", "an aromatic amine"),
        (PHTHALIMIDE, "NC(=O)c1ccccc1", "an amide"),
        (PHTHALIMIDE, "[NH3+]CC", "an ammonium ion"),
        (
            PHOSPHONIUM,
            "c1ccc([P+](c2ccccc2)(c2ccccc2)c2ccccc2)cc1",
            "a fourth aryl group",
        ),
        (
            PHOSPHONIUM,
            "CC(C)[P+](c1ccccc1)(c1ccccc1)c1ccccc1",
            "a secondary carbon",
        ),
        (PHOSPHONIUM, "CCP(c1ccccc1)c1ccccc1", "a phosphine"),
    ] {
        let found: Vec<_> = steps(name, target).iter().map(reactants).collect();
        assert!(found.is_empty(), "{name}, {why}: {found:?}");
    }
}

#[test]
fn a_stilbene_has_a_step_from_each_side() {
    // 4-Methylstilbene: two orientations of each reaction.
    let target = "Cc1ccc(/C=C/c2ccccc2)cc1";
    for name in [HWE, HECK] {
        let mut found = confirmed(name, target);
        found.sort();
        found.dedup();
        assert_eq!(found.len(), 2, "{name}: {found:?}");
    }
}

#[test]
fn a_step_costs_more_if_another_group_of_the_reactant_competes() {
    let model = PredictedCost::standard();
    let cheapest = |target: &str| -> Cost {
        steps(MITSUNOBU, target)
            .iter()
            .filter_map(|step| model.cost(step))
            .min_by(|a, b| a.value().total_cmp(&b.value()))
            .unwrap_or_else(|| panic!("no step makes {target}"))
    };
    // The second phenol OH reacts also.
    let (one, two) = (cheapest("CC(C)Oc1ccccc1"), cheapest("CC(C)Oc1ccc(O)cc1C"));
    assert!(one < two, "{one} {two}");
}

#[test]
fn each_confirmed_step_costs_the_side_reactions_of_its_rule() {
    // A reactant with one site has the share 1.
    let model = PredictedCost::standard();
    for (name, target) in [
        (WILLIAMSON, "CCCCOC1CCCC1"),
        (MITSUNOBU, "CC(C)Oc1ccccc1"),
        (WITTIG, "C=C1CCCCC1"),
        (HWE, "COC(=O)/C=C/C(C)C"),
        (HECK, "COC(=O)/C=C/c1ccccc1"),
    ] {
        let listed = NamedReaction::by_name(name).unwrap().listed.unwrap();
        let found = model.cost(&steps(name, target)[0]).unwrap().value();
        let expected = 1.0 - listed.value().ln();
        assert!(
            (found - expected).abs() < 0.01,
            "{name}: {found} {expected}"
        );
    }
}

#[test]
fn a_cinnamic_amide_has_a_route_through_the_ester() {
    let found = routes(
        "O=C(/C=C/c1ccc(F)cc1)NCc1ccccc1",
        &["O=Cc1ccc(F)cc1", "CCOP(=O)(CC(=O)OC)OCC", "NCc1ccccc1"],
    );
    assert_eq!(
        names(&found[0]),
        [HWE, "amide coupling", "ester hydrolysis"]
    );
}

#[test]
fn a_heck_route_is_found_if_the_aryl_bromide_is_in_the_stock() {
    let found = routes(
        "COC(=O)/C=C/c1ccc(OC(C)C)cc1",
        &["Oc1ccc(Br)cc1", "CC(C)O", "C=CC(=O)OC"],
    );
    assert_eq!(names(&found[0]), [HECK, MITSUNOBU]);
}

#[test]
fn a_route_to_a_chiral_ether_uses_only_the_enantiomer_that_inverts() {
    let ether = "CC[C@H](C)Oc1ccc(-c2ccncc2)cc1";
    let others = ["Oc1ccc(Br)cc1", "OB(O)c1ccncc1"];
    let from = |alcohol: &str| routes(ether, &[alcohol, others[0], others[1]]);
    let found = from("CC[C@@H](C)O");
    assert_eq!(names(&found[0]), [MITSUNOBU, "Suzuki coupling"]);
    assert!(from("CC[C@H](C)O").is_empty());
}

#[test]
fn a_terminal_alkene_comes_from_a_ketone_that_a_route_makes_first() {
    let found = routes(
        "C=C(C)c1ccc(-c2ccncc2)cc1",
        &[
            "CC(=O)c1ccc(Br)cc1",
            "OB(O)c1ccncc1",
            "C[P+](c1ccccc1)(c1ccccc1)c1ccccc1.[Br-]",
        ],
    );
    assert_eq!(names(&found[0]), ["Suzuki coupling", WITTIG]);
}

#[test]
fn a_wittig_route_starts_from_an_alkyl_halide_and_triphenylphosphine() {
    for (target, halide) in [("C=C1CCCCC1", "CI"), ("CCC=C1CCCCC1", "CCCBr")] {
        let found = routes(target, &["O=C1CCCCC1", halide, PPH3]);
        assert_eq!(names(&found[0]), [WITTIG, PHOSPHONIUM], "{target}");
    }
}

#[test]
fn a_salt_with_each_counterion_is_a_reactant_of_the_wittig_reaction() {
    for salt in [
        "C[P+](c1ccccc1)(c1ccccc1)c1ccccc1.[Br-]",
        "C[P+](c1ccccc1)(c1ccccc1)c1ccccc1.[I-]",
    ] {
        let found = routes("C=C1CCCCC1", &["O=C1CCCCC1", salt]);
        assert_eq!(names(&found[0]), [WITTIG], "{salt}");
    }
}

#[test]
fn a_primary_amine_has_a_route_from_an_alcohol() {
    let found = routes("NCCc1ccc(F)cc1", &["OCCc1ccc(F)cc1", "O=C1NC(=O)c2ccccc12"]);
    assert_eq!(names(&found[0]), [MITSUNOBU, PHTHALIMIDE]);
}

#[test]
fn a_chiral_amine_comes_from_the_opposite_enantiomer_of_the_alcohol() {
    let from = |alcohol: &str| routes("CC[C@H](C)N", &[alcohol, "O=C1NC(=O)c2ccccc12"]);
    assert_eq!(names(&from("CC[C@@H](C)O")[0]), [MITSUNOBU, PHTHALIMIDE]);
    assert!(from("CC[C@H](C)O").is_empty());
}

#[test]
fn a_phosphonium_salt_is_not_a_claim() {
    // The rule failed the gate, so the prediction lists the salt and claims
    // nothing.
    let molecules = [molecule("BrCc1ccccc1"), molecule(PPH3)];
    let flask = Flask::new(&molecules, &[]);
    let predicted = predict(&flask, RuleSet::standard(), PredictOptions::default());
    assert_eq!(predicted.predictions[0].rule, PHOSPHONIUM);
    assert!(predicted.claim().is_none());
}

#[test]
fn a_phosphine_gives_no_salt_with_an_aryl_a_tertiary_or_a_tetrahalide_carbon() {
    for halide in ["Brc1ccccc1", "BrC(Br)(Br)Br", "CC(C)(C)Br"] {
        let molecules = [molecule(halide), molecule(PPH3)];
        let flask = Flask::new(&molecules, &[]);
        let predicted = predict(&flask, RuleSet::standard(), PredictOptions::default());
        assert!(
            predicted.predictions.iter().all(|p| p.rule != PHOSPHONIUM),
            "{halide}"
        );
    }
}

/// Returns the rule and the share of the prediction that makes `product`
/// from `phthalimide` and hydrazine.
fn with_hydrazine(phthalimide: &str, product: &str) -> Option<(&'static str, f64)> {
    let molecules = [molecule(phthalimide)];
    let reagents = [molecule("NN")];
    let flask = Flask::new(&molecules, &reagents);
    let wanted = molecule(product);
    predict(&flask, RuleSet::standard(), PredictOptions::default())
        .predictions
        .iter()
        .find(|prediction| prediction.has_product(&wanted))
        .map(|prediction| (prediction.rule, prediction.share.value()))
}

#[test]
fn an_amine_that_can_reach_its_ester_closes_a_lactam_of_5_or_6_atoms() {
    for (phthalimide, lactam) in [
        ("COC(=O)CCCN1C(=O)c2ccccc2C1=O", "O=C1CCCN1"),
        ("CCOC(=O)CCCCN1C(=O)c2ccccc2C1=O", "O=C1CCCCN1"),
        ("COC(=O)c1ccccc1CN1C(=O)c2ccccc2C1=O", "O=C1NCc2ccccc12"),
        ("COC(=O)c1ccccc1CCN1C(=O)c2ccccc2C1=O", "O=C1NCCc2ccccc12"),
        ("COC(=O)Cc1ccccc1CN1C(=O)c2ccccc2C1=O", "O=C1Cc2ccccc2CN1"),
    ] {
        assert_eq!(
            with_hydrazine(phthalimide, lactam),
            Some((LACTAM, 0.5)),
            "{phthalimide}"
        );
    }
}

#[test]
fn an_amine_that_cannot_reach_its_ester_does_not_compete() {
    for (phthalimide, amine, why) in [
        (
            "COC(=O)CCN1C(=O)c2ccccc2C1=O",
            "COC(=O)CCN",
            "a ring of 4 atoms",
        ),
        (
            "COC(=O)CCCCCN1C(=O)c2ccccc2C1=O",
            "COC(=O)CCCCCN",
            "a ring of 7 atoms",
        ),
        (
            "COC(=O)c1ccc(CN2C(=O)c3ccccc3C2=O)cc1",
            "COC(=O)c1ccc(CN)cc1",
            "the para position",
        ),
        (
            "COC(=O)/C=C/CN1C(=O)c2ccccc2C1=O",
            "COC(=O)/C=C/CN",
            "a double bond",
        ),
        (
            "CC(C)(C)OC(=O)CCCN1C(=O)c2ccccc2C1=O",
            "CC(C)(C)OC(=O)CCCN",
            "a tert-butyl ester",
        ),
        (
            "OC(=O)CCCN1C(=O)c2ccccc2C1=O",
            "OC(=O)CCCN",
            "a carboxylic acid",
        ),
    ] {
        assert_eq!(
            with_hydrazine(phthalimide, amine),
            Some((PHTHALIMIDE, 1.0)),
            "{why}"
        );
    }
}

#[test]
fn a_flask_that_can_close_a_lactam_makes_no_claim() {
    let reagents = [molecule("NN")];
    let claims = |phthalimide: &str| {
        let molecules = [molecule(phthalimide)];
        let flask = Flask::new(&molecules, &reagents);
        predict(&flask, RuleSet::standard(), PredictOptions::default())
            .claim()
            .map(|claim| claim.rule)
    };
    assert_eq!(claims("COC(=O)CCCN1C(=O)c2ccccc2C1=O"), None);
    assert_eq!(claims("COC(=O)CCCCCN1C(=O)c2ccccc2C1=O"), Some(PHTHALIMIDE));
}

#[test]
fn a_route_to_an_amine_that_can_close_a_lactam_costs_more() {
    let cost = |amine: &str| {
        let step = steps(PHTHALIMIDE, amine)
            .into_iter()
            .find(|step| step.label() == Some(PHTHALIMIDE))
            .expect("the amine has a phthalimide step");
        PredictedCost::standard()
            .cost(&step)
            .expect("the forward rule makes the amine")
            .value()
    };
    // The share is one half, which adds ln 2 = 0.69. The listed fraction of
    // the two flasks can differ by a small amount.
    let difference = cost("COC(=O)CCCN") - cost("COC(=O)CCCCCN");
    assert!((0.6..0.8).contains(&difference), "{difference}");
}

const BOC: &str = "Boc deprotection";
const BOC_LACTAM: &str = "Boc deprotection to a lactam";
const TFA: &str = "OC(=O)C(F)(F)F";
const ET3N: &str = "CCN(CC)CC";

/// The predictions that a test of a deprotection compares.
struct Deprotected {
    /// The rule and the share of the prediction that makes the amine.
    amine: Option<(&'static str, f64)>,
    /// The rule and the share of the prediction that makes the lactam.
    lactam: Option<(&'static str, f64)>,
    /// The rule of the claim.
    claim: Option<&'static str>,
}

/// Returns the predictions that make `amine` and `lactam` from `protected`
/// and `reagents`.
fn deprotected(protected: &str, reagents: &[&str], amine: &str, lactam: &str) -> Deprotected {
    let molecules = [molecule(protected)];
    let reagents: Vec<_> = reagents.iter().map(|input| molecule(input)).collect();
    let found = predict(
        &Flask::new(&molecules, &reagents),
        RuleSet::standard(),
        PredictOptions::default(),
    );
    let makes = |product: &str| {
        let wanted = molecule(product);
        found
            .predictions
            .iter()
            .find(|prediction| prediction.has_product(&wanted))
            .map(|prediction| (prediction.rule, prediction.share.value()))
    };
    Deprotected {
        amine: makes(amine),
        lactam: makes(lactam),
        claim: found.claim().map(|claim| claim.rule),
    }
}

#[test]
fn a_boc_deprotection_with_a_base_gives_the_amine_and_its_lactam_in_equal_shares() {
    for (protected, amine, lactam) in [
        ("COC(=O)CCCNC(=O)OC(C)(C)C", "COC(=O)CCCN", "O=C1CCCN1"),
        ("CCOC(=O)CCCCNC(=O)OC(C)(C)C", "CCOC(=O)CCCCN", "O=C1CCCCN1"),
        (
            "COC(=O)c1ccccc1CNC(=O)OC(C)(C)C",
            "COC(=O)c1ccccc1CN",
            "O=C1NCc2ccccc12",
        ),
    ] {
        let found = deprotected(protected, &[TFA, ET3N], amine, lactam);
        assert_eq!(found.amine, Some((BOC, 0.5)), "{protected}");
        assert_eq!(found.lactam, Some((BOC_LACTAM, 0.5)), "{protected}");
        assert_eq!(found.claim, None, "{protected}");
    }
}

#[test]
fn a_boc_deprotection_with_no_base_gives_the_amine_and_no_lactam() {
    // The acid makes the amine an ammonium ion, which does not attack the
    // ester.
    for acid in [TFA, "Cl"] {
        let protected = "COC(=O)CCCNC(=O)OC(C)(C)C";
        let found = deprotected(protected, &[acid], "COC(=O)CCCN", "O=C1CCCN1");
        assert_eq!(found.amine, Some((BOC, 1.0)), "{acid}");
        assert_eq!(found.lactam, None, "{acid}");
        assert_eq!(found.claim, Some(BOC), "{acid}");
    }
}

#[test]
fn a_boc_amine_that_cannot_reach_its_ester_stays_a_claim_with_a_base() {
    for (protected, amine, why) in [
        (
            "COC(=O)CCCN(C)C(=O)OC(C)(C)C",
            "COC(=O)CCCNC",
            "a secondary amine",
        ),
        (
            "COC(=O)CCNC(=O)OC(C)(C)C",
            "COC(=O)CCN",
            "a ring of 4 atoms",
        ),
        (
            "COC(=O)CCCCCNC(=O)OC(C)(C)C",
            "COC(=O)CCCCCN",
            "a ring of 7 atoms",
        ),
        (
            "COC(=O)c1ccc(CNC(=O)OC(C)(C)C)cc1",
            "COC(=O)c1ccc(CN)cc1",
            "the para position",
        ),
        (
            "CC(C)OC(=O)CCCNC(=O)OC(C)(C)C",
            "CC(C)OC(=O)CCCN",
            "a secondary alkyl ester",
        ),
    ] {
        let found = deprotected(protected, &[TFA, ET3N], amine, amine);
        assert_eq!(found.amine, Some((BOC, 1.0)), "{why}");
        assert_eq!(found.claim, Some(BOC), "{why}");
    }
}

#[test]
fn a_lactam_from_a_boc_amine_keeps_the_stereocentre_of_the_amine() {
    let molecules = [molecule("COC(=O)CC[C@H](C)NC(=O)OC(C)(C)C")];
    let reagents = [molecule(TFA), molecule(ET3N)];
    let found = predict(
        &Flask::new(&molecules, &reagents),
        RuleSet::standard(),
        PredictOptions::default(),
    );
    let made = found
        .predictions
        .iter()
        .find(|prediction| prediction.rule == BOC_LACTAM)
        .expect("the amine can close a lactam");
    let lactam = canonical("O=C1CC[C@H](C)N1");
    assert!(
        made.reaction
            .products()
            .iter()
            .any(|species| mm_parse::smiles::write_canonical(species.molecule()) == lactam)
    );
}

#[test]
fn a_cbz_deprotection_gives_the_amine_and_no_lactam() {
    // A rule for the lactam failed its measurement: 12 of the 13 claims that it
    // removed were right (`docs/validation.md`).
    let found = deprotected(
        "COC(=O)CCCNC(=O)OCc1ccccc1",
        &["[H][H]", "[Pd]"],
        "COC(=O)CCCN",
        "O=C1CCCN1",
    );
    assert_eq!(found.claim, Some("Cbz deprotection"));
    assert_eq!(found.lactam, None);
}

/// Returns the canonical SMILES of the organic product of each prediction of
/// the rule `name`.
fn lactams(name: &str, molecule_smiles: &str, reagents: &[&str]) -> Vec<String> {
    let molecules = [molecule(molecule_smiles)];
    let reagents: Vec<_> = reagents.iter().map(|input| molecule(input)).collect();
    predict(
        &Flask::new(&molecules, &reagents),
        RuleSet::standard(),
        PredictOptions::default(),
    )
    .predictions
    .iter()
    .filter(|prediction| prediction.rule == name)
    .map(|prediction| prediction.reaction.products()[0].canonical_smiles())
    .collect()
}

#[test]
fn a_boc_amine_does_not_close_a_large_ring_with_the_ester_near_another_amine() {
    let protected = "COC(=O)CCC(NC(=O)OC(C)(C)C)CCCCCCC(NC(=O)OC(C)(C)C)CCC(=O)OC";
    assert_eq!(
        lactams(BOC_LACTAM, protected, &[TFA, ET3N]),
        [canonical("COC(=O)CCC(CCCCCCC1CCC(=O)N1)NC(=O)OC(C)(C)C")]
    );
}

#[test]
fn a_phthalimide_does_not_close_a_large_ring_with_the_ester_near_another_one() {
    let protected = "COC(=O)CCC(N1C(=O)c2ccccc2C1=O)CCCCCCC(N1C(=O)c2ccccc2C1=O)CCC(=O)OC";
    assert_eq!(
        lactams(LACTAM, protected, &["NN"]),
        [canonical(
            "COC(=O)CCC(CCCCCCC1CCC(=O)N1)N1C(=O)c2ccccc2C1=O"
        )]
    );
}
