//! Simple sugars, recognised in molecules read from SMILES.

use mm_bio::{
    Anomer, Carbonyl, Chirality, Classification, Monosaccharide, RingForm, Saccharide, SugarName,
    classify, saccharides,
};
use mm_core::CheckedMolecule;
use mm_parse::smiles;

const ALPHA_GLUCOSE: &str = "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O)O)O)O)O";
const SUCROSE: &str =
    "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O[C@]2([C@H]([C@@H]([C@H](O2)CO)O)O)CO)O)O)O)O";
const LACTOSE: &str =
    "C([C@@H]1[C@@H]([C@@H]([C@H]([C@@H](O1)O[C@@H]2[C@H](O[C@H]([C@@H]([C@H]2O)O)O)CO)O)O)O)O";

fn read(input: &str) -> CheckedMolecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_checked()
}

fn sugar(input: &str) -> Saccharide {
    match classify(&read(input)).unwrap() {
        Classification::Saccharide(found) => found,
        other => panic!("{input}: {other:?}"),
    }
}

fn one(input: &str) -> Monosaccharide {
    let found = sugar(input);
    assert_eq!(found.units.len(), 1, "{input}");
    found.units[0].clone()
}

/// Returns the mirror image of `input`: each `@` becomes `@@`, and each
/// `@@` becomes `@`.
fn mirrored(input: &str) -> String {
    input
        .replace("@@", "!")
        .replace('@', "@@")
        .replace('!', "@")
}

#[test]
fn names_sugars_as_rings() {
    for (input, name) in [
        (ALPHA_GLUCOSE, "α-D-glucopyranose"),
        (
            "C([C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O",
            "β-D-glucopyranose",
        ),
        (
            "C([C@@H]1[C@@H]([C@@H]([C@H]([C@H](O1)O)O)O)O)O",
            "α-D-galactopyranose",
        ),
        (
            "C([C@@H]1[C@H]([C@@H]([C@@H]([C@H](O1)O)O)O)O)O",
            "α-D-mannopyranose",
        ),
        // This is the same glucose, written from its anomeric carbon.
        (
            "O[C@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O",
            "α-D-glucopyranose",
        ),
        ("C1[C@@H]([C@H](O[C@H]1O)CO)O", "β-D-deoxyribofuranose"),
        (
            "C([C@@H]1[C@H]([C@@H]([C@](O1)(CO)O)O)O)O",
            "β-D-fructofuranose",
        ),
        (
            "C[C@H]1[C@H]([C@H]([C@@H]([C@@H](O1)O)O)O)O",
            "α-L-fucopyranose",
        ),
        ("C1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O", "β-D-xylopyranose"),
    ] {
        assert_eq!(one(input).name(), name, "{input}");
    }
}

#[test]
fn names_open_sugars() {
    for (input, name, class) in [
        (
            "C([C@H]([C@H]([C@@H]([C@H](C=O)O)O)O)O)O",
            "D-glucose",
            "aldohexose",
        ),
        ("C([C@H]([C@H]([C@H](C=O)O)O)O)O", "D-ribose", "aldopentose"),
        (
            "C([C@H]([C@H]([C@@H](C(=O)CO)O)O)O)O",
            "D-fructose",
            "ketohexose",
        ),
        ("C([C@H](C=O)O)O", "D-glyceraldehyde", "aldotriose"),
        ("C([C@@H](C=O)O)O", "L-glyceraldehyde", "aldotriose"),
        ("OCC(=O)CO", "dihydroxyacetone", "ketotriose"),
        ("C([C@H]([C@H](CC=O)O)O)O", "D-deoxyribose", "aldopentose"),
    ] {
        let found = one(input);
        assert_eq!(found.form, RingForm::Open, "{input}");
        assert_eq!(found.anomer, None, "{input}");
        assert_eq!(
            (found.name().as_str(), found.class().as_str()),
            (name, class)
        );
    }
}

#[test]
fn the_mirror_image_is_the_l_sugar() {
    let found = one(&mirrored(ALPHA_GLUCOSE));
    assert_eq!(found.sugar, Some(SugarName::Glucose));
    assert_eq!(found.chirality, Chirality::L);
    // The anomer is relative to the oxygen that sets D or L, so α stays α.
    assert_eq!(found.anomer, Some(Anomer::Alpha));
    assert_eq!(found.name(), "α-L-glucopyranose");
}

#[test]
fn every_aldohexose_has_its_own_name() {
    // Test each chirality of carbons 2 to 4, with carbon 5 as in the D sugars.
    let mut names = Vec::new();
    for c2 in ["@", "@@"] {
        for c3 in ["@", "@@"] {
            for c4 in ["@", "@@"] {
                let input = format!("C([C@H]([C{c4}H]([C{c3}H]([C{c2}H](C=O)O)O)O)O)O");
                let found = one(&input);
                assert_eq!(found.chirality, Chirality::D, "{input}");
                names.push(found.sugar.unwrap());
            }
        }
    }
    names.sort();
    names.dedup();
    assert_eq!(names.len(), 8);
    assert!(names.contains(&SugarName::Glucose) && names.contains(&SugarName::Talose));
}

#[test]
fn a_sugar_without_stereo_is_named_by_its_class() {
    let found = one("OCC1OC(O)C(O)C(O)C1O");
    assert_eq!(found.sugar, None);
    assert_eq!(found.chirality, Chirality::Unstated);
    assert_eq!(found.anomer, None);
    assert_eq!(found.carbonyl, Carbonyl::Aldose);
    assert_eq!(found.form, RingForm::Pyranose);
    assert_eq!(found.name(), "aldohexopyranose");
    assert_eq!(one("OCC1OC(O)(CO)C(O)C1O").name(), "ketohexofuranose");
    assert_eq!(one("OCC1OC(O)CC1O").name(), "2-deoxyaldopentofuranose");
    assert_eq!(one("OCC(O)C(O)C(O)C=O").name(), "aldopentose");
}

#[test]
fn carbons_are_numbered_from_the_carbonyl_end() {
    // The atoms are in the order O6 C6 C5 O5 C1 O1 C2 O2 C3 O3 C4 O4.
    let mol = read("OCC1OC(O)C(O)C(O)C1O");
    let found = &saccharides(&mol).unwrap()[0].units[0];
    let index =
        |ids: &[_]| -> Vec<usize> { ids.iter().map(|id: &mm_core::AtomId| id.index()).collect() };
    assert_eq!(index(&found.carbons), [4, 6, 8, 10, 2, 1]);
    let oxygens: Vec<_> = found.oxygens.iter().map(|o| o.unwrap()).collect();
    // The oxygen of the anomeric carbon is the OH. The oxygen of carbon 5
    // is the ring oxygen.
    assert_eq!(index(&oxygens), [5, 7, 9, 11, 3, 0]);
    assert_eq!(found.anomeric().index(), 4);
    assert_eq!(found.deoxy(), [] as [usize; 0]);
    assert_eq!(found.atoms().len(), 12);

    // In the ring form of fructose, carbon 1 is bonded to the anomeric carbon.
    let mol = read("OCC1OC(O)(CO)C(O)C1O");
    let found = &saccharides(&mol).unwrap()[0].units[0];
    assert_eq!(index(&found.carbons), [6, 4, 8, 10, 2, 1]);
    assert_eq!(found.anomeric().index(), 4);
}

#[test]
fn glycosidic_bonds_join_sugars() {
    let sucrose = sugar(SUCROSE);
    let names: Vec<String> = sucrose.units.iter().map(|unit| unit.name()).collect();
    assert_eq!(names, ["α-D-glucopyranose", "β-D-fructofuranose"]);
    // The link joins the two anomeric carbons and is listed once.
    assert_eq!(sucrose.links.len(), 1);
    let link = sucrose.links[0];
    assert_eq!((link.from, link.to, link.position), (0, 1, 2));

    let lactose = sugar(LACTOSE);
    let names: Vec<String> = lactose.units.iter().map(|unit| unit.name()).collect();
    assert_eq!(names, ["β-D-galactopyranose", "β-D-glucopyranose"]);
    let link = lactose.links[0];
    assert_eq!((link.from, link.to, link.position), (0, 1, 4));

    // This is three glucoses joined 1 to 4, without stereo. The first has a
    // free anomeric carbon. Each of the others is on the oxygen of carbon 4.
    let found = sugar("OCC1OC(O)C(O)C(O)C1OC2OC(CO)C(OC3OC(CO)C(O)C(O)C3O)C(O)C2O");
    assert_eq!(found.units.len(), 3);
    let links: Vec<_> = found
        .links
        .iter()
        .map(|l| (l.from, l.to, l.position))
        .collect();
    assert_eq!(links, [(1, 0, 4), (2, 1, 4)]);
}

#[test]
fn only_a_sugar_is_classified_as_one() {
    // These sugars are found but have a group on an oxygen: methyl
    // glucoside, and glucose 6-phosphate.
    for input in [
        "CO[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O",
        "OP(=O)(O)OCC1OC(O)C(O)C(O)C1O",
    ] {
        let mol = read(input);
        assert_eq!(saccharides(&mol).unwrap().len(), 1, "{input}");
        assert_eq!(classify(&mol).unwrap(), Classification::Other, "{input}");
    }
    // This molecule has two sugars that are not joined.
    let mol = read("OCC(=O)CO.OCC(O)C=O");
    assert_eq!(saccharides(&mol).unwrap().len(), 2);
    assert_eq!(classify(&mol).unwrap(), Classification::Other);
}

#[test]
fn molecules_that_are_not_sugars_have_no_saccharides() {
    for input in [
        // These are rings with too few oxygens, and a lactone.
        "OC1CCCO1",
        "OC1CCCCO1",
        "OCC1OC(=O)C(O)C(O)C1O",
        // These are sugar alcohols, an acid, and an amino sugar.
        "OCC(O)CO",
        "OCC(O)C(O)C(O)C(O)CO",
        "OCC(O)C(O)C(O)C(O)C(=O)O",
        "OCC1OC(O)C(N)C(O)C1O",
        // These are hydroxyacetone and a branched chain.
        "CC(=O)CO",
        "OCC(O)(CO)C=O",
        // This chain has seven carbons.
        "OCC(O)C(O)C(O)C(O)C(O)C=O",
    ] {
        assert_eq!(saccharides(&read(input)).unwrap(), [], "{input}");
    }
    // The sugar of a nucleoside belongs to the nucleic acid.
    let adenosine = read("Nc1ncnc2c1ncn2C1OC(CO)C(O)C1O");
    assert_eq!(saccharides(&adenosine).unwrap(), []);
    assert!(matches!(
        classify(&adenosine).unwrap(),
        Classification::NucleicAcid(_)
    ));
}
