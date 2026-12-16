//! Lipids, recognised in molecules read from SMILES.

use mm_bio::{Classification, FattyAcid, HeadGroup, Lipid, classify, lipid};
use mm_core::{CheckedMolecule, Geometry};
use mm_parse::smiles;

const PALMITIC: &str = "CCCCCCCCCCCCCCCC(=O)O";
const OLEIC: &str = r"CCCCCCCC/C=C\CCCCCCCC(=O)O";
const CHOLESTEROL: &str =
    "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C";

fn read(input: &str) -> CheckedMolecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_checked()
}

fn fatty_acid(input: &str) -> FattyAcid {
    match lipid(&read(input)).unwrap() {
        Some(Lipid::FattyAcid(acid)) => acid,
        other => panic!("{input}: {other:?}"),
    }
}

/// A saturated chain of `carbons` as an acyl group, to be written before
/// the oxygen it is on: `CCCC(=O)`.
fn acyl(carbons: usize) -> String {
    format!("{}(=O)", "C".repeat(carbons))
}

/// Returns a saturated acyl group of `carbons` carbons, to write after
/// the oxygen that it is on: `C(=O)CCC`.
fn acyl_after(carbons: usize) -> String {
    format!("C(=O){}", "C".repeat(carbons - 1))
}

#[test]
fn fatty_acids_by_name_and_shorthand() {
    for (input, name, shorthand) in [
        ("CCCC(=O)O", Some("butyric acid"), "4:0"),
        (PALMITIC, Some("palmitic acid"), "16:0"),
        ("OC(=O)CCCCCCCCCCCCCCCCC", Some("stearic acid"), "18:0"),
        ("CCCCCCCCCCCCCCC(=O)O", None, "15:0"),
        (OLEIC, Some("oleic acid"), "18:1 (9Z)"),
        (
            r"CCCCCCCC/C=C/CCCCCCCC(=O)O",
            Some("elaidic acid"),
            "18:1 (9E)",
        ),
        // The double bond is not cis or trans, so the acid has no name.
        ("CCCCCCCCC=CCCCCCCCC(=O)O", None, "18:1 (9)"),
        (
            r"CCCCC/C=C\C/C=C\CCCCCCCC(=O)O",
            Some("linoleic acid"),
            "18:2 (9Z,12Z)",
        ),
        (
            r"CC/C=C\C/C=C\C/C=C\CCCCCCCC(=O)O",
            Some("α-linolenic acid"),
            "18:3 (9Z,12Z,15Z)",
        ),
        (
            r"CCCCC/C=C\C/C=C\C/C=C\C/C=C\CCCC(=O)O",
            Some("arachidonic acid"),
            "20:4 (5Z,8Z,11Z,14Z)",
        ),
        // A terminal double bond has no cis or trans geometry.
        ("C=CCCCCCCCCC(=O)O", None, "11:1 (10)"),
    ] {
        let acid = fatty_acid(input);
        assert_eq!((acid.name(), acid.shorthand().as_str()), (name, shorthand));
    }
}

#[test]
fn a_fatty_acid_s_carbons_and_double_bonds() {
    let acid = fatty_acid(OLEIC);
    assert_eq!(acid.carbons.len(), 18);
    // The carbons start at the acid carbon, which is third from the end in
    // the SMILES.
    assert_eq!(acid.carbons[0].index(), 17);
    assert_eq!(acid.carbons[17].index(), 0);
    assert_eq!(acid.double_bonds.len(), 1);
    assert_eq!(acid.double_bonds[0].position, 9);
    assert_eq!(acid.double_bonds[0].geometry, Some(Geometry::Cis));
}

#[test]
fn charges_and_hydrogens_as_atoms_do_not_matter() {
    assert_eq!(
        fatty_acid("CCCCCCCCCCCCCCCC(=O)[O-]").name(),
        Some("palmitic acid")
    );
    assert_eq!(
        fatty_acid("[H]C([H])([H])C([H])([H])CC(=O)O[H]").name(),
        Some("butyric acid")
    );
}

#[test]
fn molecules_that_are_not_fatty_acids_are_not_lipids() {
    for input in [
        // These chains are too short, branched, or have a ring, a triple bond or
        // a hydroxyl.
        "CC(=O)O",
        "CCC(=O)O",
        "CC(C)CCCCC(=O)O",
        "OC(=O)CCCC1CCCCC1",
        "CCCCC#CCCCC(=O)O",
        "CCCCCC(O)CCCCC(=O)O",
        // These have two acid groups, an ester, or an amide.
        "OC(=O)CCCCCCC(=O)O",
        "CCCCCCCC(=O)OC",
        "CCCCCCCC(N)=O",
    ] {
        assert_eq!(lipid(&read(input)).unwrap(), None, "{input}");
    }
}

#[test]
fn glycerides() {
    let (c16, on_16) = (acyl(16), acyl_after(16));
    let (on_18, on_12) = (acyl_after(18), acyl_after(12));
    for (input, name, chains) in [
        (format!("{c16}OCC(O)CO"), "monoglyceride", vec!["16:0"]),
        (format!("OCC(O{on_16})CO"), "monoglyceride", vec!["16:0"]),
        (
            format!("{c16}OCC(O{on_18})CO"),
            "diglyceride",
            vec!["16:0", "18:0"],
        ),
        (
            format!("{c16}OCC(O{on_18})CO{on_12}"),
            "triglyceride",
            vec!["16:0", "18:0", "12:0"],
        ),
    ] {
        let Some(Lipid::Glyceride(found)) = lipid(&read(&input)).unwrap() else {
            panic!("{input}");
        };
        let each: Vec<String> = found.chains.iter().map(|chain| chain.shorthand()).collect();
        assert_eq!(
            (found.name(), each),
            (name, chains.iter().map(|s| s.to_string()).collect())
        );
    }
    // These are glycerol alone, an acetate, and an ether in place of an ester.
    for input in [
        "OCC(O)CO".to_owned(),
        "CC(=O)OCC(O)CO".to_owned(),
        format!("{c16}OCC(O)COCCCCCCCC"),
    ] {
        assert_eq!(lipid(&read(&input)).unwrap(), None, "{input}");
    }
}

#[test]
fn phospholipids_by_head_group() {
    let (c16, on_16) = (acyl(16), acyl_after(16));
    for (head, expected, name) in [
        ("O", HeadGroup::None, Some("phosphatidic acid")),
        (
            "OCC[N+](C)(C)C",
            HeadGroup::Choline,
            Some("phosphatidylcholine"),
        ),
        (
            "OCCN",
            HeadGroup::Ethanolamine,
            Some("phosphatidylethanolamine"),
        ),
        (
            "OCC[NH3+]",
            HeadGroup::Ethanolamine,
            Some("phosphatidylethanolamine"),
        ),
        (
            "OC[C@H](N)C(=O)O",
            HeadGroup::Serine,
            Some("phosphatidylserine"),
        ),
        (
            "OCC(O)CO",
            HeadGroup::Glycerol,
            Some("phosphatidylglycerol"),
        ),
        (
            "OC1C(O)C(O)C(O)C(O)C1O",
            HeadGroup::Inositol,
            Some("phosphatidylinositol"),
        ),
        ("OCCC", HeadGroup::Other, None),
    ] {
        let input = format!("{c16}OC[C@H](COP(=O)([O-]){head})O{on_16}");
        let Classification::Lipid(Lipid::Phospholipid(found)) = classify(&read(&input)).unwrap()
        else {
            panic!("{input}");
        };
        assert_eq!((found.head, found.name()), (expected, name), "{input}");
        assert_eq!(found.chains.len(), 2);
        assert!(
            read(&input)
                .atom(found.phosphorus)
                .is(mm_core::Element::Phosphorus)
        );
    }
    // This lipid has one chain, and its other oxygen is free.
    let lyso = format!("{c16}OCC(O)COP(=O)(O)OCC[N+](C)(C)C");
    assert!(
        matches!(lipid(&read(&lyso)).unwrap(), Some(Lipid::Phospholipid(found)) if found.chains.len() == 1)
    );
    // Glycerol 3-phosphate has no chains.
    assert_eq!(lipid(&read("OCC(O)COP(=O)(O)O")).unwrap(), None);
}

#[test]
fn steroids() {
    for input in [
        CHOLESTEROL,
        // These are testosterone, and estradiol with its aromatic ring.
        "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=CC(=O)CC[C@]34C",
        "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=C3C=CC(=C4)O",
        // Gonane is the ring system alone.
        "C1CCC2C(C1)CCC1C2CCC2CCCC12",
    ] {
        let Some(Lipid::Steroid(found)) = lipid(&read(input)).unwrap() else {
            panic!("{input}");
        };
        assert_eq!(found.nucleus.len(), 17, "{input}");
    }
    for input in [
        // These have four rings of six, three rings, or the rings in a straight line.
        "C1CCC2C(C1)CCC1C2CCC2CCCCC12",
        "c1ccc2c(c1)ccc1ccccc12",
        "C1CCC2CC3CC4CCCC4CC3CC2C1",
        "CCCCCCCC",
    ] {
        assert_eq!(lipid(&read(input)).unwrap(), None, "{input}");
    }
}

#[test]
fn classify_returns_lipid() {
    assert!(matches!(
        classify(&read(PALMITIC)).unwrap(),
        Classification::Lipid(Lipid::FattyAcid(_))
    ));
    assert!(matches!(
        classify(&read(CHOLESTEROL)).unwrap(),
        Classification::Lipid(Lipid::Steroid(_))
    ));
    // A known amino acid is classified as an amino acid, not as a lipid.
    assert!(matches!(
        classify(&read("N[C@@H](CO)C(=O)O")).unwrap(),
        Classification::AminoAcid(_)
    ));
    // An unknown amino acid that is not a lipid also stays an amino acid.
    assert!(matches!(
        classify(&read("NCCC[C@H](N)C(=O)O")).unwrap(),
        Classification::AminoAcid(residue) if residue.amino_acid().is_none()
    ));
}
