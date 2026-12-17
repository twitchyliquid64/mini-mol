//! `acidity`, on molecules read from SMILES. Atoms are given by their place
//! in the SMILES, from 0.
//!
//! The published values are the water values of the tables that
//! `data/acidity.rs` names: Evans (Ripin and Evans, 2024), Reich (the water
//! table of the Bordwell compilation) and Williams.

use mm_parse::smiles;
use mm_react::{AcidClass, Acidity, BaseClass, Reactant, acidity};

fn of(input: &str) -> Acidity {
    let mol = smiles::molecule(input).unwrap_or_else(|e| panic!("{input}: {e}"));
    acidity(&Reactant::new(&mol))
}

/// The strongest acid of `input`: its atom, its class and its pKa.
fn strongest_acid(input: &str) -> (usize, AcidClass, f64) {
    let found = of(input);
    let acid = found
        .strongest_acid()
        .unwrap_or_else(|| panic!("{input}: no acid"));
    (acid.atom().index(), acid.class(), acid.pka().value())
}

/// The strongest base of `input`: its atom, its class and the pKa of its
/// conjugate acid.
fn strongest_base(input: &str) -> (usize, BaseClass, f64) {
    let found = of(input);
    let base = found
        .strongest_base()
        .unwrap_or_else(|| panic!("{input}: no base"));
    (
        base.atom().index(),
        base.class(),
        base.conjugate_acid().value(),
    )
}

/// The test compounds: the SMILES, the atom of the strongest acid, its
/// class, and the published pKa of the compound with its table.
const ACIDS: &[(&str, usize, AcidClass, f64)] = {
    use AcidClass::*;
    &[
        // Methanesulfonic acid, −2.6 (Evans).
        ("CS(=O)(=O)O", 4, SulfonicAcid, -2.6),
        // Phosphoric acid, 2.12 (Evans).
        ("OP(=O)(O)O", 0, PhosphoricAcid, 2.12),
        // Acetic acid, 4.76 (Evans).
        ("CC(=O)O", 3, CarboxylicAcid, 4.76),
        // Formic acid, 3.77 (Evans).
        ("OC=O", 0, CarboxylicAcid, 3.77),
        // Carbonic acid, 6.35 (Evans).
        ("OC(=O)O", 0, CarbonicAcid, 6.35),
        // The hydrogen carbonate ion, 10.33 (Evans).
        ("OC(=O)[O-]", 0, HydrogenCarbonate, 10.33),
        // Benzoic acid, 4.2 (Evans).
        ("OC(=O)c1ccccc1", 0, CarboxylicAcid, 4.2),
        // Chloroacetic acid, 2.86 (Evans).
        ("OC(=O)CCl", 0, CarboxylicAcid, 2.86),
        // Peracetic acid, 8.2 (Evans).
        ("CC(=O)OO", 4, PeroxyAcid, 8.2),
        // Phenol, 9.95 (Evans).
        ("Oc1ccccc1", 0, Phenol, 9.95),
        // 4-Methoxyphenol, 10.2 (Evans).
        ("COc1ccc(O)cc1", 6, Phenol, 10.2),
        // Thiophenol, 6.5 (Reich).
        ("Sc1ccccc1", 0, Thiophenol, 6.5),
        // Butanethiol, 10–11 (Evans).
        ("CCCCS", 4, Thiol, 10.5),
        // Ethanethiol, 10.50 (Williams).
        ("CCS", 2, Thiol, 10.50),
        // Hydrogen sulfide, 7.00 (Evans).
        ("S", 0, HydrogenSulfide, 7.00),
        // Acetylacetone, 9.0 (Reich).
        ("CC(=O)CC(C)=O", 3, BetaDiketone, 9.0),
        // Ethyl acetoacetate, 10.7 (Reich).
        ("CCOC(=O)CC(C)=O", 5, BetaKetoEster, 10.7),
        // Diethyl malonate, 12.9 (Reich).
        ("CCOC(=O)CC(=O)OCC", 5, Malonate, 12.9),
        // Malononitrile, 11.2 (Reich).
        ("N#CCC#N", 2, Malononitrile, 11.2),
        // Nitromethane, 10.2 (Reich).
        ("C[N+](=O)[O-]", 0, AlphaToNitro, 10.2),
        // Hydrogen cyanide, 9.4 (Evans).
        ("C#N", 0, HydrogenCyanide, 9.4),
        // Hydrogen peroxide, 11.6 (Evans).
        ("OO", 0, Hydroperoxide, 11.6),
        // Benzophenone oxime, 11.3 (Evans).
        ("ON=C(c1ccccc1)c1ccccc1", 0, Oxime, 11.3),
        // Water, 14.0 (Evans).
        ("O", 0, Water, 14.0),
        // Methanol, 15.5 (Evans).
        ("CO", 1, Alcohol, 15.5),
        // Isopropanol, 16.5 (Evans).
        ("CC(C)O", 3, Alcohol, 16.5),
        // tert-Butanol, 17.0 (Evans).
        ("CC(C)(C)O", 4, Alcohol, 17.0),
        // Cyclopentadiene, 15 (Evans).
        ("C1=CCC=C1", 2, Cyclopentadiene, 15.0),
        // Acetaldehyde, 16.7 (Reich).
        ("CC=O", 0, AlphaToAldehyde, 16.7),
        // Acetone, 19.3 (Reich).
        ("CC(C)=O", 0, AlphaToKetone, 19.3),
        // Acetophenone, 18.3 (Reich).
        ("CC(=O)c1ccccc1", 0, AlphaToKetone, 18.3),
        // 3-Pentanone, 19–20 (Evans).
        ("CCC(=O)CC", 1, AlphaToKetone, 19.5),
        // Ethyl acetate, 24 (Reich).
        ("CC(=O)OCC", 0, AlphaToEster, 24.0),
        // tert-Butyl acetate, 24.5 (Evans).
        ("CC(=O)OC(C)(C)C", 0, AlphaToEster, 24.5),
        // Acetonitrile, 25 (Reich).
        ("CC#N", 0, AlphaToNitrile, 25.0),
        // Acetylene, 24 (Evans).
        ("C#C", 0, TerminalAlkyne, 24.0),
        // Phenylacetylene, 23 (Evans).
        ("C#Cc1ccccc1", 0, TerminalAlkyne, 23.0),
        // Acetamide, 15.1 (Evans).
        ("CC(N)=O", 2, Amide, 15.1),
        // Phthalimide, 8.30 (Evans).
        ("O=C1NC(=O)c2ccccc12", 2, Imide, 8.30),
        // Benzohydroxamic acid, 8.88 (Evans).
        ("O=C(NO)c1ccccc1", 3, HydroxamicAcid, 8.88),
        // Acetohydroxamic acid, 9.40 (Williams).
        ("CC(=O)NO", 4, HydroxamicAcid, 9.40),
        // Tetrazole, 4.84 (OPERA).
        ("c1nnn[nH]1", 4, Tetrazole, 4.84),
        // 5-Methyltetrazole, 5.52 (OPERA).
        ("Cc1nnn[nH]1", 5, Tetrazole, 5.52),
        // Methanesulfonamide, 10.8 (OPERA, not checked against a primary
        // source).
        ("CS(N)(=O)=O", 2, Sulfonamide, 10.8),
        // Benzenesulfonamide, 9.95 (checked against primary source).
        ("NS(=O)(=O)c1ccccc1", 0, Sulfonamide, 9.95),
        // Uracil, 9.38 (Williams).
        ("O=c1cc[nH]c(=O)[nH]1", 7, Uracil, 9.38),
        // 1-Methyluracil, 9.95 (Williams).
        ("Cn1ccc(=O)[nH]c1=O", 6, Uracil, 9.95),
        // Pyrrole, 15 (Reich).
        ("c1cc[nH]c1", 3, Pyrrole, 15.0),
        // Aniline, 28 (Reich).
        ("Nc1ccccc1", 0, Aniline, 28.0),
        // Diisopropylamine, 36 (Reich).
        ("CC(C)NC(C)C", 3, Amine, 36.0),
        // Ammonia, 38 (Evans).
        ("N", 0, Amine, 38.0),
        // Toluene, 41 (Evans).
        ("Cc1ccccc1", 0, Benzylic, 41.0),
        // Propene, 43 (Evans).
        ("C=CC", 2, Allylic, 43.0),
        // Benzene, 43 (Evans).
        ("c1ccccc1", 0, Aryl, 43.0),
        // Ethylene, 50 (Evans).
        ("C=C", 0, Vinylic, 50.0),
        // Methane, 48 (Evans).
        ("C", 0, Alkane, 48.0),
        // Ethane, 50 (Reich).
        ("CC", 0, Alkane, 50.0),
        // The ammonium ion, 9.24 (Evans).
        ("[NH4+]", 0, Ammonium, 9.24),
        // Triethylammonium, 10.75 (Evans).
        ("CC[NH+](CC)CC", 2, Ammonium, 10.75),
        // Anilinium, 4.6 (Evans).
        ("[NH3+]c1ccccc1", 0, Anilinium, 4.6),
        // Pyridinium, 5.21 (Evans).
        ("c1cc[nH+]cc1", 3, Pyridinium, 5.21),
        // Hydronium, 0.0 (Evans).
        ("[OH3+]", 0, Hydronium, 0.0),
        // Protonated methanol, −2.2 (Evans).
        ("C[OH2+]", 1, ProtonatedAlcohol, -2.2),
        // Protonated dimethyl ether, −3.8 (Evans).
        ("C[OH+]C", 1, ProtonatedEther, -3.8),
        // Protonated acetone, −3.1 and −5.1 (Reich).
        ("CC(C)=[OH+]", 3, ProtonatedCarbonyl, -5.1),
        // Hydrogen fluoride, 3.17 (Evans).
        ("F", 0, HydrogenFluoride, 3.17),
        // Hydrogen chloride, −8.0 (Evans).
        ("Cl", 0, HydrogenChloride, -8.0),
        // Hydrogen bromide, −9.0 (Evans).
        ("Br", 0, HydrogenBromide, -9.0),
        // Hydrogen iodide, −10.3 (Reich).
        ("I", 0, HydrogenIodide, -10.3),
    ]
};

#[test]
fn the_strongest_acid_is_on_the_expected_atom() {
    for &(input, atom, class, _) in ACIDS {
        let (found_atom, found_class, _) = strongest_acid(input);
        assert_eq!((found_atom, found_class), (atom, class), "{input}");
    }
}

#[test]
fn each_pka_is_within_two_units_of_the_published_value() {
    for &(input, _, _, published) in ACIDS {
        let (_, _, pka) = strongest_acid(input);
        assert!(
            (pka - published).abs() <= 2.0,
            "{input}: {pka} and the published {published}"
        );
    }
}

#[test]
fn the_classes_are_in_the_published_order_of_acidity() {
    // The published values put a β-diketone (9.0) before a phenol (9.95)
    // and a thiol (10.5), and give the same value (24) to an ester and a
    // terminal alkyne. The order is therefore not strict.
    let order = [
        "CS(=O)(=O)O",
        "CC(=O)O",
        "CC(=O)CC(C)=O",
        "Oc1ccccc1",
        "CCS",
        "O",
        "CO",
        "CC(C)=O",
        "CC(=O)OCC",
        "C#C",
        "CC(C)NC(C)C",
        "CC",
    ];
    for pair in order.windows(2) {
        let (_, _, first) = strongest_acid(pair[0]);
        let (_, _, second) = strongest_acid(pair[1]);
        assert!(first <= second, "{} before {}", pair[0], pair[1]);
    }
}

#[test]
fn an_atom_can_be_an_acid_and_a_base() {
    for input in ["O", "CO", "CN"] {
        let found = of(input);
        let last = input.len() - 1;
        assert!(found.acids().iter().any(|acid| acid.atom().index() == last));
        assert!(found.bases().iter().any(|base| base.atom().index() == last));
    }
}

#[test]
fn the_sites_are_in_order_of_atom() {
    let found = of("OCC(=O)CC(=O)O");
    let atoms: Vec<usize> = found.acids().iter().map(|a| a.atom().index()).collect();
    assert!(atoms.windows(2).all(|pair| pair[0] < pair[1]), "{atoms:?}");
    let atoms: Vec<usize> = found.bases().iter().map(|b| b.atom().index()).collect();
    assert!(atoms.windows(2).all(|pair| pair[0] < pair[1]), "{atoms:?}");
}

#[test]
fn the_strongest_base_is_on_the_expected_atom() {
    use BaseClass::*;
    let cases = [
        ("CC[O-]", 2, Alkoxide),
        ("CC(C)(C)[O-]", 4, Alkoxide),
        ("[OH-]", 0, Hydroxide),
        ("CC(=O)[O-]", 2, Carboxylate),
        ("[O-]c1ccccc1", 0, Phenoxide),
        ("OC(=O)[O-].[Na+]", 2, HydrogenCarbonate),
        ("[O-]C(=O)[O-]", 0, Carbonate),
        ("CC(C)[N-]C(C)C", 3, AmideIon),
        ("CCCC[Li]", 3, Carbanion),
        ("C[Mg]Br", 0, Carbanion),
        ("CC#C[Na]", 2, Acetylide),
        ("[H-]", 0, Hydride),
        ("[C-]#N", 0, Cyanide),
        ("C=C(C)[O-]", 3, Enolate),
        ("CCN(CC)CC", 2, Amine),
        ("Nc1ccccc1", 0, Aniline),
        ("c1ccncc1", 3, Pyridine),
        ("c1ccnnc1", 3, Pyridazine),
        ("c1cncnc1", 2, Pyrimidine),
        ("c1cnccn1", 2, Pyrazine),
        ("c1ccc2ncncc2c1", 4, Pyrimidine),
        ("Nc1cc[nH]c(=O)n1", 7, Pyridine),
        ("c1c[nH]cn1", 4, Imidazole),
        ("c1cn[nH]c1", 2, Pyrazole),
        ("Cn1cccn1", 5, Pyrazole),
        ("c1nc[nH]n1", 1, Triazole),
        ("Cn1cncn1", 3, Triazole),
        ("c1cscn1", 4, Thiazole),
        ("CN(C)C(=N)N(C)C", 4, Guanidine),
        ("CC(=N)N", 2, Amidine),
        ("CCP(CC)CC", 2, Phosphine),
        ("CC(N)=O", 3, Amide),
        ("CC(C)=O", 3, Ketone),
        ("COC", 1, Ether),
        ("CSC", 1, Sulfide),
        ("CS(C)=O", 3, Sulfoxide),
        ("CC#N", 2, Nitrile),
        ("[Cl-]", 0, Chloride),
    ];
    for (input, atom, class) in cases {
        let (found_atom, found_class, _) = strongest_base(input);
        assert_eq!((found_atom, found_class), (atom, class), "{input}");
    }
}

#[test]
fn the_conjugate_acid_of_each_base_is_an_acid_with_the_same_pka() {
    // A base and its conjugate acid. The strongest acid of the conjugate
    // acid is on the atom of the base, and its pKa is the pKa of the
    // conjugate acid of the base. Otherwise the direction of an acid–base
    // reaction depends on which side is written.
    let pairs = [
        ("CC[O-]", "CCO"),
        ("CC(=O)[O-]", "CC(=O)O"),
        ("OC(=O)[O-]", "OC(=O)O"),
        ("[O-]C(=O)[O-]", "OC(=O)[O-]"),
        ("[O-]c1ccccc1", "Oc1ccccc1"),
        ("CC[S-]", "CCS"),
        ("[F-]", "F"),
        ("[Cl-]", "Cl"),
        ("CCN", "CC[NH3+]"),
        ("Nc1ccccc1", "[NH3+]c1ccccc1"),
        ("c1ccncc1", "c1cc[nH+]cc1"),
        ("c1ccnnc1", "c1cc[nH+]nc1"),
        ("c1cncnc1", "c1c[nH+]cnc1"),
        ("c1cnccn1", "c1c[nH+]ccn1"),
        ("Cc1c[nH]cn1", "Cc1c[nH]c[nH+]1"),
        ("Cn1cccn1", "Cn1ccc[nH+]1"),
        ("Cn1cncn1", "Cn1c[nH+]cn1"),
        ("c1cscn1", "c1csc[nH+]1"),
        ("NC(N)=N", "NC(N)=[NH2+]"),
        ("CC(N)=N", "CC(N)=[NH2+]"),
        ("CCP(CC)CC", "CC[PH+](CC)CC"),
        ("CC#N", "CC#[NH+]"),
        ("O", "[OH3+]"),
        ("CO", "C[OH2+]"),
        ("COC", "C[OH+]C"),
        ("CC(N)=O", "CC(N)=[OH+]"),
        ("CC(O)=O", "CC(O)=[OH+]"),
        ("CC(OC)=O", "CC(OC)=[OH+]"),
        ("CC(C)=O", "CC(C)=[OH+]"),
        ("CSC", "C[SH+]C"),
        ("[cH-]1cccc1", "C1C=CC=C1"),
    ];
    for (base, acid) in pairs {
        let (_, _, conjugate_acid) = strongest_base(base);
        let (_, _, pka) = strongest_acid(acid);
        assert_eq!(pka, conjugate_acid, "{base} and {acid}");
    }
}

#[test]
fn an_isocyanide_and_carbon_monoxide_are_not_carbon_bases() {
    // Each carbon has a formal negative charge and a triple bond to a
    // positive atom. Neither is a cyanide ion or a carbanion.
    for input in ["[C-]#[N+]c1ccccc1", "C[N+]#[C-]", "[C-]#[O+]"] {
        let found = of(input);
        assert!(
            found
                .bases()
                .iter()
                .all(|base| !matches!(base.class(), BaseClass::Cyanide | BaseClass::Carbanion)),
            "{input}"
        );
    }
}

#[test]
fn both_oxygens_of_a_carboxylate_are_bases() {
    let found = of("CC(=O)[O-]");
    let classes: Vec<(usize, BaseClass)> = found
        .bases()
        .iter()
        .map(|base| (base.atom().index(), base.class()))
        .collect();
    assert_eq!(
        classes,
        [(2, BaseClass::Carboxylate), (3, BaseClass::Carboxylate)]
    );
}

#[test]
fn a_bond_from_oxygen_to_sodium_is_used_as_written() {
    assert!(of("CCO[Na]").bases().is_empty());
    assert_eq!(strongest_base("CC[O-].[Na+]").1, BaseClass::Alkoxide);
}

#[test]
fn the_reaction_goes_to_the_side_of_the_weaker_acid() {
    // The base, the acid, and whether the base removes the hydrogen: the
    // pKa of the conjugate acid of the base is higher than the pKa of the
    // acid.
    let pairs = [
        // Ethoxide and acetylacetone: ethanol (15.5) and acetylacetone (9).
        ("CC[O-]", "CC(=O)CC(C)=O", true),
        // Ethoxide and acetone: ethanol (15.5) and acetone (19.3). The
        // enolate forms only in a small amount.
        ("CC[O-]", "CC(C)=O", false),
        // LDA and acetone: diisopropylamine (36) and acetone.
        ("CC(C)[N-]C(C)C", "CC(C)=O", true),
        // Hydroxide and phenol.
        ("[OH-]", "Oc1ccccc1", true),
        // Hydroxide and ethanol: water (14.0) and ethanol (15.5).
        ("[OH-]", "CCO", false),
        // Hydrogen carbonate and acetic acid: carbonic acid (6.35) and
        // acetic acid (4.76).
        ("OC(=O)[O-]", "CC(=O)O", true),
        // Hydrogen carbonate and phenol: carbonic acid (6.35) and phenol
        // (9.95).
        ("OC(=O)[O-]", "Oc1ccccc1", false),
        // Carbonate and phenol: hydrogen carbonate (10.33) and phenol.
        ("[O-]C(=O)[O-]", "Oc1ccccc1", true),
        // Acetate and hydrogen chloride.
        ("CC(=O)[O-]", "Cl", true),
        // Triethylamine and acetic acid.
        ("CCN(CC)CC", "CC(=O)O", true),
        // Sodium amide and a terminal alkyne.
        ("[NH2-]", "CC#C", true),
        // Hydroxide and a terminal alkyne.
        ("[OH-]", "CC#C", false),
        // Butyllithium and diisopropylamine.
        ("CCCC[Li]", "CC(C)NC(C)C", true),
        // Sodium hydride and ethanol.
        ("[H-]", "CCO", true),
    ];
    for (base, acid, goes) in pairs {
        let (.., conjugate) = strongest_base(base);
        let (.., pka) = strongest_acid(acid);
        assert_eq!(conjugate > pka, goes, "{base} and {acid}");
    }
}

#[test]
fn the_values_agree_with_ionisable_sites() {
    // `ionisable_sites` of mm-standardise has a separate table for the
    // charge state in water. Where both tables have a row for the same
    // group, the values agree to within one unit. The sulfonic acid is not
    // compared: that table starts at a pKa of about −1, and gives −1.0.
    let cases = [
        ("CC(=O)O", 3),
        ("Oc1ccccc1", 0),
        ("Sc1ccccc1", 0),
        ("CCS", 2),
        ("O=C1NC(=O)c2ccccc12", 2),
        ("COP(=O)(O)O", 4),
        ("CCN", 2),
        ("CCNCC", 2),
        ("CCN(CC)CC", 2),
        ("Nc1ccccc1", 0),
        ("c1ccncc1", 3),
        ("Cc1c[nH]cn1", 5),
        ("NC(N)=N", 3),
    ];
    for (input, atom) in cases {
        let mol = smiles::molecule(input).unwrap();
        let theirs = mm_standardise::ionisable_sites(&mol)
            .into_iter()
            .find(|site| site.atom().index() == atom)
            .unwrap_or_else(|| panic!("{input}: no ionisable site at {atom}"));
        let found = of(input);
        let ours = match theirs.kind() {
            mm_standardise::IonisableKind::Acid => found
                .acids()
                .iter()
                .find(|acid| acid.atom().index() == atom)
                .map(|acid| acid.pka()),
            mm_standardise::IonisableKind::Base => found
                .bases()
                .iter()
                .find(|base| base.atom().index() == atom)
                .map(|base| base.conjugate_acid()),
        }
        .unwrap_or_else(|| panic!("{input}: no site at {atom}"));
        let (group, ours, theirs) = (theirs.group(), ours.value(), theirs.pka().value());
        assert!(
            (ours - theirs).abs() <= 1.0,
            "{input}, {group}: {ours} and {theirs}"
        );
    }
}

/// A site of the table of `acidity`: an acid class or a base class.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Site {
    Acid(AcidClass),
    Base(BaseClass),
}

/// The value of the table for `site`, from a compound of the class.
fn table_value(input: &str, site: Site) -> f64 {
    let found = of(input);
    match site {
        Site::Acid(class) => found
            .acids()
            .iter()
            .find(|acid| acid.class() == class)
            .map(|acid| acid.pka()),
        Site::Base(class) => found
            .bases()
            .iter()
            .find(|base| base.class() == class)
            .map(|base| base.conjugate_acid()),
    }
    .unwrap_or_else(|| panic!("{input}: no site of {site:?}"))
    .value()
}

/// The rows of "Approximate pKa chart of the functional groups: values to
/// know". This is a teaching chart of rounded values. It names no source,
/// so it is only a coarse check. The tables that `data/acidity.rs` names
/// are the primary sources, and the values of the table do not change to
/// agree with the chart.
///
/// Each row is the label of the chart, the lowest and highest value of
/// the chart (the same value for a single value), a compound, and the
/// site of the table for the row. "Above 50" is the range from 50 with no
/// upper end.
const CHART: &[(&str, f64, f64, &str, Site)] = {
    use AcidClass::*;
    use Site::Acid;
    &[
        (
            "protonated carbonyl",
            -7.0,
            -7.0,
            "CC(C)=[OH+]",
            Acid(ProtonatedCarbonyl),
        ),
        (
            "protonated alcohol",
            -3.0,
            -2.0,
            "C[OH2+]",
            Acid(ProtonatedAlcohol),
        ),
        (
            "protonated ether",
            -3.0,
            -2.0,
            "C[OH+]C",
            Acid(ProtonatedEther),
        ),
        ("carboxylic acid", 4.0, 5.0, "CC(=O)O", Acid(CarboxylicAcid)),
        ("ammonium ion", 9.0, 10.0, "CC[NH3+]", Acid(Ammonium)),
        ("phenol", 10.0, 10.0, "Oc1ccccc1", Acid(Phenol)),
        ("thiol", 10.0, 10.0, "CCS", Acid(Thiol)),
        ("alcohol", 16.0, 18.0, "CCO", Acid(Alcohol)),
        ("water", 15.7, 15.7, "O", Acid(Water)),
        ("amide", 18.0, 18.0, "CC(N)=O", Acid(Amide)),
        (
            "alpha proton of ketone",
            20.0,
            20.0,
            "CC(C)=O",
            Acid(AlphaToKetone),
        ),
        (
            "alpha proton of aldehyde",
            20.0,
            20.0,
            "CC=O",
            Acid(AlphaToAldehyde),
        ),
        (
            "alpha proton of ester",
            25.0,
            25.0,
            "CC(=O)OCC",
            Acid(AlphaToEster),
        ),
        ("terminal alkyne", 25.0, 25.0, "CC#C", Acid(TerminalAlkyne)),
        ("amine", 38.0, 40.0, "CC(C)NC(C)C", Acid(Amine)),
        ("aryl", 43.0, 43.0, "c1ccccc1", Acid(Aryl)),
        ("benzylic", 41.0, 41.0, "Cc1ccccc1", Acid(Benzylic)),
        ("vinyl", 45.0, 50.0, "C=C", Acid(Vinylic)),
        ("allylic", 43.0, 43.0, "C=CC", Acid(Allylic)),
        ("alkane", 50.0, f64::INFINITY, "CC", Acid(Alkane)),
        // The pKa of H2 is the value of the conjugate acid of hydride.
        ("H2", 35.0, 35.0, "[H-]", Site::Base(BaseClass::Hydride)),
    ]
};

/// The rows of `CHART` where the table is more than `CHART_TOLERANCE` from
/// the range of the chart: the label, the value of the table, and the
/// reason.
const CHART_DIFFERENCES: &[(&str, f64, &str)] = &[
    (
        "water",
        14.0,
        "the chart uses the older 15.7; Evans (2024) gives 14.0 as the \
         measured value",
    ),
    (
        "amide",
        15.1,
        "acetamide is 15.1 (Evans); the chart rounds to 18",
    ),
    (
        "alpha proton of aldehyde",
        16.7,
        "the chart gives one value (20) for a ketone and an aldehyde; \
         acetaldehyde is 16.7 (Reich)",
    ),
    (
        "amine",
        36.0,
        "diisopropylamine is 36 (Reich); the chart gives 38-40, near \
         ammonia (38, Evans)",
    ),
];

/// The largest distance in pKa units from the range of the chart. All the
/// values are within 3 units except acetaldehyde (3.3). A tolerance of 3
/// units finds almost no differences, so the check uses 1 unit.
const CHART_TOLERANCE: f64 = 1.0;

#[test]
fn the_values_agree_with_a_teaching_chart() {
    let differences: Vec<(&str, f64)> = CHART
        .iter()
        .filter_map(|&(label, low, high, input, site)| {
            let value = table_value(input, site);
            let distance = (low - value).max(value - high).max(0.0);
            (distance > CHART_TOLERANCE).then_some((label, value))
        })
        .collect();
    let expected: Vec<(&str, f64)> = CHART_DIFFERENCES
        .iter()
        .map(|&(label, value, _)| (label, value))
        .collect();
    assert_eq!(differences, expected);
}
