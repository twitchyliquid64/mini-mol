//! `acidity`, on molecules read from SMILES. Atoms are given by their place
//! in the SMILES, from 0.
//!
//! The published values are the water values of the tables that
//! `data/acidity.rs` names: Evans (Ripin and Evans, 2024), Reich (the water
//! table of the Bordwell compilation) and Williams.

use mm_parse::smiles;
use mm_react::{AcidClass, Acidity, BaseClass, Reactant, acidity};

fn of(input: &str) -> Acidity {
    let mol = smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule();
    acidity(&Reactant::new(&mol).unwrap())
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
        ("c1c[nH]cn1", 4, Imidazole),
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
        let mol = smiles::parse(input).unwrap().into_molecule();
        let theirs = mm_standardise::ionisable_sites(&mol)
            .unwrap()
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
