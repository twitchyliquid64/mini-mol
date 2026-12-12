//! Tests of the protonation states that `protonate` gives.

mod common;

use common::parse;
use mm_parse::smiles;
use mm_standardise::{IonisableKind, Ph, ionisable_sites, protonate};

/// Asserts that `input` at pH `ph` gives the molecule `expected`.
#[track_caller]
fn assert_state(input: &str, ph: f64, expected: &str) {
    let found = protonate(&parse(input), Ph::new(ph).unwrap()).unwrap();
    assert!(
        found.molecule().is_same_molecule(&parse(expected)),
        "{input} at pH {ph}: expected {expected}, found {}",
        smiles::write(found.molecule())
    );
}

#[test]
fn a_carboxylic_acid_is_ionised_above_its_pka() {
    assert_state("CC(=O)O", 7.4, "CC(=O)[O-]");
    assert_state("CC(=O)O", 2.0, "CC(=O)O");
}

#[test]
fn the_result_does_not_depend_on_the_charges_of_the_input() {
    assert_state("CC(=O)[O-]", 2.0, "CC(=O)O");
    assert_state("C[NH3+]", 12.5, "CN");
    assert_state("[Na+].CC(=O)[O-]", 2.0, "[Na+].CC(=O)O");
}

#[test]
fn an_amine_is_protonated_below_its_pka() {
    assert_state("CN", 7.4, "C[NH3+]");
    assert_state("CN(C)C", 7.4, "C[NH+](C)C");
    assert_state("CN", 12.0, "CN");
}

#[test]
fn an_amino_acid_is_a_zwitterion_at_physiological_ph() {
    assert_state("NCC(=O)O", 7.4, "[NH3+]CC(=O)[O-]");
    assert_state("NCC(=O)O", 1.0, "[NH3+]CC(=O)O");
    assert_state("NCC(=O)O", 11.0, "NCC(=O)[O-]");
}

#[test]
fn lysine_has_two_ammonium_groups_at_physiological_ph() {
    assert_state(
        "NCCCC[C@H](N)C(=O)O",
        7.4,
        "[NH3+]CCCC[C@H]([NH3+])C(=O)[O-]",
    );
}

#[test]
fn weak_bases_are_neutral_at_physiological_ph() {
    assert_state("Nc1ccccc1", 7.4, "Nc1ccccc1");
    assert_state("c1ccncc1", 7.4, "c1ccncc1");
    assert_state("Nc1ccccc1", 2.0, "[NH3+]c1ccccc1");
    assert_state("c1ccncc1", 3.0, "c1cc[nH+]cc1");
}

#[test]
fn amides_and_sulfonamides_do_not_change() {
    assert_state("CC(=O)NC", 7.4, "CC(=O)NC");
    assert_state("NS(=O)(=O)c1ccccc1", 7.4, "NS(=O)(=O)c1ccccc1");
    assert_state("CC(=O)NC", 1.0, "CC(=O)NC");
}

#[test]
fn a_guanidine_and_an_amidine_are_protonated_at_physiological_ph() {
    assert_state("CNC(=N)N", 7.4, "CNC(=[NH2+])N");
    assert_state("NC(=N)c1ccccc1", 7.4, "NC(=[NH2+])c1ccccc1");
}

#[test]
fn imidazole_is_protonated_only_below_physiological_ph() {
    assert_state("Cc1c[nH]cn1", 7.4, "Cc1c[nH]cn1");
    assert_state("Cc1c[nH]cn1", 5.0, "Cc1c[nH]c[nH+]1");
}

#[test]
fn the_second_nitrogen_of_piperazine_is_protonated_only_at_low_ph() {
    assert_state("C1CNCCN1", 7.4, "C1C[NH2+]CCN1");
    assert_state("C1CNCCN1", 3.0, "C1C[NH2+]CC[NH2+]1");
}

#[test]
fn a_phosphate_monoester_loses_its_second_proton_near_neutral_ph() {
    assert_state("COP(=O)(O)O", 7.4, "COP(=O)([O-])[O-]");
    assert_state("COP(=O)(O)O", 4.0, "COP(=O)([O-])O");
}

#[test]
fn a_charge_that_a_hydrogen_cannot_remove_does_not_change() {
    assert_state("C[N+](C)(C)CC(=O)[O-]", 7.4, "C[N+](C)(C)CC(=O)[O-]");
    assert_state("C[N+](C)(C)CC(=O)[O-]", 1.0, "C[N+](C)(C)CC(=O)O");
    assert_state("[O-][N+](=O)c1ccccc1", 7.4, "[O-][N+](=O)c1ccccc1");
}

#[test]
fn a_tetrazole_is_ionised_at_physiological_ph() {
    assert_state("Cc1nn[nH]n1", 7.4, "Cc1nn[n-]n1");
    assert_state("Cc1nnn[nH]1", 7.4, "Cc1nnn[n-]1");
}

#[test]
fn plain_hydrogen_atoms_become_hydrogen_counts() {
    assert_state("[H]OC(=O)C([H])([H])[H]", 7.4, "CC(=O)[O-]");
}

#[test]
fn a_protonation_state_is_its_own_result() {
    let ph = Ph::PHYSIOLOGICAL;
    for input in ["NCCCC[C@H](N)C(=O)O", "C1CNCCN1", "COP(=O)(O)O", "CNC(=N)N"] {
        let once = protonate(&parse(input), ph).unwrap().into_molecule();
        let twice = protonate(&once, ph).unwrap().into_molecule();
        assert!(once.is_same_molecule(&twice), "{input}");
    }
}

#[test]
fn each_site_has_its_group_and_pka() {
    let sites = ionisable_sites(&parse("NCC(=O)O")).unwrap();
    let found: Vec<(usize, IonisableKind, &str, f64)> = sites
        .iter()
        .map(|site| {
            let at = site.atom().index();
            (at, site.kind(), site.group(), site.pka().value())
        })
        .collect();
    assert_eq!(
        found,
        [
            (0, IonisableKind::Base, "α-amino acid", 9.6),
            (4, IonisableKind::Acid, "α-amino acid", 2.3),
        ]
    );
}

#[test]
fn a_charge_shifts_the_pka_of_a_near_site_of_the_same_kind() {
    let found = protonate(&parse("C1CNCCN1"), Ph::PHYSIOLOGICAL).unwrap();
    let mut states: Vec<(bool, f64)> = found
        .sites()
        .iter()
        .map(|state| (state.is_charged(), state.pka().value()))
        .collect();
    states.sort_by(|a, b| a.1.total_cmp(&b.1));
    // Two paths of three bonds join the nitrogens. The shift uses the
    // shorter path only.
    assert_eq!(states, [(false, 9.5 - 3.0), (true, 9.5)]);
}

#[test]
fn the_charged_fraction_is_one_half_at_the_pka() {
    let found = protonate(&parse("CC(=O)O"), Ph::new(4.6).unwrap()).unwrap();
    let fraction = found.sites()[0].charged_fraction();
    assert!((fraction - 0.5).abs() < 1e-12, "{fraction}");
    let found = protonate(&parse("CC(=O)O"), Ph::new(6.6).unwrap()).unwrap();
    let fraction = found.sites()[0].charged_fraction();
    assert!((fraction - 0.99).abs() < 1e-3, "{fraction}");
}

#[test]
fn common_drugs_have_their_known_charge_state_at_physiological_ph() {
    // Each expected state follows from the measured pKa values of the
    // molecule, not from the output of `protonate`.
    let cases = [
        // Neutral: no site has a pKa on the charged side of 7.4.
        ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"), // caffeine
        ("CC(=O)Nc1ccc(O)cc1", "CC(=O)Nc1ccc(O)cc1"),                 // paracetamol
        // Anions.
        ("CC(=O)Oc1ccccc1C(=O)O", "CC(=O)Oc1ccccc1C(=O)[O-]"), // aspirin
        (
            "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
            "CC(C)Cc1ccc(cc1)C(C)C(=O)[O-]",
        ), // ibuprofen
        (
            "Cc1onc(NS(=O)(=O)c2ccc(N)cc2)c1",
            "Cc1onc([N-]S(=O)(=O)c2ccc(N)cc2)c1",
        ), // sulfamethoxazole
        (
            "OC(=O)CC(O)(CC(=O)O)C(=O)O",
            "[O-]C(=O)CC(O)(CC(=O)[O-])C(=O)[O-]",
        ), // citric acid
        // Cations: the aliphatic amine is protonated, the aromatic
        // nitrogen is not.
        ("CN1CCC[C@H]1c1cccnc1", "C[NH+]1CCC[C@H]1c1cccnc1"), // nicotine
        (
            "CC(C)NCC(O)COc1cccc2ccccc12",
            "CC(C)[NH2+]CC(O)COc1cccc2ccccc12",
        ), // propranolol
        (
            "CN(C)CCCN1c2ccccc2CCc2ccccc21",
            "C[NH+](C)CCCN1c2ccccc2CCc2ccccc21",
        ), // imipramine
        // Amino acids: zwitterions, with the charge of the side chain.
        (
            "N[C@@H](Cc1c[nH]cn1)C(=O)O",
            "[NH3+][C@@H](Cc1c[nH]cn1)C(=O)[O-]",
        ), // histidine
        (
            "N[C@@H](CCCNC(=N)N)C(=O)O",
            "[NH3+][C@@H](CCCNC(=[NH2+])N)C(=O)[O-]",
        ), // arginine
        (
            "OC(=O)C[C@@H](C(=O)O)N",
            "[O-]C(=O)C[C@@H](C(=O)[O-])[NH3+]",
        ), // aspartic acid
    ];
    for (input, expected) in cases {
        assert_state(input, 7.4, expected);
    }
}
