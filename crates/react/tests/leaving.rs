//! `leaving_groups`, on molecules read from SMILES. Atoms are given by
//! their place in the SMILES, from 0.

use mm_parse::smiles;
use mm_react::{
    Activation, AlkeneSubstitution, AntiHydrogen, LeavingGroup, LeavingGroupKind, Reactant,
    acidity, leaving_groups,
};

fn groups(input: &str) -> Vec<LeavingGroup> {
    let mol = smiles::molecule(input).unwrap_or_else(|e| panic!("{input}: {e}"));
    leaving_groups(&Reactant::new(&mol))
}

/// The one leaving group of `input`.
fn group(input: &str) -> LeavingGroup {
    match groups(input).as_slice() {
        [group] => group.clone(),
        other => panic!("{input}: {} leaving groups", other.len()),
    }
}

/// The anti hydrogen of the β carbon `beta` of the one leaving group of
/// `input`.
fn anti_hydrogen(input: &str, beta: usize) -> AntiHydrogen {
    group(input)
        .beta
        .iter()
        .find(|carbon| carbon.atom.index() == beta)
        .unwrap_or_else(|| panic!("{input}: atom {beta} is not a β carbon"))
        .anti_hydrogen
}

#[test]
fn a_leaving_group_names_its_bond_and_atoms() {
    let found = group("CCBr");
    assert_eq!(found.carbon.index(), 1);
    assert_eq!(found.atom.index(), 2);
    assert_eq!(found.kind, LeavingGroupKind::Bromide);
    assert_eq!(found.activation, Activation::AsWritten);
    let mol = smiles::molecule("CCBr").unwrap();
    let (a, b) = mol.bond(found.bond).atoms();
    assert_eq!((a.index(), b.index()), (1, 2));
}

#[test]
fn each_kind_is_found() {
    use LeavingGroupKind::*;
    for (input, kind, activation) in [
        ("CI", Iodide, Activation::AsWritten),
        ("CBr", Bromide, Activation::AsWritten),
        ("CCl", Chloride, Activation::AsWritten),
        ("CF", Fluoride, Activation::AsWritten),
        ("COS(=O)(=O)C(F)(F)F", Triflate, Activation::AsWritten),
        ("COS(=O)(=O)c1ccc(C)cc1", Sulfonate, Activation::AsWritten),
        ("COS(=O)(=O)[O-]", Sulfate, Activation::AsWritten),
        ("COP(=O)([O-])[O-]", Phosphate, Activation::AsWritten),
        ("C[OH2+]", Water, Activation::AsWritten),
        ("CO", Water, Activation::AfterProtonation),
        ("C[S+](C)C", Sulfide, Activation::AsWritten),
        ("C[N+](C)(C)C", Amine, Activation::AsWritten),
    ] {
        // The group on the first carbon.
        let found = groups(input);
        let first = found
            .iter()
            .find(|group| group.carbon.index() == 0)
            .unwrap_or_else(|| panic!("{input}: no leaving group on atom 0"));
        assert_eq!(
            (first.kind, first.activation),
            (kind, activation),
            "{input}"
        );
    }
}

#[test]
fn an_ether_and_an_amine_leave_after_protonation() {
    // Each carbon of diethyl ether has the other half as a leaving group.
    let found = groups("CCOCC");
    assert_eq!(found.len(), 2);
    assert!(
        found
            .iter()
            .all(|group| group.kind == LeavingGroupKind::Alcohol
                && group.activation == Activation::AfterProtonation)
    );
    let amine = group("CCN");
    assert_eq!(amine.kind, LeavingGroupKind::Amine);
    assert_eq!(amine.activation, Activation::AfterProtonation);
}

#[test]
fn esters_amides_and_unsaturated_carbons_have_no_leaving_group() {
    // The C–O bond of the methyl of an ester can break, but it is not
    // listed. The oxygen is bonded to the carbon of a C=O.
    assert!(groups("CC(=O)OC").is_empty());
    assert!(groups("CC(=O)NC").is_empty());
    // A vinyl, an aryl and an acyl halide are not saturated carbons.
    assert!(groups("C=CBr").is_empty());
    assert!(groups("Brc1ccccc1").is_empty());
    assert!(groups("CC(=O)Cl").is_empty());
    assert!(groups("CCCC").is_empty());
}

#[test]
fn a_nitrogen_in_an_aromatic_ring_is_not_a_leaving_group() {
    // N-methylimidazole, N-methylindole, caffeine and the N-glycosidic
    // bond of thymidine. Each ring nitrogen has only single bonds in a
    // Kekulé form, but it is not an amine.
    for input in ["Cn1ccnc1", "Cn1ccc2ccccc21", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"] {
        assert!(groups(input).is_empty(), "{input}");
    }
    let thymidine = groups("Cc1cn([C@H]2C[C@H](O)[C@@H](CO)O2)c(=O)[nH]c1=O");
    assert!(
        thymidine
            .iter()
            .all(|group| group.kind != LeavingGroupKind::Amine)
    );
    // An N-alkyl aniline keeps its leaving group.
    assert_eq!(group("CNc1ccccc1").kind, LeavingGroupKind::Amine);
}

#[test]
fn a_fluorine_of_a_cf2_or_cf3_group_is_not_a_leaving_group() {
    // A triflate has one leaving group, the triflate itself.
    assert_eq!(
        group("COS(=O)(=O)C(F)(F)F").kind,
        LeavingGroupKind::Triflate
    );
    for input in [
        "FC(F)(F)c1ccccc1",
        "OC(=O)C(F)(F)F",
        "FC(F)(Cl)Cl",
        "OCC(F)F",
    ] {
        assert!(
            groups(input)
                .iter()
                .all(|group| group.kind != LeavingGroupKind::Fluoride),
            "{input}"
        );
    }
    // A fluorine with no other fluorine on its carbon still leaves.
    assert_eq!(group("CCF").kind, LeavingGroupKind::Fluoride);
    assert_eq!(groups("FCOC")[0].kind, LeavingGroupKind::Fluoride);
}

#[test]
fn a_sulfoxide_and_an_amine_oxide_are_not_leaving_groups() {
    // Each is written with a positive charge on the central atom.
    assert!(groups("C[S+](C)[O-]").is_empty());
    assert!(groups("C[S@@+]([O-])c1ccccc1").is_empty());
    assert!(groups("C[N+](C)(C)[O-]").is_empty());
}

#[test]
fn a_protonated_amine_leaves_as_written() {
    // The ammonium ion is the form of an amine after it gains a hydrogen,
    // as the oxonium ion is for an alcohol.
    for input in ["CC[NH3+]", "CC[NH+](C)C"] {
        let found = &groups(input)[0];
        assert_eq!(found.carbon.index(), 1, "{input}");
        assert_eq!(
            (found.kind, found.activation),
            (LeavingGroupKind::Amine, Activation::AsWritten),
            "{input}"
        );
    }
    // An iminium ion and an N-alkylpyridinium ion are not ammonium ions.
    assert!(groups("C[NH+]=CC").is_empty());
    assert!(groups("C[n+]1ccccc1").is_empty());
}

#[test]
fn the_conjugate_acid_orders_the_leaving_groups() {
    // The group on the first carbon.
    let pka = |input: &str| groups(input)[0].conjugate_acid.value();
    // Iodide leaves best, then bromide, chloride and fluoride.
    assert!(pka("CI") < pka("CBr"));
    assert!(pka("CBr") < pka("CCl"));
    assert!(pka("CCl") < pka("CF"));
    // A triflate leaves better than a tosylate, and water better than
    // hydroxide would.
    assert!(pka("COS(=O)(=O)C(F)(F)F") < pka("COS(=O)(=O)c1ccc(C)cc1"));
    assert!(pka("CBr") < pka("COS(=O)(=O)c1ccc(C)cc1"));
    assert!(pka("CO") < pka("CCN"));
}

#[test]
fn the_conjugate_acid_agrees_with_acidity() {
    // The substrate, and the species that leaves from it. The pKa of the
    // conjugate acid of the leaving group is the pKa of the conjugate acid
    // of the strongest base of that species.
    let pairs = [
        ("CI", "[I-]"),
        ("CBr", "[Br-]"),
        ("CCl", "[Cl-]"),
        ("CF", "[F-]"),
        ("COS(C)(=O)=O", "CS(=O)(=O)[O-]"),
        ("C[OH2+]", "O"),
        ("CO", "O"),
        ("C[OH+]C", "CO"),
        ("C[S+](C)C", "CSC"),
        ("C[N+](C)(C)C", "CN(C)C"),
    ];
    for (substrate, species) in pairs {
        let mol = smiles::molecule(species).unwrap();
        let base = acidity(&Reactant::new(&mol))
            .strongest_base()
            .map(|base| base.conjugate_acid())
            .unwrap_or_else(|| panic!("{species}: no base"));
        assert_eq!(groups(substrate)[0].conjugate_acid, base, "{substrate}");
    }
}

#[test]
fn two_bromobutane_has_two_beta_carbons() {
    let found = group("CC(Br)CC");
    let beta: Vec<(usize, u8, AlkeneSubstitution)> = found
        .beta
        .iter()
        .map(|carbon| (carbon.atom.index(), carbon.hydrogens.get(), carbon.alkene))
        .collect();
    // Elimination towards C1 gives but-1-ene. Elimination towards C3 gives
    // but-2-ene, with no geometry.
    assert_eq!(
        beta,
        [
            (0, 3, AlkeneSubstitution::Mono),
            (3, 2, AlkeneSubstitution::Vicinal)
        ]
    );
    assert!(
        found
            .beta
            .iter()
            .all(|carbon| carbon.anti_hydrogen == AntiHydrogen::Present)
    );
}

#[test]
fn a_beta_carbon_needs_a_hydrogen() {
    // tert-Butyl bromide has three β carbons. Neopentyl bromide has none,
    // because its β carbon has no hydrogen.
    assert_eq!(group("CC(C)(C)Br").beta.len(), 3);
    assert!(group("CC(C)(C)CBr").beta.is_empty());
    // An aryl carbon is not a β carbon.
    assert!(group("BrCc1ccccc1").beta.is_empty());
}

#[test]
fn ethanol_has_a_leaving_group_after_protonation() {
    let found = group("CCO");
    assert_eq!(found.carbon.index(), 1);
    assert_eq!(found.activation, Activation::AfterProtonation);
    assert_eq!(found.kind, LeavingGroupKind::Water);
}

#[test]
fn neomenthyl_and_menthyl_chloride_differ_in_anti_hydrogen() {
    // In menthyl chloride, the chlorine and the isopropyl group are trans.
    // The hydrogen on the carbon with the isopropyl group (atom 3) is
    // therefore cis to the chlorine, and cannot be anti-periplanar to it.
    // In neomenthyl chloride, the chlorine is on the other face.
    let menthyl = "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1Cl";
    let neomenthyl = "CC(C)[C@@H]1CC[C@@H](C)C[C@@H]1Cl";
    assert_eq!(anti_hydrogen(menthyl, 3), AntiHydrogen::Absent);
    assert_eq!(anti_hydrogen(neomenthyl, 3), AntiHydrogen::Present);
    // The CH₂ of the ring (atom 8) has two hydrogens. The rule gives
    // `Present` for a β carbon with two hydrogens. In menthyl chloride, the
    // conformer with an anti-periplanar hydrogen has all three groups
    // axial, and MMFF94 puts it 5 kcal/mol above the lowest conformer (see
    // `tests/anti_hydrogen_conformers.rs`).
    assert_eq!(anti_hydrogen(menthyl, 8), AntiHydrogen::Present);
    assert_eq!(anti_hydrogen(neomenthyl, 8), AntiHydrogen::Present);
}

#[test]
fn trans_and_cis_substituents_on_a_ring() {
    // trans-1-Bromo-2-methylcyclohexane, (1R,2R): the hydrogen on C2 is
    // cis to the bromine. In the cis isomer, it is trans.
    assert_eq!(
        anti_hydrogen("C[C@@H]1CCCC[C@H]1Br", 1),
        AntiHydrogen::Absent
    );
    assert_eq!(
        anti_hydrogen("C[C@@H]1CCCC[C@@H]1Br", 1),
        AntiHydrogen::Present
    );
}

#[test]
fn a_ring_of_more_than_nine_atoms_can_turn_a_cis_hydrogen_anti() {
    // trans-2-Methylcyclodecyl bromide: the hydrogen on C2 is cis to the
    // bromine, but the ring of 10 atoms can turn the bond.
    assert_eq!(
        anti_hydrogen("C[C@@H]1CCCCCCCC[C@H]1Br", 1),
        AntiHydrogen::Present
    );
    // The stereo is then not needed.
    assert_eq!(anti_hydrogen("CC1CCCCCCCCC1Br", 1), AntiHydrogen::Present);
    // A ring of 9 atoms cannot: trans-2-methylcyclononyl bromide.
    assert_eq!(
        anti_hydrogen("C[C@@H]1CCCCCCC[C@H]1Br", 1),
        AntiHydrogen::Absent
    );
}

#[test]
fn an_explicit_hydrogen_gives_the_same_answer() {
    let implicit = anti_hydrogen("C[C@@H]1CCCC[C@H]1Br", 1);
    // The hydrogen follows the ring bond here, so the same centre is `@`.
    let explicit = anti_hydrogen("C[C@]1([H])CCCC[C@H]1Br", 1);
    assert_eq!(implicit, explicit);
}

#[test]
fn unstated_stereo_gives_an_unknown_anti_hydrogen() {
    assert_eq!(anti_hydrogen("CC1CCCCC1Br", 1), AntiHydrogen::Unknown);
    assert_eq!(anti_hydrogen("C[C@@H]1CCCCC1Br", 1), AntiHydrogen::Unknown);
}

#[test]
fn a_ring_double_bond_from_elimination_is_cis() {
    let found = group("BrC1CCCCC1");
    assert!(
        found
            .beta
            .iter()
            .all(|carbon| carbon.alkene == AlkeneSubstitution::Cis)
    );
}

#[test]
fn beta_carbons_are_in_order_of_atom() {
    // In this norbornyl chloride, the bonds of the carbon with the chlorine
    // are not stored in the order of their atoms.
    let mol = mm_parse::smiles::molecule("C1CC2CCC1C2Cl").unwrap();
    let reactant = mm_react::Reactant::new(&mol);
    let found = mm_react::leaving_groups(&reactant);
    let atoms: Vec<usize> = found[0].beta.iter().map(|beta| beta.atom.index()).collect();
    assert_eq!(atoms, [2, 5]);
}

#[test]
fn the_halide_rank_follows_the_halide_from_the_halogen() {
    use mm_core::Element;
    use mm_react::LeavingGroupKind;
    let rank =
        |element| LeavingGroupKind::from_halogen(element).and_then(LeavingGroupKind::halide_rank);
    assert_eq!(rank(Element::Chlorine), Some(1));
    assert_eq!(rank(Element::Bromine), Some(2));
    assert_eq!(rank(Element::Iodine), Some(3));
    assert_eq!(rank(Element::Fluorine), None);
    assert_eq!(rank(Element::Oxygen), None);
}
