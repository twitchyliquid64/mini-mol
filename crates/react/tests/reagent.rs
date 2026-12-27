//! `reagent`, `solvent_class` and `Conditions`.

use mm_parse::smiles;
use mm_react::{
    CatalystMetal, Conditions, Hardness, KnownReagent, Reagent, ReagentRole, ReductantKind,
    Solvent, SolventClass, Strength, Temperature, reagent, solvent_class,
};

use ReagentRole::{Base, BronstedAcid, Nucleophile};
use Strength::{Moderate, Strong, Weak};

fn of(input: &str) -> Reagent {
    let mol = smiles::molecule(input).unwrap_or_else(|e| panic!("{input}: {e}"));
    reagent(&mol)
}

/// The sum of the formal charges of `input`.
fn charge(input: &str) -> i32 {
    let mol = smiles::molecule(input).unwrap();
    mol.atoms().map(|atom| i32::from(atom.charge)).sum()
}

#[test]
fn each_row_is_found_with_and_without_a_counter_ion() {
    let all: Vec<KnownReagent> = KnownReagent::all().collect();
    for (at, known) in all.iter().enumerate() {
        assert!(!all[..at].contains(known), "{known:?} has two rows");
    }
    for known in all {
        let input = known.smiles();
        assert_eq!(of(input).known(), Some(known), "{input}");
        let missing = usize::try_from(-charge(input)).unwrap_or(0);
        if missing == 0 {
            continue;
        }
        for metal in ["[Na+]", "[Li+]", "[K+]"] {
            let salt = format!("{input}{}", format!(".{metal}").repeat(missing));
            let found = of(&salt);
            assert_eq!(found.known(), Some(known), "{salt}");
            assert_eq!(found.spectators().len(), missing, "{salt}");
        }
    }
}

#[test]
fn a_covalent_bond_to_sodium_is_read_as_ionic() {
    let covalent = of("CCO[Na]");
    let ions = of("[Na+].[O-]CC");
    assert_eq!(covalent.known(), Some(KnownReagent::SodiumEthoxide));
    assert_eq!(covalent.roles(), ions.roles());
    assert_eq!(covalent.spectators()[0].index(), 3);
    assert_eq!(ions.spectators()[0].index(), 0);
    assert_eq!(of("[NaH]").known(), Some(KnownReagent::SodiumHydride));
    assert_eq!(of("CC#C[Na]").roles(), of("CC#[C-].[Na+]").roles());
}

#[test]
fn the_hydride_ions_of_a_boron_or_aluminium_cation_form_one_complex() {
    assert_eq!(
        of("[H-].[H-].[H-].[H-].[Li+].[Al+3]").known(),
        Some(KnownReagent::LithiumAluminiumHydride)
    );
    assert_eq!(
        of("[H-].CC(C)C[Al+]CC(C)C").known(),
        Some(KnownReagent::Dibal)
    );
    // Sodium hydride has no such cation, so its hydride ion stays.
    assert_eq!(of("[H-].[Na+]").known(), Some(KnownReagent::SodiumHydride));
}

#[test]
fn hydride_ions_with_two_aluminium_cations_form_no_complex() {
    // With two cations, the reader does not choose one. The hydride ions
    // stay, so the reagent is not lithium aluminium hydride.
    assert_eq!(of("[H-].[H-].[H-].[H-].[Li+].[Al+3].[Al+3]").known(), None);
}

#[test]
fn an_aluminium_cation_with_no_hydride_ion_gets_no_hydrogen() {
    assert_eq!(of("CC(C)C[Al+]CC(C)C").known(), None);
}

#[test]
fn tert_butoxide_is_a_bulky_strong_base() {
    for input in ["CC(C)(C)O[K]", "CC(C)(C)[O-].[K+]"] {
        assert!(
            of(input).roles().contains(&Base {
                strength: Strong,
                bulky: true
            }),
            "{input}"
        );
    }
}

#[test]
fn butyllithium_is_a_strong_base_and_a_nucleophile() {
    let found = of("CCCC[Li]");
    assert_eq!(found.known(), Some(KnownReagent::Butyllithium));
    assert!(found.spectators().is_empty());
    assert!(found.roles().contains(&Base {
        strength: Strong,
        bulky: false
    }));
    assert!(
        found
            .roles()
            .iter()
            .any(|role| matches!(role, Nucleophile { .. }))
    );
}

#[test]
fn the_halide_of_a_grignard_reagent_is_a_spectator() {
    for input in ["C[Mg]Cl", "C[Mg]Br", "C[Mg]I", "[Cl-].C[Mg+]"] {
        let found = of(input);
        assert_eq!(
            found.known(),
            Some(KnownReagent::MethylmagnesiumBromide),
            "{input}"
        );
        assert_eq!(found.spectators().len(), 1, "{input}");
    }
    // A halide ion with no bond from magnesium to carbon is not a
    // spectator.
    assert!(of("[Br-].[Na+]").spectators().len() == 1);
}

#[test]
fn an_unnamed_grignard_reagent_is_a_strong_base_and_nucleophile() {
    let found = of("CC(C)[Mg]Br");
    assert_eq!(found.known(), None);
    assert!(found.roles().contains(&Base {
        strength: Strong,
        bulky: false
    }));
    assert!(found.roles().contains(&Nucleophile {
        strength: Strong,
        hardness: Hardness::Soft
    }));
}

#[test]
fn thionyl_chloride_and_pbr3_replace_an_oh_with_a_halogen() {
    for input in ["O=S(Cl)Cl", "BrP(Br)Br"] {
        assert_eq!(
            of(input).roles(),
            [ReagentRole::Deoxyhalogenation],
            "{input}"
        );
    }
}

#[test]
fn a_reagent_not_in_the_table_gets_its_roles_from_its_sites() {
    let base = |input: &str| {
        of(input)
            .roles()
            .iter()
            .find_map(|role| match *role {
                Base { strength, bulky } => Some((strength, bulky)),
                _ => None,
            })
            .unwrap_or_else(|| panic!("{input}: no base"))
    };
    // Triethylamine.
    assert_eq!(of("CCN(CC)CC").known(), None);
    assert_eq!(base("CCN(CC)CC"), (Moderate, false));
    // Diisopropylethylamine (Hünig's base) is hindered.
    assert_eq!(base("CCN(C(C)C)C(C)C"), (Moderate, true));
    // Pyridine and 2,6-lutidine.
    assert_eq!(base("c1ccncc1"), (Weak, false));
    assert_eq!(base("Cc1cccc(C)n1"), (Weak, true));
    // Sodium acetate.
    assert_eq!(base("CC(=O)[O-].[Na+]"), (Weak, false));
    // Isopropylmagnesium bromide: the carbon keeps its bond to magnesium.
    assert_eq!(base("CC(C)[Mg]Br"), (Strong, false));

    let acid = |input: &str| {
        of(input).roles().iter().find_map(|role| match *role {
            BronstedAcid { strength } => Some(strength),
            _ => None,
        })
    };
    assert_eq!(acid("CC(=O)O"), Some(Moderate));
    assert_eq!(acid("Oc1ccccc1"), Some(Weak));
    assert_eq!(acid("CS(=O)(=O)O"), Some(Strong));
    // Ethanol is not an acid by the limits of `Strength`.
    assert_eq!(acid("CCO"), None);

    let nucleophile = |input: &str| {
        of(input).roles().iter().find_map(|role| match *role {
            Nucleophile { strength, hardness } => Some((strength, hardness)),
            _ => None,
        })
    };
    assert_eq!(nucleophile("CC[S-].[Na+]"), Some((Strong, Hardness::Soft)));
    assert_eq!(
        nucleophile("[Br-].[Na+]"),
        Some((Moderate, Hardness::Borderline))
    );
    assert_eq!(nucleophile("CCN"), Some((Strong, Hardness::Hard)));
    assert_eq!(nucleophile("CCCC"), None);
}

#[test]
fn a_quaternary_ammonium_ion_is_a_spectator() {
    let found = of("CCCC[N+](CCCC)(CCCC)CCCC.[Br-]");
    assert_eq!(found.spectators().len(), 17);
    assert_eq!(
        found.roles(),
        [Nucleophile {
            strength: Moderate,
            hardness: Hardness::Borderline
        }]
    );
}

#[test]
fn the_strengths_are_ordered() {
    assert!(Weak < Moderate && Moderate < Strong);
    assert!(Temperature::Cold < Temperature::Ambient);
    assert!(Temperature::Ambient < Temperature::Heated);
}

#[test]
fn the_default_conditions_state_nothing() {
    let conditions = Conditions::default();
    assert_eq!(conditions.solvent, None);
    assert_eq!(conditions.temperature, Temperature::Ambient);
    assert!(!conditions.light);
}

#[test]
fn the_class_of_a_solvent() {
    let class = |input: &str| solvent_class(&smiles::molecule(input).unwrap());
    assert_eq!(class("O"), Some(SolventClass::Protic));
    assert_eq!(class("CS(C)=O"), Some(SolventClass::PolarAprotic));
    assert_eq!(class("CN(C)C=O"), Some(SolventClass::PolarAprotic));
    assert_eq!(class("C1CCOC1"), Some(SolventClass::Nonpolar));
    assert_eq!(class("CCCCCC"), Some(SolventClass::Nonpolar));
    // Not in the table.
    assert_eq!(class("CCCCO"), Some(SolventClass::Protic));
    assert_eq!(class("CCCCCCC"), None);
}

#[test]
fn each_solvent_of_the_table_is_found_from_its_molecule() {
    for solvent in Solvent::all() {
        assert_eq!(Solvent::of(solvent.molecule()), Some(solvent));
    }
}

#[test]
fn a_solvent_is_found_from_its_name_or_a_short_name() {
    let dmso = Solvent::of(&smiles::molecule("CS(C)=O").unwrap());
    assert!(dmso.is_some());
    assert_eq!(Solvent::named("dimethyl sulfoxide"), dmso);
    assert_eq!(Solvent::named("DMSO"), dmso);
    assert_eq!(Solvent::named(" dmso "), dmso);
    assert_eq!(Solvent::named("brine"), None);
    for solvent in Solvent::all() {
        assert_eq!(Solvent::named(solvent.name()), Some(solvent));
    }
}

#[test]
fn the_concentration_of_a_solvent_is_its_density_over_its_molar_mass() {
    let concentration = |name: &str| Solvent::named(name).unwrap().concentration();
    assert!((concentration("water") - 55.4).abs() < 0.05);
    assert!((concentration("ethanol") - 17.13).abs() < 0.05);
    assert!((concentration("dichloromethane") - 15.61).abs() < 0.05);
}

#[test]
fn a_solvent_has_its_measured_properties() {
    let solvent = |input: &str| Solvent::of(&smiles::molecule(input).unwrap());
    let water = solvent("O").unwrap();
    let ethanol = solvent("CCO").unwrap();
    let dmso = solvent("CS(C)=O").unwrap();
    assert_eq!(water.class(), SolventClass::Protic);
    assert_eq!(ethanol.class(), SolventClass::Protic);
    // Two solvents of one class differ much in their properties.
    assert_eq!(water.ionising_power(), Some(3.493));
    assert_eq!(ethanol.ionising_power(), Some(-2.033));
    assert!(water.hydrogen_bond_donor() > ethanol.hydrogen_bond_donor());
    assert_eq!(dmso.hydrogen_bond_donor(), Some(0.0));
    assert_eq!(dmso.polarity(), Some(1.0));
    // No rate of ionisation is measured in dimethyl sulfoxide.
    assert_eq!(dmso.ionising_power(), None);
    assert_eq!(solvent("CCCCO"), None);
}

#[test]
fn the_strength_of_a_nucleophile_not_in_the_table() {
    let strength = |input: &str| {
        of(input).roles().iter().find_map(|role| match *role {
            Nucleophile { strength, .. } => Some(strength),
            _ => None,
        })
    };
    assert_eq!(strength("[Cl-].[Na+]"), Some(Moderate));
    assert_eq!(strength("CC(=O)[O-].[Na+]"), Some(Moderate));
    assert_eq!(strength("O"), Some(Weak));
    assert_eq!(strength("[F-].[K+]"), Some(Weak));
    assert_eq!(strength("CC(C)=O"), None);
}

#[test]
fn a_carbodiimide_a_uronium_salt_a_phosphonium_salt_and_cdi_are_coupling_agents() {
    for input in [
        "CCN=C=NCCCN(C)C",
        "C1CCC(CC1)N=C=NC1CCCCC1",
        "CN(C)C(=[N+](C)C)On1nnc2cccnc21.F[P-](F)(F)(F)(F)F",
        "C1CCN(C1)[P+](N1CCCC1)(N1CCCC1)On1nnc2ccccc21.F[P-](F)(F)(F)(F)F",
        "O=C(n1ccnc1)n1ccnc1",
    ] {
        assert!(
            of(input).roles().contains(&ReagentRole::CouplingAgent),
            "{input}"
        );
    }
    assert!(
        !of("CCN(CC)CC")
            .roles()
            .contains(&ReagentRole::CouplingAgent)
    );
}

#[test]
fn a_reagent_with_palladium_or_copper_is_a_metal_catalyst() {
    let palladium = ReagentRole::MetalCatalyst(CatalystMetal::Palladium);
    let copper = ReagentRole::MetalCatalyst(CatalystMetal::Copper);
    assert!(of("CC(=O)O[Pd]OC(C)=O").roles().contains(&palladium));
    assert!(
        of("[Pd].P(c1ccccc1)(c1ccccc1)c1ccccc1")
            .roles()
            .contains(&palladium)
    );
    assert!(of("[Cu+].[I-]").roles().contains(&copper));
    assert!(!of("[Cu+].[I-]").roles().contains(&palladium));
    assert!(
        !of("Cl[Al](Cl)Cl")
            .roles()
            .iter()
            .any(|role| matches!(role, ReagentRole::MetalCatalyst(_)))
    );
}

#[test]
fn a_heterogeneous_catalyst_stands_for_a_hydrogenation() {
    use mm_react::{ReagentRole, ReductantKind, reagent};
    let hydrogenation = ReagentRole::Reductant(ReductantKind::Hydrogenation);
    let roles = |input: &str| {
        reagent(&mm_parse::smiles::molecule(input).unwrap())
            .roles()
            .to_vec()
    };
    ["[Pd]", "[Pt]", "[Ni]", "[O]=[Pt]=[O]", "[OH][Pd][OH]"]
        .into_iter()
        .for_each(|input| assert!(roles(input).contains(&hydrogenation), "{input}"));
    // A complex of palladium for a cross-coupling is not one.
    ["CC(=O)O[Pd]OC(C)=O", "Cl[Pd]Cl"]
        .into_iter()
        .for_each(|input| assert!(!roles(input).contains(&hydrogenation), "{input}"));
}

#[test]
fn the_coupling_agents_of_the_patents_are_coupling_agents() {
    use mm_react::{ReagentRole, reagent};
    let roles = |input: &str| {
        reagent(&mm_parse::smiles::molecule(input).unwrap())
            .roles()
            .to_vec()
    };
    [
        // HATU in its N-oxide form.
        "CN(C)C(N(C)C)=[N+]1N=[N+]([O-])c2ncccc21.F[P-](F)(F)(F)(F)F",
        // T3P.
        "CCCP1(=O)OP(=O)(CCC)OP(=O)(CCC)O1",
        // Isobutyl chloroformate.
        "CC(C)COC(=O)Cl",
        // HOBt.
        "On1nnc2ccccc21",
    ]
    .into_iter()
    .for_each(|input| {
        assert!(
            roles(input).contains(&ReagentRole::CouplingAgent),
            "{input}"
        )
    });
}

#[test]
fn only_a_reagent_with_a_hydroxide_ion_is_hydroxide() {
    use mm_react::{ReagentRole, reagent};
    let is_hydroxide = |input: &str| {
        reagent(&mm_parse::smiles::molecule(input).unwrap())
            .roles()
            .contains(&ReagentRole::Hydroxide)
    };
    [
        "[Na+].[OH-]",
        "[Li][OH]",
        "O.[Li+].[OH-]",
        "[Ba+2].[OH-].[OH-]",
    ]
    .into_iter()
    .for_each(|input| assert!(is_hydroxide(input), "{input}"));
    // An alkoxide, water and a carbonate are not hydroxide.
    [
        "C[O-].[Na+]",
        "CC[O-].[Na+]",
        "O",
        "[K+].[K+].[O-]C([O-])=O",
    ]
    .into_iter()
    .for_each(|input| assert!(!is_hydroxide(input), "{input}"));
}

#[test]
fn a_phosphine_accepts_oxygen_and_a_phosphonium_salt_does_not() {
    let acceptor = ReagentRole::Reductant(ReductantKind::OxygenAcceptor);
    assert!(of("CCCCP(CCCC)CCCC").roles().contains(&acceptor));
    assert!(
        of("P(c1ccccc1)(c1ccccc1)c1ccccc1")
            .roles()
            .contains(&acceptor)
    );
    assert!(
        !of("C[P+](c1ccccc1)(c1ccccc1)c1ccccc1.[Br-]")
            .roles()
            .contains(&acceptor)
    );
    assert!(
        !of("O=P(c1ccccc1)(c1ccccc1)c1ccccc1")
            .roles()
            .contains(&acceptor)
    );
}

#[test]
fn an_azodicarboxylate_is_an_ester_or_an_amide_of_the_acid() {
    let role = ReagentRole::Azodicarboxylate;
    assert!(of("CCOC(=O)/N=N/C(=O)OCC").roles().contains(&role));
    assert!(of("O=C(N=NC(=O)N1CCCCC1)N1CCCCC1").roles().contains(&role));
    // AIBN is also an azo compound.
    assert!(!of("CC(C)(C#N)N=NC(C)(C)C#N").roles().contains(&role));
}

#[test]
fn a_hydrazine_has_no_acyl_group_and_no_aryl_group() {
    let is_hydrazine = |input| of(input).roles().contains(&ReagentRole::Hydrazine);
    assert!(
        ["NN", "NN.O", "CNN", "N[NH3+].[Cl-]"]
            .into_iter()
            .all(is_hydrazine)
    );
    // A hydrazide, phenylhydrazine, a 1,1-dialkylhydrazine, hydroxylamine
    // and ethylenediamine.
    assert!(
        !["CC(=O)NN", "NNc1ccccc1", "CN(C)N", "NO", "NCCN"]
            .into_iter()
            .any(is_hydrazine)
    );
}

#[test]
fn a_boron_trihalide_hbr_and_alcl3_cleave_an_ether() {
    let cleaves = |input| of(input).roles().contains(&ReagentRole::EtherCleavage);
    assert!(
        ["BrB(Br)Br", "ClB(Cl)Cl", "Br", "Cl[Al](Cl)Cl"]
            .into_iter()
            .all(cleaves)
    );
    // Boron trifluoride, a boronic acid and HCl.
    assert!(!["FB(F)F", "OB(O)c1ccccc1", "Cl"].into_iter().any(cleaves));
    assert!(of("BrB(Br)Br").roles().contains(&ReagentRole::LewisAcid));
}
