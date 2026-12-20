//! The ionic view of a molecule: the particles of each way to write a
//! salt, and the molecules that are not read as ions.

use mm_core::Element;
use mm_parse::smiles;
use mm_react::{Ion, Particle, PolyatomicIon, particles};

/// Returns a short text for each particle of the SMILES `input`, sorted:
/// the canonical SMILES of an ion, `metal` and the SMILES for a metal
/// atom, and `molecule` and the SMILES for another component.
fn view(input: &str) -> Vec<String> {
    let molecule = smiles::molecule(input).unwrap_or_else(|e| panic!("{input}: {e}"));
    let mut found: Vec<String> = particles(&molecule)
        .iter()
        .map(|particle| {
            let written = smiles::write_canonical(&particle.molecule());
            match particle {
                Particle::Ion(_) => written,
                Particle::Metal(_) => format!("metal {written}"),
                Particle::Molecule(_) => format!("molecule {written}"),
            }
        })
        .collect();
    found.sort();
    found
}

#[test]
fn silver_chloride_gives_the_same_ions_in_each_form() {
    for input in ["[Ag]Cl", "Cl[Ag]", "[Ag+].[Cl-]", "[Cl-].[Ag+]"] {
        assert_eq!(view(input), ["[Ag+]", "[Cl-]"], "{input}");
    }
}

#[test]
fn a_nitrate_is_read_in_both_of_its_forms() {
    let nitrate = Particle::Ion(Ion::Polyatomic(PolyatomicIon::Nitrate));
    for input in [
        "[Ag+].[O-][N+](=O)[O-]",
        "[Ag+].[O-]N(=O)=O",
        "[Ag]ON(=O)=O",
    ] {
        let molecule = smiles::molecule(input).unwrap();
        assert!(particles(&molecule).contains(&nitrate), "{input}");
        assert_eq!(particles(&molecule).len(), 2, "{input}");
    }
}

#[test]
fn copper_sulfate_gives_the_same_ions_in_each_form() {
    let copper = Particle::Ion(Ion::monatomic(Element::Copper, 2).unwrap());
    let sulfate = Particle::Ion(Ion::Polyatomic(PolyatomicIon::Sulfate));
    for input in [
        "[Cu+2].[O-]S([O-])(=O)=O",
        "O=S1(=O)O[Cu]O1",
        "[O-]S(=O)(=O)[O-].[Cu+2]",
    ] {
        let found = particles(&smiles::molecule(input).unwrap());
        assert_eq!(found.len(), 2, "{input}");
        assert!(
            found.contains(&copper) && found.contains(&sulfate),
            "{input}"
        );
    }
}

#[test]
fn each_ion_of_a_salt_is_one_particle() {
    assert_eq!(
        view("O=S(=O)(O[Na])O[Na]"),
        ["[Na+]", "[Na+]", "[O-]S([O-])(=O)=O"]
    );
    assert_eq!(view("Cl[Cu]Cl"), ["[Cl-]", "[Cl-]", "[Cu+2]"]);
    assert_eq!(view("Cl[Fe](Cl)Cl"), ["[Cl-]", "[Cl-]", "[Cl-]", "[Fe+3]"]);
    assert_eq!(view("[NH4+].[Cl-]"), ["[Cl-]", "[NH4+]"]);
    assert_eq!(view("CC(=O)O[Na]"), ["CC([O-])=O", "[Na+]"]);
}

#[test]
fn a_hydroxide_is_read_with_a_bond_or_with_charges() {
    for input in ["[Na]O", "[Na][OH]", "[Na+].[OH-]"] {
        assert_eq!(view(input), ["[Na+]", "[OH-]"], "{input}");
    }
    assert_eq!(view("O[Cu]O"), ["[Cu+2]", "[OH-]", "[OH-]"]);
}

#[test]
fn a_double_bond_to_a_metal_gives_two_charges() {
    assert_eq!(view("O=[Cu]"), ["[Cu+2]", "[O-2]"]);
    assert_eq!(view("[Mg+2].[O-2]"), ["[Mg+2]", "[O-2]"]);
    assert_eq!(view("O=[Al]O[Al]=O").len(), 5);
}

#[test]
fn the_hydrogens_of_a_group_1_metal_are_hydride_ions() {
    assert_eq!(view("[NaH]"), ["[H-]", "[Na+]"]);
}

#[test]
fn a_neutral_metal_atom_is_a_metal() {
    assert_eq!(view("[Zn]"), ["metal [Zn]"]);
    assert_eq!(view("[Na]"), ["metal [Na]"]);
    let zinc = smiles::molecule("[Zn]").unwrap();
    assert_eq!(particles(&zinc), [Particle::Metal(Element::Zinc)]);
}

#[test]
fn a_cation_of_a_transition_metal_is_an_ion() {
    assert_eq!(view("[Cu+2]"), ["[Cu+2]"]);
    assert_eq!(view("[Fe+3]"), ["[Fe+3]"]);
}

#[test]
fn a_molecule_with_no_metal_is_a_molecule() {
    assert_eq!(view("CCO"), ["molecule CCO"]);
    assert_eq!(view("Cl"), ["molecule Cl"]);
    assert_eq!(view("O"), ["molecule O"]);
    // A neutral atom that is not a metal is not a particle of the tables.
    assert_eq!(view("[C]"), ["molecule [C]"]);
}

#[test]
fn a_bond_to_a_metal_stays_if_the_result_is_not_a_set_of_known_ions() {
    // Tin(IV) is not a cation in water.
    assert_eq!(view("Cl[Sn](Cl)(Cl)Cl"), ["molecule Cl[Sn](Cl)(Cl)Cl"]);
    // The manganese of a permanganate ion keeps its oxygens.
    assert_eq!(
        view("[K+].[O-][Mn](=O)(=O)=O"),
        ["[K+]", "molecule [O-][Mn](=O)(=O)=O"]
    );
    // A Grignard reagent has a bond from the metal to carbon.
    assert_eq!(view("C[Mg]Br"), ["molecule C[Mg]Br"]);
    // An alkoxide ion is not in the table of polyatomic ions.
    assert_eq!(view("CCO[Na]"), ["molecule CCO[Na]"]);
}

#[test]
fn an_ion_that_is_not_in_the_tables_is_a_molecule() {
    assert_eq!(view("[Na+].CC[O-]"), ["[Na+]", "molecule CC[O-]"]);
    assert_eq!(view("[Sn+4]"), ["molecule [Sn+4]"]);
}

#[test]
fn the_molecule_of_each_polyatomic_ion_has_the_charge_of_the_ion() {
    for ion in PolyatomicIon::all() {
        let molecule = Ion::Polyatomic(ion).molecule();
        assert_eq!(
            molecule.formula().charge(),
            i32::from(ion.charge()),
            "{ion:?}"
        );
        assert_eq!(
            particles(&molecule),
            [Particle::Ion(Ion::Polyatomic(ion))],
            "{}",
            ion.name()
        );
        assert_eq!(
            smiles::write_canonical(&molecule),
            smiles::write_canonical(&smiles::molecule(ion.smiles()).unwrap())
        );
    }
}
