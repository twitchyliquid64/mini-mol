//! `ring_closures`, on molecules read from SMILES. Atoms are given by their
//! place in the SMILES, from 0.

use mm_parse::smiles;
use mm_react::{
    Baldwin, BreakingBond, ElectrophileGeometry, Reactant, RingClosure, reactive_sites,
    ring_closures,
};

use BreakingBond::{Endo, Exo};
use ElectrophileGeometry::{Dig, Tet, Trig};

fn closures(input: &str) -> Vec<RingClosure> {
    let mol = smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule();
    let reactant = Reactant::new(&mol).unwrap();
    ring_closures(&reactant, &reactive_sites(&reactant))
}

/// The name of the closure from `nucleophile` to `electrophile`, and
/// whether it is favoured.
fn closure(input: &str, nucleophile: usize, electrophile: usize) -> (String, bool) {
    closures(input)
        .into_iter()
        .find(|c| c.nucleophile.index() == nucleophile && c.electrophile.index() == electrophile)
        .map(|c| (c.to_string(), c.favoured))
        .unwrap_or_else(|| panic!("{input}: no closure from {nucleophile} to {electrophile}"))
}

fn favoured(name: &str) -> (String, bool) {
    (name.to_owned(), true)
}

fn disfavoured(name: &str) -> (String, bool) {
    (name.to_owned(), false)
}

#[test]
fn an_alkoxide_displaces_a_halide_exo_tet() {
    // A halohydrin alkoxide closes an epoxide: 3-exo-tet.
    assert_eq!(closure("[O-]CCCl", 0, 2), favoured("3-exo-tet"));
    assert_eq!(closure("[O-]CCCCl", 0, 3), favoured("4-exo-tet"));
    // Tetrahydrofuran and tetrahydropyran.
    assert_eq!(closure("[O-]CCCCCl", 0, 4), favoured("5-exo-tet"));
    assert_eq!(closure("[O-]CCCCCCl", 0, 5), favoured("6-exo-tet"));
}

#[test]
fn an_epoxide_opens_five_exo_not_six_endo() {
    // 4,5-Epoxyhexan-1-ol. Attack at C4 gives a tetrahydrofuran (5-exo-tet).
    // Attack at C5 gives a tetrahydropyran (6-endo-tet). The bond from C4
    // to C5 is in the six-membered ring.
    let input = "OCCCC1OC1C";
    assert_eq!(closure(input, 0, 4), favoured("5-exo-tet"));
    assert_eq!(closure(input, 0, 6), disfavoured("6-endo-tet"));
}

#[test]
fn a_hydroxy_aldehyde_closes_exo_trig() {
    // The lactols of 4-hydroxybutanal and 5-hydroxypentanal.
    assert_eq!(closure("OCCCC=O", 0, 4), favoured("5-exo-trig"));
    assert_eq!(closure("OCCCCC=O", 0, 5), favoured("6-exo-trig"));
    // An amino ester closes a lactam.
    assert_eq!(closure("NCCCC(=O)OC", 0, 4), favoured("5-exo-trig"));
}

#[test]
fn a_conjugate_addition_with_the_alkene_in_the_ring_is_endo_trig() {
    // The alcohol adds to the CH2 of the enone. The other carbon of the
    // C=C is on the path, so the π bond is in the ring.
    assert_eq!(closure("OCCC(=C)C(C)=O", 0, 4), disfavoured("5-endo-trig"));
    assert_eq!(closure("OCCCC(=C)C(C)=O", 0, 5), favoured("6-endo-trig"));
    // The same alcohol also attacks the C=O: 5-exo-trig.
    assert_eq!(closure("OCCC(=C)C(C)=O", 0, 5), favoured("5-exo-trig"));
}

#[test]
fn a_conjugate_addition_with_the_alkene_outside_the_ring_is_exo_trig() {
    assert_eq!(closure("OCCCC=CC=O", 0, 4), favoured("5-exo-trig"));
}

#[test]
fn an_alkyne_closes_endo_dig_and_exo_dig() {
    // The alcohol adds to the far carbon of an ynone: 6-endo-dig.
    assert_eq!(closure("OCCC(=O)C#C", 0, 6), favoured("6-endo-dig"));
    // The alcohol adds to the near carbon of a nitroalkyne: the C≡C is
    // outside the ring.
    assert_eq!(closure("OCCCC#C[N+](=O)[O-]", 0, 4), favoured("5-exo-dig"));
    assert_eq!(
        closure("OCCC#C[N+](=O)[O-]", 0, 3),
        disfavoured("4-exo-dig")
    );
    assert_eq!(closure("OCC#CC(C)=O", 0, 2), disfavoured("3-exo-dig"));
}

#[test]
fn only_rings_of_three_to_seven_atoms_are_listed() {
    // The ring from the alkoxide to the carbon with the chlorine would
    // have eight atoms.
    assert!(closures("[O-]CCCCCCCCl").is_empty());
    // A nucleophile and an electrophile in two molecules close no ring.
    assert!(closures("[O-]C.ClC").is_empty());
}

#[test]
fn the_closure_names_its_atoms_and_size() {
    let found = closures("[O-]CCCCCl");
    assert_eq!(found.len(), 1);
    let c = found[0];
    assert_eq!((c.nucleophile.index(), c.electrophile.index()), (0, 4));
    assert_eq!(c.size, 5);
    assert_eq!(
        c.mode,
        Baldwin {
            bond: Exo,
            geometry: Tet
        }
    );
}

#[test]
fn baldwins_rules() {
    let rule = |bond, geometry| {
        (3..=7)
            .filter(|&size| Baldwin { bond, geometry }.is_favoured(size))
            .collect::<Vec<u8>>()
    };
    assert_eq!(rule(Exo, Tet), [3, 4, 5, 6, 7]);
    assert_eq!(rule(Endo, Tet), []);
    assert_eq!(rule(Exo, Trig), [3, 4, 5, 6, 7]);
    assert_eq!(rule(Endo, Trig), [6, 7]);
    assert_eq!(rule(Exo, Dig), [5, 6, 7]);
    assert_eq!(rule(Endo, Dig), [3, 4, 5, 6, 7]);
}

#[test]
fn an_episulfonium_ion_opens_as_an_epoxide_does() {
    // The sulfur with its charge is the leaving group of both carbons of
    // the ring. Attack at C5 puts the bond from C4 to C5 in the ring.
    let input = "OCCCC1C[S+](C)1";
    assert_eq!(closure(input, 0, 4), favoured("5-exo-tet"));
    assert_eq!(closure(input, 0, 5), disfavoured("6-endo-tet"));
}

/// Returns `true` if the closures of `input` include the pair from
/// `nucleophile` to `electrophile`.
fn has(input: &str, nucleophile: usize, electrophile: usize) -> bool {
    closures(input)
        .iter()
        .any(|c| c.nucleophile.index() == nucleophile && c.electrophile.index() == electrophile)
}

#[test]
fn the_oxygen_of_an_enone_does_not_close_onto_its_own_beta_carbon() {
    // O4=C2 is on the path from O4 to C0. The ring would be an oxete.
    assert!(!has("C=CC(C)=O", 4, 0));
}

#[test]
fn a_carboxylic_acid_does_not_close_onto_its_own_alpha_carbon() {
    // Maleic acid. C3 is the β carbon of the other acid group.
    let input = "OC(=O)/C=C\\C(=O)O";
    assert!(!has(input, 0, 3));
    assert!(!has(input, 2, 3));
    // Propiolic acid: 4-endo-dig, with the C=O in the ring.
    assert!(!has("C#CC(=O)O", 3, 0));
}

#[test]
fn an_aromatic_carbon_does_not_close_a_four_membered_ring_through_its_ring() {
    // Phenyl acetate. The path from C5 to C1 has the aromatic bond C4–C5.
    assert!(!has("CC(=O)Oc1ccccc1", 5, 1));
}

#[test]
fn an_alpha_carbon_does_not_close_onto_its_own_enone() {
    // But-3-en-2-one. As an enolate, C3 is in the π system of C0.
    assert!(!has("C=CC(C)=O", 3, 0));
}

#[test]
fn an_alpha_carbon_displaces_the_halide_of_an_alpha_haloketone() {
    // The first step of the Favorskii rearrangement: 3-exo-tet.
    assert_eq!(closure("ClCC(=O)CC", 4, 1), favoured("3-exo-tet"));
}

#[test]
fn a_four_membered_ring_without_a_pi_bond_is_listed() {
    // A β-hydroxy acid closes a β-lactone: no π bond on the path.
    assert_eq!(closure("OCCC(=O)O", 0, 3), favoured("4-exo-trig"));
}

#[test]
fn no_three_membered_ring_forms_at_a_trigonal_carbon() {
    // Lactic acid gives no α-lactone, glycine gives no α-lactam, and
    // glycolaldehyde gives no epoxide.
    assert!(!has("CC(O)C(=O)O", 2, 3));
    assert!(!has("NCC(=O)O", 0, 2));
    assert!(!has("OCC=O", 0, 2));
}

#[test]
fn a_three_membered_ring_at_a_tetrahedral_carbon_is_listed() {
    assert_eq!(closure("OC(C)C(C)Cl", 0, 3), favoured("3-exo-tet"));
}

#[test]
fn an_ether_oxygen_does_not_close_onto_a_trigonal_carbon() {
    // The adduct would be an oxonium ion that cannot lose a proton.
    assert!(!has("COCCCC(=O)OC", 1, 5));
    // A thioether does not add to a C=O either.
    assert!(!has("CSCCCC(=O)OC", 1, 5));
}

#[test]
fn an_ether_oxygen_assists_a_leaving_group_through_five_and_six_membered_rings() {
    // Winstein: 4- and 5-methoxyalkyl sulfonates, but not the 2- and
    // 3-methoxyalkyl sulfonates.
    assert_eq!(closure("COCCCCOS(C)(=O)=O", 1, 5), favoured("5-exo-tet"));
    assert_eq!(closure("COCCCCCOS(C)(=O)=O", 1, 6), favoured("6-exo-tet"));
    assert!(!has("COCCOS(C)(=O)=O", 1, 3));
    assert!(!has("COCCCOS(C)(=O)=O", 1, 4));
}

#[test]
fn a_thioether_closes_an_episulfonium_ion() {
    // Sulfur mustard.
    assert_eq!(closure("ClCCSCCCl", 3, 1), favoured("3-exo-tet"));
}

#[test]
fn the_oxygen_of_an_ester_is_not_a_neighbouring_group() {
    // The lone pairs of O1 are delocalised into the C=O.
    assert!(!has("CC(=O)OCCCCCl", 3, 7));
}

#[test]
fn an_atom_of_the_leaving_group_does_not_attack_its_own_carbon() {
    // Methyl methanesulfonate: the oxygens of the sulfonate are 4 atoms
    // from the methyl carbon, through the sulfur and O3.
    let input = "CS(=O)(=O)OC";
    assert!(!has(input, 2, 5));
    assert!(!has(input, 3, 5));
    // Trimethylamine N-oxide.
    assert!(!has("C[N+](C)(C)[O-]", 4, 0));
}

#[test]
fn a_larger_endo_tet_closure_is_listed_as_disfavoured() {
    // The methyl transfer of Eschenmoser: 6-endo-tet.
    assert_eq!(
        closure("[CH-](S(C)(=O)=O)c1ccccc1S(=O)(=O)OC", 0, 15),
        disfavoured("6-endo-tet")
    );
}

#[test]
fn no_closure_across_a_ring_gives_two_fused_four_membered_rings() {
    // Cyclohex-2-enone: C6 and C3 are 1,4 in the ring. The bond would
    // give bicyclo[2.2.0]hexane.
    assert!(!has("O=C1C=CCCC1", 6, 3));
    // 4-Chloropiperidine: N0 and C3 are 1,4 in the ring.
    assert!(!has("N1CCC(Cl)CC1", 0, 3));
    // In 4-chloroazepane the second ring has 5 atoms: bicyclo[3.2.0].
    assert_eq!(closure("N1CCC(Cl)CCC1", 0, 3), favoured("4-exo-tet"));
    // 4-(2-Chloroethyl)piperidine closes quinuclidine.
    assert_eq!(closure("N1CCC(CCCl)CC1", 0, 5), favoured("6-exo-tet"));
}
