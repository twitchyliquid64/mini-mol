//! Transforms: the checks when one is made, and the products of a run.
//! `transform_rdkit.rs` compares the products with RDKit.

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_rxn::{
    CentreChange, MapNumber, Role, RunError, Transform, TransformError, TransformParseError,
};

fn transform(smarts: &str) -> Transform {
    Transform::parse(smarts).unwrap_or_else(|e| panic!("{smarts}: {e}"))
}

/// Returns the canonical SMILES of the products of each outcome.
fn run(smarts: &str, reactants: &[&str]) -> Vec<String> {
    let transform = transform(smarts);
    let molecules: Vec<CheckedMolecule> = reactants
        .iter()
        .map(|r| smiles::molecule(r).unwrap())
        .collect();
    let refs: Vec<&CheckedMolecule> = molecules.iter().collect();
    transform
        .run(&refs)
        .unwrap()
        .map(|outcome| {
            let products: Vec<String> = outcome
                .reaction()
                .products()
                .iter()
                .map(|p| p.canonical_smiles())
                .collect();
            products.join(".")
        })
        .collect()
}

fn canonical(input: &str) -> String {
    smiles::write_canonical(&smiles::molecule(input).unwrap())
}

fn error(smarts: &str) -> TransformError {
    match Transform::parse(smarts) {
        Err(TransformParseError::Transform(error)) => error,
        other => panic!("{smarts}: {other:?}"),
    }
}

#[test]
fn an_unmapped_reactant_atom_is_removed_and_a_product_atom_is_added() {
    assert_eq!(run("[C:1][OH]>>[C:1]Br", &["CCO"]), [canonical("CCBr")]);
}

#[test]
fn a_new_atom_written_as_a_wildcard_is_a_wildcard_atom() {
    assert_eq!(run("[C:1]Br>>[C:1]*", &["CCBr"]), [canonical("*CC")]);
    assert_eq!(run("[C:1]Br>>[C:1][#0]", &["CCBr"]), [canonical("*CC")]);
    // The wildcard gets the isotope label that the template states.
    assert_eq!(
        run(
            "[C:1](=[O:3])[N:2]>>[C:1](=[O:3])[1*].[2*][N:2]",
            &["CC(=O)NC"]
        ),
        [format!(
            "{}.{}",
            canonical("[1*]C(C)=O"),
            canonical("[2*]NC")
        )]
    );
}

#[test]
fn a_mapped_atom_written_as_a_wildcard_keeps_its_element() {
    assert_eq!(
        run("[C:1][Br:2]>>[C:1][*:2]", &["CCBr"]),
        [canonical("CCBr")]
    );
    assert_eq!(
        run("[C:1][Br:2]>>[C:1][#0:2]", &["CCBr"]),
        [canonical("CCBr")]
    );
}

#[test]
fn a_wildcard_of_a_molecule_goes_through_a_transform() {
    assert_eq!(
        run("[C:1](=O)Cl>>[C:1](=O)O", &["[1*]CC(=O)Cl"]),
        [canonical("[1*]CC(=O)O")]
    );
    // `[#0]` in a reactant template matches the wildcard, which is removed.
    assert_eq!(
        run("[1#0][c:1]>>N[c:1]", &["[1*]c1ccc([2*])cc1"]),
        [canonical("[2*]c1ccc(N)cc1")]
    );
}

#[test]
fn two_molecules_are_joined() {
    assert_eq!(
        run(
            "[C:1](=[O:2])[OH].[NX3;H2:3]>>[C:1](=[O:2])[N:3]",
            &["CC(=O)O", "NCC"]
        ),
        [canonical("CC(=O)NCC")]
    );
}

#[test]
fn each_product_template_gives_a_product() {
    assert_eq!(
        run(
            "[C:1](=[O:2])[O:3][C:4]>>[C:1](=[O:2])O.[O:3][C:4]",
            &["CC(=O)OCC"]
        ),
        [format!("{}.{}", canonical("CC(=O)O"), canonical("OCC"))]
    );
}

#[test]
fn the_hydrogen_counts_follow_the_new_bonds() {
    assert_eq!(
        run("[C:1]=[O:2]>>[C:1][O:2]", &["CC(C)=O"]),
        [canonical("CC(C)O")]
    );
    assert_eq!(
        run("[C:1][OH:2]>>[C:1]=[O:2]", &["CC(C)O"]),
        [canonical("CC(C)=O")]
    );
    assert_eq!(
        run("[N:1]>>[N+:1]C", &["CN(C)C"]),
        [canonical("C[N+](C)(C)C")]
    );
}

#[test]
fn a_stated_hydrogen_count_is_used() {
    assert_eq!(
        run("[C:1][O-:2]>>[C:1][OH0-:2]", &["C[O-]"]),
        [canonical("C[O-]")]
    );
    assert_eq!(run("[O:1]>>[OH3+:1]", &["O"]), [canonical("[OH3+]")]);
}

#[test]
fn a_charge_changes_only_if_the_product_template_states_it() {
    assert_eq!(run("[N+:1]>>[N:1]", &["C[NH3+]"]), [canonical("C[NH3+]")]);
    assert_eq!(run("[N+:1]>>[N+0:1]", &["C[NH3+]"]), [canonical("CN")]);
    assert_eq!(
        run("[O:1][H]>>[O-:1]", &["C(=O)O[H]"]),
        [canonical("C(=O)[O-]")]
    );
}

#[test]
fn atoms_outside_the_templates_stay() {
    assert_eq!(
        run("[c:1][Br]>>[c:1]C#N", &["Brc1ccc(OC)cc1"]),
        [canonical("N#Cc1ccc(OC)cc1")]
    );
}

#[test]
fn a_part_with_no_product_template_atom_is_discarded() {
    // The ethyl group of the ether leaves with the oxygen.
    assert_eq!(
        run("[c:1]O>>[c:1]Br", &["c1ccccc1OCC"]),
        [canonical("Brc1ccccc1")]
    );
}

#[test]
fn two_aromatic_atoms_are_joined_by_a_single_bond() {
    assert_eq!(
        run(
            "[c:1][B](O)O.[c:2][Br,I]>>[c:1][c:2]",
            &["OB(O)c1ccccc1", "Brc1ccncc1"]
        ),
        [canonical("c1ccccc1-c1ccncc1")]
    );
}

#[test]
fn a_component_group_closes_a_ring() {
    assert_eq!(
        run("([N;H2:1].[C:2]Br)>>[N:1][C:2]", &["NCCCCBr"]),
        [canonical("C1CCCN1")]
    );
    assert!(run("[N;H2:1].[C:2]Br>>[N:1][C:2]", &["NCCCCBr", "CC"]).is_empty());
}

#[test]
fn a_ring_is_made_from_two_molecules() {
    assert_eq!(
        run(
            "[C:1]=[C:2][C:3]=[C:4].[C:5]=[C:6]>>[C:1]1[C:2]=[C:3][C:4][C:5][C:6]1",
            &["C=CC=C", "C=C"]
        ),
        [canonical("C1CC=CCC1")]
    );
}

#[test]
fn each_distinct_outcome_is_returned_one_time() {
    // The two hydroxyl groups of the diol give the same product.
    assert_eq!(run("[C:1][OH]>>[C:1]Br", &["OCCO"]), [canonical("OCCBr")]);
    // The two groups of this diol give different products.
    assert_eq!(
        run("[C:1][OH]>>[C:1]Br", &["OCC(C)O"]),
        [canonical("BrCC(C)O"), canonical("OCC(C)Br")]
    );
}

#[test]
fn a_match_that_gives_too_many_bonds_gives_no_outcome() {
    assert!(run("[C:1]>>[C:1]=O", &["CC(C)(C)C"]).len() < 5);
    assert!(run("[CX4;H0:1]>>[C:1]C", &["CC(C)(C)C"]).is_empty());
}

#[test]
fn no_match_gives_no_outcome() {
    assert!(run("[C:1][OH]>>[C:1]Br", &["CCN"]).is_empty());
}

#[test]
fn a_centre_keeps_its_chirality_if_the_templates_state_none() {
    // The centre is not in the template.
    assert_eq!(
        run("[C:1][OH]>>[C:1]Br", &["OC[C@H](C)F"]),
        [canonical("BrC[C@H](C)F")]
    );
    // The centre is in the template and one neighbour is replaced.
    assert_eq!(
        run("[C:1][OH]>>[C:1]S", &["C[C@H](O)F"]),
        [canonical("C[C@H](S)F")]
    );
    assert_eq!(
        run("[C:1][OH]>>[C:1]S", &["C[C@@H](O)F"]),
        [canonical("C[C@@H](S)F")]
    );
}

#[test]
fn a_centre_that_gets_a_double_bond_loses_its_chirality() {
    // The β carbon of an elimination loses its hydrogen. It has three
    // neighbours and no lone pair, so it is not a centre.
    assert_eq!(
        run("[CX4;!H0:3][CX4:1]Br>>[C:3]=[C:1]", &["C[C@@H](F)CBr"]),
        [canonical("CC(F)=C")]
    );
}

#[test]
fn a_centre_is_inverted_if_the_templates_have_opposite_chirality() {
    let sn2 = "[C@:1]([*:2])([*:3])Br>>[C@@:1]([*:2])([*:3])O";
    let a = run(sn2, &["C[C@H](Br)F"]);
    let b = run(sn2, &["C[C@@H](Br)F"]);
    assert_eq!(a, [canonical("C[C@@H](O)F")]);
    assert_eq!(b, [canonical("C[C@H](O)F")]);
}

#[test]
fn a_centre_is_kept_if_the_templates_have_the_same_chirality() {
    let retention = "[C@:1]([*:2])([*:3])Br>>[C@:1]([*:2])([*:3])O";
    assert_eq!(run(retention, &["C[C@H](Br)F"]), [canonical("C[C@H](O)F")]);
    // The same chirality, with the neighbours written in another order.
    let reordered = "[C@:1]([*:2])([*:3])Br>>[C@@:1]([*:3])([*:2])O";
    assert_eq!(run(reordered, &["C[C@H](Br)F"]), [canonical("C[C@H](O)F")]);
}

#[test]
fn a_centre_loses_its_chirality_if_only_the_reactant_template_states_one() {
    assert_eq!(
        run(
            "[C@:1]([*:2])([*:3])Br>>[C:1]([*:2])([*:3])O",
            &["C[C@H](Br)F"]
        ),
        [canonical("CC(O)F")]
    );
}

#[test]
fn a_centre_gets_the_chirality_of_the_product_template() {
    let made = run(
        "[C:1](=[O:2])([C:3])[F:4]>>[C@:1]([OH:2])([C:3])([F:4])",
        &["CC(=O)F"],
    );
    assert_eq!(made, [canonical("[C@H](O)(C)F")]);
}

#[test]
fn a_double_bond_keeps_its_geometry() {
    assert_eq!(
        run("[C:1][OH]>>[C:1]Br", &["OC/C=C/C"]),
        [canonical("BrC/C=C/C")]
    );
    assert_eq!(
        run("[C:1]=[C:2][Cl]>>[C:1]=[C:2]Br", &["C/C=C/Cl"]),
        [canonical("C/C=C/Br")]
    );
}

#[test]
fn a_double_bond_gets_the_geometry_of_the_product_template() {
    assert_eq!(
        run(
            "[C:1][C:2]#[C:3][C:4]>>[C:1]/[C:2]=[C:3]\\[C:4]",
            &["CC#CCC"]
        ),
        [canonical("C/C=C\\CC")]
    );
}

#[test]
fn an_outcome_is_a_reaction_with_atom_maps() {
    let transform = transform("[C:1][OH]>>[C:1]Br");
    let ethanol = smiles::molecule("CCO").unwrap();
    let outcome = transform.run(&[&ethanol]).unwrap().next().unwrap();
    assert_eq!(
        outcome.reaction().to_smiles(),
        "[CH3:1][CH2:2][OH:3]>>[CH3:1][CH2:2]Br"
    );
    let centre = outcome.reaction().centre();
    assert_eq!(centre.atoms(), [MapNumber::new(2).unwrap()]);
}

#[test]
fn the_number_of_molecules_is_the_number_of_reactant_templates() {
    let transform = transform("[C:1][OH].[N:2]>>[C:1][N:2]");
    let ethanol = smiles::molecule("CCO").unwrap();
    assert_eq!(
        transform.run(&[&ethanol]).unwrap_err(),
        RunError::WrongReactantCount {
            expected: 2,
            found: 1
        }
    );
}

#[test]
fn a_transform_is_checked_when_it_is_made() {
    assert_eq!(
        error("[C:1][C:1]>>[C:1]"),
        TransformError::DuplicateClass(Role::Reactant, MapNumber::new(1).unwrap())
    );
    assert_eq!(
        error("[C:1]>>[C:1][C,N]"),
        TransformError::NoElement {
            template: 0,
            atom: 1
        }
    );
    assert_eq!(
        error("[C:1]>>[C:1]~O"),
        TransformError::NoOrder { template: 0 }
    );
    // A bond that the reactant template has can stay as it is.
    assert!(Transform::parse("[C:1]~[O:2]>>[C:1]~[O:2]").is_ok());
}

#[test]
fn a_transform_is_reversed_if_its_reactant_side_can_be_built() {
    let forward = transform("[C:1](=[O:2])O.[N:3]>>[C:1](=[O:2])[N:3]");
    let retro = forward.reversed().unwrap();
    let amide = smiles::molecule("CC(=O)NCC").unwrap();
    let outcomes: Vec<String> = retro
        .run(&[&amide])
        .unwrap()
        .map(|o| o.into_reaction().reversed().key())
        .collect();
    assert_eq!(outcomes, ["CC(=O)O.CCN>>CCNC(C)=O"]);
    assert!(transform("[C:1][F,Cl]>>[C:1]O").reversed().is_err());
}

#[test]
fn a_changed_aromatic_ring_gets_a_new_kekule_form() {
    // The exocyclic bond becomes double, so the double bonds of the ring
    // move. The ring is then a pyridone and not aromatic.
    assert_eq!(
        run(
            "[N,O,P,S;-1:1]-[a+0:2]:[n,o,p,s;+1:3]>>[*-0:1]=[*:2]:[*+0:3]",
            &["[O-]c1cccc[n+]1C"]
        ),
        [canonical("CN1C=CC=CC1=O")]
    );
    // The exocyclic bond becomes single, so the ring becomes aromatic.
    assert_eq!(
        run(
            "[n,o,p,s;-1:1]:[a:2]=[N,O,P,S;+1:3]>>[*-0:1]:[*:2]-[*+0:3]",
            &["[n-]1c(=[N+](C)C)cccc1"]
        ),
        [canonical("CN(C)c1ccccn1")]
    );
}

#[test]
fn an_outcome_records_the_atom_of_each_class() {
    // 1,2-Diaminopropane has two NH2 groups, so the coupling has two
    // outcomes. Each outcome records the nitrogen that it acylated.
    let transform = transform("[C:1](=[O:2])[OH].[NX3;H2:3]>>[C:1](=[O:2])[N:3]");
    let acid = smiles::molecule("CC(=O)O").unwrap();
    let diamine = smiles::molecule("NCC(C)N").unwrap();
    let nitrogens: Vec<(usize, usize)> = transform
        .run(&[&acid, &diamine])
        .unwrap()
        .map(|outcome| {
            let found = outcome.atom_of(3).unwrap();
            (found.molecule, found.atom.index())
        })
        .collect();
    assert_eq!(nitrogens.len(), 2);
    assert!(nitrogens.contains(&(1, 0)));
    assert!(nitrogens.contains(&(1, 4)));
}

#[test]
fn an_outcome_lists_only_the_atoms_with_a_class() {
    let transform = transform("[C:1][OH]>>[C:1]Br");
    let ethanol = smiles::molecule("CCO").unwrap();
    let outcome = transform.run(&[&ethanol]).unwrap().next().unwrap();
    let matched: Vec<(u32, usize, usize)> = outcome
        .matched()
        .iter()
        .map(|found| (found.class, found.template, found.atom.index()))
        .collect();
    assert_eq!(matched, [(1, 0, 1)]);
    assert_eq!(outcome.atom_of(2), None);
}

/// Returns the reaction key of each outcome of `run_unordered`.
fn unordered(smarts: &str, flask: &[&str]) -> Vec<String> {
    let transform = transform(smarts);
    let molecules: Vec<CheckedMolecule> = flask
        .iter()
        .map(|input| smiles::molecule(input).unwrap())
        .collect();
    let refs: Vec<&CheckedMolecule> = molecules.iter().collect();
    transform
        .run_unordered(&refs)
        .map(|outcome| outcome.reaction().key())
        .collect()
}

#[test]
fn an_unordered_run_does_not_depend_on_the_order_of_the_flask() {
    let amide = "[C:1](=[O:2])[OH].[NX3;H2:3]>>[C:1](=[O:2])[N:3]";
    let expected = ["CC(=O)O.CCN>>CCNC(C)=O"];
    assert_eq!(unordered(amide, &["CC(=O)O", "NCC"]), expected);
    assert_eq!(unordered(amide, &["NCC", "CC(=O)O"]), expected);
}

#[test]
fn a_flask_can_hold_molecules_that_do_not_react() {
    let amide = "[C:1](=[O:2])[OH].[NX3;H2:3]>>[C:1](=[O:2])[N:3]";
    assert_eq!(
        unordered(amide, &["O", "NCC", "ClCCl", "CC(=O)O"]),
        ["CC(=O)O.CCN>>CCNC(C)=O"]
    );
}

#[test]
fn one_molecule_is_not_used_for_two_templates() {
    let coupling = "[C:1]Br.[C:2]Br>>[C:1][C:2]";
    assert!(unordered(coupling, &["CBr"]).is_empty());
    // The two assignments of two equal molecules give one reaction.
    assert_eq!(unordered(coupling, &["CBr", "CBr"]), ["CBr.CBr>>CC"]);
}

#[test]
fn a_flask_with_too_few_molecules_has_no_outcome() {
    let amide = "[C:1](=[O:2])[OH].[NX3;H2:3]>>[C:1](=[O:2])[N:3]";
    assert!(unordered(amide, &["CC(=O)O"]).is_empty());
    assert!(unordered(amide, &[]).is_empty());
}

#[test]
fn unordered_outcomes_follow_the_positions_in_the_flask() {
    // The assignment (0, 1) comes before the assignment (2, 1).
    let amide = "[C:1](=[O:2])[OH].[NX3;H2:3]>>[C:1](=[O:2])[N:3]";
    assert_eq!(
        unordered(amide, &["CC(=O)O", "NCC", "CCC(=O)O"]),
        ["CC(=O)O.CCN>>CCNC(C)=O", "CCC(=O)O.CCN>>CCNC(=O)CC"]
    );
    assert_eq!(
        unordered(amide, &["CCC(=O)O", "NCC", "CC(=O)O"]),
        ["CCC(=O)O.CCN>>CCNC(=O)CC", "CC(=O)O.CCN>>CCNC(C)=O"]
    );
}

#[test]
fn a_molecule_given_two_times_gives_one_outcome() {
    // The assignments (0, 2) and (1, 2) give the same reaction.
    let amide = "[C:1](=[O:2])[OH].[NX3;H2:3]>>[C:1](=[O:2])[N:3]";
    assert_eq!(
        unordered(amide, &["CC(=O)O", "CC(=O)O", "NCC"]),
        ["CC(=O)O.CCN>>CCNC(C)=O"]
    );
}

#[test]
fn an_unordered_outcome_gives_the_position_of_each_molecule_in_the_flask() {
    let transform = transform("[C:1](=[O:2])[OH].[NX3;H2:3]>>[C:1](=[O:2])[N:3]");
    let water = smiles::molecule("O").unwrap();
    let amine = smiles::molecule("NCC").unwrap();
    let acid = smiles::molecule("CC(=O)O").unwrap();
    let outcome = transform
        .run_unordered(&[&water, &amine, &acid])
        .next()
        .unwrap();
    let carbon = outcome.atom_of(1).unwrap();
    let nitrogen = outcome.atom_of(3).unwrap();
    assert_eq!((carbon.template, carbon.molecule), (0, 2));
    assert_eq!((nitrogen.template, nitrogen.molecule), (1, 1));
}

/// Returns the canonical SMILES of the products of each outcome of
/// `transform` on `reactants`.
fn products_of(transform: &Transform, reactants: &[&str]) -> Vec<String> {
    let molecules: Vec<CheckedMolecule> = reactants
        .iter()
        .map(|r| smiles::molecule(r).unwrap())
        .collect();
    let refs: Vec<&CheckedMolecule> = molecules.iter().collect();
    transform
        .run(&refs)
        .unwrap()
        .map(|outcome| {
            let products: Vec<String> = outcome
                .reaction()
                .products()
                .iter()
                .map(|p| p.canonical_smiles())
                .collect();
            products.join(".")
        })
        .collect()
}

#[test]
fn a_centre_change_inverts_a_centre_that_the_templates_do_not_state() {
    let sn2 = transform("[CX4:1][Br:3].[O-:2]>>[C:1]-[O+0:2].[-:3]")
        .with_centre_change(1, CentreChange::Inverted)
        .unwrap();
    // A secondary and a tertiary centre are inverted.
    assert_eq!(
        products_of(&sn2, &["C[C@H](Br)CC", "[OH-]"]),
        [format!("{}.[Br-]", canonical("C[C@@H](O)CC"))]
    );
    assert_eq!(
        products_of(&sn2, &["C[C@](F)(Br)CC", "[OH-]"]),
        [format!("{}.[Br-]", canonical("C[C@@](F)(O)CC"))]
    );
    // A carbon with no chirality gets none, and another centre of the
    // molecule keeps its chirality.
    assert_eq!(
        products_of(&sn2, &["BrC[C@H](C)F", "[OH-]"]),
        [format!("{}.[Br-]", canonical("OC[C@H](C)F"))]
    );
}

#[test]
fn a_centre_change_removes_a_chirality() {
    let sn1 = transform("[CX4:1]Br>>[C:1]O")
        .with_centre_change(1, CentreChange::Removed)
        .unwrap();
    assert_eq!(products_of(&sn1, &["C[C@H](Br)CC"]), [canonical("CC(O)CC")]);
}

#[test]
fn a_centre_change_needs_a_mapped_atom() {
    let made = transform("[CX4:1]Br>>[C:1]O").with_centre_change(2, CentreChange::Inverted);
    assert_eq!(made, Err(TransformError::NoMappedAtom(2)));
}

/// The olefination of a C=O by a phosphorus ylide, with a trans geometry
/// for the new double bond.
fn trans_olefination() -> Transform {
    transform("[C:1]=[O:3].[C:2]=[P:4]>>[C:1]=[C:2].[O:3]=[P:4]")
        .with_trans_bond(1, 2)
        .unwrap()
}

/// Returns the canonical SMILES of the first product of each outcome.
fn alkenes_of(transform: &Transform, reactants: &[&str]) -> Vec<String> {
    products_of(transform, reactants)
        .iter()
        .map(|products| products.split('.').next().unwrap().to_owned())
        .collect()
}

#[test]
fn a_trans_bond_is_trans_if_each_end_has_one_hydrogen() {
    assert_eq!(
        alkenes_of(&trans_olefination(), &["CC=O", "CCC=P(C)(C)C"]),
        [canonical("C/C=C/CC")]
    );
}

#[test]
fn a_trans_bond_has_no_geometry_if_an_end_has_two_or_no_hydrogens() {
    // A trisubstituted, a tetrasubstituted and a terminal alkene.
    for (carbonyl, ylide, alkene) in [
        ("CCC(C)=O", "CC=P(C)(C)C", "CCC(C)=CC"),
        ("CCC(C)=O", "CCC(C)=P(C)(C)C", "CCC(C)=C(C)CC"),
        ("CC=O", "C=P(C)(C)C", "CC=C"),
    ] {
        assert_eq!(
            alkenes_of(&trans_olefination(), &[carbonyl, ylide]),
            [canonical(alkene)]
        );
    }
}

#[test]
fn a_trans_bond_in_a_new_ring_has_no_geometry() {
    // The two ends are in one molecule, and the product is cyclopentene.
    let closure = transform("([C:1]=[O:3].[C:2]=[P:4])>>[C:1]=[C:2].[O:3]=[P:4]")
        .with_trans_bond(1, 2)
        .unwrap();
    assert_eq!(
        alkenes_of(&closure, &["O=CCCCC=P(C)(C)C"]),
        [canonical("C1=CCCC1")]
    );
}

#[test]
fn a_trans_bond_does_not_change_another_double_bond() {
    assert_eq!(
        alkenes_of(&trans_olefination(), &["C/C=C\\CC=O", "CC=P(C)(C)C"]),
        [canonical("C/C=C\\C/C=C/C")]
    );
}

#[test]
fn a_trans_bond_needs_two_mapped_atoms() {
    let made = transform("[C:1]=[O:2]>>[C:1]=C").with_trans_bond(1, 5);
    assert_eq!(made, Err(TransformError::NoMappedAtom(5)));
}
