//! Tests of the matcher with queries built in code and from molecules.

use std::num::NonZeroUsize;

use mm_core::{Aromaticity, Element, Geometry, MoleculeBuilder, Winding};
use mm_query::{
    AtomPrimitive as A, BondPrimitive as B, Expr, MatchOptions, Query, QueryBuilder, QueryError,
    QueryNeighbour, Stereo, Target, Uniqueness,
};

fn element(e: Element) -> Expr<A> {
    A::Element(e).into()
}

fn and(items: impl IntoIterator<Item = A>) -> Expr<A> {
    Expr::And(items.into_iter().map(Expr::Primitive).collect())
}

/// Returns a query of one atom.
fn atom(expr: impl Into<Expr<A>>) -> Query {
    let mut b = QueryBuilder::new();
    b.add_atom(expr);
    b.build()
}

/// Returns a chain query: atoms joined in order by the bonds.
fn chain(atoms: Vec<Expr<A>>, bonds: Vec<Expr<B>>) -> Query {
    let mut b = QueryBuilder::new();
    let ids: Vec<_> = atoms.into_iter().map(|a| b.add_atom(a)).collect();
    for (pair, bond) in ids.windows(2).zip(bonds) {
        b.add_bond(pair[0], pair[1], bond).unwrap();
    }
    b.build()
}

/// Returns the number of unique matches of `query` in the molecule of
/// `smiles`.
fn count(query: &Query, smiles: &str) -> usize {
    count_with(query, smiles, MatchOptions::default())
}

fn count_with(query: &Query, smiles: &str, options: MatchOptions) -> usize {
    let molecule = mm_parse::smiles::molecule(smiles).unwrap();
    let target = Target::new(&molecule);
    query.matches(&target, options).count()
}

fn query_of(smiles: &str) -> Query {
    Query::from_molecule(&mm_parse::smiles::molecule(smiles).unwrap())
}

const C: Element = Element::Carbon;
const N: Element = Element::Nitrogen;
const O: Element = Element::Oxygen;

#[test]
fn an_atom_query_matches_each_atom_of_its_element() {
    assert_eq!(count(&atom(element(C)), "CCO"), 2);
    assert_eq!(count(&atom(element(O)), "CCO"), 1);
    assert_eq!(count(&atom(element(N)), "CCO"), 0);
    assert_eq!(count(&atom(A::Any), "CCO"), 3);
}

#[test]
fn hydrogen_counts_include_hydrogen_atoms() {
    // Methanol written with explicit hydrogen atoms.
    let q = atom(and([A::Element(C), A::TotalHydrogens(3)]));
    assert_eq!(count(&q, "[H]C([H])([H])O"), 1);
    assert_eq!(count(&q, "CO"), 1);
    let implicit = atom(and([A::Element(C), A::ImplicitHydrogens(3)]));
    assert_eq!(count(&implicit, "[H]C([H])([H])O"), 0);
    assert_eq!(
        count(&atom(element(Element::Hydrogen)), "[H]C([H])([H])O"),
        3
    );
}

#[test]
fn degree_connectivity_and_valence() {
    // Isobutane: three CH3 and one CH.
    assert_eq!(count(&atom(A::Degree(1)), "CC(C)C"), 3);
    assert_eq!(count(&atom(A::Degree(3)), "CC(C)C"), 1);
    assert_eq!(count(&atom(A::Connectivity(4)), "CC(C)C"), 4);
    // The carbonyl carbon of acetone has a valence of 4 and the oxygen 2.
    assert_eq!(
        count(&atom(and([A::Valence(4), A::Degree(3)])), "CC(=O)C"),
        1
    );
    assert_eq!(
        count(&atom(and([A::Element(O), A::Valence(2)])), "CC(=O)C"),
        1
    );
}

#[test]
fn charge_and_isotope() {
    assert_eq!(count(&atom(A::Charge(-1)), "CC(=O)[O-]"), 1);
    assert_eq!(count(&atom(A::Charge(0)), "CC(=O)[O-]"), 3);
    assert_eq!(count(&atom(A::Isotope(13)), "C[13CH2]O"), 1);
    assert_eq!(count(&atom(A::Isotope(12)), "CCO"), 0);
}

#[test]
fn hetero_neighbours_are_not_carbon_and_not_hydrogen() {
    // Acetamide. The carbonyl carbon has an oxygen and a nitrogen.
    let acetamide = "CC(=O)N";
    assert_eq!(count(&atom(A::HeteroNeighbours(2)), acetamide), 1);
    assert_eq!(count(&atom(A::HeteroNeighbours(0)), acetamide), 3);
    // A hydrogen atom is not counted.
    assert_eq!(count(&atom(A::HeteroNeighbours(1)), "[H]OC"), 2);
}

#[test]
fn ring_primitives() {
    // Decalin: two fused six-membered rings. The fusion atoms are in two
    // rings and have three ring bonds.
    let decalin = "C1CCC2CCCCC2C1";
    assert_eq!(count(&atom(A::InRing), decalin), 10);
    assert_eq!(count(&atom(A::RingCount(2)), decalin), 2);
    assert_eq!(count(&atom(A::RingBonds(3)), decalin), 2);
    assert_eq!(count(&atom(A::SmallestRing(6)), decalin), 10);
    // Methylcyclopropane.
    assert_eq!(count(&atom(A::RingCount(0)), "CC1CC1"), 1);
    assert_eq!(count(&atom(A::SmallestRing(3)), "CC1CC1"), 3);
    let ring_bond = chain(vec![element(C), element(C)], vec![B::Ring.into()]);
    assert_eq!(count(&ring_bond, "CC1CC1"), 3);
}

#[test]
fn aromaticity_is_perceived_whatever_the_input_says() {
    let aromatic_carbon = atom(and([A::Element(C), A::Aromatic]));
    assert_eq!(count(&aromatic_carbon, "c1ccccc1"), 6);
    assert_eq!(count(&aromatic_carbon, "C1=CC=CC=C1"), 6);
    assert_eq!(count(&aromatic_carbon, "C1=CCCC=C1"), 0);
    // Pyrrole: the nitrogen is aromatic too.
    assert_eq!(count(&atom(A::Aromatic), "c1cc[nH]c1"), 5);
    assert_eq!(count(&atom(A::Aliphatic), "Cc1ccccc1"), 1);
}

#[test]
fn the_target_rule_decides_a_ring_written_aromatic_that_fails_huckels_rule() {
    // Cyclooctatetraene has 8 π electrons.
    let molecule = mm_parse::smiles::molecule("c1ccccccc1").unwrap();
    let aromatic = atom(A::Aromatic);
    let count_by = |rule| {
        let target = Target::with_aromaticity(&molecule, rule);
        aromatic.matches(&target, MatchOptions::default()).count()
    };
    assert_eq!(count_by(Aromaticity::Huckel), 0);
    assert_eq!(count_by(Aromaticity::StatedOrHuckel), 8);
    assert_eq!(count(&aromatic, "c1ccccccc1"), 0);
}

#[test]
fn single_and_double_bonds_do_not_match_aromatic_bonds() {
    let double = chain(vec![element(C), element(C)], vec![B::Double.into()]);
    assert_eq!(count(&double, "C1=CC=CC=C1"), 0);
    assert_eq!(count(&double, "C=CC=C"), 2);
    let aromatic = chain(vec![element(C), element(C)], vec![B::Aromatic.into()]);
    assert_eq!(count(&aromatic, "C1=CC=CC=C1"), 6);
    let unwritten = chain(vec![element(C), element(C)], vec![B::unwritten()]);
    assert_eq!(count(&unwritten, "Cc1ccccc1"), 7);
    let any = chain(vec![element(C), element(C)], vec![B::Any.into()]);
    assert_eq!(count(&any, "C=CC#C"), 3);
}

#[test]
fn logical_operators() {
    // Carbon or nitrogen, but not in a ring.
    let expr = Expr::And(vec![
        Expr::Or(vec![element(C), element(N)]),
        Expr::Primitive(A::InRing).negated(),
    ]);
    assert_eq!(count(&atom(expr), "NCC1CCCO1"), 2);
    assert_eq!(count(&atom(Expr::Or(vec![])), "CCO"), 0);
    assert_eq!(count(&atom(Expr::And(vec![])), "CCO"), 3);
}

#[test]
fn a_ring_query_closes_on_the_target() {
    let ring = query_of("C1CCCCC1");
    assert_eq!(count(&ring, "C1CCCCC1"), 1);
    assert_eq!(count(&ring, "C1CCCCCC1"), 0);
    // A six-membered chain is not a ring.
    assert_eq!(count(&ring, "CCCCCC"), 0);
}

#[test]
fn uniqueness_by_atom_set_or_by_mapping() {
    let benzene = query_of("c1ccccc1");
    let mapping = MatchOptions {
        uniqueness: Uniqueness::Mapping,
        ..MatchOptions::default()
    };
    assert_eq!(count(&benzene, "c1ccccc1"), 1);
    assert_eq!(count_with(&benzene, "c1ccccc1", mapping), 12);
    // Naphthalene has two benzene rings.
    assert_eq!(count(&benzene, "c1ccc2ccccc2c1"), 2);
    let ethane = query_of("CC");
    assert_eq!(count(&ethane, "CCC"), 2);
    assert_eq!(count_with(&ethane, "CCC", mapping), 4);
}

#[test]
fn a_limit_stops_the_search() {
    let options = MatchOptions {
        limit: NonZeroUsize::new(2),
        ..MatchOptions::default()
    };
    assert_eq!(count_with(&atom(element(C)), "CCCCC", options), 2);
}

#[test]
fn the_target_can_have_more_bonds_than_the_query() {
    // A chain of three carbons matches inside cyclopropane. All six maps
    // cover the same three atoms.
    let propane = query_of("CCC");
    let mapping = MatchOptions {
        uniqueness: Uniqueness::Mapping,
        ..MatchOptions::default()
    };
    assert_eq!(count(&propane, "C1CC1"), 1);
    assert_eq!(count_with(&propane, "C1CC1", mapping), 6);
}

#[test]
fn parts_of_a_query_match_independently() {
    let two = query_of("O.O");
    assert_eq!(count(&two, "OCCO"), 1);
    assert_eq!(count(&two, "CCO"), 0);
    // Two parts can match in one connected part of the target.
    assert_eq!(count(&query_of("C.O"), "CO"), 1);
}

#[test]
fn a_query_larger_than_the_target_has_no_match() {
    assert_eq!(count(&query_of("CCCC"), "CCC"), 0);
    assert_eq!(count(&Query::default(), "CCC"), 0);
}

#[test]
fn a_match_maps_query_atoms_and_bonds() {
    let q = query_of("C=O");
    let molecule = mm_parse::smiles::molecule("CC(=O)O").unwrap();
    let target = Target::new(&molecule);
    let found = q.first_match(&target).unwrap();
    let atoms: Vec<usize> = found.atoms().iter().map(|a| a.index()).collect();
    assert_eq!(atoms, [1, 2]);
    let bond = molecule.bond(found.bonds()[0]);
    assert_eq!(bond.atoms(), (found.atoms()[0], found.atoms()[1]));
}

#[test]
fn a_molecule_query_ignores_hydrogen_counts_and_neutral_charges() {
    assert_eq!(count(&query_of("CO"), "CCOC"), 2);
    assert_eq!(count(&query_of("CC(=O)O"), "CC(=O)[O-]"), 1);
    assert_eq!(count(&query_of("CC(=O)[O-]"), "CC(=O)O"), 0);
    // Hydrogen atoms of the query are left out.
    assert_eq!(count(&query_of("[H]OC"), "CCO"), 1);
    // A Kekulé query matches an aromatic ring.
    assert_eq!(count(&query_of("C1=CC=CC=C1"), "Oc1ccccc1"), 1);
}

#[test]
fn a_molecule_matches_itself() {
    for smiles in [
        "CCO",
        "c1ccc2ccccc2c1",
        "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
        "C1CC2CCC1C2",
        "N[C@@H](C)C(=O)O",
        "F/C=C/F",
        "C12C3C4C1C5C2C3C45",
    ] {
        let molecule = mm_parse::smiles::molecule(smiles).unwrap();
        let target = Target::new(&molecule);
        let q = Query::from_molecule(&molecule);
        let checked = MatchOptions {
            stereo: Stereo::Checked,
            ..MatchOptions::default()
        };
        assert!(q.matches(&target, checked).next().is_some(), "{smiles}");
    }
}

#[test]
fn a_wildcard_of_a_molecule_matches_any_atom() {
    // A wildcard bonded to an oxygen.
    let q = query_of("*O");
    assert_eq!(count(&q, "CO"), 1);
    assert_eq!(count(&q, "NO"), 1);
    assert_eq!(count(&q, "OO"), 1);
    assert_eq!(count(&q, "*O"), 1);
    assert_eq!(count(&q, "O"), 0);
}

#[test]
fn the_label_of_a_wildcard_of_a_molecule_is_not_compared() {
    let q = query_of("[1*]c1ccccc1");
    assert_eq!(count(&q, "Cc1ccccc1"), 1);
    assert_eq!(count(&q, "[2*]c1ccccc1"), 1);
    assert_eq!(count(&q, "c1ccccc1"), 0);
    // The isotope of an atom of an element is compared.
    assert_eq!(count(&query_of("[13CH3]c1ccccc1"), "Cc1ccccc1"), 0);
}

#[test]
fn the_charge_of_a_wildcard_of_a_molecule_is_compared() {
    let q = query_of("[*+]C");
    assert_eq!(count(&q, "C[NH3+]"), 1);
    assert_eq!(count(&q, "CN"), 0);
}

#[test]
fn the_wildcard_primitive_matches_only_a_wildcard_of_the_target() {
    let wildcard = atom(A::Wildcard);
    assert_eq!(count(&wildcard, "*c1ccc([1*])cc1"), 2);
    assert_eq!(count(&wildcard, "Cc1ccccc1"), 0);
    // Each other primitive tests a wildcard as it tests each other atom.
    assert_eq!(count(&atom(A::Any), "*C"), 2);
    assert_eq!(count(&atom(A::Isotope(1)), "[1*]C*"), 1);
    assert_eq!(count(&atom(A::Degree(1)), "*C*"), 2);
    assert_eq!(count(&atom(element(Element::Carbon).negated()), "*C"), 1);
    // A wildcard is a neighbour that is not carbon and not hydrogen.
    assert_eq!(count(&atom(A::HeteroNeighbours(1)), "*C"), 1);
}

#[test]
fn recursive_queries_test_the_surroundings_of_an_atom() {
    // An oxygen bonded to a carbonyl carbon: $(O[C]=O).
    let acid_oxygen = {
        let mut b = QueryBuilder::new();
        let o = b.add_atom(element(O));
        let c = b.add_atom(element(C));
        let o2 = b.add_atom(element(O));
        b.add_bond(o, c, B::Single).unwrap();
        b.add_bond(c, o2, B::Double).unwrap();
        b.build()
    };
    let q = atom(and([
        A::Element(O),
        A::TotalHydrogens(1),
        A::Recursive(acid_oxygen.into()),
    ]));
    assert_eq!(count(&q, "OCC(=O)O"), 1);
    assert_eq!(count(&q, "OCCO"), 0);
}

#[test]
fn chirality_is_tested_only_when_asked() {
    let checked = MatchOptions {
        stereo: Stereo::Checked,
        ..MatchOptions::default()
    };
    let l_alanine = query_of("N[C@@H](C)C(=O)O");
    assert_eq!(count_with(&l_alanine, "N[C@@H](C)C(=O)O", checked), 1);
    assert_eq!(count_with(&l_alanine, "N[C@H](C)C(=O)O", checked), 0);
    assert_eq!(count_with(&l_alanine, "NC(C)C(=O)O", checked), 0);
    assert_eq!(count(&l_alanine, "N[C@H](C)C(=O)O"), 1);
    // L-alanine written in another order. The neighbours are an even
    // permutation of the first order, so the chirality symbol (`@@`) is the
    // same.
    assert_eq!(count_with(&l_alanine, "OC(=O)[C@@H](N)C", checked), 1);
    assert_eq!(count_with(&l_alanine, "OC(=O)[C@H](N)C", checked), 0);
    // As part of a larger molecule, with an explicit hydrogen atom.
    assert_eq!(count_with(&l_alanine, "[H][C@](N)(C)C(=O)O", checked), 1);
}

#[test]
fn a_query_centre_with_three_atoms_maps_the_fourth_to_the_rest() {
    // N, C and C(=O) around the alpha carbon, written in code.
    let mut b = QueryBuilder::new();
    let n = b.add_atom(element(N));
    let ca = b.add_atom(element(C));
    let cb = b.add_atom(element(C));
    let c = b.add_atom(element(C));
    for x in [n, cb, c] {
        b.add_bond(ca, x, B::Single).unwrap();
    }
    // As in N[C@@H](C)C: viewed from N, the hydrogen, C and C run
    // clockwise.
    let order = [
        QueryNeighbour::Atom(n),
        QueryNeighbour::Other,
        QueryNeighbour::Atom(cb),
        QueryNeighbour::Atom(c),
    ];
    b.set_chirality(ca, order, Winding::Clockwise).unwrap();
    let q = b.build();
    let checked = MatchOptions {
        stereo: Stereo::Checked,
        ..MatchOptions::default()
    };
    // The match maps cb and c to the two carbons in both ways. Only one of
    // the two ways agrees, so each molecule has one match.
    assert_eq!(count_with(&q, "N[C@@H](C)C(=O)O", checked), 1);
    assert_eq!(count_with(&q, "N[C@H](C)C(=O)O", checked), 1);
    let mapping = MatchOptions {
        uniqueness: Uniqueness::Mapping,
        ..checked
    };
    assert_eq!(count_with(&q, "N[C@@H](C)C(=O)O", mapping), 1);
}

#[test]
fn double_bond_geometry_is_tested_only_when_asked() {
    let checked = MatchOptions {
        stereo: Stereo::Checked,
        ..MatchOptions::default()
    };
    let trans = query_of("F/C=C/F");
    assert_eq!(count_with(&trans, "F/C=C/F", checked), 1);
    assert_eq!(count_with(&trans, "F/C=C\\F", checked), 0);
    assert_eq!(count_with(&trans, "FC=CF", checked), 0);
    assert_eq!(count(&trans, "F/C=C\\F"), 1);
    assert_eq!(count_with(&trans, "CC/C(F)=C/F", checked), 0);
    assert_eq!(count_with(&trans, "CC/C(F)=C\\F", checked), 1);
}

#[test]
fn a_target_needs_known_hydrogens() {
    let mut b = MoleculeBuilder::new();
    b.add_atom(Element::Carbon);
    let molecule = b.build(mm_core::Hydrogens::AsStated).unwrap();
    // `Target::new` takes a checked molecule, and the check fails.
    assert!(molecule.as_checked().is_err());
    assert!(molecule.infer_hydrogens().as_checked().is_ok());
}

#[test]
fn a_molecule_query_keeps_the_stereo_of_a_left_out_hydrogen_atom() {
    let checked = MatchOptions {
        stereo: Stereo::Checked,
        ..MatchOptions::default()
    };
    // The hydrogen is trans to F, so Cl is cis to F.
    let cis = query_of("[H]/C(Cl)=C/F");
    assert_eq!(count_with(&cis, "Cl/C=C\\F", checked), 1);
    assert_eq!(count_with(&cis, "Cl/C=C/F", checked), 0);
    // This L-alanine has its hydrogen as an atom. The query leaves it out.
    let l_alanine = query_of("[H][C@](N)(C)C(=O)O");
    assert_eq!(count_with(&l_alanine, "N[C@@H](C)C(=O)O", checked), 1);
    assert_eq!(count_with(&l_alanine, "N[C@H](C)C(=O)O", checked), 0);
}

#[test]
fn a_target_finds_its_aromatic_atoms() {
    let pyridine = mm_parse::smiles::molecule("c1ccncc1").unwrap();
    let target = Target::new(&pyridine);
    assert!(pyridine.atoms().all(|a| target.is_aromatic_atom(a.id())));
    let toluene = mm_parse::smiles::molecule("Cc1ccccc1").unwrap();
    let target = Target::new(&toluene);
    let aromatic: Vec<bool> = toluene
        .atoms()
        .map(|a| target.is_aromatic_atom(a.id()))
        .collect();
    assert_eq!(aromatic, [false, true, true, true, true, true, true]);
}

#[test]
fn the_target_rule_decides_which_atoms_are_aromatic() {
    // Cyclooctatetraene written aromatic fails Hückel's rule.
    let molecule = mm_parse::smiles::molecule("c1ccccccc1").unwrap();
    let first = molecule.atoms().next().unwrap().id();
    let huckel = Target::with_aromaticity(&molecule, Aromaticity::Huckel);
    assert!(!huckel.is_aromatic_atom(first));
    let stated = Target::with_aromaticity(&molecule, Aromaticity::StatedOrHuckel);
    assert!(stated.is_aromatic_atom(first));
}

#[test]
fn a_query_bond_needs_two_distinct_unbonded_atoms_of_the_query() {
    let mut other = QueryBuilder::new();
    let [_, _, stray] = [C; 3].map(|e| other.add_atom(element(e)));
    let mut b = QueryBuilder::new();
    let c = b.add_atom(element(C));
    let o = b.add_atom(element(O));
    assert_eq!(
        b.add_bond(c, stray, B::Single),
        Err(QueryError::UnknownAtom(stray))
    );
    assert_eq!(b.set_class(stray, 1), Err(QueryError::UnknownAtom(stray)));
    assert_eq!(b.add_bond(c, c, B::Single), Err(QueryError::SelfBond(c)));
    b.add_bond(c, o, B::Single).unwrap();
    assert_eq!(
        b.add_bond(o, c, B::Double),
        Err(QueryError::DuplicateBond(o, c))
    );
}

#[test]
fn a_query_centre_needs_three_bonded_atoms_and_one_chirality() {
    // The centre is a carbon with N, O and F. The fourth neighbour is open.
    let mut b = QueryBuilder::new();
    let centre = b.add_atom(element(C));
    let [n, o, f] = [N, O, Element::Fluorine].map(|e| b.add_atom(element(e)));
    let unbonded = b.add_atom(element(C));
    for x in [n, o, f] {
        b.add_bond(centre, x, B::Single).unwrap();
    }
    let atom = QueryNeighbour::Atom;
    let other = QueryNeighbour::Other;
    let invalid = Err(QueryError::InvalidCentre(centre));
    let clockwise = Winding::Clockwise;
    // Two neighbours are open.
    let two_open = [atom(n), atom(o), other, other];
    assert_eq!(b.set_chirality(centre, two_open, clockwise), invalid);
    // The same atom occurs twice.
    let repeated = [atom(n), atom(n), atom(o), other];
    assert_eq!(b.set_chirality(centre, repeated, clockwise), invalid);
    // One atom is not bonded to the centre.
    let not_bonded = [atom(n), atom(o), atom(unbonded), other];
    assert_eq!(b.set_chirality(centre, not_bonded, clockwise), invalid);

    let valid = [atom(n), atom(o), atom(f), other];
    b.set_chirality(centre, valid, clockwise).unwrap();
    assert_eq!(
        b.set_chirality(centre, valid, Winding::Anticlockwise),
        Err(QueryError::DuplicateCentre(centre))
    );
}

#[test]
fn a_query_double_bond_configuration_needs_a_neighbour_at_each_end() {
    // The query is F-C=C-Cl.
    let mut b = QueryBuilder::new();
    let [f, c1, c2, cl] =
        [Element::Fluorine, C, C, Element::Chlorine].map(|e| b.add_atom(element(e)));
    b.add_bond(f, c1, B::Single).unwrap();
    b.add_bond(c1, c2, B::Double).unwrap();
    b.add_bond(c2, cl, B::Single).unwrap();
    // C2 is the other end of the double bond, so it cannot be the
    // neighbour beside C1.
    assert_eq!(
        b.set_double_bond((c1, c2), (c2, cl), Geometry::Cis),
        Err(QueryError::InvalidDoubleBond)
    );
    // F and C2 are not bonded.
    assert_eq!(
        b.set_double_bond((f, c2), (c1, cl), Geometry::Cis),
        Err(QueryError::InvalidDoubleBond)
    );
    b.set_double_bond((c1, f), (c2, cl), Geometry::Cis).unwrap();
    assert_eq!(
        b.set_double_bond((c2, cl), (c1, f), Geometry::Trans),
        Err(QueryError::DuplicateDoubleBond)
    );
}
