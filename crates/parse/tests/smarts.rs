//! Reading SMARTS: the expressions that the reader makes, and its errors.
//! `smarts_rdkit.rs` tests what the patterns match.

use mm_core::{Element, Hybridisation, Winding};
use mm_parse::smarts::{ErrorKind, parse};
use mm_query::{AtomPrimitive as A, BondPrimitive as B, Expr, Query, QueryNeighbour};

fn first_atom(smarts: &str) -> Expr<A> {
    let query = parse(smarts).unwrap_or_else(|e| panic!("{}", e.pointed(smarts)));
    query.atom_expr(query.atoms().next().unwrap()).clone()
}

fn first_bond(smarts: &str) -> Expr<B> {
    let query = parse(smarts).unwrap();
    query.bond_expr(query.bonds().next().unwrap()).clone()
}

fn p<P>(primitive: P) -> Expr<P> {
    Expr::Primitive(primitive)
}

fn aliphatic(e: Element) -> Expr<A> {
    Expr::And(vec![p(A::Element(e)), p(A::Aliphatic)])
}

fn aromatic(e: Element) -> Expr<A> {
    Expr::And(vec![p(A::Element(e)), p(A::Aromatic)])
}

fn error(smarts: &str) -> (usize, ErrorKind) {
    let e = parse(smarts).expect_err(smarts);
    (e.offset, e.kind)
}

#[test]
fn atoms_outside_brackets() {
    assert_eq!(first_atom("C"), aliphatic(Element::Carbon));
    assert_eq!(first_atom("c"), aromatic(Element::Carbon));
    assert_eq!(first_atom("Cl"), aliphatic(Element::Chlorine));
    assert_eq!(first_atom("*"), p(A::Any));
    assert_eq!(first_atom("a"), p(A::Aromatic));
    assert_eq!(first_atom("A"), p(A::Aliphatic));
}

#[test]
fn the_atomic_number_zero_is_a_wildcard_atom() {
    assert_eq!(first_atom("[#0]"), p(A::Wildcard));
    assert_eq!(
        first_atom("[1#0]"),
        Expr::And(vec![p(A::Isotope(1)), p(A::Wildcard)])
    );
    // `*` is each atom, not only a wildcard atom.
    assert_eq!(first_atom("[*]"), p(A::Any));
}

#[test]
fn operators_have_smarts_precedence() {
    // `&` binds before `,`, which binds before `;`.
    let c = || aliphatic(Element::Carbon);
    let n = || aliphatic(Element::Nitrogen);
    assert_eq!(
        first_atom("[C,N;H1]"),
        Expr::And(vec![Expr::Or(vec![c(), n()]), p(A::TotalHydrogens(1))])
    );
    assert_eq!(
        first_atom("[C,N&H1]"),
        Expr::Or(vec![c(), Expr::And(vec![n(), p(A::TotalHydrogens(1))])])
    );
    // No operator is a high-precedence `&`.
    assert_eq!(
        first_atom("[CH2,N]"),
        Expr::Or(vec![Expr::And(vec![c(), p(A::TotalHydrogens(2))]), n()])
    );
    // `!` applies to the element and its aromaticity together.
    assert_eq!(first_atom("[!c]"), aromatic(Element::Carbon).negated());
    assert_eq!(first_atom("[!!R]"), p(A::InRing).negated().negated());
}

#[test]
fn counts_and_their_defaults() {
    let cases = [
        ("[H2]", A::TotalHydrogens(2)),
        ("[D]", A::Degree(1)),
        ("[D3]", A::Degree(3)),
        ("[X4]", A::Connectivity(4)),
        ("[v]", A::Valence(1)),
        ("[h0]", A::ImplicitHydrogens(0)),
        ("[R]", A::InRing),
        ("[R2]", A::RingCount(2)),
        ("[r]", A::InRing),
        ("[r0]", A::RingCount(0)),
        ("[r5]", A::SmallestRing(5)),
        ("[x]", A::InRing),
        ("[x3]", A::RingBonds(3)),
        ("[+]", A::Charge(1)),
        ("[++]", A::Charge(2)),
        ("[-2]", A::Charge(-2)),
        ("[+0]", A::Charge(0)),
        ("[13]", A::Isotope(13)),
        ("[#7]", A::Element(Element::Nitrogen)),
        ("[^2]", A::Hybridisation(Hybridisation::Sp2)),
    ];
    for (smarts, primitive) in cases {
        assert_eq!(first_atom(smarts), p(primitive), "{smarts}");
    }
}

#[test]
fn h_is_hydrogen_only_first_and_alone() {
    let hydrogen = p(A::Element(Element::Hydrogen));
    assert_eq!(first_atom("[H]"), hydrogen);
    assert_eq!(
        first_atom("[2H]"),
        Expr::And(vec![p(A::Isotope(2)), hydrogen.clone()])
    );
    assert_eq!(
        first_atom("[H+]"),
        Expr::And(vec![hydrogen, p(A::Charge(1))])
    );
    assert_eq!(
        first_atom("[CH]"),
        Expr::And(vec![aliphatic(Element::Carbon), p(A::TotalHydrogens(1))])
    );
    assert_eq!(first_atom("[Hg]"), p(A::Element(Element::Mercury)));
}

#[test]
fn symbols_in_brackets_take_two_letters_first() {
    assert_eq!(first_atom("[Cl]"), aliphatic(Element::Chlorine));
    assert_eq!(first_atom("[se]"), aromatic(Element::Selenium));
    assert_eq!(first_atom("[as]"), aromatic(Element::Arsenic));
    assert_eq!(
        first_atom("[nH]"),
        Expr::And(vec![aromatic(Element::Nitrogen), p(A::TotalHydrogens(1))])
    );
}

#[test]
fn bonds() {
    assert_eq!(first_bond("CC"), B::unwritten());
    assert_eq!(first_bond("C=C"), p(B::Double));
    assert_eq!(first_bond("C~C"), p(B::Any));
    assert_eq!(first_bond("C!@C"), p(B::Ring).negated());
    assert_eq!(
        first_bond("C-,=C"),
        Expr::Or(vec![p(B::Single), p(B::Double)])
    );
    assert_eq!(first_bond("C/C=C/C"), p(B::Single));
    // A ring closure bond can be written at either end.
    let ring = parse("C=1CC1").unwrap();
    let closure = ring.bonds().last().unwrap();
    assert_eq!(ring.bond_expr(closure), &p(B::Double));
}

#[test]
fn structure() {
    let q = parse("CC(C)(O)C.N").unwrap();
    assert_eq!((q.len(), q.bonds().len()), (6, 4));
    let ring = parse("C1CC%10CC1C%10").unwrap();
    assert_eq!((ring.len(), ring.bonds().len()), (6, 7));
}

#[test]
fn atom_classes() {
    let q = parse("[C:1][O:12]C").unwrap();
    let classes: Vec<_> = q.atoms().map(|a| q.atom_class(a)).collect();
    assert_eq!(classes, [Some(1), Some(12), None]);
}

#[test]
fn recursive_patterns_nest() {
    let expr = first_atom("[$([$(C=O)]O)]");
    let Expr::Primitive(A::Recursive(outer)) = expr else {
        panic!("{expr:?}");
    };
    assert_eq!(outer.len(), 2);
    let inner = outer.atom_expr(outer.atoms().next().unwrap());
    assert!(matches!(inner, Expr::Primitive(A::Recursive(q)) if q.len() == 2));
}

#[test]
fn chirality_counts_the_hydrogen_and_the_unwritten_neighbour() {
    let q: Query = parse("N[C@@H](C)C").unwrap();
    let centre = q.centres()[0];
    let ids: Vec<_> = q.atoms().collect();
    assert_eq!(centre.winding(), Winding::Clockwise);
    assert_eq!(
        centre.neighbours(),
        [
            QueryNeighbour::Atom(ids[0]),
            QueryNeighbour::Other,
            QueryNeighbour::Atom(ids[2]),
            QueryNeighbour::Atom(ids[3]),
        ]
    );
    // With no atom before it, the hydrogen is first.
    let q = parse("[C@H](N)(C)C").unwrap();
    assert_eq!(q.centres()[0].neighbours()[0], QueryNeighbour::Other);
    // A mark on an atom with fewer than three neighbours has no effect.
    assert!(parse("[C@@H]C").unwrap().centres().is_empty());
}

#[test]
fn double_bond_geometry() {
    let q = parse("F/C=C\\F").unwrap();
    assert_eq!(q.double_bonds().len(), 1);
    assert_eq!(q.double_bonds()[0].geometry(), mm_core::Geometry::Cis);
    // `/` and `\` apply only to a bond written `=`.
    assert!(parse("F/C~C/F").unwrap().double_bonds().is_empty());
}

#[test]
fn a_symbol_outside_the_organic_subset_is_the_element_only() {
    assert_eq!(first_atom("[Cl]"), aliphatic(Element::Chlorine));
    assert_eq!(first_atom("[B]"), aliphatic(Element::Boron));
    assert_eq!(first_atom("[Se]"), p(A::Element(Element::Selenium)));
    assert_eq!(first_atom("[se]"), aromatic(Element::Selenium));
    let selenophene = mm_parse::smiles::molecule("c1cc[se]c1").unwrap();
    let target = mm_query::Target::new(&selenophene);
    assert!(parse("[Se]").unwrap().has_match(&target));
    assert!(!parse("[Se;A]").unwrap().has_match(&target));
}

#[test]
fn zinc_and_zirconium_are_not_the_rdkit_primitive_z() {
    assert_eq!(first_atom("[Zn]"), p(A::Element(Element::Zinc)));
    assert_eq!(
        first_atom("[Zr+4]"),
        Expr::And(vec![p(A::Element(Element::Zirconium)), p(A::Charge(4))])
    );
    assert!(matches!(
        error("[Z2]").1,
        ErrorKind::Unsupported("the RDKit primitive Z")
    ));
}

#[test]
fn rdkit_z_counts_the_neighbours_that_are_not_carbon() {
    assert_eq!(first_atom("[z2]"), p(A::HeteroNeighbours(2)));
    assert_eq!(first_atom("[z]"), p(A::HeteroNeighbours(0)).negated());
    assert_eq!(
        first_atom("[#6z1]"),
        Expr::And(vec![
            p(A::Element(Element::Carbon)),
            p(A::HeteroNeighbours(1))
        ])
    );
}

#[test]
fn a_range_is_a_choice_of_counts() {
    assert_eq!(
        first_atom("[D{2-3}]"),
        Expr::Or(vec![p(A::Degree(2)), p(A::Degree(3))])
    );
    assert_eq!(
        first_atom("[R{-1}]"),
        Expr::Or(vec![p(A::RingCount(0)), p(A::RingCount(1))])
    );
    assert_eq!(
        first_atom("[z{1-}]"),
        Expr::Or(vec![p(A::HeteroNeighbours(0))]).negated()
    );
    assert!(matches!(error("[D{-}]").1, ErrorKind::Syntax));
    assert!(matches!(error("[D{2}]").1, ErrorKind::Syntax));
}

#[test]
fn unsupported_elements_match_no_atom() {
    let none = Expr::Or(vec![]);
    for smarts in ["[#43]", "[Ho]", "[U]", "[Tc+]"] {
        let expr = first_atom(smarts);
        assert!(
            expr == none || matches!(&expr, Expr::And(all) if all.contains(&none)),
            "{smarts}: {expr:?}"
        );
    }
    let either = first_atom("[Fe,Ho]");
    assert_eq!(either, Expr::Or(vec![p(A::Element(Element::Iron)), none]));

    let molecule = mm_parse::smiles::molecule("[Fe]C").unwrap();
    let target = mm_query::Target::new(&molecule);
    assert!(!parse("[#43]").unwrap().has_match(&target));
    assert!(parse("[Fe,Ho]").unwrap().has_match(&target));
}

#[test]
fn errors_point_at_the_problem() {
    let cases = [
        ("", 0, ErrorKind::Empty),
        ("C(", 1, ErrorKind::UnclosedBranch),
        ("C)", 1, ErrorKind::UnmatchedClose),
        ("C()", 2, ErrorKind::EmptyBranch),
        ("C1CC", 1, ErrorKind::UnclosedRing(1)),
        ("C-1CC=1", 6, ErrorKind::RingBondConflict(1)),
        ("C=", 1, ErrorKind::MisplacedBond),
        ("=C", 0, ErrorKind::MisplacedBond),
        ("1C", 0, ErrorKind::MisplacedRingNumber),
        (".C", 0, ErrorKind::MisplacedDot),
        ("[C", 2, ErrorKind::UnclosedBracket),
        ("[]", 1, ErrorKind::Syntax),
        ("[C;Q]", 3, ErrorKind::Syntax),
        ("Q", 0, ErrorKind::Syntax),
        ("[#119]", 1, ErrorKind::UnknownAtomicNumber(119)),
        ("[#99999999999]", 2, ErrorKind::NumberTooLarge),
        ("[^5]", 1, ErrorKind::UnknownHybridisation),
        ("[$(CC]", 3, ErrorKind::UnclosedRecursion),
        ("[$()]", 3, ErrorKind::Empty),
        ("[C,@]", 0, ErrorKind::NestedChirality),
        ("[C@](F)(Cl)(Br)(I)N", 0, ErrorKind::ChiralityNeighbours),
        ("C/!C", 2, ErrorKind::NestedDirection),
    ];
    for (smarts, offset, kind) in cases {
        assert_eq!(error(smarts), (offset, kind), "{smarts}");
    }
    // A ring closure between two atoms that are already bonded.
    let (offset, kind) = error("C1C1");
    assert_eq!(offset, 3);
    assert!(matches!(
        kind,
        ErrorKind::Query(mm_query::QueryError::DuplicateBond(..))
    ));
}

#[test]
fn conflicting_directions_are_refused() {
    // Both neighbours of the first carbon are marked on the same side.
    assert_eq!(
        error("F/C(\\Cl)=C/F"),
        (2, ErrorKind::ConflictingDirections)
    );
    assert!(parse("F/C(/Cl)=C/F").is_ok());
}

#[test]
fn marks_that_belong_to_another_double_bond_are_not_a_conflict() {
    // The two marks on the carbon of the C=O belong to the two C=C. The
    // oxygen has no marked neighbour, so the C=O has no stereo.
    assert!(parse("O=C(/C=C/C)/C=C/C").is_ok());
}

#[test]
fn unsupported_features_are_named() {
    for (smarts, offset) in [
        ("(C.C)", 0),
        ("C.(C)", 2),
        ("[C@?]", 2),
        ("[C@SP1]", 2),
        ("C$C", 1),
        ("C%(100)C", 1),
        ("[Z2]", 1),
        ("[r{5-6}]", 2),
    ] {
        let (at, kind) = error(smarts);
        assert!(
            matches!(kind, ErrorKind::Unsupported(_)),
            "{smarts}: {kind:?}"
        );
        assert_eq!(at, offset, "{smarts}");
    }
}

#[test]
fn the_pointed_error_shows_the_position() {
    let input = "CC(=O";
    let e = parse(input).unwrap_err();
    assert_eq!(e.pointed(input), "branch not closed\n  CC(=O\n    ^");
}

fn reaction_error(smarts: &str) -> (usize, ErrorKind) {
    let e = mm_parse::smarts::parse_reaction(smarts).expect_err(smarts);
    (e.offset, e.kind)
}

#[test]
fn a_pattern_is_not_a_reaction() {
    assert_eq!(error("C>>C"), (1, ErrorKind::Syntax));
}

#[test]
fn a_reaction_has_a_template_for_each_component() {
    let reaction = mm_parse::smarts::parse_reaction("(C.C).N>O>CC").unwrap();
    let sizes = |templates: &[Query]| templates.iter().map(Query::len).collect::<Vec<_>>();
    assert_eq!(sizes(reaction.reactants()), [2, 1]);
    assert_eq!(sizes(reaction.agents()), [1]);
    assert_eq!(sizes(reaction.products()), [2]);
}

#[test]
fn reaction_errors_point_at_the_problem() {
    let cases = [
        ("C", 1, ErrorKind::ReactionParts),
        ("C>C", 3, ErrorKind::ReactionParts),
        (
            "C>>C>C",
            4,
            ErrorKind::Unsupported("a reaction with more than one step"),
        ),
        ("(C.C>>C", 1, ErrorKind::UnclosedGroup),
        ("(C.C)C>>C", 5, ErrorKind::Syntax),
        ("C..C>>C", 1, ErrorKind::MisplacedDot),
        (".C>>C", 0, ErrorKind::MisplacedDot),
        ("C>>C.", 4, ErrorKind::MisplacedDot),
        ("()>>C", 1, ErrorKind::Empty),
        ("C(.C)>>C", 1, ErrorKind::UnclosedBranch),
        ("C1.C1>>C", 1, ErrorKind::UnclosedRing(1)),
        ("C=>>C", 1, ErrorKind::MisplacedBond),
        ("C>>[C:1", 7, ErrorKind::UnclosedBracket),
    ];
    for (smarts, offset, kind) in cases {
        assert_eq!(reaction_error(smarts), (offset, kind), "{smarts}");
    }
    let (_, kind) = reaction_error("((C.C))>>C");
    assert!(matches!(kind, ErrorKind::Unsupported(_)));
}
