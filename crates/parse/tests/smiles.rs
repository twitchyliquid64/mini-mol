//! SMILES of well-known molecules, checked against their formulas and
//! structure, and against the same molecules read from the CCD.

use std::collections::BTreeMap;

use mm_core::{Aromaticity, BondOrder, Element, Geometry, Huckel, Molecule, Neighbour, Winding};
use mm_parse::ccd;
use mm_parse::smiles::{self, Chirality, Direction, ErrorKind};

fn read(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

/// The molecular formula in Hill order, checking every hydrogen count
/// was inferred.
fn formula(mol: &Molecule) -> String {
    assert!(mol.atoms().all(|a| a.hydrogens.is_some()));
    mol.formula().to_string()
}

#[test]
fn formulas_of_well_known_molecules() {
    for (input, expected) in [
        ("O", "H2O"),
        ("C", "CH4"),
        ("CCO", "C2H6O"),
        ("CC(=O)O", "C2H4O2"),
        ("C#N", "CHN"),
        ("NCC(=O)O", "C2H5NO2"),
        ("c1ccccc1", "C6H6"),
        ("c1ccncc1", "C5H5N"),
        ("c1cc[nH]c1", "C4H5N"),
        ("c1ccoc1", "C4H4O"),
        ("c1ccsc1", "C4H4S"),
        ("c1ccc2ccccc2c1", "C10H8"),
        ("c1ccc2cccc2cc1", "C10H8"),
        ("CC(=O)Oc1ccccc1C(=O)O", "C9H8O4"),
        ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", "C8H10N4O2"),
        ("N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O", "C11H12N2O2"),
        ("O=c1cccc[nH]1", "C5H5NO"),
        ("C1CC2CCC1C2", "C7H12"),
        ("C12C3C4C1C5C2C3C45", "C8H8"),
        ("[NH4+]", "H4N"),
        ("[Na+].[Cl-]", "ClNa"),
        ("[2H]O[2H]", "H2O"),
        ("FC(F)(F)Cl", "CClF3"),
        ("C1CCCC%10CCCCC1%10", "C10H18"),
        ("c1cc[se]c1", "C4H4Se"),
    ] {
        assert_eq!(formula(&read(input)), expected, "{input}");
    }
}

#[test]
fn aromatic_rings_come_out_kekule_and_aromatic() {
    let caffeine = read("Cn1cnc2c1c(=O)n(C)c(=O)n2C");
    let rings: Vec<_> = caffeine
        .rings()
        .iter()
        .map(|r| (r.len(), r.is_stated_aromatic(), r.huckel()))
        .collect();
    assert_eq!(
        rings,
        [(5, true, Huckel::Aromatic), (6, true, Huckel::Aromatic)]
    );

    let benzene = read("c1ccccc1");
    let doubles = benzene
        .bonds()
        .filter(|b| b.order() == BondOrder::Double)
        .count();
    assert_eq!(doubles, 3);
    assert!(benzene.bonds().all(|b| b.is_stated_aromatic()));

    // Biphenyl's linking bond is written `-`. It is single, not aromatic.
    let biphenyl = read("c1ccccc1-c1ccccc1");
    let aromatic = biphenyl.bonds().filter(|b| b.is_stated_aromatic()).count();
    assert_eq!(aromatic, 12);
    // Without `-` the result is the same. A bond that is not in a ring
    // cannot be aromatic.
    assert_eq!(read("c1ccccc1c1ccccc1"), biphenyl);
}

#[test]
fn a_bracket_atom_has_only_the_hydrogens_written_in_it() {
    let mol = read("[CH3][C]");
    let h: Vec<_> = mol.atoms().map(|a| a.hydrogens).collect();
    assert_eq!(h, [Some(3), Some(0)]);

    let mol = read("[13CH4]");
    assert_eq!(mol.atoms().next().unwrap().isotope, Some(13));

    let mol = read("C[N+](C)(C)C");
    let n = mol.atoms().nth(1).unwrap();
    assert_eq!((n.charge, n.hydrogens), (1, Some(0)));
}

#[test]
fn ring_closures_may_carry_a_bond_at_either_end() {
    for input in ["C=1CCCCC1", "C1CCCCC=1", "C=1CCCCC=1"] {
        let mol = read(input);
        let doubles = mol
            .bonds()
            .filter(|b| b.order() == BondOrder::Double)
            .count();
        assert_eq!(doubles, 1, "{input}");
        assert_eq!(formula(&mol), "C6H10", "{input}");
    }
}

#[test]
fn a_title_after_a_tab_or_a_line_end() {
    let s = smiles::parse("CCO\tethanol\r\n").unwrap();
    assert_eq!(s.name(), Some("ethanol"));
    assert_eq!(s.molecule().len(), 3);
    let s = smiles::parse("CCO\r\n").unwrap();
    assert_eq!(s.name(), None);
    assert_eq!(s.molecule().len(), 3);
}

#[test]
fn parsed_smiles_keeps_the_written_form_of_each_atom_and_bond() {
    let s = smiles::parse("[CH3:1]/C=C/[C@@H](O)Cl trans-thing").unwrap();
    assert_eq!(s.name(), Some("trans-thing"));
    let mol = s.molecule();
    let atoms: Vec<_> = mol.atoms().map(|a| a.id()).collect();
    assert_eq!(s.atom_class(atoms[0]), Some(1));
    assert_eq!(s.atom_class(atoms[1]), None);
    assert_eq!(s.chirality(atoms[3]), Some(&Chirality::Clockwise));
    assert_eq!(s.offset(atoms[3]), 12);

    let first = mol.bond_between(atoms[0], atoms[1]).unwrap().id();
    let last = mol.bond_between(atoms[2], atoms[3]).unwrap().id();
    assert_eq!(s.direction(first), Some(Direction::Up));
    assert_eq!(s.direction(last), Some(Direction::Up));

    let s = smiles::parse("c1ccc2ccccc2c1").unwrap();
    let numbers: Vec<_> = s.ring_closures().iter().map(|c| c.number).collect();
    assert_eq!(numbers, [2, 1]);
}

/// Returns the chirality of the one stated stereocentre of the molecule.
/// The neighbours are in an order that does not depend on the SMILES: by
/// element, then by the number of atoms that each neighbour is bonded to.
fn chirality_of(input: &str) -> Winding {
    let mol = read(input);
    let [centre] = mol.stereocentres() else {
        panic!("{input}: {} centres", mol.stereocentres().len());
    };
    let key = |n: &Neighbour| match *n {
        Neighbour::Atom(id) => (mol.atom(id).atomic_number(), mol.atom(id).degree()),
        Neighbour::Hydrogen => (1, 0),
        Neighbour::LonePair => (0, 0),
    };
    let mut order = centre.neighbours();
    order.sort_by_key(key);
    assert!(
        order.windows(2).all(|pair| key(&pair[0]) != key(&pair[1])),
        "{input}: neighbours not told apart"
    );
    centre.winding_of(order).unwrap()
}

#[test]
fn a_centre_is_the_same_however_it_is_written() {
    for (same, mirror) in [
        // L-alanine and D-alanine.
        (
            vec![
                "N[C@@H](C)C(=O)O",
                "C[C@H](N)C(=O)O",
                "[C@H](N)(C)C(=O)O",
                "OC(=O)[C@@H](N)C",
                "[H][C@](N)(C)C(=O)O",
                "N[C@TH2H](C)C(=O)O",
            ],
            vec!["N[C@H](C)C(=O)O", "C[C@@H](N)C(=O)O"],
        ),
        // The examples from the OpenSMILES specification.
        (
            vec![
                "N[C@](Br)(O)C",
                "Br[C@](O)(N)C",
                "O[C@](Br)(C)N",
                "Br[C@](C)(O)N",
                "C[C@](Br)(N)O",
                "Br[C@](N)(C)O",
                "C[C@@](Br)(O)N",
                "Br[C@@](N)(O)C",
                "[C@@](C)(Br)(O)N",
                "[C@@](Br)(N)(O)C",
            ],
            vec!["N[C@@](Br)(O)C"],
        ),
        // A ring-closure digit takes the position where it is written.
        (
            vec!["C[C@H]1CCCCO1", "O1CCCC[C@@H]1C", "[C@H]1(C)CCCCO1"],
            vec!["C[C@@H]1CCCCO1"],
        ),
        // A sulfoxide: the lone pair takes the position of the sulfur.
        (
            vec!["C[S@](=O)CC", "O=[S@@](C)CC", "[S@@](C)(=O)CC"],
            vec!["C[S@@](=O)CC"],
        ),
    ] {
        let expected = chirality_of(same[0]);
        for input in same {
            assert_eq!(chirality_of(input), expected, "{input}");
        }
        for input in mirror {
            assert_eq!(chirality_of(input), expected.reversed(), "{input}");
        }
    }
}

#[test]
fn a_centre_is_stored_with_its_implicit_hydrogen_last() {
    // Looking from N towards the centre, H, CH3 and COOH are clockwise.
    // CH3, COOH and H are then also clockwise.
    let mol = read("N[C@@H](C)C(=O)O");
    let ids: Vec<_> = mol.atoms().map(|a| a.id()).collect();
    let centre = mol.atom(ids[1]).stereo().unwrap();
    assert_eq!(centre.centre(), ids[1]);
    assert_eq!(
        centre.neighbours(),
        [
            Neighbour::Atom(ids[0]),
            Neighbour::Atom(ids[2]),
            Neighbour::Atom(ids[3]),
            Neighbour::Hydrogen
        ]
    );
    assert_eq!(centre.winding(), Winding::Clockwise);
    assert!(mol.atom(ids[0]).stereo().is_none());
}

#[test]
fn chirality_marks_that_give_no_stereocentre_are_ignored() {
    for input in [
        "NCC(=O)O",
        // Two hydrogens, or three neighbours and no lone pair.
        "N[C@H2]C",
        "C[C@](=O)C",
        // Stereo classes that the molecule cannot store.
        "C[C@AL1]=C",
        "F[Pt@SP1](Cl)(Br)I",
    ] {
        let s = smiles::parse(input).unwrap();
        assert!(s.molecule().stereocentres().is_empty(), "{input}");
    }
}

/// The geometry of each double bond with one stated, as the elements of
/// its two reference neighbours.
fn geometries(input: &str) -> Vec<(&'static str, &'static str, Geometry)> {
    let mol = read(input);
    mol.bonds()
        .filter_map(|bond| {
            let stereo = bond.stereo()?;
            let (a, b) = stereo.references();
            Some((
                mol.atom(a).symbol(),
                mol.atom(b).symbol(),
                stereo.geometry(),
            ))
        })
        .collect()
}

#[test]
fn double_bond_geometry() {
    for input in [
        "F/C=C/F",
        "F\\C=C\\F",
        "C(\\F)=C/F",
        "F/C=C/1.F1",
        "F/C=C1.F\\1",
    ] {
        assert_eq!(geometries(input), [("F", "F", Geometry::Trans)], "{input}");
    }
    for input in [
        "F/C=C\\F",
        "F\\C=C/F",
        "C(/F)=C/F",
        "F/C=C\\1.F1",
        "F/C=C1.F/1",
    ] {
        assert_eq!(geometries(input), [("F", "F", Geometry::Cis)], "{input}");
    }
    // A mark at only one end, or at no end, gives no geometry.
    for input in ["F/C=CF", "FC=CF"] {
        assert_eq!(geometries(input), [], "{input}");
    }
    // A single bond between two double bonds applies to both.
    assert_eq!(
        geometries("F/C=C/C=C/Cl"),
        [("F", "C", Geometry::Trans), ("C", "Cl", Geometry::Trans)]
    );
    assert_eq!(
        geometries("F/C=C\\C=C/Cl"),
        [("F", "C", Geometry::Cis), ("C", "Cl", Geometry::Cis)]
    );
}

#[test]
fn double_bond_geometry_answers_for_either_neighbour() {
    // Cl and F are trans, so Br, on the carbon with Cl, is cis to F.
    for input in [
        "Cl/C(Br)=C/F",
        "BrC(\\Cl)=C/F",
        "Br\\C(Cl)=C/F",
        "F/C=C(Br)/Cl",
    ] {
        let mol = read(input);
        let find = |element| {
            mol.atoms()
                .find(|a| a.element().unwrap() == element)
                .unwrap()
                .id()
        };
        let (cl, br, f) = (
            find(Element::Chlorine),
            find(Element::Bromine),
            find(Element::Fluorine),
        );
        let double = mol
            .bonds()
            .find(|b| b.order() == BondOrder::Double)
            .unwrap();
        assert_eq!(double.geometry(cl, f), Some(Geometry::Trans), "{input}");
        assert_eq!(double.geometry(f, br), Some(Geometry::Cis), "{input}");
        assert_eq!(double.geometry(cl, br), None, "{input}");
    }
}

#[test]
fn several_parts_and_branches() {
    let mol = read("CC(C)(C)C.O");
    assert_eq!(mol.len(), 6);
    assert_eq!(mol.bonds().len(), 4);
    let centre = mol.atoms().nth(1).unwrap();
    assert_eq!((centre.degree(), centre.hydrogens), (4, Some(0)));
    // A branch can start with a disconnection.
    assert_eq!(read("C(.O)C").bonds().len(), 1);
}

#[test]
fn errors() {
    let kind = |input: &str| smiles::parse(input).unwrap_err().kind;
    let at = |input: &str| smiles::parse(input).unwrap_err().offset;

    assert_eq!(kind("C1CC"), ErrorKind::UnclosedRing(1));
    assert_eq!(at("CC1CC"), 2);
    assert_eq!(kind("C(C"), ErrorKind::UnclosedBranch);
    assert_eq!(kind("C)C"), ErrorKind::UnmatchedClose);
    assert_eq!(kind("C()C"), ErrorKind::EmptyBranch);
    assert_eq!(kind("C="), ErrorKind::MisplacedBond);
    assert_eq!(kind("=C"), ErrorKind::MisplacedBond);
    assert_eq!(kind("C=#C"), ErrorKind::MisplacedBond);
    assert_eq!(kind("C=(C)C"), ErrorKind::MisplacedBond);
    assert_eq!(kind("(C)C"), ErrorKind::MisplacedBranch);
    assert_eq!(kind("1CC1"), ErrorKind::MisplacedRingNumber);
    assert_eq!(kind(".C"), ErrorKind::MisplacedDot);
    assert_eq!(kind("C=1CCCCC#1"), ErrorKind::RingBondConflict(1));
    assert_eq!(
        kind("C11"),
        ErrorKind::Bond(mm_core::BondError::SelfBond(
            read("C").atoms().next().unwrap().id()
        ))
    );
    assert_eq!(kind("[Xx]"), ErrorKind::UnknownElement("Xx".into()));
    assert_eq!(kind("C$C"), ErrorKind::QuadrupleBond);
    assert_eq!(kind("Cc"), ErrorKind::AromaticAtomWithoutRing);
    assert_eq!(kind("F/C(\\Cl)=C/F"), ErrorKind::ConflictingDirections);
    assert_eq!(at("F/C(\\Cl)=C/F"), 2);
    assert!(smiles::parse("F/C(/Cl)=C/F").is_ok());
    // The two marks on the carbon of the C=O belong to the two C=C, and the
    // oxygen has no marked neighbour. This is dibenzylideneacetone.
    assert_eq!(
        read("O=C(/C=C/c1ccccc1)/C=C/c1ccccc1")
            .bonds()
            .filter(|bond| bond.stereo().is_some())
            .count(),
        2
    );
    assert_eq!(kind("C[C"), ErrorKind::Syntax);
    assert_eq!(at("CC[C+x]"), 5);
    assert_eq!(kind("CQ"), ErrorKind::Syntax);
    assert_eq!(at("CQ"), 1);

    // No Kekulé form: five atoms that each need a double bond, and pyrrole
    // written without its N-H.
    assert!(matches!(kind("c1cccc1"), ErrorKind::Kekule(_)));
    let err = smiles::parse("Cn1cccc1C.c1ccnc1").unwrap_err();
    assert!(matches!(err.kind, ErrorKind::Kekule(_)));
    assert_eq!(err.offset, 10, "points at the bad ring's first atom");
}

#[test]
fn empty_input_is_an_empty_molecule() {
    assert!(read("").is_empty());
}

/// The SMILES and the CCD's own file describe the same molecule: the same
/// formula, and the same rings stated aromatic.
#[test]
fn agrees_with_the_ccd() {
    for (input, file) in [
        ("NCC(=O)O", include_str!("data/GLY.cif")),
        ("O", include_str!("data/HOH.cif")),
        ("[Cl-]", include_str!("data/CL.cif")),
        ("c1ccccc1", include_str!("data/BNZ.cif")),
    ] {
        let from_smiles = read(input);
        let component = ccd::parse(file).unwrap().remove(0);
        let from_ccd = component.molecule();
        // Convert the CCD's hydrogen atoms to counts, as in SMILES.
        let mut ccd_formula: BTreeMap<Element, u32> = BTreeMap::new();
        for atom in from_ccd.atoms() {
            *ccd_formula.entry(atom.element().unwrap()).or_default() += 1;
        }
        let mut smiles_formula: BTreeMap<Element, u32> = BTreeMap::new();
        for atom in from_smiles.atoms() {
            *smiles_formula.entry(atom.element().unwrap()).or_default() += 1;
            *smiles_formula.entry(Element::Hydrogen).or_default() +=
                u32::from(atom.hydrogens.unwrap());
        }
        smiles_formula.retain(|_, n| *n > 0);
        assert_eq!(smiles_formula, ccd_formula, "{input}");

        let stated = |mol: &Molecule| {
            mol.rings()
                .iter()
                .map(|r| (r.len(), r.is_stated_aromatic()))
                .collect::<Vec<_>>()
        };
        assert_eq!(stated(&from_smiles), stated(from_ccd), "{input}");
    }
}

#[test]
fn smiles_leaves_no_hydrogen_count_unknown() {
    // A bracket atom states its count, which is zero if none is written.
    // Every element written without brackets has valences to infer it.
    // The mm command and the WebAssembly report can use every count.
    for input in [
        "CCO",
        "[NH4+]",
        "[O-]C(=O)C",
        "[Cu]",
        "[Fe+2]",
        "C1=CC=N([Cu])C=C1",
        "FC(F)(F)(F)F",
        "[C]",
        "c1ccccc1B(O)O",
        "S(=O)(=O)(O)O",
        "BrI",
    ] {
        assert_eq!(read(input).check_hydrogens(), Ok(()), "{input}");
    }
}

#[test]
fn a_plain_hydrogen_atom_is_neutral_and_bonded_once_to_a_heavy_atom() {
    let plain = |smiles: &str| -> Vec<bool> {
        let mol = read(smiles);
        mol.atoms()
            .filter(|a| a.is(Element::Hydrogen))
            .map(|a| a.is_plain_hydrogen())
            .collect()
    };
    assert_eq!(plain("[H]C([H])([H])O[H]"), [true; 4]);
    // Deuterium, H⁺, H₂ and a hydrogen with two bonds are not plain.
    assert_eq!(plain("[2H]C"), [false]);
    assert_eq!(plain("[H+]"), [false]);
    assert_eq!(plain("[H][H]"), [false, false]);
    assert_eq!(plain("B1[H]B[H]1"), [false, false]);
    assert_eq!(plain("C=[H]"), [false]);
}

#[test]
fn a_star_is_a_wildcard_atom_with_no_hydrogens() {
    let mol = read("*CC");
    let star = mol.atoms().next().unwrap();
    assert!(star.is_wildcard());
    assert_eq!(star.hydrogens, Some(0));
    assert_eq!(formula(&mol), "C2H5*");
    // A wildcard has no limit on its bonds.
    assert_eq!(formula(&read("*(C)(C)(C)(C)(C)C")), "C6H18*");
    assert_eq!(read("*").len(), 1);
}

#[test]
fn a_bracket_wildcard_has_the_properties_written_in_it() {
    let parsed = smiles::parse("[1*]C[*:2]").unwrap();
    let atoms: Vec<_> = parsed.molecule().atoms().collect();
    assert!(atoms[0].is_wildcard());
    assert_eq!(atoms[0].isotope, Some(1));
    assert_eq!(parsed.atom_class(atoms[0].id()), None);
    assert_eq!(atoms[2].isotope, None);
    assert_eq!(parsed.atom_class(atoms[2].id()), Some(2));

    let mol = read("[*H2+]C");
    let star = mol.atoms().next().unwrap();
    assert_eq!((star.hydrogens, star.charge), (Some(2), 1));
}

#[test]
fn a_wildcard_on_an_aromatic_ring_has_a_single_bond_to_it() {
    let mol = read("*c1ccccc1");
    let star = mol.atoms().next().unwrap();
    let (bond, carbon) = star.bonds().next().unwrap();
    assert_eq!(bond.order(), BondOrder::Single);
    assert!(!bond.is_stated_aromatic());
    assert!(carbon.in_aromatic_ring(Aromaticity::default()));
    assert_eq!(formula(&mol), "C6H5*");
}

#[test]
fn a_bond_to_a_wildcard_with_no_symbol_is_a_single_bond() {
    // The wildcard is in a ring that is fused to an aromatic ring.
    let indane = read("c1ccc2c(c1)*CC2");
    assert_eq!(formula(&indane), "C8H8*");
    assert!(indane.is_same_molecule(&read("*1CCc2ccccc21")));
    // The four lowercase atoms have a Kekulé form with no double bond to
    // the wildcard.
    assert!(read("c1cc*c1").is_same_molecule(&read("*1C=CC=C1")));
    // A ring with a wildcard is not aromatic.
    let ring = read("c1cc*c1");
    assert!(
        ring.atoms()
            .all(|atom| !atom.in_aromatic_ring(Aromaticity::default()))
    );
}

#[test]
fn a_ring_that_needs_a_double_bond_to_a_wildcard_is_rejected() {
    let error = |input: &str| smiles::parse(input).unwrap_err();
    // The offset is that of the wildcard.
    assert_eq!(error("c1cc*cc1").kind, ErrorKind::AromaticWildcard);
    assert_eq!(error("c1cc*cc1").offset, 4);
    assert_eq!(error("*1ccccc1").kind, ErrorKind::AromaticWildcard);
    assert_eq!(error("c1cc:*:cc1").kind, ErrorKind::AromaticWildcard);
    // A ring with no wildcard beside it keeps the Kekulé error.
    assert!(matches!(error("*CC.c1cccc1").kind, ErrorKind::Kekule(_)));
    assert!(matches!(error("*CCc1cccc1").kind, ErrorKind::Kekule(_)));
}
