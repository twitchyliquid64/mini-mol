//! Tests that find the atoms of a residue or a nucleotide by their names.

use mm_bio::{
    AminoAcid, AminoAtom, NucleotideAtom, Residue, Unit, Variant, nucleic_acids, peptides, residues,
};
use mm_core::{AtomId, AtomMap, BondOrder, Element, Molecule};
use mm_parse::{ccd, smiles};

fn read(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

fn heavy_atoms(mol: &Molecule) -> usize {
    mol.atoms()
        .filter(|a| a.element != Element::Hydrogen)
        .count()
}

fn bonded(mol: &Molecule, a: Option<AtomId>, b: Option<AtomId>) -> bool {
    mol.bond_between(a.unwrap(), b.unwrap()).is_some()
}

/// Returns the number of bonds from the α carbon to each atom, on paths
/// that do not pass through the backbone nitrogen.
fn from_alpha(mol: &Molecule, residue: &Residue) -> AtomMap<Option<usize>> {
    let mut far = AtomMap::new(mol, None);
    far[residue.alpha] = Some(0);
    let mut queue = std::collections::VecDeque::from([residue.alpha]);
    while let Some(id) = queue.pop_front() {
        for to in mol.atom(id).neighbours() {
            if far[to.id()].is_none() && to.id() != residue.nitrogen {
                far[to.id()] = far[id].map(|d| d + 1);
                queue.push_back(to.id());
            }
        }
    }
    far
}

/// Checks the properties that every atom name has, in any residue.
fn check_names(mol: &Molecule, residue: &Residue, input: &str) {
    let names: Vec<_> = residue.names().iter().collect();
    let far = from_alpha(mol, residue);
    for (i, &(name, id)) in names.iter().enumerate() {
        // Each name and each atom occurs once, and the lookup works both ways.
        assert!(
            names[..i].iter().all(|n| n.0 != name && n.1 != id),
            "{input}"
        );
        assert_eq!(residue.atom(name), Some(id));
        assert_eq!(residue.atom_name(id), Some(name));
        // A name starts with its element.
        let symbol = mol.atom(id).element.symbol();
        assert!(name.name().starts_with(symbol), "{input}: {name}");
        // The next letter gives the distance of the atom from the α carbon.
        let side_chain =
            ![AminoAtom::N, AminoAtom::C, AminoAtom::O, AminoAtom::OXT].contains(&name);
        if side_chain {
            let letter = name.name().chars().nth(1).unwrap();
            let expected = "ABGDEZH".find(letter).unwrap();
            assert_eq!(far[id], Some(expected), "{input}: {name}");
        }
    }
    assert_eq!(residue.atom(AminoAtom::N), Some(residue.nitrogen));
    assert_eq!(residue.atom(AminoAtom::CA), Some(residue.alpha));
    assert_eq!(residue.atom(AminoAtom::C), Some(residue.carbonyl));
    let oxygen = residue.atom(AminoAtom::O).unwrap();
    let bond = mol.bond_between(residue.carbonyl, oxygen).unwrap();
    assert_eq!(bond.order(), BondOrder::Double, "{input}");
}

#[test]
fn every_atom_of_the_twenty_has_its_name() {
    for acid in AminoAcid::ALL {
        let mol = read(acid.smiles());
        let residue = &residues(&mol).unwrap()[0];
        check_names(&mol, residue, acid.smiles());
        assert_eq!(residue.names().len(), heavy_atoms(&mol), "{acid:?}");
        assert!(bonded(
            &mol,
            residue.atom(AminoAtom::C),
            residue.atom(AminoAtom::OXT)
        ));
    }
}

#[test]
fn names_of_particular_atoms() {
    use AminoAtom::*;
    let one = |input: &str| (read(input), residues(&read(input)).unwrap().remove(0));
    let element = |mol: &Molecule, id: Option<AtomId>| mol.atom(id.unwrap()).element;
    let order = |mol: &Molecule, a: Option<AtomId>, b: Option<AtomId>| {
        mol.bond_between(a.unwrap(), b.unwrap()).unwrap().order()
    };

    let (mol, ser) = one("N[C@@H](CO)C(=O)O");
    assert_eq!(element(&mol, ser.atom(OG)), Element::Oxygen);
    assert!(bonded(&mol, ser.atom(CB), ser.atom(OG)));
    assert_eq!(ser.atom(SG), None);
    assert_eq!(ser.atom(CG), None);

    // In isoleucine, CG1 is the carbon bonded to CD1. In threonine, the
    // oxygen and the methyl have the same letter.
    let (mol, ile) = one("CC[C@H](C)[C@H](N)C(=O)O");
    assert!(bonded(&mol, ile.atom(CG1), ile.atom(CD1)));
    assert_eq!(mol.atom(ile.atom(CG2).unwrap()).degree(), 1);
    let (mol, thr) = one("C[C@@H](O)[C@H](N)C(=O)O");
    assert_eq!(element(&mol, thr.atom(OG1)), Element::Oxygen);
    assert_eq!(element(&mol, thr.atom(CG2)), Element::Carbon);

    // In an acid or an amide, oxygen 1 is the double bonded oxygen.
    let (mol, asp) = one("OC(=O)C[C@H](N)C(=O)O");
    assert_eq!(order(&mol, asp.atom(CG), asp.atom(OD1)), BondOrder::Double);
    assert_eq!(order(&mol, asp.atom(CG), asp.atom(OD2)), BondOrder::Single);
    let (mol, glu) = one("N[C@@H](CCC(=O)[O-])C(=O)O");
    assert_eq!(mol.atom(glu.atom(OE2).unwrap()).charge, -1);
    assert_eq!(mol.atom(glu.atom(OE1).unwrap()).charge, 0);
    let (mol, gln) = one("NC(=O)CC[C@H](N)C(=O)O");
    assert_eq!(element(&mol, gln.atom(OE1)), Element::Oxygen);
    assert_eq!(element(&mol, gln.atom(NE2)), Element::Nitrogen);

    // In both tautomers of histidine, ND1 is bonded to CG.
    for input in ["N[C@@H](Cc1c[nH]cn1)C(=O)O", "N[C@@H](Cc1cnc[nH]1)C(=O)O"] {
        let (mol, his) = one(input);
        assert!(bonded(&mol, his.atom(CG), his.atom(ND1)), "{input}");
        assert!(bonded(&mol, his.atom(CG), his.atom(CD2)));
        assert!(bonded(&mol, his.atom(CD2), his.atom(NE2)));
        assert!(bonded(&mol, his.atom(CE1), his.atom(NE2)));
        assert!(bonded(&mol, his.atom(CE1), his.atom(ND1)));
    }
    // The two rings of tryptophan share CD2 and CE2.
    let (mol, trp) = one("N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O");
    for (a, b) in [
        (CG, CD1),
        (CD1, NE1),
        (NE1, CE2),
        (CE2, CD2),
        (CD2, CG),
        (CE2, CZ2),
        (CZ2, CH2),
        (CH2, CZ3),
        (CZ3, CE3),
        (CE3, CD2),
    ] {
        assert!(bonded(&mol, trp.atom(a), trp.atom(b)), "{a} {b}");
    }
    // In proline, CD is on the nitrogen and CB is on the α carbon, from
    // either end of the written ring. The same applies to hydroxyproline.
    for input in [
        "N1CCC[C@H]1C(=O)O",
        "C1CCN[C@@H]1C(=O)O",
        "OC(=O)[C@@H]1CCCN1",
        "C1[C@H](CN[C@@H]1C(=O)O)O",
        "N1C[C@H](O)C[C@H]1C(=O)O",
    ] {
        let (mol, pro) = one(input);
        assert!(bonded(&mol, pro.atom(N), pro.atom(CD)), "{input}");
        assert!(bonded(&mol, pro.atom(CA), pro.atom(CB)), "{input}");
        assert!(bonded(&mol, pro.atom(CB), pro.atom(CG)), "{input}");
    }
    // In arginine, if one terminal nitrogen has the double bond, that
    // nitrogen is NH2.
    let (mol, arg) = one("N[C@@H](CCCNC(=N)N)C(=O)O");
    assert_eq!(order(&mol, arg.atom(CZ), arg.atom(NH2)), BondOrder::Double);
    assert_eq!(order(&mol, arg.atom(CZ), arg.atom(NH1)), BondOrder::Single);
    let (mol, arg) = one("N[C@@H](CCC[NH+]=C(N)N)C(=O)O");
    assert_eq!(order(&mol, arg.atom(CZ), arg.atom(NE)), BondOrder::Double);
    assert!(arg.atom(NH1) < arg.atom(NH2));
}

#[test]
fn equivalent_atoms_are_numbered_by_id() {
    use AminoAtom::*;
    // Each molecule is written forwards and backwards, so each pair occurs
    // in both orders.
    for input in [
        "N[C@@H](C(C)C)C(=O)O",
        "CC(C)[C@H](N)C(=O)O",
        "N[C@@H](CC(C)C)C(=O)O",
        "CC(C)C[C@H](N)C(=O)O",
        "N[C@@H](Cc1ccccc1)C(=O)O",
        "c1ccc(cc1)C[C@H](N)C(=O)O",
        "c1cc(ccc1O)C[C@H](N)C(=O)O",
        "Oc1ccc(cc1)C[C@H](N)C(=O)O",
        "NC(N)=NCCC[C@H](N)C(=O)O",
        "N[C@@H](CCCN=C(N)N)C(=O)O",
    ] {
        let mol = read(input);
        let residue = &residues(&mol).unwrap()[0];
        check_names(&mol, residue, input);
        for (one, two) in [(CG1, CG2), (CD1, CD2), (CE1, CE2), (NH1, NH2)] {
            if let (Some(one), Some(two)) = (residue.atom(one), residue.atom(two)) {
                assert!(one < two, "{input}");
            }
        }
        // Each δ atom of a ring stays bonded to its ε atom.
        if residue.atom(CE1).is_some() {
            assert!(
                bonded(&mol, residue.atom(CD1), residue.atom(CE1)),
                "{input}"
            );
            assert!(
                bonded(&mol, residue.atom(CD2), residue.atom(CE2)),
                "{input}"
            );
        }
    }
}

#[test]
fn variants_keep_the_names_of_their_amino_acid() {
    for variant in Variant::ALL {
        let mol = read(variant.smiles());
        let residue = &residues(&mol).unwrap()[0];
        check_names(&mol, residue, variant.smiles());
        // The variant has every atom name of its amino acid, except the atoms
        // that the variant changes.
        let parent = residues(&read(variant.amino_acid().smiles()))
            .unwrap()
            .remove(0);
        let missing = parent
            .names()
            .iter()
            .filter(|(name, _)| residue.atom(*name).is_none())
            .count();
        let expected = match variant {
            Variant::Selenocysteine | Variant::Selenomethionine => 1,
            // These are the two terminal nitrogens of the guanidine. One is now oxygen.
            Variant::Citrulline => 2,
            // This is the acid OH, which the ring closure removes.
            Variant::Pyroglutamate => 1,
            _ => 0,
        };
        assert_eq!(missing, expected, "{variant:?}");
    }
    // The atoms that a variant adds have no name.
    let mol = read("N[C@@H](COP(=O)(O)O)C(=O)O");
    let sep = &residues(&mol).unwrap()[0];
    let phosphorus = mol
        .atoms()
        .find(|a| a.element == Element::Phosphorus)
        .unwrap();
    assert_eq!(sep.atom_name(phosphorus.id()), None);
    assert_eq!(sep.names().len(), heavy_atoms(&mol) - 4);
    // The side chain of an unknown residue has no names, but its backbone
    // has names.
    let mol = read("N[C@@H](CCCCCN)C(=O)O");
    let homolysine = &residues(&mol).unwrap()[0];
    let names: Vec<_> = homolysine.names().iter().map(|n| n.0.name()).collect();
    assert_eq!(names, ["N", "CA", "C", "O", "OXT"]);
}

#[test]
fn names_agree_with_the_ccd() {
    // The file has explicit hydrogens and gives the names to compare.
    let glycine = ccd::parse(include_str!("../../parse/tests/data/GLY.cif")).unwrap();
    let mol = glycine[0].molecule();
    let residue = &residues(mol).unwrap()[0];
    assert_eq!(residue.names().len(), 5);
    for (name, id) in residue.names().iter() {
        assert_eq!(glycine[0].atom_name(id), name.name());
        assert_eq!(glycine[0].atom(name.name()), Some(id));
    }
}

#[test]
fn atoms_by_position_in_a_peptide() {
    use AminoAtom::*;
    // This is Gly-Ser-Ala, capped.
    let mol = read("CC(=O)NCC(=O)N[C@@H](CO)C(=O)N[C@@H](C)C(=O)N");
    let peptide = &peptides(&mol).unwrap()[0];
    assert_eq!(peptide.sequence(), "GSA");
    let oxygen = peptide.atom(2, OG).unwrap();
    assert_eq!(mol.atom(oxygen).element, Element::Oxygen);
    assert_eq!(mol.atom(oxygen).hydrogens, Some(1));
    assert_eq!(peptide.unit(2).unwrap().amino_acid(), Some(AminoAcid::Ser));
    // Each peptide bond joins the C of one residue to the N of the next.
    for position in 1..3 {
        assert!(bonded(
            &mol,
            peptide.atom(position, C),
            peptide.atom(position + 1, N)
        ));
    }
    // A chain has no OXT inside it or at a cap, glycine has no CB, and there is
    // no residue 0 or 4.
    for position in 1..=3 {
        assert_eq!(peptide.atom(position, OXT), None);
        check_names(&mol, peptide.unit(position).unwrap(), "GSA");
    }
    assert_eq!(peptide.atom(1, CB), None);
    assert_eq!(peptide.atom(0, CA), None);
    assert_eq!(peptide.atom(4, CA), None);
    assert!(peptide.unit(0).is_none() && peptide.unit(4).is_none());
    // Every heavy atom that is not in a cap is in one residue.
    let named: usize = peptide.units.iter().map(|r| r.names().len()).sum();
    assert_eq!(named, heavy_atoms(&mol) - 4);
    // Test the ends, and the residues counted from the C terminus.
    assert_eq!(peptide.n_terminus(), peptide.atom(1, N));
    assert_eq!(peptide.c_terminus(), peptide.atom(3, C));
    assert_eq!(peptide.unit_from_end(1), peptide.unit(3));
    assert_eq!(peptide.unit_from_end(3), peptide.unit(1));
    assert!(peptide.unit_from_end(0).is_none() && peptide.unit_from_end(4).is_none());
    // In the locants, each name comes after the position of its residue.
    let locants = peptide.locants();
    assert_eq!(locants.len(), named);
    assert_eq!(locants.atom("2.OG"), Some(oxygen));
    assert_eq!(locants.label(oxygen), Some("2.OG"));
    assert_eq!(locants.atom_ignoring_case("3.ca"), peptide.atom(3, CA));
    assert_eq!(locants.atom("1.CB"), None);
    let serine = peptide.unit(2).unwrap().locants();
    assert_eq!(serine.atom("OG"), Some(oxygen));

    // The last residue of a free chain has its OXT.
    let mol = read("NCC(=O)N[C@@H](C)C(=O)O");
    let peptide = &peptides(&mol).unwrap()[0];
    assert!(peptide.atom(2, OXT).is_some() && peptide.atom(1, OXT).is_none());
}

#[test]
fn names_read_and_write() {
    for &name in AminoAtom::ALL {
        assert_eq!(AminoAtom::from_name(name.name()), Some(name));
        assert_eq!(
            AminoAtom::from_name(&name.name().to_lowercase()),
            Some(name)
        );
        assert_eq!(name.to_string(), name.name());
    }
    for &name in NucleotideAtom::ALL {
        assert_eq!(NucleotideAtom::from_name(name.name()), Some(name));
    }
    assert_eq!(
        NucleotideAtom::from_name("o5'"),
        Some(NucleotideAtom::O5Prime)
    );
    assert_eq!(NucleotideAtom::C5Prime.to_string(), "C5'");
    assert_eq!(format!("[{:<4}]", AminoAtom::CA), "[CA  ]");
    for bad in ["", "CA ", "XX", "C5", "HA"] {
        assert_eq!(AminoAtom::from_name(bad), None, "{bad}");
    }
    assert_eq!(NucleotideAtom::from_name("CA"), None);
}

/// A strand as SMILES, 5′ to 3′, with a phosphate on its 5′ end.
fn strand(sequence: &str, ribose: bool) -> String {
    let units: Vec<String> = sequence
        .chars()
        .map(|letter| {
            let base = match letter {
                'A' => "n2cnc3c(N)ncnc23",
                'C' => "n2ccc(N)nc2=O",
                'G' => "n2cnc3c(=O)[nH]c(N)nc23",
                'T' => "n2cc(C)c(=O)[nH]c2=O",
                'U' => "n2ccc(=O)[nH]c2=O",
                other => panic!("{other}"),
            };
            let o2 = if ribose { "(O)" } else { "" };
            format!("OCC1OC({base})C{o2}C1O")
        })
        .collect();
    format!("OP(=O)(O){}", units.join("P(=O)(O)"))
}

#[test]
fn every_atom_of_a_strand_has_its_name() {
    use NucleotideAtom::*;
    for (sequence, ribose) in [("GATC", false), ("GAUC", true), ("A", true), ("TT", false)] {
        let mol = read(&strand(sequence, ribose));
        let found = &nucleic_acids(&mol).unwrap()[0];
        assert_eq!(found.sequence().to_string(), sequence);
        let at = |position, name| found.atom(position, name);
        let mut seen = Vec::new();
        for (i, nucleotide) in found.units.iter().enumerate() {
            let position = i + 1;
            for (name, id) in nucleotide.names().iter() {
                assert!(!seen.contains(&id), "{sequence}: {name}");
                seen.push(id);
                assert_eq!(nucleotide.atom(name), Some(id));
                assert_eq!(nucleotide.atom_name(id), Some(name));
                let symbol = mol.atom(id).element.symbol();
                assert!(name.name().starts_with(symbol), "{sequence}: {name}");
            }
            // Check the bonds along the backbone and round the sugar.
            for (a, b) in [
                (P, OP1),
                (P, OP2),
                (P, O5Prime),
                (O5Prime, C5Prime),
                (C5Prime, C4Prime),
                (C4Prime, O4Prime),
                (O4Prime, C1Prime),
                (C1Prime, C2Prime),
                (C2Prime, C3Prime),
                (C3Prime, C4Prime),
                (C3Prime, O3Prime),
            ] {
                assert!(
                    bonded(&mol, at(position, a), at(position, b)),
                    "{sequence}: {a} {b}"
                );
            }
            assert_eq!(at(position, O2Prime).is_some(), ribose);
            if ribose {
                assert!(bonded(&mol, at(position, C2Prime), at(position, O2Prime)));
            }
            assert_eq!(at(position, C1Prime), Some(nucleotide.anomeric));
            let double = mol.bond_between(at(position, P).unwrap(), at(position, OP1).unwrap());
            assert_eq!(double.unwrap().order(), BondOrder::Double);
            // The 3′ oxygen is bonded to the next phosphorus.
            if position < sequence.len() {
                assert!(bonded(&mol, at(position, O3Prime), at(position + 1, P)));
            }
            // Check the bonds round the six-membered ring of the base. A substituent
            // has the number of the ring atom it is bonded to.
            for (a, b) in [(N1, C2), (C2, N3), (N3, C4), (C4, C5), (C5, C6), (C6, N1)] {
                assert!(
                    bonded(&mol, at(position, a), at(position, b)),
                    "{sequence}: {a} {b}"
                );
            }
            for (on, ring) in [
                (N2, C2),
                (O2, C2),
                (N4, C4),
                (O4, C4),
                (N6, C6),
                (O6, C6),
                (C7, C5),
            ] {
                if at(position, on).is_some() {
                    assert!(bonded(&mol, at(position, on), at(position, ring)), "{on}");
                }
            }
            // A purine bonds to the sugar through N9, a pyrimidine through N1.
            let purine = at(position, N9).is_some();
            assert_eq!(purine, "AG".contains(nucleotide.letter()));
            if purine {
                for (a, b) in [(C5, N7), (N7, C8), (C8, N9), (N9, C4), (N9, C1Prime)] {
                    assert!(bonded(&mol, at(position, a), at(position, b)), "{a} {b}");
                }
            } else {
                assert!(bonded(&mol, at(position, N1), at(position, C1Prime)));
            }
        }
        // Only the first phosphate has a third oxygen, OP3.
        assert!(at(1, OP3).is_some());
        assert!((2..=sequence.len()).all(|position| at(position, OP3).is_none()));
        assert_eq!(seen.len(), heavy_atoms(&mol), "{sequence}");
        assert_eq!(found.atom(0, P), None);
        assert_eq!(found.atom(sequence.len() + 1, P), None);
    }
}

#[test]
fn names_of_particular_nucleotide_atoms() {
    use NucleotideAtom::*;
    let one = |input: &str| {
        let mol = read(input);
        let nucleotide = nucleic_acids(&mol).unwrap()[0].units[0].clone();
        (mol, nucleotide)
    };
    // Adenosine has no phosphate, so it has no phosphate names.
    let (mol, adenosine) = one("Nc1ncnc2c1ncn2[C@@H]1O[C@H](CO)[C@@H](O)[C@H]1O");
    assert_eq!(adenosine.atom(P), None);
    assert_eq!(adenosine.atom(OP1), None);
    assert_eq!(mol.atom(adenosine.atom(N6).unwrap()).hydrogens, Some(2));
    assert_eq!(
        mol.atom(adenosine.atom(O5Prime).unwrap()).hydrogens,
        Some(1)
    );
    assert_eq!(adenosine.atom(O6), None);
    // In ATP, the named phosphorus is the one on the sugar. Its oxygen that
    // bonds to the next phosphorus is not OP1, OP2 or OP3.
    let (mol, atp) = one("Nc1ncnc2c1ncn2C1OC(COP(=O)(O)OP(=O)(O)OP(=O)(O)O)C(O)C1O");
    assert!(bonded(&mol, atp.atom(P), atp.atom(O5Prime)));
    assert!(atp.atom(OP2).is_some() && atp.atom(OP3).is_none());
    // In a charged phosphate, OP1 is still the double bonded oxygen.
    let (mol, amp) = one("Nc1ncnc2c1ncn2C1OC(COP([O-])(=O)[O-])C(O)C1O");
    assert_eq!(mol.atom(amp.atom(OP1).unwrap()).charge, 0);
    assert_eq!(mol.atom(amp.atom(OP2).unwrap()).charge, -1);
    assert!(amp.atom(OP2) < amp.atom(OP3));
    // An unknown base has no names, but the sugar has names.
    let (_, inosine) = one("O=c1[nH]cnc2c1ncn2C1OC(CO)C(O)C1O");
    assert_eq!(inosine.atom(N9), None);
    assert!(inosine.atom(C1Prime).is_some());
    assert_eq!(inosine.names().len(), 9);
}

#[test]
fn names_through_a_whole_peptide() {
    use AminoAtom::*;
    // This chain has all twenty. Every heavy atom has one name in one
    // residue.
    let all = "ACDEFGHIKLMNPQRSTVWY";
    let mut chain = String::new();
    for letter in all.chars() {
        let acid = AminoAcid::from_letter(letter).unwrap().smiles();
        chain.push_str(acid.strip_suffix('O').unwrap());
    }
    chain.push('O');
    let mol = read(&chain);
    let peptide = &peptides(&mol).unwrap()[0];
    assert_eq!(peptide.sequence(), all);
    let mut seen = Vec::new();
    for (i, residue) in peptide.units.iter().enumerate() {
        check_names(&mol, residue, &chain);
        let alone = residues(&read(residue.amino_acid().unwrap().smiles()))
            .unwrap()
            .remove(0);
        // The names are those of the free amino acid, without OXT except in the
        // last residue.
        let last = i + 1 == all.len();
        let expected = alone.names().len() - usize::from(!last);
        assert_eq!(residue.names().len(), expected, "{}", residue.letter());
        seen.extend(residue.names().iter().map(|n| n.1));
    }
    seen.sort();
    let before = seen.len();
    seen.dedup();
    assert_eq!((seen.len(), before), (heavy_atoms(&mol), before));

    // Test a cyclic peptide, D-residues, and both halves of a cystine.
    let mol = read("C[C@H]1NC(=O)[C@H](Cc2ccccc2)NC(=O)[C@H](CO)NC(=O)[C@H](C(C)C)NC1=O");
    let ring = &peptides(&mol).unwrap()[0];
    assert!(ring.cyclic);
    for position in 1..=4 {
        check_names(&mol, ring.unit(position).unwrap(), "ring");
        assert_eq!(ring.atom(position, OXT), None);
        let next = position % 4 + 1;
        assert!(bonded(&mol, ring.atom(position, C), ring.atom(next, N)));
    }
    let mol = read("N[C@H](CO)C(=O)N[C@H](CC(C)C)C(=O)O");
    for residue in &peptides(&mol).unwrap()[0].units {
        check_names(&mol, residue, "D");
    }
    let mol = read("N[C@@H](CSSC[C@H](N)C(=O)O)C(=O)O");
    let halves = residues(&mol).unwrap();
    assert!(bonded(&mol, halves[0].atom(SG), halves[1].atom(SG)));
    assert_ne!(halves[0].atom(SG), halves[1].atom(SG));
}

#[test]
fn names_do_not_depend_on_charge() {
    use AminoAtom::*;
    // Each charged form has the names of the neutral one.
    for (charged, neutral) in [
        ("[NH3+][C@@H](CCCC[NH3+])C(=O)[O-]", "N[C@@H](CCCCN)C(=O)O"),
        (
            "[NH3+][C@@H](CC(=O)[O-])C(=O)[O-]",
            "N[C@@H](CC(=O)O)C(=O)O",
        ),
        (
            "N[C@@H](Cc1c[nH]c[nH+]1)C(=O)O",
            "N[C@@H](Cc1c[nH]cn1)C(=O)O",
        ),
        (
            "[NH3+][C@@H](CCCNC(N)=[NH2+])C(=O)[O-]",
            "N[C@@H](CCCNC(N)=N)C(=O)O",
        ),
    ] {
        let mol = read(charged);
        let residue = &residues(&mol).unwrap()[0];
        check_names(&mol, residue, charged);
        let plain = residues(&read(neutral)).unwrap().remove(0);
        let names = |r: &Residue| -> Vec<AminoAtom> {
            let mut names: Vec<_> = r.names().iter().map(|n| n.0).collect();
            names.sort();
            names
        };
        assert_eq!(names(residue), names(&plain), "{charged}");
    }
    // The charged oxygen of a carboxylate is OXT. The charged nitrogen is
    // NZ in lysine and NH2 in the guanidinium.
    let mol = read("[NH3+][C@@H](CCCC[NH3+])C(=O)[O-]");
    let lys = &residues(&mol).unwrap()[0];
    assert_eq!(mol.atom(lys.atom(OXT).unwrap()).charge, -1);
    assert_eq!(mol.atom(lys.atom(NZ).unwrap()).charge, 1);
    let mol = read("[NH3+][C@@H](CCCNC(N)=[NH2+])C(=O)[O-]");
    let arg = &residues(&mol).unwrap()[0];
    assert_eq!(mol.atom(arg.atom(NH2).unwrap()).charge, 1);
    assert_eq!(mol.atom(arg.atom(NH1).unwrap()).charge, 0);
}

#[test]
fn phosphates_that_are_not_plain() {
    use NucleotideAtom::*;
    let da = "OCC1OC(n2cnc3c(N)ncnc23)CC1O";
    // In a phosphorothioate link, the sulfur has no name, and the remaining
    // oxygen is OP1.
    let mol = read(&format!("{da}P(=S)(O){da}"));
    let found = &nucleic_acids(&mol).unwrap()[0];
    assert_eq!(found.units.len(), 2);
    let oxygen = found.atom(2, OP1).unwrap();
    assert_eq!(mol.atom(oxygen).element, Element::Oxygen);
    assert_eq!(found.atom(2, OP2), None);
    let sulfur = mol.atoms().find(|a| a.element == Element::Sulfur).unwrap();
    assert!(
        found
            .units
            .iter()
            .all(|n| n.atom_name(sulfur.id()).is_none())
    );
    // The first nucleotide has no phosphate on its 5′ oxygen.
    assert_eq!(found.atom(1, P), None);
    assert!(bonded(&mol, found.atom(1, O3Prime), found.atom(2, P)));

    // A phosphate on the 3′ end is not on the 5′ oxygen of a nucleotide,
    // so it has no name.
    let mol = read(&format!("{da}P(=O)(O)O"));
    let found = &nucleic_acids(&mol).unwrap()[0];
    let phosphorus = mol
        .atoms()
        .find(|a| a.element == Element::Phosphorus)
        .unwrap();
    assert_eq!(found.units[0].atom_name(phosphorus.id()), None);
    assert!(bonded(&mol, found.atom(1, O3Prime), Some(phosphorus.id())));

    // In a ring of two, each has a phosphate on the 3′ oxygen of the other.
    let ring = "O1CC2OC(n3cnc4c(N)ncnc34)CC2OP(=O)(O)OCC2OC(n3cnc4c(N)ncnc34)CC2OP1(=O)O";
    let mol = read(ring);
    let found = &nucleic_acids(&mol).unwrap()[0];
    assert!(found.cyclic);
    assert!(bonded(&mol, found.atom(1, O3Prime), found.atom(2, P)));
    assert!(bonded(&mol, found.atom(2, O3Prime), found.atom(1, P)));
    let named: usize = found.units.iter().map(|n| n.names().len()).sum();
    assert_eq!(named, heavy_atoms(&mol));
}

/// The CCD's own component for each amino acid and nucleotide, to check
/// names against a source that is not this crate.
fn component(id: &str) -> ccd::Component {
    let path = format!(
        "{}/../parse/tests/data/{id}.cif",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    ccd::parse(&text).unwrap().remove(0)
}

/// Returns `name` changed to the name of its equivalent atom (for example
/// CG1 to CG2 in valine), for the pairs of `amino_acid` that are numbered
/// by id. Other names are unchanged.
fn twin(amino_acid: AminoAcid, name: &str) -> String {
    let pairs: &[(&str, &str)] = match amino_acid {
        AminoAcid::Val => &[("CG1", "CG2")],
        AminoAcid::Leu => &[("CD1", "CD2")],
        AminoAcid::Phe | AminoAcid::Tyr => &[("CD1", "CD2"), ("CE1", "CE2")],
        _ => &[],
    };
    for &(a, b) in pairs {
        if name == a {
            return b.to_owned();
        } else if name == b {
            return a.to_owned();
        }
    }
    name.to_owned()
}

#[test]
fn amino_acid_names_agree_with_the_ccd() {
    for acid in AminoAcid::ALL {
        let id = acid.code().to_uppercase();
        let component = component(&id);
        let mol = component.molecule();
        let found = residues(mol).unwrap();
        assert_eq!(found.len(), 1, "{id}");
        let residue = &found[0];
        assert_eq!(residue.amino_acid(), Some(acid), "{id}");
        assert_eq!(residue.names().len(), heavy_atoms(mol), "{id}");
        check_names(mol, residue, &id);
        // Every name agrees with the file, or every name agrees after the
        // equivalent atoms are swapped.
        let ours: Vec<(&str, &str)> = residue
            .names()
            .iter()
            .map(|(name, at)| (name.name(), component.atom_name(at)))
            .collect();
        let same = ours.iter().all(|(ours, theirs)| ours == theirs);
        let twins = ours
            .iter()
            .all(|(ours, theirs)| twin(acid, ours) == *theirs);
        assert!(same || twins, "{id}: {ours:?}");
    }
}

#[test]
fn nucleotide_names_agree_with_the_ccd() {
    for (id, letter) in [("A", 'A'), ("C", 'C'), ("G", 'G'), ("U", 'U'), ("DT", 'T')] {
        let component = component(id);
        let mol = component.molecule();
        let found = nucleic_acids(mol).unwrap();
        assert_eq!(found.len(), 1, "{id}");
        let nucleotide = &found[0].units[0];
        assert_eq!(nucleotide.letter(), letter, "{id}");
        assert_eq!(nucleotide.names().len(), heavy_atoms(mol), "{id}");
        for (name, at) in nucleotide.names().iter() {
            let theirs = component.atom_name(at);
            // The two OH of the phosphate are equivalent and numbered by id.
            let alike = ["OP2", "OP3"].contains(&name.name()) && ["OP2", "OP3"].contains(&theirs);
            assert!(name.name() == theirs || alike, "{id}: {name} is {theirs}");
        }
    }
}

#[test]
fn a_strand_has_two_ends() {
    use NucleotideAtom::*;
    let mol = read(&strand("ACG", false));
    let found = &nucleic_acids(&mol).unwrap()[0];
    assert_eq!(found.units.len(), 3);
    assert_eq!(found.five_prime_end(), found.atom(1, C5Prime));
    assert_eq!(found.three_prime_end(), found.atom(3, C3Prime));
    assert_eq!(found.unit_from_end(1), found.unit(3));
    assert_eq!(found.unit_from_end(3), found.unit(1));
    assert!(found.unit_from_end(0).is_none() && found.unit_from_end(4).is_none());
    // In the locants, each name comes after the position of its
    // nucleotide.
    let locants = found.locants();
    assert_eq!(locants.atom("3.O3'"), found.atom(3, O3Prime));
    assert_eq!(locants.atom("1.N9"), found.atom(1, N9));
}
