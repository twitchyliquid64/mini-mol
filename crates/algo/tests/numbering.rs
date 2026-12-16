//! `ring_numberings`, on molecules read from SMILES.

use mm_algo::{RingNumbering, ring_numberings};
use mm_core::{BondOrder, CheckedMolecule, Element};
use mm_parse::smiles;

fn read(input: &str) -> CheckedMolecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_checked()
}

/// The one numbering of `mol`.
fn only(mol: &CheckedMolecule) -> RingNumbering {
    let mut found = ring_numberings(mol);
    assert_eq!(found.len(), 1);
    found.remove(0)
}

/// Returns the locant of each ring atom that has a substituent, with the
/// elements of the substituent atoms bonded to it.
fn substituents(mol: &CheckedMolecule, numbering: &RingNumbering) -> Vec<(String, String)> {
    numbering
        .locants
        .iter()
        .filter_map(|(label, atom)| {
            let mut off: Vec<&str> = mol
                .atom(atom)
                .neighbours()
                .filter(|n| numbering.locants.label(n.id()).is_none())
                .map(|n| n.symbol())
                .collect();
            off.sort_unstable();
            (!off.is_empty()).then(|| (label.to_owned(), off.concat()))
        })
        .collect()
}

fn pairs(found: &[(String, String)]) -> Vec<(&str, &str)> {
    found
        .iter()
        .map(|(a, b)| (a.as_str(), b.as_str()))
        .collect()
}

#[test]
fn caffeine_is_numbered_as_purine() {
    // 1,3,7-Trimethylpurine-2,6-dione. The SMILES starts at the methyl on
    // N7.
    let mol = read("Cn1cnc2c1c(=O)n(C)c(=O)n2C");
    let numbering = only(&mol);
    assert_eq!(numbering.parent, "purine");
    assert_eq!(numbering.system, mol.ring_systems()[0].id());
    assert_eq!(mol.ring_system(numbering.system).atoms().len(), 9);
    let labels: Vec<&str> = numbering.locants.iter().map(|(label, _)| label).collect();
    assert_eq!(labels, ["1", "2", "3", "4", "5", "6", "7", "8", "9"]);
    assert_eq!(
        pairs(&substituents(&mol, &numbering)),
        [("1", "C"), ("2", "O"), ("3", "C"), ("6", "O"), ("7", "C")]
    );
    for (label, element) in [("1", Element::Nitrogen), ("8", Element::Carbon)] {
        let atom = numbering.locants.atom(label).unwrap();
        assert_eq!(mol.atom(atom).element().unwrap(), element);
    }
    // A different SMILES of the same molecule gives the same result.
    let again = read("O=c1n(C)c(=O)c2n(C)cnc2n1C");
    assert_eq!(
        substituents(&again, &only(&again)),
        substituents(&mol, &numbering)
    );
}

#[test]
fn cholesterol_is_numbered_as_a_steroid() {
    let mol =
        read("C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C");
    let numbering = only(&mol);
    assert_eq!(numbering.parent, "steroid");
    assert_eq!(numbering.locants.len(), 17);
    // Cholest-5-en-3-ol: the hydroxyl is on 3, methyls are on 10 and 13,
    // and the side chain is on 17.
    assert_eq!(
        pairs(&substituents(&mol, &numbering)),
        [("3", "O"), ("10", "C"), ("13", "C"), ("17", "C")]
    );
    let atom = |label: &str| numbering.locants.atom(label).unwrap();
    let double = mol.bond_between(atom("5"), atom("6")).unwrap();
    assert_eq!(double.order(), BondOrder::Double);
}

#[test]
fn a_ring_is_numbered_whatever_its_saturation() {
    for (input, parent) in [
        ("c1ccncc1", "pyridine"),
        ("C1CCNCC1", "pyridine"),
        ("C1COCCN1", "1,4-oxazine"),
        ("c1ccc2[nH]ccc2c1", "indole"),
        ("c1ccc2ncccc2c1", "quinoline"),
        ("c1ccc2cnccc2c1", "isoquinoline"),
        ("c1ncc2nc[nH]c2n1", "purine"),
        ("c1ccsc1", "thiophene"),
    ] {
        assert_eq!(only(&read(input)).parent, parent, "{input}");
    }
}

#[test]
fn rings_with_no_numbering_of_their_own_have_none() {
    // Benzene, naphthalene and cyclohexane get their numbers from their
    // substituents. The last ring is not in the table.
    for input in ["c1ccccc1", "c1ccc2ccccc2c1", "C1CCCCC1", "CCO", "C1CCSSC1"] {
        assert_eq!(ring_numberings(&read(input)), [], "{input}");
    }
}

#[test]
fn each_ring_system_is_numbered_on_its_own() {
    // Nicotine: a pyridine and a pyrrolidine, joined by a single bond.
    let mol = read("CN1CCCC1c1cccnc1");
    let found = ring_numberings(&mol);
    let parents: Vec<&str> = found.iter().map(|n| n.parent).collect();
    assert_eq!(parents, ["pyrrole", "pyridine"]);
    let systems: Vec<_> = found.iter().map(|n| n.system.index()).collect();
    assert_eq!(systems, [0, 1]);
    // 3-(1-Methylpyrrolidin-2-yl)pyridine.
    assert_eq!(
        pairs(&substituents(&mol, &found[0])),
        [("1", "C"), ("2", "C")]
    );
    assert_eq!(pairs(&substituents(&mol, &found[1])), [("3", "C")]);
}

#[test]
fn substituted_atoms_get_the_lowest_locants() {
    // 2-Methylpyridine, not 6-methylpyridine, for each SMILES.
    for input in ["Cc1ccccn1", "n1ccccc1C", "c1ccc(C)nc1"] {
        let mol = read(input);
        assert_eq!(
            pairs(&substituents(&mol, &only(&mol))),
            [("2", "C")],
            "{input}"
        );
    }
    // Cytosine, 4-aminopyrimidin-2(1H)-one. The NH is 1, and then the
    // amine is 4, not 6.
    let cytosine = read("Nc1cc[nH]c(=O)n1");
    let numbering = only(&cytosine);
    assert_eq!(
        pairs(&substituents(&cytosine, &numbering)),
        [("2", "O"), ("4", "N")]
    );
    let n1 = numbering.locants.atom("1").unwrap();
    assert_eq!(cytosine.atom(n1).hydrogens, Some(1));
    // The ring of histidine is 1H-imidazol-4-yl or -5-yl. The position of
    // its hydrogen decides which.
    for (input, at) in [
        ("NC(Cc1c[nH]cn1)C(=O)O", "4"),
        ("NC(Cc1cnc[nH]1)C(=O)O", "5"),
    ] {
        let mol = read(input);
        assert_eq!(
            pairs(&substituents(&mol, &only(&mol))),
            [(at, "C")],
            "{input}"
        );
    }
}

#[test]
fn a_fused_ring_is_numbered_around_its_fusion_atoms() {
    // Indole: the fusion atoms are 3a and 7a, and each is in both rings.
    let indole = read("c1ccc2[nH]ccc2c1");
    let numbering = only(&indole);
    let labels: Vec<&str> = numbering.locants.iter().map(|(label, _)| label).collect();
    assert_eq!(labels, ["1", "2", "3", "3a", "4", "5", "6", "7", "7a"]);
    for label in ["3a", "7a"] {
        let atom = numbering.locants.atom(label).unwrap();
        assert_eq!(indole.atom(atom).degree(), 3, "{label}");
    }
    let n1 = numbering.locants.atom("1").unwrap();
    assert_eq!(indole.atom(n1).element().unwrap(), Element::Nitrogen);
}

#[test]
fn substituents_of_a_fused_ring_get_its_locants() {
    for (input, expected) in [
        // Tryptophan: 1H-indol-3-yl.
        ("NC(Cc1c[nH]c2ccccc12)C(=O)O", vec![("3", "C")]),
        // Serotonin: 3-(2-aminoethyl)-1H-indol-5-ol.
        ("NCCc1c[nH]c2ccc(O)cc12", vec![("3", "C"), ("5", "O")]),
        // 6-Methoxyquinoline.
        ("COc1ccc2ncccc2c1", vec![("6", "O")]),
        // 1-Methylisoquinoline.
        ("Cc1nccc2ccccc12", vec![("1", "C")]),
    ] {
        let mol = read(input);
        assert_eq!(pairs(&substituents(&mol, &only(&mol))), expected, "{input}");
    }
}
