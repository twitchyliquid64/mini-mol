//! Building peptides and nucleic acids from their sequences: what is built
//! is the molecule the sequence spells, and the chain given with it is the
//! chain the recognisers find in it.

use mm_bio::build::{self, BuildError, Handedness, NucleicOptions, PeptideOptions};
use mm_bio::sequence::{AminoSequence, NucleicKind, NucleicSequence};
use mm_bio::{
    AminoAcid, AminoAtom, Cap, Chirality, End, Nucleobase, NucleotideAtom, Sugar, Unit, Variant,
    nucleic_acids, peptides, saccharides,
};
use mm_core::{Element, Matching, Molecule, StereoMatching};
use mm_parse::smiles;

fn read(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

/// A peptide of L-amino acids written out as SMILES, each residue's own
/// SMILES less the OH it gives up.
fn written(sequence: &str) -> String {
    let mut out = String::new();
    for letter in sequence.chars() {
        let acid = AminoAcid::from_letter(letter).unwrap().smiles();
        out.push_str(acid.strip_suffix('O').unwrap());
    }
    out.push('O');
    out
}

fn peptide(sequence: &str, options: &PeptideOptions) -> build::Built<mm_bio::Residue> {
    build::peptide(&sequence.parse().unwrap(), options).unwrap()
}

const ALL: &str = "ACDEFGHIKLMNPQRSTVWY";

#[test]
fn a_peptide_is_the_molecule_its_sequence_spells() {
    for sequence in ["G", "GA", "AG", "PPG", "GPW", ALL] {
        let built = peptide(sequence, &PeptideOptions::default());
        assert!(
            built.molecule.is_same_molecule(&read(&written(sequence))),
            "{sequence}: {}",
            smiles::write(&built.molecule)
        );
        assert_eq!(built.chain.sequence(), sequence);
    }
}

#[test]
fn the_chain_given_is_the_chain_found() {
    let capped = PeptideOptions {
        n_cap: Some(Cap::Acetyl),
        c_cap: Some(Cap::MethylAmide),
        ..PeptideOptions::default()
    };
    let ring = PeptideOptions {
        cyclic: true,
        ..PeptideOptions::default()
    };
    let mirrored = PeptideOptions {
        handedness: Handedness::D,
        ..PeptideOptions::default()
    };
    for options in [&PeptideOptions::default(), &capped, &ring, &mirrored] {
        for sequence in ["GA", "GSW", ALL] {
            let built = peptide(sequence, options);
            let found = peptides(&built.molecule).unwrap();
            assert_eq!(found.len(), 1, "{sequence} {options:?}");
            assert_eq!(found[0], built.chain, "{sequence} {options:?}");
        }
    }
    // One residue, which no ring can be made of, is still a chain.
    let glycine = peptide("G", &capped);
    assert_eq!(peptides(&glycine.molecule).unwrap()[0], glycine.chain);
}

#[test]
fn a_sequence_is_typed_or_read() {
    use AminoAcid::{Ala, Gly, Val};
    let typed = AminoSequence::from([Gly, Ala, Val]);
    let from_slice = AminoSequence::from(&[Gly, Ala, Val][..]);
    let collected: AminoSequence = vec![Gly, Ala, Val].into_iter().collect();
    let read: AminoSequence = "gav".parse().unwrap();
    assert!(typed == from_slice && typed == collected && typed == read);
    assert_eq!(typed.residues(), [Some(Gly), Some(Ala), Some(Val)]);
    assert_eq!("GXV".parse::<AminoSequence>().unwrap().residues()[1], None);
    assert!("GBV".parse::<AminoSequence>().is_err());

    let options = PeptideOptions::default();
    let built = build::peptide(&typed, &options).unwrap();
    assert_eq!(built, peptide("GAV", &options));
    assert_eq!(built.molecule.formula().to_string(), "C10H19N3O4");
}

#[test]
fn atoms_of_what_was_built_go_by_name() {
    let built = peptide("GS", &PeptideOptions::default());
    let (mol, chain) = (&built.molecule, &built.chain);
    let oxygen = chain.atom(2, AminoAtom::OG).unwrap();
    assert_eq!(mol.atom(oxygen).element, Element::Oxygen);
    assert_eq!(mol.atom(oxygen).hydrogens, Some(1));
    // The peptide bond, and the ends.
    let (c, n) = (chain.atom(1, AminoAtom::C), chain.atom(2, AminoAtom::N));
    assert!(mol.bond_between(c.unwrap(), n.unwrap()).is_some());
    assert_eq!(chain.atom(1, AminoAtom::OXT), None);
    assert!(chain.atom(2, AminoAtom::OXT).is_some());
    assert_eq!(chain.n_terminus(), chain.atom(1, AminoAtom::N));
    let ends: Vec<_> = chain.units.iter().map(|r| (r.n_end, r.c_end)).collect();
    assert_eq!(ends, [(End::Free, End::Peptide), (End::Peptide, End::Free)]);
    assert_eq!(chain.locants().atom("2.OG"), Some(oxygen));
}

#[test]
fn handedness_is_as_asked() {
    let hand = |handedness| PeptideOptions {
        handedness,
        ..PeptideOptions::default()
    };
    let of = |options: &PeptideOptions| -> Vec<Chirality> {
        let built = peptide("ATG", options);
        built.chain.units.iter().map(|r| r.chirality).collect()
    };
    use Chirality::{Achiral, D, L, Unstated};
    assert_eq!(of(&hand(Handedness::L)), [L, L, Achiral]);
    assert_eq!(of(&hand(Handedness::D)), [D, D, Achiral]);
    assert_eq!(
        of(&hand(Handedness::Unstated)),
        [Unstated, Unstated, Achiral]
    );

    let l = peptide("ATG", &hand(Handedness::L)).molecule;
    let d = peptide("ATG", &hand(Handedness::D)).molecule;
    let unstated = peptide("ATG", &hand(Handedness::Unstated)).molecule;
    assert!(!l.is_same_molecule(&d));
    // D-threonine, both its centres turned over: the mirror image, which
    // is the same SMILES with each @ and @@ changed over.
    let mirror = written("ATG")
        .replace("@@", "!")
        .replace('@', "@@")
        .replace('!', "@");
    assert_eq!(l.stereocentres().len(), 3);
    assert!(d.is_same_molecule(&read(&mirror)));
    assert!(unstated.stereocentres().is_empty());
    let either = Matching {
        stereo: StereoMatching::Ignored,
    };
    assert!(l.is_same_molecule_with(&d, either) && l.is_same_molecule_with(&unstated, either));
}

#[test]
fn caps_rings_and_variants() {
    let capped = PeptideOptions {
        n_cap: Some(Cap::Acetyl),
        c_cap: Some(Cap::Amide),
        ..PeptideOptions::default()
    };
    let built = peptide("GA", &capped);
    assert!(
        built
            .molecule
            .is_same_molecule(&read("CC(=O)NCC(=O)N[C@@H](C)C(=O)N"))
    );
    assert_eq!(built.chain.units[0].n_end, End::Capped(Cap::Acetyl));
    assert_eq!(built.chain.units[1].c_end, End::Capped(Cap::Amide));
    for (cap, tail) in [(Cap::MethylAmide, "NC"), (Cap::MethylEster, "OC")] {
        let options = PeptideOptions {
            n_cap: Some(Cap::Formyl),
            c_cap: Some(cap),
            ..PeptideOptions::default()
        };
        let expected = read(&format!("O=CNCC(=O){tail}"));
        assert!(peptide("G", &options).molecule.is_same_molecule(&expected));
    }

    let ring = PeptideOptions {
        cyclic: true,
        ..PeptideOptions::default()
    };
    let built = peptide("GAG", &ring);
    assert!(built.chain.cyclic);
    assert!(
        built
            .molecule
            .is_same_molecule(&read("N1CC(=O)N[C@@H](C)C(=O)NCC1=O"))
    );
    assert_eq!(built.chain.n_terminus(), None);

    let phospho = PeptideOptions {
        variants: vec![(2, Variant::Phosphoserine)],
        ..PeptideOptions::default()
    };
    let built = peptide("GSG", &phospho);
    assert_eq!(built.chain.units[1].variant(), Some(Variant::Phosphoserine));
    assert_eq!(built.chain.sequence(), "GSG");
    assert_eq!(built.molecule.formula().count(Element::Phosphorus), 1);
    assert_eq!(peptides(&built.molecule).unwrap()[0], built.chain);
    // Every variant can be built into a chain, and is found there.
    for variant in Variant::ALL {
        let letter = variant.amino_acid().letter();
        let options = PeptideOptions {
            variants: vec![(2, variant)],
            ..PeptideOptions::default()
        };
        let built = peptide(&format!("G{letter}G"), &options);
        assert_eq!(
            peptides(&built.molecule).unwrap()[0],
            built.chain,
            "{variant:?}"
        );
    }
}

#[test]
fn what_cannot_be_built_says_why() {
    let plain = PeptideOptions::default();
    let build = |sequence: &str, options: &PeptideOptions| {
        build::peptide(&sequence.parse().unwrap(), options).map(|built| built.molecule)
    };
    assert_eq!(build("GXA", &plain), Err(BuildError::Unknown(2)));
    let with = |n_cap, c_cap, cyclic| PeptideOptions {
        n_cap,
        c_cap,
        cyclic,
        ..PeptideOptions::default()
    };
    assert_eq!(
        build("GA", &with(Some(Cap::Amide), None, false)),
        Err(BuildError::CapOnWrongEnd(Cap::Amide))
    );
    assert_eq!(
        build("GA", &with(None, Some(Cap::Acetyl), false)),
        Err(BuildError::CapOnWrongEnd(Cap::Acetyl))
    );
    assert_eq!(
        build("GA", &with(Some(Cap::Acetyl), None, true)),
        Err(BuildError::CapOnARing)
    );
    assert_eq!(
        build("G", &with(None, None, true)),
        Err(BuildError::RingTooShort)
    );
    let variant = |position, variant| PeptideOptions {
        variants: vec![(position, variant)],
        ..PeptideOptions::default()
    };
    assert_eq!(
        build("GA", &variant(2, Variant::Phosphoserine)),
        Err(BuildError::VariantOfAnother(2, Variant::Phosphoserine))
    );
    assert_eq!(
        build("GS", &variant(3, Variant::Phosphoserine)),
        Err(BuildError::NoSuchPosition(3, Variant::Phosphoserine))
    );
    assert_eq!(
        BuildError::Unknown(2).to_string(),
        "position 2 is not known, so there is nothing to build there"
    );
    // Nothing is something: the empty molecule.
    let nothing = build::peptide(&AminoSequence::default(), &plain).unwrap();
    assert!(nothing.molecule.is_empty() && nothing.chain.is_empty());
}

/// A strand without stereo written out as SMILES, 5′ to 3′.
fn strand(sequence: &str, sugar: Sugar, five_prime_phosphate: bool) -> String {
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
            match sugar {
                Sugar::Deoxyribose => format!("OCC1OC({base})CC1O"),
                Sugar::Ribose => format!("OCC1OC({base})C(O)C1O"),
            }
        })
        .collect();
    let lead = if five_prime_phosphate {
        "OP(=O)(O)"
    } else {
        ""
    };
    format!("{lead}{}", units.join("P(=O)(O)"))
}

#[test]
fn a_strand_is_the_molecule_its_sequence_spells() {
    let no_stereo = Matching {
        stereo: StereoMatching::Ignored,
    };
    for (sequence, sugar) in [
        ("A", Sugar::Ribose),
        ("A", Sugar::Deoxyribose),
        ("GATTACA", Sugar::Deoxyribose),
        ("GAUUACA", Sugar::Ribose),
        ("ACGT", Sugar::Deoxyribose),
        ("ACGU", Sugar::Ribose),
    ] {
        for five_prime_phosphate in [false, true] {
            // Read as DNA unless it has a U, so say which is meant.
            let typed: NucleicSequence = sequence.parse().unwrap();
            let typed = match sugar {
                Sugar::Ribose => typed.to_rna(),
                Sugar::Deoxyribose => typed,
            };
            let sequence = &typed.to_string();
            let options = NucleicOptions {
                five_prime_phosphate,
            };
            let built = build::nucleic_acid(&typed, &options).unwrap();
            let expected = read(&strand(sequence, sugar, five_prime_phosphate));
            assert!(
                built.molecule.is_same_molecule_with(&expected, no_stereo),
                "{sequence}: {}",
                smiles::write(&built.molecule)
            );
            let found = nucleic_acids(&built.molecule).unwrap();
            assert_eq!(found.len(), 1, "{sequence}");
            assert_eq!(found[0], built.chain, "{sequence}");
            assert_eq!(built.chain.sequence(), typed);
        }
    }
}

#[test]
fn atoms_of_a_strand_go_by_name() {
    let dna = NucleicSequence::of(NucleicKind::Dna, [Nucleobase::A, Nucleobase::T]);
    let built = build::nucleic_acid(&dna, &NucleicOptions::default()).unwrap();
    let (mol, chain) = (&built.molecule, &built.chain);
    assert_eq!(chain.kind(), NucleicKind::Dna);
    // The phosphate between the two is the second's, on its 5′ oxygen.
    use NucleotideAtom::{O3Prime, O5Prime, OP1, OP2, OP3, P};
    assert_eq!(chain.atom(1, P), None);
    let p = chain.atom(2, P).unwrap();
    assert_eq!(mol.atom(p).element, Element::Phosphorus);
    for (position, oxygen) in [(1, O3Prime), (2, O5Prime)] {
        let oxygen = chain.atom(position, oxygen).unwrap();
        assert!(mol.bond_between(p, oxygen).is_some());
        assert_eq!(mol.atom(oxygen).hydrogens, Some(0));
    }
    assert!(chain.atom(2, OP1).is_some() && chain.atom(2, OP2).is_some());
    assert_eq!(chain.atom(2, OP3), None);
    assert_eq!(
        chain.five_prime_end(),
        chain.atom(1, NucleotideAtom::C5Prime)
    );
    assert_eq!(
        chain.units[0].atom(NucleotideAtom::N9),
        Some(chain.units[0].base_atoms[0])
    );

    // A nucleotide on its own keeps all three of its phosphate's oxygens.
    let amp = NucleicSequence::of(NucleicKind::Rna, [Nucleobase::A]);
    let options = NucleicOptions {
        five_prime_phosphate: true,
    };
    let built = build::nucleic_acid(&amp, &options).unwrap();
    assert!(built.chain.atom(1, OP3).is_some());
    assert_eq!(built.molecule.formula().to_string(), "C10H14N5O7P");

    let unknown: NucleicSequence = "ANG".parse().unwrap();
    assert_eq!(
        build::nucleic_acid(&unknown, &NucleicOptions::default()).map(|b| b.molecule),
        Err(BuildError::Unknown(2))
    );
}

#[test]
fn the_sugars_are_the_natural_ones() {
    // The sugar of each strand with an OH where its base was is the
    // β-D-furanose: ribose in RNA, 2-deoxyribose in DNA.
    for (kind, sugar) in [
        (NucleicKind::Rna, "O[C@H]3[C@@H]([C@@H]([C@H](O3)CO)O)O"),
        (NucleicKind::Dna, "O[C@H]3C[C@@H]([C@H](O3)CO)O"),
    ] {
        let found = saccharides(&read(sugar)).unwrap();
        let name = found[0].units[0].name();
        assert!(
            name.contains("β-D-") && name.contains("ribofuranose"),
            "{name}"
        );

        // And that sugar is the one built, handedness and all.
        let strand = NucleicSequence::of(kind, [Nucleobase::U]);
        let built = build::nucleic_acid(&strand, &NucleicOptions::default()).unwrap();
        let centres = match kind {
            NucleicKind::Rna => 4,
            NucleicKind::Dna => 3,
        };
        assert_eq!(built.molecule.stereocentres().len(), centres);
        let uridine = match kind {
            NucleicKind::Rna => "O=c1ccn(c(=O)[nH]1)[C@H]3[C@@H]([C@@H]([C@H](O3)CO)O)O",
            NucleicKind::Dna => "O=c1ccn(c(=O)[nH]1)[C@H]3C[C@@H]([C@H](O3)CO)O",
        };
        assert!(built.molecule.is_same_molecule(&read(uridine)));
    }
}
