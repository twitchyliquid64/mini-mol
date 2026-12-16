//! Amino acids, peptides and nucleic acids, recognised in molecules read
//! from SMILES.

use mm_bio::sequence::{Codon, CodonTable, NucleicKind, NucleicSequence, SequenceError};
use mm_bio::{
    AminoAcid, CCap, Chirality, Classification, End, NCap, Noncanonical, Nucleobase, SideChain,
    Sugar, Unit, Variant, classify, nucleic_acids, peptides, residues,
};
use mm_core::Molecule;
use mm_parse::{ccd, smiles};

fn read(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

/// A peptide of L-amino acids as SMILES, from its one-letter codes.
fn peptide(sequence: &str) -> String {
    let mut out = String::new();
    for letter in sequence.chars() {
        let acid = AminoAcid::from_letter(letter).unwrap().smiles();
        // Each is written N ... C(=O)O. Remove the OH to join the next one.
        out.push_str(acid.strip_suffix('O').unwrap());
    }
    out.push('O');
    out
}

/// A strand as SMILES, 5′ to 3′, from its letters.
fn strand(sequence: &str, sugar: Sugar, phosphate: &str) -> String {
    let units: Vec<String> = sequence
        .chars()
        .map(|letter| {
            let base = match letter {
                'A' => "n2cnc3c(N)ncnc23",
                'C' => "n2ccc(N)nc2=O",
                'G' => "n2cnc3c(=O)[nH]c(N)nc23",
                'T' => "n2cc(C)c(=O)[nH]c2=O",
                'U' => "n2ccc(=O)[nH]c2=O",
                // This is hypoxanthine, as in inosine. It is not one of the five.
                'N' => "n2cnc3c(=O)[nH]cnc23",
                other => panic!("{other}"),
            };
            // The atoms are in the order O5′ C5′ C4′ O4′ C1′(base) C2′ C3′ O3′.
            match sugar {
                Sugar::Deoxyribose => format!("OCC1OC({base})CC1O"),
                Sugar::Ribose => format!("OCC1OC({base})C(O)C1O"),
            }
        })
        .collect();
    units.join(phosphate)
}

fn amino_acid(input: &str) -> mm_bio::Residue {
    match classify(&read(input)).unwrap() {
        Classification::AminoAcid(residue) => residue,
        other => panic!("{input}: {other:?}"),
    }
}

fn sequence_of(input: &str) -> String {
    match classify(&read(input)).unwrap() {
        Classification::Peptide(peptide) => peptide.sequence().to_string(),
        other => panic!("{input}: {other:?}"),
    }
}

#[test]
fn the_tables_are_in_order() {
    for (i, acid) in AminoAcid::ALL.into_iter().enumerate() {
        assert_eq!(acid as usize, i);
        assert_eq!(AminoAcid::from_letter(acid.letter()), Some(acid));
        assert_eq!(acid.code().len(), 3);
    }
    assert_eq!(AminoAcid::Trp.letter(), 'W');
    assert_eq!(AminoAcid::Trp.name(), "tryptophan");
    assert_eq!(AminoAcid::from_letter('b'), None);
    for base in Nucleobase::ALL {
        assert_eq!(Nucleobase::from_letter(base.letter()), Some(base));
    }
    assert_eq!(Nucleobase::G.name(), "guanine");
}

#[test]
fn each_of_the_twenty_is_recognised() {
    for acid in AminoAcid::ALL {
        let found = amino_acid(acid.smiles());
        assert_eq!(found.amino_acid(), Some(acid));
        let chirality = if acid == AminoAcid::Gly {
            Chirality::Achiral
        } else {
            Chirality::L
        };
        assert_eq!(found.chirality, chirality, "{acid:?}");
        assert_eq!((found.n_end, found.c_end), (End::Free, End::Free));
    }
}

#[test]
fn side_chains_on_their_own() {
    for (amino_acid, side_chain) in [
        (AminoAcid::Ala, "[CH3]"),
        (AminoAcid::Ser, "[CH2]O"),
        (AminoAcid::Val, "[CH](C)C"),
        (AminoAcid::Phe, "[CH2]c1ccccc1"),
        (AminoAcid::Pro, "[CH2]C[CH2]"),
        (AminoAcid::Ile, "[CH](C)CC"),
        (AminoAcid::His, "[CH2]c1c[nH]cn1"),
    ] {
        assert!(
            amino_acid.side_chain().is_same_molecule(&read(side_chain)),
            "{amino_acid:?}"
        );
    }
    assert!(AminoAcid::Gly.side_chain().is_empty());
    // Every side chain is the whole amino acid minus its five backbone
    // atoms.
    for amino_acid in AminoAcid::ALL {
        let side_chain = amino_acid.side_chain();
        let whole = read(amino_acid.smiles());
        assert_eq!(
            side_chain
                .atoms()
                .filter(|a| !a.is(mm_core::Element::Hydrogen))
                .count()
                + 5,
            whole.len(),
            "{amino_acid:?}"
        );
    }
}

#[test]
fn amino_acids_however_written() {
    let is = |input: &str, acid, chirality| {
        let found = amino_acid(input);
        assert_eq!(
            (found.amino_acid(), found.chirality),
            (Some(acid), chirality),
            "{input}"
        );
    };
    use AminoAcid::*;
    use Chirality::*;
    is("OC(=O)[C@H](C)N", Ala, L);
    is("C[C@@H](C(=O)O)N", Ala, L);
    is("N[C@H](C)C(=O)O", Ala, D);
    is("NC(C)C(=O)O", Ala, Unstated);
    is("N[C@@]([H])(C)C(=O)O", Ala, L);
    is("[H]N([H])[C@]([H])(C)C(=O)O[H]", Ala, D);
    // Test the charged forms.
    is("[NH3+][C@@H](C)C(=O)[O-]", Ala, L);
    is("[NH3+]CC(=O)[O-]", Gly, Achiral);
    is("[NH3+][C@@H](CCCC[NH3+])C(=O)[O-]", Lys, L);
    is("N[C@@H](CC(=O)[O-])C(=O)[O-]", Asp, L);
    is("NC(=[NH2+])NCCC[C@H](N)C(=O)O", Arg, L);
    is("N=C(N)NCCC[C@H](N)C(=O)O", Arg, L);
    is("[NH3+][C@@H](Cc1c[nH]c[nH+]1)C(=O)[O-]", His, L);
    is("N[C@@H](Cc1cnc[nH]1)C(=O)O", His, L);
    is("N[C@@H](Cc1ccc([O-])cc1)C(=O)O", Tyr, L);
    // Test the Kekulé forms.
    is("N[C@@H](CC1=CC=CC=C1)C(=O)O", Phe, L);
    is("N[C@@H](CC1=CNC2=CC=CC=C12)C(=O)O", Trp, L);
    // This is D-proline. The stereo in a side chain is not checked.
    is("N1CCC[C@@H]1C(=O)O", Pro, D);
    is("N[C@@H]([C@@H](O)C)C(=O)O", Thr, L);

    let glycine = ccd::parse(include_str!("../../parse/tests/data/GLY.cif")).unwrap();
    let Classification::AminoAcid(found) = classify(glycine[0].molecule()).unwrap() else {
        panic!("GLY.cif");
    };
    assert_eq!(found.amino_acid(), Some(Gly));
    assert_eq!(found.chirality, Achiral);
    assert_eq!(glycine[0].atom("CA"), Some(found.alpha));
    assert_eq!(glycine[0].atom("N"), Some(found.nitrogen));
    assert_eq!(glycine[0].atom("C"), Some(found.carbonyl));
}

#[test]
fn amino_acids_outside_the_twenty() {
    // These are ornithine, norvaline, and 2-aminoisobutyric acid. The last
    // has two methyls on the α carbon.
    for (input, noncanonical) in [
        ("NCCC[C@H](N)C(=O)O", Noncanonical::Ornithine),
        ("CCC[C@H](N)C(=O)O", Noncanonical::Norvaline),
        ("CC(C)(N)C(=O)O", Noncanonical::Aib),
    ] {
        let found = amino_acid(input);
        assert_eq!(found.amino_acid(), None, "{input}");
        assert_eq!(found.kind, Some(SideChain::Noncanonical(noncanonical)));
    }
    // Homolysine is an α-amino acid that is in no table.
    let homolysine = amino_acid("N[C@@H](CCCCCN)C(=O)O");
    assert_eq!((homolysine.kind, homolysine.letter()), (None, 'X'));
    // These molecules are not an α-amino acid, or not only an α-amino acid.
    for input in [
        "NCCC(=O)O",
        "CC(=O)O",
        "CCN",
        "NC(=O)N",
        "CC(=O)N[C@@H](C)C(=O)O",
        "N[C@@H](C)C(=O)OC",
        "N[C@@H](C)C=O",
        "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
        // These are methyl glycosides: a sugar with a group on it.
        "OCC1OC(OC)C(O)C(O)C1O",
        "OCC1OC(OC)C(O)C1O",
        "O",
        "",
    ] {
        assert_eq!(
            classify(&read(input)).unwrap(),
            Classification::Other,
            "{input}"
        );
    }
}

#[test]
fn noncanonical_amino_acids_are_recognised() {
    for (i, noncanonical) in Noncanonical::ALL.into_iter().enumerate() {
        assert_eq!(noncanonical as usize, i);
        assert!(!noncanonical.name().is_empty() && !noncanonical.code().is_empty());
        let kind = Some(SideChain::Noncanonical(noncanonical));
        let found = amino_acid(noncanonical.smiles());
        assert_eq!(found.kind, kind, "{noncanonical:?}");
        assert_eq!(found.amino_acid(), None);
        assert_eq!(found.letter(), 'X');
        assert!(!found.is_modified());
        let chirality = match noncanonical {
            Noncanonical::Aib => Chirality::Unstated,
            _ => Chirality::L,
        };
        assert_eq!(found.chirality, chirality, "{noncanonical:?}");

        // Test the same residue inside a chain, between two glycines.
        let middle = noncanonical.smiles().strip_suffix('O').unwrap();
        let input = format!("NCC(=O){middle}NCC(=O)O");
        let found = peptides(&read(&input)).unwrap();
        assert_eq!(found.len(), 1, "{input}");
        assert_eq!(found[0].units[1].kind, kind, "{input}");
        assert_eq!(found[0].sequence(), "GXG");
    }
    // The D form and the N-methyl form are still norleucine.
    let d = amino_acid("CN[C@H](CCCC)C(=O)O");
    assert_eq!(
        d.kind,
        Some(SideChain::Noncanonical(Noncanonical::Norleucine))
    );
    assert_eq!((d.chirality, d.n_methyl), (Chirality::D, true));
}

#[test]
fn elamipretide() {
    // SS-31 is D-Arg-Dmt-Lys-Phe-NH2. The Dmt atoms have the tyrosine names.
    let input = "CC1=CC(=CC(=C1C[C@@H](C(=O)N[C@@H](CCCCN)C(=O)N[C@@H](CC2=CC=CC=C2)C(=O)N)NC(=O)[C@@H](CCCN=C(N)N)N)C)O";
    let mol = read(input);
    let Classification::Peptide(found) = classify(&mol).unwrap() else {
        panic!("{input}");
    };
    assert_eq!(found.sequence(), "RXKF");
    assert_eq!(
        found.helm().as_deref(),
        Some("PEPTIDE1{[dR].[Tyr_26diMe].K.F.[am]}$$$$V2.0")
    );
    let dmt = &found.units[1];
    assert_eq!(dmt.kind, Some(SideChain::Noncanonical(Noncanonical::Dmt)));
    assert_eq!(dmt.kind.unwrap().parent(), Some(AminoAcid::Tyr));
    let oh = dmt.atom(mm_bio::AminoAtom::OH).unwrap();
    assert!(mol.atom(oh).is(mm_core::Element::Oxygen));
    assert_eq!(found.units[3].c_end, End::Capped(CCap::Amide));
}

#[test]
fn peptides_in_helm() {
    let helm = |input: &str| {
        let Classification::Peptide(found) = classify(&read(input)).unwrap() else {
            panic!("{input}");
        };
        found.helm()
    };
    let cases = [
        // These have D residues, N-methyl residues, caps and a variant. Each has its
        // own monomer.
        (
            "CC(=O)NCC(=O)N[C@@H](COP(=O)(O)O)C(=O)N(C)[C@@H](C)C(=O)N",
            "PEPTIDE1{[ac].G.[Ser_PO3H2].[meA].[am]}$$$$V2.0",
        ),
        (
            "N[C@H](C)C(=O)N[C@@H](CCCN)C(=O)N[C@@H](C)C(=O)OC",
            "PEPTIDE1{[dA].[Orn].A.[-OMe]}$$$$V2.0",
        ),
        (
            "N[C@H](CCCN)C(=O)NCC(=O)NC",
            "PEPTIDE1{[D-Orn].G.[NHMe]}$$$$V2.0",
        ),
        // A histidine tautomer and a disulfide half are written as the plain
        // amino acid.
        (
            "N[C@@H](Cc1c[nH]c[nH+]1)C(=O)NCC(=O)O",
            "PEPTIDE1{H.G}$$$$V2.0",
        ),
        // This is a head-to-tail cyclic peptide.
        (
            "C1C(=O)N[C@@H](C)C(=O)N1",
            "PEPTIDE1{G.A}$PEPTIDE1,PEPTIDE1,2:R2-1:R1$$$V2.0",
        ),
        // These have no monomer: homolysine, D-N-methylalanine, D-Dmt.
        (
            "N[C@@H](CCCCCN)C(=O)NCC(=O)N(C)[C@H](C)C(=O)N[C@H](Cc1c(C)cc(O)cc1C)C(=O)O",
            "PEPTIDE1{X.G.X.X}$$$$V2.0",
        ),
    ];
    for (input, expected) in cases {
        assert_eq!(helm(input).as_deref(), Some(expected), "{input}");
    }
    // A formyl cap has no monomer, and HELM does not omit it.
    assert_eq!(helm("O=CNCC(=O)NCC(=O)O"), None);
}

#[test]
fn variants_belong_to_their_amino_acid() {
    for (i, variant) in Variant::ALL.into_iter().enumerate() {
        assert_eq!(variant as usize, i);
        assert!(!variant.name().is_empty());
        let found = residues(&read(variant.smiles())).unwrap();
        assert_eq!(found.len(), 1, "{variant:?}");
        assert_eq!(found[0].variant(), Some(variant), "{variant:?}");
        assert_eq!(found[0].amino_acid(), Some(variant.amino_acid()));
        assert_eq!(found[0].letter(), variant.amino_acid().letter());
        assert_eq!(found[0].is_modified(), variant.is_modification());
        assert_eq!(found[0].chirality, Chirality::L, "{variant:?}");
    }
    // The twenty as written have no variant, except the histidine tautomer.
    for acid in AminoAcid::ALL {
        let variant = amino_acid(acid.smiles()).variant();
        let tautomer = (acid == AminoAcid::His).then_some(Variant::HisEpsilon);
        assert_eq!(variant, tautomer, "{acid:?}");
    }

    // The charges are reported, and the form is still found.
    let lys = amino_acid("[NH3+][C@@H](CCCC[NH3+])C(=O)[O-]");
    assert_eq!(
        (lys.amino_acid(), lys.variant()),
        (Some(AminoAcid::Lys), None)
    );
    assert_eq!(lys.side_chain_charge, 1);
    let sep = amino_acid("[NH3+][C@@H](COP(=O)([O-])[O-])C(=O)[O-]");
    assert_eq!(sep.variant(), Some(Variant::Phosphoserine));
    assert_eq!(sep.side_chain_charge, -2);
    let hip = amino_acid("N[C@@H](Cc1c[nH+]c[nH]1)C(=O)O");
    assert_eq!(hip.variant(), Some(Variant::HisProtonated));
    assert_eq!(hip.side_chain_charge, 1);
    assert_eq!(amino_acid("NCC(=O)O").side_chain_charge, 0);

    // Test each half of cystine, and a phosphoserine inside a chain.
    let cystine = residues(&read("N[C@@H](CSSC[C@H](N)C(=O)O)C(=O)O")).unwrap();
    assert_eq!(cystine[0].variant(), Some(Variant::CysDisulfide));
    assert_eq!(cystine[1].variant(), Some(Variant::CysDisulfide));
    let Classification::Peptide(found) =
        classify(&read("NCC(=O)N[C@@H](COP(=O)(O)O)C(=O)N[C@@H](C)C(=O)O")).unwrap()
    else {
        panic!();
    };
    assert_eq!(found.sequence(), "GSA");
    let modified: Vec<_> = found.units.iter().map(|r| r.is_modified()).collect();
    assert_eq!(modified, [false, true, false]);
}

#[test]
fn ends_report_their_group() {
    let ends = |input: &str| {
        let found = peptides(&read(input)).unwrap();
        assert_eq!(found.len(), 1, "{input}");
        let residues = &found[0].units;
        (residues[0].n_end, residues.last().unwrap().c_end)
    };
    for (input, n_end, c_end) in [
        ("CC(=O)NCC(=O)NC", NCap::Acetyl, CCap::MethylAmide),
        ("O=CN[C@@H](CCSC)C(=O)N", NCap::Formyl, CCap::Amide),
        (
            "CC(=O)N[C@@H](C)C(=O)NCC(=O)OC",
            NCap::Acetyl,
            CCap::MethylEster,
        ),
        // Test the same molecules with explicit hydrogen atoms.
        (
            "[H]C([H])([H])C(=O)N([H])C([H])([H])C(=O)N([H])[H]",
            NCap::Acetyl,
            CCap::Amide,
        ),
    ] {
        assert_eq!(
            ends(input),
            (End::Capped(n_end), End::Capped(c_end)),
            "{input}"
        );
    }
    // These caps have no name: a benzoyl, and an ethyl ester.
    assert_eq!(ends("O=C(c1ccccc1)NCC(=O)OCC"), (End::Other, End::Other));
    let capped = &residues(&read("CC(=O)NCC(=O)O")).unwrap()[0];
    assert!(capped.is_capped() && !capped.is_modified());

    // Glutathione: the glutamate side chain is bonded to the cysteine
    // nitrogen. This bond is not a peptide bond.
    let found = residues(&read("N[C@@H](CCC(=O)N[C@@H](CS)C(=O)NCC(=O)O)C(=O)O")).unwrap();
    let n_ends: Vec<_> = found.iter().map(|r| r.n_end).collect();
    assert_eq!(n_ends, [End::Free, End::Other, End::Peptide]);

    // Sarcosine is N-methylglycine, and a methyl is not a cap.
    let sarcosine = amino_acid("CNCC(=O)O");
    assert_eq!(sarcosine.amino_acid(), Some(AminoAcid::Gly));
    assert!(sarcosine.n_methyl && sarcosine.is_modified() && !sarcosine.is_capped());
    let Classification::Peptide(found) = classify(&read("NCC(=O)N(C)[C@@H](C)C(=O)O")).unwrap()
    else {
        panic!();
    };
    assert_eq!(found.sequence(), "GA");
    assert_eq!(found.units[1].n_end, End::Peptide);
    assert!(found.units[1].n_methyl && !found.units[0].n_methyl);
}

#[test]
fn residues_on_their_own() {
    let residue = |input: &str| match classify(&read(input)).unwrap() {
        Classification::AminoAcidResidue(residue) => residue,
        other => panic!("{input}: {other:?}"),
    };
    // This is alanine as a residue in a chain: -NH-CH(CH3)-CO-.
    let ala = residue("[NH][C@@H](C)[C]=O");
    assert_eq!(ala.amino_acid(), Some(AminoAcid::Ala));
    assert_eq!(ala.chirality, Chirality::L);
    assert_eq!((ala.n_end, ala.c_end), (End::Open, End::Open));
    // Test the residue at the C terminus and at the N terminus.
    let last = residue("[NH][C@@H](CO)C(=O)O");
    assert_eq!(last.amino_acid(), Some(AminoAcid::Ser));
    assert_eq!((last.n_end, last.c_end), (End::Open, End::Free));
    let first = residue("N[C@@H](CO)[C]=O");
    assert_eq!((first.n_end, first.c_end), (End::Free, End::Open));
    // In a chain, the proline nitrogen has no hydrogen.
    let pro = residue("[N]1CCC[C@H]1[C]=O");
    assert_eq!(pro.amino_acid(), Some(AminoAcid::Pro));
    assert_eq!((pro.n_end, pro.c_end), (End::Open, End::Open));
    assert_eq!(residue("[NH]C[C]=O").amino_acid(), Some(AminoAcid::Gly));
}

#[test]
fn residues_inside_other_molecules() {
    // This is N-acetylalanine methyl ester.
    let mol = read("CC(=O)N[C@@H](C)C(=O)OC");
    let found = residues(&mol).unwrap();
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].amino_acid(), Some(AminoAcid::Ala));
    assert_eq!(
        (found[0].n_end, found[0].c_end),
        (End::Capped(NCap::Acetyl), End::Capped(CCap::MethylEster))
    );
    assert_eq!(found[0].side_chain.len(), 1);
    assert_eq!(mol.atom(found[0].alpha).hydrogens, Some(1));

    // Cystine is two cysteines joined by a disulfide bridge. It is not a peptide.
    let mol = read("N[C@@H](CSSC[C@H](N)C(=O)O)C(=O)O");
    let found = residues(&mol).unwrap();
    assert_eq!(found.len(), 2);
    for residue in &found {
        assert_eq!(residue.amino_acid(), Some(AminoAcid::Cys));
        assert_eq!(residue.chirality, Chirality::L);
        assert_eq!(residue.side_chain.len(), 2);
    }
    assert_eq!(peptides(&mol).unwrap().len(), 2);
    assert_eq!(classify(&mol).unwrap(), Classification::Other);
}

#[test]
fn peptides_give_their_sequence() {
    let all = "ACDEFGHIKLMNPQRSTVWY";
    assert_eq!(sequence_of(&peptide(all)), all);
    for sequence in ["GG", "GAV", "YGGFM", "PPGPP", "CCC", "WHY"] {
        assert_eq!(sequence_of(&peptide(sequence)), sequence);
    }

    // If the SMILES starts at the C terminus, the sequence still runs N to C.
    assert_eq!(
        sequence_of("OC(=O)[C@H](C(C)C)NC(=O)[C@H](C)NC(=O)CN"),
        "GAV"
    );
    // This is a zwitterion with charged side chains.
    assert_eq!(
        sequence_of("[NH3+]CC(=O)N[C@@H](CCCC[NH3+])C(=O)N[C@@H](CC(=O)[O-])C(=O)[O-]"),
        "GKD"
    );
    // Aspartame is Asp-Phe methyl ester.
    assert_eq!(
        sequence_of("N[C@@H](CC(=O)O)C(=O)N[C@@H](Cc1ccccc1)C(=O)OC"),
        "DF"
    );
    // This peptide is capped at both ends and has an ornithine in the middle.
    assert_eq!(
        sequence_of("CC(=O)NCC(=O)N[C@@H](CCCN)C(=O)N[C@@H](C)C(=O)N"),
        "GXA"
    );
    // D-residues are also residues.
    let Classification::Peptide(found) = classify(&read("N[C@H](C)C(=O)N[C@@H](C)C(=O)O")).unwrap()
    else {
        panic!();
    };
    assert_eq!(found.sequence(), "AA");
    let hands: Vec<_> = found.units.iter().map(|r| r.chirality).collect();
    assert_eq!(hands, [Chirality::D, Chirality::L]);
    assert!(!found.cyclic);
    let ends: Vec<_> = found.units.iter().map(|r| (r.n_end, r.c_end)).collect();
    assert_eq!(ends, [(End::Free, End::Peptide), (End::Peptide, End::Free)]);
}

#[test]
fn peptides_with_rings_and_bridges() {
    // This is cyclo(Gly-Ala), a diketopiperazine.
    let Classification::Peptide(found) = classify(&read("C1C(=O)N[C@@H](C)C(=O)N1")).unwrap()
    else {
        panic!();
    };
    assert!(found.cyclic);
    assert_eq!(found.sequence(), "GA");

    // Glutathione: Glu is joined to Cys-Gly through its side chain. The run
    // is Cys-Gly, and the Glu is a separate residue that is not recognised.
    let mol = read("N[C@@H](CCC(=O)N[C@@H](CS)C(=O)NCC(=O)O)C(=O)O");
    let runs: Vec<String> = peptides(&mol)
        .unwrap()
        .iter()
        .map(|p| p.sequence().to_string())
        .collect();
    assert_eq!(runs, ["X", "CG"]);
    assert_eq!(
        sequence_of("N[C@@H](CCC(=O)N[C@@H](CS)C(=O)NCC(=O)O)C(=O)O"),
        "CG"
    );

    // A disulfide bridge joins two chains: Cys-Gly and Ala-Cys.
    let mol = read("N[C@@H](CSSC[C@H](NC(=O)[C@H](C)N)C(=O)O)C(=O)NCC(=O)O");
    let mut runs: Vec<String> = peptides(&mol)
        .unwrap()
        .iter()
        .map(|p| p.sequence().to_string())
        .collect();
    runs.sort();
    assert_eq!(runs, ["AC", "CG"]);
}

#[test]
fn an_intrachain_disulfide_does_not_split_the_peptide() {
    // Oxytocin: a disulfide joins Cys1 and Cys6, and the C terminus is an
    // amide.
    let oxytocin = read(
        "CC[C@H](C)[C@H]1C(=O)N[C@H](C(=O)N[C@H](C(=O)N[C@@H](CSSC[C@@H](C(=O)N[C@H](C(=O)N1)\
         CC2=CC=C(C=C2)O)N)C(=O)N3CCC[C@H]3C(=O)N[C@@H](CC(C)C)C(=O)NCC(=O)N)CC(=O)N)CCC(=O)N",
    );
    let Classification::Peptide(found) = classify(&oxytocin).unwrap() else {
        panic!();
    };
    assert_eq!(found.sequence(), "CYIQNCPLG");
    assert!(!found.cyclic);
    let first = found.unit(1).unwrap();
    let sixth = found.unit(6).unwrap();
    assert_eq!(first.variant(), Some(Variant::CysDisulfide));
    assert_eq!(sixth.variant(), Some(Variant::CysDisulfide));
    assert_eq!(first.n_end, End::Free);
    assert_eq!(
        found.unit_from_end(1).unwrap().c_end,
        End::Capped(CCap::Amide)
    );
}

#[test]
fn dna_and_rna_give_their_sequence() {
    let nucleic = |input: &str| match classify(&read(input)).unwrap() {
        Classification::NucleicAcid(found) => found,
        other => panic!("{input}: {other:?}"),
    };
    for phosphate in ["P(=O)(O)", "P(=O)([O-])", "P([O-])(=O)"] {
        let dna = nucleic(&strand("GATTACA", Sugar::Deoxyribose, phosphate));
        assert_eq!(dna.kind(), NucleicKind::Dna);
        assert_eq!(dna.sequence().to_string(), "GATTACA");
        assert!(!dna.cyclic);

        let rna = nucleic(&strand("GAUUACA", Sugar::Ribose, phosphate));
        assert_eq!(rna.kind(), NucleicKind::Rna);
        assert_eq!(rna.sequence().to_string(), "GAUUACA");
        assert_eq!(rna.sequence().kind(), NucleicKind::Rna);
    }
    let found = nucleic(&strand("ACGNT", Sugar::Deoxyribose, "P(=O)(O)"));
    assert_eq!(found.sequence().to_string(), "ACGNT");
    assert_eq!(found.units[3].base, None);
    assert_eq!(found.units[0].base_atoms.len(), 10);

    // The strand has a phosphate on the 5′ end, as is usual.
    let capped = format!(
        "OP(=O)(O){}",
        strand("TTAGGG", Sugar::Deoxyribose, "P(=O)(O)")
    );
    assert_eq!(nucleic(&capped).sequence().to_string(), "TTAGGG");
}

#[test]
fn nucleosides_and_nucleotides_alone() {
    let one = |input: &str| {
        let runs = nucleic_acids(&read(input)).unwrap();
        assert_eq!(runs.len(), 1, "{input}");
        assert_eq!(runs[0].units.len(), 1, "{input}");
        (runs[0].units[0].sugar, runs[0].units[0].base)
    };
    use Nucleobase::*;
    // This is adenosine, with its stereo.
    assert_eq!(
        one("Nc1ncnc2c1ncn2[C@@H]1O[C@H](CO)[C@@H](O)[C@H]1O"),
        (Sugar::Ribose, Some(A))
    );
    // This is thymidine.
    assert_eq!(
        one("CC1=CN(C(=O)NC1=O)[C@H]1C[C@H](O)[C@@H](CO)O1"),
        (Sugar::Deoxyribose, Some(T))
    );
    // This is ATP.
    assert_eq!(
        one("Nc1ncnc2c1ncn2C1OC(COP(=O)(O)OP(=O)(O)OP(=O)(O)O)C(O)C1O"),
        (Sugar::Ribose, Some(A))
    );
    // Cyclic AMP: one phosphate joins the 3′ and 5′ oxygens of the same
    // nucleotide. This is not a cyclic chain.
    let camp = "Nc1ncnc2c1ncn2C1OC2COP(=O)(O)OC2C1O";
    assert_eq!(one(camp), (Sugar::Ribose, Some(A)));
    assert!(!nucleic_acids(&read(camp)).unwrap()[0].cyclic);
    // These are guanosine, cytidine and uridine in Kekulé form.
    assert_eq!(
        one("NC1=NC2=C(N=CN2C2OC(CO)C(O)C2O)C(=O)N1"),
        (Sugar::Ribose, Some(G))
    );
    assert_eq!(
        one("NC1=NC(=O)N(C=C1)C1OC(CO)C(O)C1O"),
        (Sugar::Ribose, Some(C))
    );
    assert_eq!(
        one("O=C1NC(=O)N(C=C1)C1OC(CO)C(O)C1O"),
        (Sugar::Ribose, Some(U))
    );
    // This is inosine.
    assert_eq!(
        one("O=c1[nH]cnc2c1ncn2C1OC(CO)C(O)C1O"),
        (Sugar::Ribose, None)
    );
}

#[test]
fn sequences_read_and_write() {
    let dna: NucleicSequence = "GATTACA".parse().unwrap();
    assert_eq!(dna.kind(), NucleicKind::Dna);
    assert_eq!(dna.len(), 7);
    assert_eq!(dna.to_string(), "GATTACA");
    assert_eq!(dna.complement().to_string(), "CTAATGT");
    assert_eq!(dna.reverse_complement().to_string(), "TGTAATC");
    assert_eq!(dna.reverse_complement().reverse_complement(), dna);

    let rna = dna.to_rna();
    assert_eq!(rna.kind(), NucleicKind::Rna);
    assert_eq!(rna.to_string(), "GAUUACA");
    assert_eq!(rna.complement().to_string(), "CUAAUGU");
    assert_eq!(rna.to_dna(), dna);
    assert_eq!("gauuaca".parse(), Ok(rna));

    let unknown: NucleicSequence = "ACNNGT".parse().unwrap();
    assert_eq!(unknown.bases()[2], None);
    assert_eq!(unknown.reverse_complement().to_string(), "ACNNGT");
    assert!("".parse::<NucleicSequence>().unwrap().is_empty());

    assert_eq!(
        "ACGX".parse::<NucleicSequence>(),
        Err(SequenceError::NotABase('X', 3))
    );
    assert_eq!(
        "ATU".parse::<NucleicSequence>(),
        Err(SequenceError::ThymineAndUracil)
    );
}

#[test]
fn translation() {
    let standard = &CodonTable::STANDARD;
    let translate = |s: &str, table| s.parse::<NucleicSequence>().unwrap().translate(table);
    assert_eq!(
        translate("ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG", standard),
        "MAIVMGR*KGAR*"
    );
    assert_eq!(translate("AUGGCCAUUGUAAUGGGCCGCUGA", standard), "MAIVMGR*");
    // Remaining bases are dropped. A codon with an unknown base is X.
    assert_eq!(translate("ATGGC", standard), "M");
    assert_eq!(translate("ATGNCCTGG", standard), "MXW");
    assert_eq!(translate("", standard), "");
    // Translate the other frames.
    let dna: NucleicSequence = "CATGGCC".parse().unwrap();
    assert_eq!(dna.skip(1).translate(standard), "MA");
    assert_eq!(dna.reverse_complement().translate(standard), "GH");

    // Every amino acid has a codon, and there are three stops.
    let bases = [Nucleobase::T, Nucleobase::C, Nucleobase::A, Nucleobase::G];
    let mut stops = 0;
    let mut seen = std::collections::BTreeSet::new();
    for a in bases {
        for b in bases {
            for c in bases {
                match standard.codon([a, b, c]) {
                    Codon::AminoAcid(acid) => {
                        seen.insert(acid);
                    }
                    Codon::Stop => stops += 1,
                }
            }
        }
    }
    assert_eq!((seen.len(), stops), (20, 3));
    use Nucleobase::{A, G, U};
    assert_eq!(standard.codon([A, U, G]), Codon::AminoAcid(AminoAcid::Met));
    assert_eq!(standard.codon([U, G, G]), Codon::AminoAcid(AminoAcid::Trp));
    assert_eq!(standard.codon([U, A, A]), Codon::Stop);

    // The mitochondrial code reads four codons differently.
    let mito = &CodonTable::VERTEBRATE_MITOCHONDRIAL;
    assert_eq!(translate("ATATGAAGAAGG", standard), "I*RR");
    assert_eq!(translate("ATATGAAGAAGG", mito), "MW**");

    let ncbi = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    assert_eq!(CodonTable::from_ncbi(ncbi).as_ref(), Some(standard));
    assert_eq!(CodonTable::from_ncbi(&ncbi[1..]), None);
    assert_eq!(CodonTable::from_ncbi(&ncbi.replace('W', "B")), None);
}

#[test]
fn a_structure_translates_through_its_sequence() {
    let mol = read(&strand("ATGGCC", Sugar::Deoxyribose, "P(=O)(O)"));
    let Classification::NucleicAcid(found) = classify(&mol).unwrap() else {
        panic!();
    };
    let protein = found.sequence().translate(&CodonTable::STANDARD);
    assert_eq!(protein, "MA");
    let protein = protein.protein().to_string();
    assert_eq!(sequence_of(&peptide(&protein)), protein);
}

/// Returns each of the twenty amino acids after `change` is applied to its
/// SMILES, with the residue found in the result.
fn each_as(change: impl Fn(&str) -> String) -> Vec<(AminoAcid, mm_bio::Residue)> {
    AminoAcid::ALL
        .into_iter()
        .map(|acid| {
            let input = change(acid.smiles());
            let found = residues(&read(&input)).unwrap();
            assert_eq!(found.len(), 1, "{input}");
            assert_eq!(found[0].amino_acid(), Some(acid), "{input}");
            (acid, found[0].clone())
        })
        .collect()
}

#[test]
fn each_of_the_twenty_in_every_form() {
    let handed = |acid| acid != AminoAcid::Gly;
    // The mirror image: invert the α carbon. It is the first @@ centre,
    // except in proline, where it is the only centre and is written @.
    for (acid, found) in each_as(|s| match s.find("@@") {
        Some(at) => format!("{}@{}", &s[..at], &s[at + 2..]),
        None => s.replacen("@", "@@", 1),
    }) {
        let hand = if handed(acid) {
            Chirality::D
        } else {
            Chirality::Achiral
        };
        assert_eq!(found.chirality, hand, "{acid:?}");
    }
    for (acid, found) in each_as(|s| s.replace('@', "")) {
        let hand = if handed(acid) {
            Chirality::Unstated
        } else {
            Chirality::Achiral
        };
        assert_eq!(found.chirality, hand, "{acid:?}");
    }
    // Test the zwitterion.
    for (acid, found) in each_as(|s| {
        let s = s.strip_suffix("C(=O)O").unwrap();
        let s = match s.strip_prefix("N1") {
            Some(proline) => format!("[NH2+]1{proline}"),
            None => format!("[NH3+]{}", s.strip_prefix('N').unwrap()),
        };
        format!("{s}C(=O)[O-]")
    }) {
        assert_eq!(
            (found.n_end, found.c_end),
            (End::Free, End::Free),
            "{acid:?}"
        );
        assert_eq!(found.side_chain_charge, 0);
    }
    // Test each as a residue in a chain, between two glycines, and alone.
    for (acid, found) in each_as(|s| {
        let s = s.strip_suffix("C(=O)O").unwrap();
        let s = match s.strip_prefix("N1") {
            Some(proline) => format!("[N]1{proline}"),
            None => format!("[NH]{}", s.strip_prefix('N').unwrap()),
        };
        format!("{s}[C]=O")
    }) {
        assert_eq!(
            (found.n_end, found.c_end),
            (End::Open, End::Open),
            "{acid:?}"
        );
    }
    for acid in AminoAcid::ALL {
        let middle = acid.smiles().strip_suffix('O').unwrap();
        let input = format!("NCC(=O){middle}NCC(=O)O");
        let Classification::Peptide(found) = classify(&read(&input)).unwrap() else {
            panic!("{input}");
        };
        assert_eq!(found.sequence(), format!("G{}G", acid.letter()));
        assert_eq!(
            found.units[1].chirality,
            each_as(str::to_owned)[acid as usize].1.chirality
        );
    }
}

#[test]
fn each_variant_inside_a_chain() {
    for variant in Variant::ALL {
        let (input, at) = match variant {
            // Its nitrogen is in its ring, so it can only be first.
            Variant::Pyroglutamate => {
                let first = variant.smiles().strip_suffix('O').unwrap();
                (format!("{first}NCC(=O)O"), 0)
            }
            // The SMILES starts at the ring, not at the nitrogen.
            Variant::Hydroxyproline => ("NCC(=O)N1C[C@H](O)C[C@H]1C(=O)NCC(=O)O".to_owned(), 1),
            _ => {
                let middle = variant.smiles().strip_suffix('O').unwrap();
                (format!("NCC(=O){middle}NCC(=O)O"), 1)
            }
        };
        let found = peptides(&read(&input)).unwrap();
        assert_eq!(found.len(), 1, "{input}");
        let residue = &found[0].units[at];
        assert_eq!(residue.variant(), Some(variant), "{input}");
        assert_eq!(found[0].units.len(), at + 2, "{input}");
        assert_eq!(residue.c_end, End::Peptide, "{input}");
    }
}

#[test]
fn similar_molecules_are_not_residues() {
    for input in [
        // These have no α carbon between N and C=O: β-alanine, GABA, carbamic acid.
        "NCCC(=O)O",
        "NCCCC(=O)O",
        "NC(=O)O",
        // The α carbon is not sp³: dehydroalanine, and anthranilic acid.
        "NC(=C)C(=O)O",
        "Nc1ccccc1C(=O)O",
        // Lactic acid has no nitrogen on it. Ethanolamine has no carbonyl.
        "CC(O)C(=O)O",
        "NCCO",
        // These have a ketone, an aldehyde, a nitrile, or an acid chloride in
        // place of the acid.
        "NCC(=O)C",
        "NCC=O",
        "NCC#N",
        "NCC(=O)Cl",
        // These have a thiocarbonyl and an amidine.
        "NCC(=S)O",
        "NCC(=N)N",
    ] {
        assert_eq!(residues(&read(input)).unwrap(), [], "{input}");
        assert_eq!(
            classify(&read(input)).unwrap(),
            Classification::Other,
            "{input}"
        );
    }
    // These are residues, and their ends are `End::Other`: a thioacid, a
    // hydrazide, and an N-nitroso.
    for (input, n_end, c_end) in [
        ("NCC(=O)S", End::Free, End::Other),
        ("NCC(=O)NN", End::Free, End::Other),
        ("O=NNCC(=O)O", End::Other, End::Free),
    ] {
        let found = residues(&read(input)).unwrap();
        assert_eq!(found.len(), 1, "{input}");
        assert_eq!((found[0].n_end, found[0].c_end), (n_end, c_end), "{input}");
        assert_eq!(
            classify(&read(input)).unwrap(),
            Classification::Other,
            "{input}"
        );
    }
}

#[test]
fn branched_and_disconnected_chains() {
    let runs = |input: &str| {
        let mut runs: Vec<String> = peptides(&read(input))
            .unwrap()
            .iter()
            .map(|p| p.sequence().to_string())
            .collect();
        runs.sort();
        runs
    };
    // Test two peptides in one molecule, and a peptide with water and sodium.
    assert_eq!(
        runs("NCC(=O)N[C@@H](C)C(=O)O.N[C@@H](CO)C(=O)NCC(=O)NCC(=O)O"),
        ["GA", "SGG"]
    );
    assert_eq!(sequence_of("NCC(=O)N[C@@H](C)C(=O)[O-].[Na+].O"), "GA");
    // The sequence of the molecule is the longest run.
    assert_eq!(
        sequence_of("NCC(=O)N[C@@H](C)C(=O)O.N[C@@H](CO)C(=O)NCC(=O)NCC(=O)O"),
        "SGG"
    );
    // A glycine on the lysine side chain in Ala-Lys-Ala. This isopeptide
    // bond joins no run, and the lysine becomes unknown.
    let branched = "N[C@@H](C)C(=O)N[C@@H](CCCCNC(=O)CN)C(=O)N[C@@H](C)C(=O)O";
    assert_eq!(runs(branched), ["AXA", "G"]);
    let glycine = &peptides(&read(branched))
        .unwrap()
        .into_iter()
        .find(|run| run.units.len() == 1)
        .unwrap()
        .units[0];
    assert_eq!((glycine.n_end, glycine.c_end), (End::Free, End::Other));

    // This chain has three hundred residues.
    let long = "ACDEFGHIKLMNPQRSTVWY".repeat(15);
    assert_eq!(sequence_of(&peptide(&long)), long);
    // This ring has eight residues.
    let ring = format!(
        "N1{}C1=O",
        peptide("GAGAGAGA")
            .strip_prefix('N')
            .unwrap()
            .strip_suffix("C(=O)O")
            .unwrap()
    );
    let Classification::Peptide(found) = classify(&read(&ring)).unwrap() else {
        panic!("{ring}");
    };
    assert!(found.cyclic);
    assert_eq!(found.units.len(), 8);
    assert!(
        found
            .units
            .iter()
            .all(|r| (r.n_end, r.c_end) == (End::Peptide, End::Peptide))
    );
}

#[test]
fn nucleic_acids_that_are_not_plain_strands() {
    let runs = |input: &str| nucleic_acids(&read(input)).unwrap();
    let dna = strand("GAT", Sugar::Deoxyribose, "P(=O)(O)");
    let rna = strand("CCA", Sugar::Ribose, "P(=O)(O)");

    // This molecule has two strands.
    let both = runs(&format!("{dna}.{rna}"));
    let mut found: Vec<_> = both
        .iter()
        .map(|r| (r.sequence().to_string(), r.kind() == NucleicKind::Dna))
        .collect();
    found.sort();
    assert_eq!(found, [("CCA".to_owned(), false), ("GAT".to_owned(), true)]);
    // One ribose among deoxyriboses makes the strand RNA. The T stays T.
    let mixed = format!("{}P(=O)(O){dna}", strand("A", Sugar::Ribose, ""));
    let found = runs(&mixed);
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].kind(), NucleicKind::Rna);
    assert_eq!(found[0].units.len(), 4);
    let letters: String = found[0].units.iter().map(|n| n.letter()).collect();
    assert_eq!(letters, "AGAT");

    // Test a phosphorothioate link and a 2′-O-methyl ribose.
    let thio = strand("GAT", Sugar::Deoxyribose, "P(=S)(O)");
    assert_eq!(runs(&thio)[0].sequence().to_string(), "GAT");
    let methyl = runs("COC1C(O)C(CO)OC1n1ccc(=O)[nH]c1=O");
    assert_eq!(methyl[0].units[0].sugar, Sugar::Ribose);
    assert_eq!(methyl[0].units[0].base, Some(Nucleobase::U));

    // In a ring of two, the 3′ end of each joins the 5′ end of the other.
    let ring = "O1CC2OC(n3cnc4c(N)ncnc34)CC2OP(=O)(O)OCC2OC(n3cnc4c(N)ncnc34)CC2OP1(=O)O";
    let found = runs(ring);
    assert_eq!(found.len(), 1);
    assert!(found[0].cyclic);
    assert_eq!(found[0].sequence().to_string(), "AA");

    // These bases are not the five: 5-methylcytosine, and no base.
    assert_eq!(runs("OCC1OC(n2cc(C)c(N)nc2=O)CC1O")[0].units[0].base, None);
    assert_eq!(runs("OCC1OC(O)CC1O"), []);
    // These rings are not the sugar: a six-membered ring, a ring with
    // sulfur, and a carbocycle.
    for input in [
        "OCC1OC(n2ccc(=O)[nH]c2=O)C(O)C(O)C1O",
        "OCC1SC(n2ccc(=O)[nH]c2=O)C(O)C1O",
        "OCC1CC(n2ccc(=O)[nH]c2=O)C(O)C1O",
    ] {
        assert_eq!(runs(input), [], "{input}");
    }

    // This strand has five hundred nucleotides.
    let long = "GATTACA".repeat(72);
    let found = runs(&strand(&long, Sugar::Deoxyribose, "P(=O)(O)"));
    assert_eq!(found[0].sequence().to_string(), long);
}

#[test]
fn sequence_edge_cases() {
    let dna: NucleicSequence = "GATNACA".parse().unwrap();
    // An unknown base stays unknown and stays in its position.
    assert_eq!(dna.complement().to_string(), "CTANTGT");
    assert_eq!(dna.to_rna().to_string(), "GAUNACA");
    assert_eq!(dna.to_rna().to_rna(), dna.to_rna());
    assert_eq!(dna.to_dna(), dna);
    assert_eq!(dna.complement().complement(), dna);
    // A sequence with no T and no U is DNA until it is converted to RNA.
    let neither: NucleicSequence = "GACA".parse().unwrap();
    assert_eq!(neither.kind(), NucleicKind::Dna);
    assert_eq!(neither.complement().to_string(), "CTGT");
    assert_eq!(neither.to_rna().complement().to_string(), "CUGU");
    assert_eq!(neither.to_rna().kind(), NucleicKind::Rna);

    assert_eq!(dna.skip(0), dna);
    assert_eq!(dna.skip(7).len(), 0);
    assert!(dna.skip(100).is_empty());
    assert_eq!(dna.skip(2).kind(), NucleicKind::Dna);
    assert_eq!(format!("[{dna:>9}]"), "[  GATNACA]");
    assert_eq!(format!("[{dna:<9}]"), "[GATNACA  ]");

    assert_eq!(
        "GAT ACA".parse::<NucleicSequence>(),
        Err(SequenceError::NotABase(' ', 3))
    );
    assert_eq!(
        "GATé".parse::<NucleicSequence>(),
        Err(SequenceError::NotABase('é', 3))
    );
    assert_eq!(
        "tu".parse::<NucleicSequence>(),
        Err(SequenceError::ThymineAndUracil)
    );
    assert!(!SequenceError::NotABase('x', 0).to_string().is_empty());

    // DNA and the RNA made from it code for the same protein, in every
    // frame and with each table.
    let gene: NucleicSequence = "ATGAGAATATGAAGGTTTCTAGCCTAA".parse().unwrap();
    for table in [&CodonTable::STANDARD, &CodonTable::VERTEBRATE_MITOCHONDRIAL] {
        for frame in 0..3 {
            let protein = gene.skip(frame).translate(table);
            assert_eq!(protein.codons().len(), (gene.len() - frame) / 3);
            assert_eq!(gene.to_rna().skip(frame).translate(table), protein);
        }
    }
    assert_eq!(gene.translate(&CodonTable::STANDARD), "MRI*RFLA*");
    assert_eq!(
        gene.translate(&CodonTable::VERTEBRATE_MITOCHONDRIAL),
        "M*MW*FLA*"
    );
}

#[test]
fn codon_tables() {
    let bases = [Nucleobase::T, Nucleobase::C, Nucleobase::A, Nucleobase::G];
    let codons = || {
        bases.into_iter().flat_map(move |a| {
            bases
                .into_iter()
                .flat_map(move |b| bases.map(|c| [a, b, c]))
        })
    };
    // Count the codons of each amino acid in the standard code.
    let count = |table: &CodonTable, meaning: Codon| {
        codons()
            .filter(|&codon| table.codon(codon) == meaning)
            .count()
    };
    let standard = &CodonTable::STANDARD;
    for (letters, expected) in [
        ("MW", 1),
        ("CDEFHKNQY", 2),
        ("I", 3),
        ("AGPTV", 4),
        ("LRS", 6),
    ] {
        for letter in letters.chars() {
            let acid = AminoAcid::from_letter(letter).unwrap();
            assert_eq!(
                count(standard, Codon::AminoAcid(acid)),
                expected,
                "{letter}"
            );
        }
    }
    assert_eq!(count(standard, Codon::Stop), 3);
    // The two codes differ at four codons.
    let mito = &CodonTable::VERTEBRATE_MITOCHONDRIAL;
    assert_eq!(count(mito, Codon::Stop), 4);
    assert_eq!(
        codons()
            .filter(|&c| standard.codon(c) != mito.codon(c))
            .count(),
        4
    );
    // U is read as T.
    use Nucleobase::{A, G, T, U};
    assert_eq!(standard.codon([A, U, G]), standard.codon([A, T, G]));
    assert_eq!(standard.codon([U, G, A]), Codon::Stop);
    assert_eq!(mito.codon([U, G, A]), Codon::AminoAcid(AminoAcid::Trp));

    // A table parsed from the NCBI letters is equal to the built-in table.
    let letters = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    assert_eq!(CodonTable::from_ncbi(letters).as_ref(), Some(standard));
    assert_ne!(CodonTable::from_ncbi(letters).as_ref(), Some(mito));
    // The strings are too short, too long, have a letter that is not an amino
    // acid, or are not ASCII.
    assert_eq!(CodonTable::from_ncbi(&letters[1..]), None);
    assert_eq!(CodonTable::from_ncbi(&format!("{letters}F")), None);
    assert_eq!(CodonTable::from_ncbi(&letters.replace('W', "B")), None);
    assert_eq!(CodonTable::from_ncbi(&letters.replace('W', "-")), None);
    assert_eq!(CodonTable::from_ncbi(&format!("é{}", &letters[2..])), None);
    assert_eq!(CodonTable::from_ncbi(""), None);
}

#[test]
fn side_chains_fit_their_residues() {
    // The side chain cut from any residue is the side chain of its amino
    // acid, whatever molecule contains the residue.
    let all = "ACDEFGHIKLMNPQRSTVWY";
    let mol = read(&peptide(all));
    let found = residues(&mol).unwrap();
    assert_eq!(found.len(), 20);
    for residue in &found {
        let acid = residue.amino_acid().unwrap();
        let cut = mm_algo::fragment(&mol, &residue.side_chain);
        let matching = mm_core::Matching {
            stereo: mm_core::StereoMatching::Ignored,
        };
        assert!(
            cut.is_same_molecule_with(&acid.side_chain(), matching),
            "{acid:?}"
        );
        assert_eq!(
            acid.side_chain().len(),
            residue.side_chain.len(),
            "{acid:?}"
        );
    }
    // No two of the twenty share a side chain.
    let chains: Vec<_> = AminoAcid::ALL.iter().map(|a| a.side_chain()).collect();
    for (i, a) in chains.iter().enumerate() {
        for b in &chains[..i] {
            assert!(!a.is_same_molecule(b), "{:?}", AminoAcid::ALL[i]);
        }
    }
}

#[test]
fn nothing_is_recognised_where_hydrogens_are_not_known() {
    use mm_bio::{RecogniseError, lipid, saccharides};
    use mm_core::{Hydrogens, MoleculeBuilder};

    // This molecule has the heavy atoms of glycine, with unspecified hydrogen
    // counts.
    let glycine = read("NCC(=O)O");
    let mut b = MoleculeBuilder::new();
    b.append(&glycine, |atom| {
        Some(mm_core::Atom {
            hydrogens: None,
            ..*atom
        })
    });
    let skeleton = b.clone().build(Hydrogens::AsStated).unwrap();
    let every: Vec<_> = skeleton.atoms().map(|atom| atom.id()).collect();
    let unknown = |error: RecogniseError| match error {
        RecogniseError::UnknownHydrogens(unknown) => unknown.atoms().to_vec(),
        other => panic!("expected unknown hydrogens, got {other}"),
    };
    assert_eq!(unknown(classify(&skeleton).unwrap_err()), every);
    assert_eq!(unknown(residues(&skeleton).unwrap_err()), every);
    assert_eq!(unknown(peptides(&skeleton).unwrap_err()), every);
    assert_eq!(unknown(nucleic_acids(&skeleton).unwrap_err()), every);
    assert_eq!(unknown(saccharides(&skeleton).unwrap_err()), every);
    assert_eq!(unknown(lipid(&skeleton).unwrap_err()), every);

    let inferred = b.build(Hydrogens::Infer).unwrap();
    assert!(matches!(
        classify(&inferred).unwrap(),
        Classification::AminoAcid(_)
    ));
}

#[test]
fn nothing_is_recognised_in_a_molecule_with_a_wildcard() {
    use mm_bio::{RecogniseError, lipid, saccharides};
    use mm_core::{AtomKind, Hydrogens, MoleculeBuilder};

    // This molecule is glycine with a wildcard atom in place of the
    // hydroxyl oxygen.
    let glycine = read("NCC(=O)O");
    let hydroxyl = glycine.atoms().last().unwrap().id();
    let mut b = MoleculeBuilder::new();
    b.append(&glycine, |atom| {
        Some(match atom.id() == hydroxyl {
            true => mm_core::Atom {
                kind: AtomKind::Wildcard,
                hydrogens: Some(0),
                ..*atom
            },
            false => *atom,
        })
    });
    let with_wildcard = b.build(Hydrogens::AsStated).unwrap();
    let error = RecogniseError::Wildcard(hydroxyl);
    assert_eq!(classify(&with_wildcard).unwrap_err(), error);
    assert_eq!(residues(&with_wildcard).unwrap_err(), error);
    assert_eq!(peptides(&with_wildcard).unwrap_err(), error);
    assert_eq!(nucleic_acids(&with_wildcard).unwrap_err(), error);
    assert_eq!(saccharides(&with_wildcard).unwrap_err(), error);
    assert_eq!(lipid(&with_wildcard).unwrap_err(), error);
}
