# mini-mol

A small library for chemistry and molecular work: representing molecules, naming them and rendering them.

## Crate map

| Crate     | Role |
|-----------|------|
| `mm-core` (`crates/core`) | The library: molecule representation, naming and rendering. |
| `mm-parse` (`crates/parse`) | Readers and writers for molecule formats, built on nom: SMILES (read and write), CIF, and the PDB's Chemical Component Dictionary on top of CIF. |
| `mm-algo` (`crates/algo`) | Algorithms over molecules, kept out of `mm-core` so it stays small: taking charges off, cutting out fragments. |
| `mm-bio` (`crates/bio`) | Recognising amino acids, peptides, DNA and RNA in a molecule, and their sequences. |
| `mm` (`crates/mm`) | A small command-line frontend over the others. |

## Examples

Read a SMILES string, and write one:

```rust
use mm_parse::smiles;

let caffeine = smiles::parse("Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine").unwrap();
let mol = caffeine.molecule();
assert_eq!(caffeine.name(), Some("caffeine"));
assert_eq!(mol.formula().to_string(), "C8H10N4O2");
assert_eq!(mol.rings().len(), 2);
assert_eq!(smiles::write(mol), "Cn1cnc2c1c(=O)n(C)c(=O)n2C");
```

Build a molecule by hand. A built molecule never changes, so its ids stay valid:

```rust
use mm_core::{BondOrder, Element, MoleculeBuilder};

// Formic acid.
let mut b = MoleculeBuilder::new();
let carbon = b.add_atom(Element::Carbon);
let carbonyl = b.add_atom(Element::Oxygen);
let hydroxyl = b.add_atom(Element::Oxygen);
b.add_bond(carbon, carbonyl, BondOrder::Double).unwrap();
b.add_bond(carbon, hydroxyl, BondOrder::Single).unwrap();
let mol = b.build().unwrap().infer_hydrogens();

assert_eq!(mol.atom(hydroxyl).hydrogens, Some(1));
assert_eq!(mol.formula().to_string(), "CH2O2");
assert_eq!(mm_parse::smiles::write(&mol), "C(=O)O");
```

Walk the atoms, bonds and rings:

```rust
use mm_core::{BondOrder, Element, Huckel};

let mol = mm_parse::smiles::parse("Oc1ccccc1").unwrap().into_molecule(); // phenol

for atom in mol.atoms() {
    let bonded: Vec<_> = atom.neighbours().map(|(to, _)| to.element.symbol()).collect();
    println!("{} {} H{:?} -> {bonded:?}", atom.id(), atom.element.symbol(), atom.hydrogens);
}
let oxygen = mol.atoms().find(|a| a.element == Element::Oxygen).unwrap();
assert_eq!((oxygen.degree(), oxygen.hydrogens, oxygen.is_in_ring()), (1, Some(1), false));

// Aromatic rings are held as single and double bonds, flagged aromatic.
let doubles = mol.bonds().iter().filter(|b| b.order() == BondOrder::Double).count();
let aromatic = mol.bonds().iter().filter(|b| b.is_aromatic()).count();
assert_eq!((doubles, aromatic), (3, 6));

let ring = &mol.rings()[0];
assert_eq!((ring.len(), ring.huckel()), (6, Huckel::Aromatic));
assert!(!ring.contains(oxygen.id()));
```

Stereo is held against the molecule's own atoms, not as written:

```rust
use mm_core::{Geometry, Winding};

let mol = mm_parse::smiles::parse("C/C=C/[C@@H](O)Cl").unwrap().into_molecule();

// Seen from its first neighbour, the centre's other three run clockwise.
let centre = mol.stereocentres()[0];
assert_eq!(centre.winding(), Winding::Clockwise);
assert_eq!(mol.atom(centre.centre()).stereo(), Some(&centre));

let double = mol.bonds().iter().find_map(|b| b.stereo()).unwrap();
assert_eq!(double.geometry(), Geometry::Trans);
```

Ask whether two molecules are the same one, however each is written:

```rust
let read = |s| mm_parse::smiles::parse(s).unwrap().into_molecule();

// Atom order, Kekulé form, and hydrogens as atoms or counts do not matter.
let toluene = read("Cc1ccccc1");
assert!(toluene.is_same_molecule(&read("C1=CC=C(C)C=C1")));
assert!(toluene.is_same_molecule(&read("[H]C([H])([H])c1ccccc1")));
assert!(!toluene.is_same_molecule(&read("C1=CC=CC=CC1"))); // cycloheptatriene

// Stereo does: L-alanine is not D-alanine.
let alanine = read("N[C@@H](C)C(=O)O");
assert!(alanine.is_same_molecule(&read("OC(=O)[C@@H](N)C")));
assert!(!alanine.is_same_molecule(&read("N[C@H](C)C(=O)O")));

// Which atom is which: the methyl carbon, first here, is fifth there.
let map = toluene.map_onto(&read("c1ccc(C)cc1")).unwrap();
assert_eq!(map[0].unwrap().index(), 4);
```

Read a component of the PDB's Chemical Component Dictionary, and find atoms by their PDB names:

```rust,no_run
use mm_parse::ccd;

let cif = std::fs::read_to_string("GLY.cif").unwrap();
let glycine = &ccd::parse(&cif).unwrap()[0];
let alpha = glycine.atom("CA").unwrap();
assert_eq!(glycine.molecule().atom(alpha).degree(), 4);
```

Say what a molecule is, and read off its sequence (`mm-bio`):

```rust
use mm_bio::{Classification, classify, sequence::CodonTable};

let read = |s| mm_parse::smiles::parse(s).unwrap().into_molecule();

// Gly-Ala-Val, written from either end.
for gly_ala_val in [
    "NCC(=O)N[C@@H](C)C(=O)N[C@@H](C(C)C)C(=O)O",
    "OC(=O)[C@H](C(C)C)NC(=O)[C@H](C)NC(=O)CN",
] {
    let Classification::Peptide(peptide) = classify(&read(gly_ala_val)) else {
        panic!("not a peptide");
    };
    assert_eq!(peptide.sequence(), "GAV");
}

// A sequence as text, translated with the standard genetic code.
let dna: mm_bio::sequence::NucleicSequence = "ATGGCCTAA".parse().unwrap();
assert_eq!(dna.to_rna().to_string(), "AUGGCCUAA");
assert_eq!(dna.translate(&CodonTable::STANDARD), "MA*");
```

Look at each residue: its variant, its ends, its side chain (`mm-bio`):

```rust
use mm_bio::{AminoAcid, Cap, End, Variant, residues};

let read = |s| mm_parse::smiles::parse(s).unwrap().into_molecule();

// Acetyl-phosphoserine amide, with the phosphate charged.
let found = residues(&read("CC(=O)N[C@@H](COP(=O)([O-])[O-])C(=O)N"));
let serine = &found[0];
assert_eq!(serine.amino_acid, Some(AminoAcid::Ser));
assert_eq!(serine.variant, Some(Variant::Phosphoserine));
assert_eq!(serine.side_chain_charge, -2);
assert_eq!((serine.n_end, serine.c_end), (End::Capped(Cap::Acetyl), End::Capped(Cap::Amide)));
assert!(serine.is_modified() && serine.is_capped());

assert!(AminoAcid::Ser.side_chain().is_same_molecule(&read("[CH2]O")));
```

Find atoms by the names they go by, and by position in a chain:

```rust
use mm_bio::{AminoAtom, NucleotideAtom, nucleic_acids, peptides};
use mm_core::Element;

let read = |s| mm_parse::smiles::parse(s).unwrap().into_molecule();

// Gly-Ser: the side chain oxygen of residue 2.
let mol = read("NCC(=O)N[C@@H](CO)C(=O)O");
let peptide = &peptides(&mol)[0];
let oxygen = peptide.atom(2, AminoAtom::OG).unwrap();
assert_eq!(mol.atom(oxygen).element, Element::Oxygen);
assert_eq!(peptide.residues[1].atom_name(oxygen), Some(AminoAtom::OG));
assert_eq!(peptide.atom(1, AminoAtom::CB), None); // glycine has none

// Adenosine: the amine on the base, and the 5′ oxygen.
let mol = read("Nc1ncnc2c1ncn2C1OC(CO)C(O)C1O");
let rna = &nucleic_acids(&mol)[0];
assert_eq!(rna.atom(1, NucleotideAtom::N6).unwrap().index(), 0);
assert!(rna.atom(1, NucleotideAtom::O5Prime).is_some());
```

Read DNA off a structure:

```rust
use mm_bio::{nucleic_acids, sequence::NucleicKind};

// Two deoxyadenosines joined by a phosphate.
let da = "OCC1OC(n2cnc3c(N)ncnc23)CC1O";
let strand = format!("{da}P(=O)(O){da}");
let mol = mm_parse::smiles::parse(&strand).unwrap().into_molecule();
let found = &nucleic_acids(&mol)[0];
assert_eq!(found.kind(), NucleicKind::Dna);
assert_eq!(found.sequence().to_string(), "AA");
```

Take charges off, cut a piece out, and compare without stereo (`mm-algo`):

```rust
use mm_algo::{fragment, neutralise};
use mm_core::{Matching, StereoMatching};

let read = |s| mm_parse::smiles::parse(s).unwrap().into_molecule();

let zwitterion = read("[NH3+][C@@H](C)C(=O)[O-]");
let alanine = neutralise(&zwitterion);
assert!(alanine.is_same_molecule(&read("N[C@@H](C)C(=O)O")));

// The methyl: atom 2, left a hydrogen short where it was cut.
let methyl = fragment(&alanine, &[alanine.atoms().nth(2).unwrap().id()]);
assert!(methyl.is_same_molecule(&read("[CH3]")));

let either_hand = Matching { stereo: StereoMatching::Ignored };
assert!(alanine.is_same_molecule_with(&read("N[C@H](C)C(=O)O"), either_hand));
```

From the command line:

```console
$ mm smiles 'C/C=C/[C@@H](O)Cl'
formula  C4H7ClO
weight   106.55 g/mol
atoms    6, with 7 implicit hydrogens
bonds    5
stereo   1 tetrahedral centre, 1 cis/trans double bond
  C#4      seen from C#3: O#5, Cl#6, H run clockwise
  C#2=C#3  C#1 and C#4 are trans
rings    none
```

```console
$ mm classify 'NCC(=O)N[C@@H](C)C(=O)O'
kind      peptide, 2 residues
sequence  GA
```

```console
$ mm classify 'CC(=O)NCC(=O)N[C@@H](COP(=O)(O)O)C(=O)N(C)[C@@H](C)C(=O)N'
kind      peptide, 3 residues
sequence  GSA
ends      N acetyl, C amide
modified  2 phosphoserine, 3 N-methylalanine
```

```console
$ mm locate 'NCC(=O)N[C@@H](CO)C(=O)O' S2.OG 1.CA
S2.OG     O#8
1.CA      C#2
```

## What `mm-bio` recognises

- **Amino acids and residues.** The twenty, L or D, free or with an end open as cut from a chain. Charges, Kekulé forms and hydrogens as atoms or counts do not matter.
- **Variants.** Each belongs to one of the twenty and reads as its letter: histidine's tautomers and protonated form, disulfide cysteine, phosphoserine, phosphothreonine, phosphotyrosine, selenocysteine, selenomethionine, methionine sulfoxide, hydroxyproline, acetyllysine, pyroglutamate, citrulline. A methyl on the backbone nitrogen is a flag on the residue.
- **Ends.** Free, open, a peptide bond, a named cap (acetyl, formyl, amide, N-methylamide, methyl ester), or other.
- **Peptides.** The sequence from N to C terminus, linear or cyclic, `X` for a residue not known.
- **Atom names.** The PDB's names for the heavy atoms of a residue (`CA`, `OG`, `NE2`) and of a nucleotide (`C5'`, `P`, `N9`), alone or by position in a chain. Atoms that cannot be told apart, such as valine's two methyls, are numbered by id.
- **DNA and RNA.** The sequence 5′ to 3′, `N` for a base not known; then complement, transcription and translation by any genetic code.

Every kind of chain is found the same way: find the units, say which follows which, and name each unit by comparing its variable part with one cut from a reference molecule. A new variant, cap or base is a row in a table.

Not yet told apart or handled:

- Stereo inside a side chain or sugar: allo-threonine reads as threonine, arabinose as ribose.
- Residues joined through their side chains other than by a disulfide read as `X`.
- Pyrrolysine, and bases joined through carbon such as pseudouridine.
- A charge on an atom whose hydrogens are all atoms is not taken off.
