# mini-mol

A small library for chemistry and molecular work: representing molecules, naming them and rendering them.

## Crate map

| Crate     | Role |
|-----------|------|
| `mm-core` (`crates/core`) | The library: molecule representation, naming and rendering. |
| `mm-parse` (`crates/parse`) | Readers and writers for molecule formats, built on nom: SMILES (read and write), CIF, and the PDB's Chemical Component Dictionary on top of CIF. |
| `mm` (`crates/mm`) | A small command-line frontend over `mm-core`. |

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

Read a component of the PDB's Chemical Component Dictionary, and find atoms by their PDB names:

```rust,no_run
use mm_parse::ccd;

let cif = std::fs::read_to_string("GLY.cif").unwrap();
let glycine = &ccd::parse(&cif).unwrap()[0];
let alpha = glycine.atom("CA").unwrap();
assert_eq!(glycine.molecule().atom(alpha).degree(), 4);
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
