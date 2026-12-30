# mini-mol

See the wasm demo [here](https://mini-mol.twitchyliquid.net/).

A small Rust library for chemistry. It reads, writes, searches, describes,
draws and simulates molecules. Descriptors and standardisation are checked
against RDKit, and Hartree–Fock energies against PySCF.

## Crates

| Crate | Role |
|-------|------|
| `mm-core` (`crates/core`) | Molecule representation: atoms, bonds, rings, stereochemistry, canonical ranking and symmetry classes. |
| `mm-parse` (`crates/parse`) | Reads and writes SMILES, SMARTS, Molfile and SDF (V2000), XYZ, CIF and the PDB Chemical Component Dictionary (CCD). |
| `mm-space` (`crates/space`) | 3D coordinates: conformers, geometry, superposition and RMSD, clashes, hydrogen placement, surfaces, isosurfaces of a field on a lattice, and bond perception from positions. |
| `mm-sim` (`crates/sim`) | Universal Force Field: energy, minimisation, molecular dynamics, partial charges and electrostatics. The minimiser, the integrator, the pair terms and the neighbour list are traits that you can replace. |
| `mm-qm` (`crates/qm`) | Restricted and unrestricted Hartree–Fock with analytic gradients, and the MP2, CCSD and CCSD(T) correlation energies. The included basis sets are STO-3G, 6-31G, 6-31G*, cc-pVDZ, def2-TZVP and cc-pVTZ, for hydrogen to argon. Other basis sets come from a table. The electron density, the spin density and the orbitals on a lattice, cube files, and surfaces of constant density. The basis set, the integrals and the destination of the lattice values are traits that you can replace. This crate is a demonstration. |
| `mm-query` (`crates/query`) | Substructure search with the semantics of RDKit. |
| `mm-descriptors` (`crates/descriptors`) | Molecular descriptors (mass, TPSA, log P, Lipinski, QED), checked against RDKit. |
| `mm-standardise` (`crates/standardise`) | Standardisation and tautomers with the rules of RDKit's `rdMolStandardize`, and protonation states at a given pH. |
| `mm-fragment` (`crates/fragment`) | Murcko scaffolds, the replacement of a core or of its side chains, RECAP and BRICS fragments, and R-group decomposition, with the rules of RDKit. |
| `mm-similarity` (`crates/similarity`) | Bit and count fingerprints, Tanimoto, Dice and Tversky similarity, search in a library, Butina clustering and MaxMin selection, as in RDKit. |
| `mm-fingerprint` (`crates/fingerprint`) | Fingerprints with the bits of RDKit: Morgan (ECFP and FCFP), atom pairs, topological torsions, MACCS keys and the RDKit path fingerprint. |
| `mm-algo` (`crates/algo`) | Algorithms on molecules: neutralisation, components, functional groups, ring numbering, Hückel π systems, CIP labels (R/S, E/Z). |
| `mm-react` (`crates/react`) | Reactivity perception: nucleophiles and electrophiles, acids and bases with a pKa, leaving groups, carbon environments, and the roles of a reagent. |
| `mm-rxn` (`crates/rxn`) | Reactions: reaction SMILES with atom maps, search in reactions, transforms from reaction SMARTS with the rules of RDKit, and the search for a synthesis route. |
| `mm-predict` (`crates/predict`) | Reaction prediction: forward rules of common named reactions, a score for each site from the reactivity of `mm-react` on one scale for all rules, the share of each product inside its competition, the probability of each product from counts on patent reactions, the course of a flask with amounts through rounds of reactions, and a step cost for the route search. Checked on a sample of USPTO reactions. Inorganic reactions (a metal with an acid, water, a salt or oxygen, a halogen with a halide, precipitation, combustion) as balanced equations with states, from standard reduction potentials and solubility products. |
| `mm-layout` (`crates/layout`) | 2D coordinates for drawing. |
| `mm-draw` (`crates/draw`) | Draws molecules in 2D as SVG or braille text, and in 3D as ball-and-stick SVG. |
| `mm-bio` (`crates/bio`) | Peptides, DNA, RNA, sugars and lipids: recognition, sequences, and building from a sequence. Reads PDB mmCIF files into one molecule with chains, residues and models. |
| `mm` (`crates/mm`) | Command-line tool. |
| `mm-wasm` (`crates/wasm`) | WebAssembly module, JavaScript API and demo page. |

The crate docs (`cargo doc --open`) describe each crate in full.

## Examples

### Molecules

These examples use `mm-core`, with `mm-parse` to read SMILES.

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

Build a molecule by hand. A molecule does not change after it is built, so its atom ids stay valid:

```rust
use mm_core::{BondOrder, Element, Hydrogens, MoleculeBuilder};

// Formic acid.
let mut b = MoleculeBuilder::new();
let carbon = b.add_atom(Element::Carbon);
let carbonyl = b.add_atom(Element::Oxygen);
let hydroxyl = b.add_atom(Element::Oxygen);
b.add_bond(carbon, carbonyl, BondOrder::Double).unwrap();
b.add_bond(carbon, hydroxyl, BondOrder::Single).unwrap();
let mol = b.build(Hydrogens::Infer).unwrap();

assert_eq!(mol.atom(hydroxyl).hydrogens, Some(1));
assert_eq!(mol.formula().to_string(), "CH2O2");
assert_eq!(mm_parse::smiles::write(&mol), "C(=O)O");
```

Iterate over the atoms, bonds and rings:

```rust
use mm_core::{AtomMap, BondOrder, Element, Huckel};

let mol = mm_parse::smiles::molecule("Oc1ccccc1").unwrap(); // phenol

for atom in mol.atoms() {
    let bonded: Vec<_> = atom.neighbours().map(|to| to.symbol()).collect();
    println!("{} {} H{:?} -> {bonded:?}", atom.id(), atom.symbol(), atom.hydrogens);
}
let oxygen = mol.atoms().find(|a| a.is(Element::Oxygen)).unwrap();
assert_eq!((oxygen.degree(), oxygen.hydrogens, oxygen.is_in_ring()), (1, Some(1), false));

// An aromatic ring has single and double bonds with an aromatic flag.
let doubles = mol.bonds().filter(|b| b.order() == BondOrder::Double).count();
let aromatic = mol.bonds().filter(|b| b.is_stated_aromatic()).count();
assert_eq!((doubles, aromatic), (3, 6));

let ring = &mol.rings()[0];
assert_eq!((ring.len(), ring.huckel()), (6, Huckel::Aromatic));
assert!(!ring.contains(oxygen.id()));

// A ring stores the id of its ring system. The molecule returns the ring system for that id.
let system = mol.ring_system(ring.system());
assert_eq!(system.rings(), [ring.id()]);

// Each bond of an atom comes with the atom at the other end.
let (bond, carbon) = oxygen.bonds().next().unwrap();
assert_eq!((bond.order(), carbon.element()), (BondOrder::Single, Some(Element::Carbon)));
assert!(!bond.is_in_ring() && carbon.is_in_ring());

// An `AtomMap` holds one value for each atom. The atom id is the index.
let mut on_ring = AtomMap::new(&mol, false);
for &id in ring.atoms() {
    on_ring[id] = true;
}
assert!(on_ring[carbon.id()] && !on_ring[oxygen.id()]);
```

The molecule stores stereochemistry relative to its own atoms, not to the order of the SMILES string:

```rust
use mm_core::{Geometry, Winding};

let mol = mm_parse::smiles::molecule("C/C=C/[C@@H](O)Cl").unwrap();

// Viewed from the first neighbour, the other three neighbours of the centre are clockwise.
let centre = mol.stereocentres()[0];
assert_eq!(centre.winding(), Winding::Clockwise);
assert_eq!(mol.atom(centre.centre()).stereo(), Some(&centre));

let double = mol.bonds().find_map(|b| b.stereo()).unwrap();
assert_eq!(double.geometry(), Geometry::Trans);
```

Two SMILES strings for one molecule give the same canonical SMILES. Atoms that
are equivalent by symmetry have the same class. `possible_stereo` finds the
stereocentres and double bonds that can have a configuration:

```rust
use mm_parse::smiles;

let a = smiles::molecule("OC(C)CC").unwrap();
let b = smiles::molecule("CCC(C)O").unwrap();
assert_eq!(smiles::write_canonical(&a), smiles::write_canonical(&b));

// Isopropanol: the two methyl carbons have the same class.
let ipa = smiles::molecule("CC(C)O").unwrap();
let ranking = ipa.canonical_ranking();
let ids: Vec<_> = ipa.atoms().map(|a| a.id()).collect();
let [methyl, centre, other] = [0, 1, 2].map(|i| ranking.class(ids[i]));
assert_eq!(methyl, other);
assert_ne!(methyl, centre);

// Butan-2-ol has one stereocentre that the SMILES does not specify.
let possible = a.possible_stereo();
assert_eq!(possible.centres().len(), 1);
assert!(possible.bonds().is_empty());
```

Label stereocentres R/S and double bonds E/Z by the Cahn–Ingold–Prelog rules (`mm-algo`). The labels agree with RDKit's CIP labeler:

```rust
use mm_algo::{CentreLabel, DoubleBondLabel, cip_labels};

let read = |s| mm_parse::smiles::molecule(s).unwrap();

let alanine = read("N[C@@H](C)C(=O)O");
let centre = alanine.stereocentres()[0].centre();
assert_eq!(cip_labels(&alanine).centre(centre), Some(CentreLabel::S));

let fumaric = read("OC(=O)/C=C/C(=O)O");
let (_, label) = cip_labels(&fumaric).bonds().next().unwrap();
assert_eq!(label, DoubleBondLabel::E);
```

Check whether two molecules are the same, independent of how each one is written:

```rust
let read = |s| mm_parse::smiles::molecule(s).unwrap();

// Atom order, Kekulé form, and explicit or implicit hydrogens do not change the result.
let toluene = read("Cc1ccccc1");
assert!(toluene.is_same_molecule(&read("C1=CC=C(C)C=C1")));
assert!(toluene.is_same_molecule(&read("[H]C([H])([H])c1ccccc1")));
assert!(!toluene.is_same_molecule(&read("C1=CC=CC=CC1"))); // cycloheptatriene

// Stereochemistry changes the result: L-alanine is not D-alanine.
let alanine = read("N[C@@H](C)C(=O)O");
assert!(alanine.is_same_molecule(&read("OC(=O)[C@@H](N)C")));
assert!(!alanine.is_same_molecule(&read("N[C@H](C)C(=O)O")));

// `map_onto` gives the matching atom in the other molecule. The methyl carbon
// is atom 0 in toluene and atom 4 in the other molecule.
let map = toluene.map_onto(&read("c1ccc(C)cc1")).unwrap();
let methyl = toluene.atoms().next().unwrap().id();
assert_eq!(map[methyl].unwrap().index(), 4);
```

Remove charges (`mm-algo`), cut out a fragment, and compare molecules without stereochemistry (`mm-core`):

```rust
use mm_algo::neutralise;
use mm_core::{Matching, StereoMatching};

let read = |s| mm_parse::smiles::molecule(s).unwrap();

let zwitterion = read("[NH3+][C@@H](C)C(=O)[O-]");
let alanine = neutralise(&zwitterion);
assert!(alanine.is_same_molecule(&read("N[C@@H](C)C(=O)O")));

// The methyl group is atom 2. The cut leaves it with one hydrogen fewer.
let methyl = alanine.fragment(&[alanine.atoms().nth(2).unwrap().id()]);
assert!(methyl.is_same_molecule(&read("[CH3]")));

let either_hand = Matching { stereo: StereoMatching::Ignored };
assert!(alanine.is_same_molecule_with(&read("N[C@H](C)C(=O)O"), either_hand));
```

Find atoms by their standard names. Each numbering is a `Locants`, a table from labels to atoms. A numbering can come from a ring system (`mm-algo`), the atom names of a residue or a nucleotide (`mm-bio`), or the atom names of a CCD component (`mm-parse`):

```rust
use mm_algo::ring_numberings;
use mm_bio::peptides;
use mm_core::Element;

let read = |s| mm_parse::smiles::molecule(s).unwrap();

// Caffeine is 1,3,7-trimethylpurine-2,6-dione. The numbering does not depend on the SMILES.
let caffeine = read("Cn1cnc2c1c(=O)n(C)c(=O)n2C");
let purine = &ring_numberings(&caffeine)[0];
assert_eq!(purine.parent, "purine");
let n7 = purine.locants.atom("7").unwrap();
assert!(caffeine.atom(n7).is(Element::Nitrogen));
assert_eq!(purine.locants.label(n7), Some("7"));

// Gly-Ser: the side chain oxygen of the serine.
let gly_ser = read("NCC(=O)N[C@@H](CO)C(=O)O");
let names = peptides(&gly_ser).unwrap()[0].locants();
let og = names.atom("2.OG").unwrap();
assert!(gly_ser.atom(og).is(Element::Oxygen));
```

### File formats

`mm-parse` reads and writes the file formats. A Molfile or an XYZ file can also give coordinates and stereochemistry.

Read a component of the PDB Chemical Component Dictionary, and find atoms by their PDB names:

```rust,no_run
use mm_parse::ccd;

let cif = std::fs::read_to_string("GLY.cif").unwrap();
let glycine = &ccd::parse(&cif).unwrap()[0];
let alpha = glycine.atom("CA").unwrap();
assert_eq!(glycine.molecule().atom(alpha).degree(), 4);
```

Write a molecule as a Molfile, and read it back. The layout gives 2D coordinates and a wedge at each stereocentre. The reader gets the stereochemistry from the wedges (`mm-parse`, `mm-layout`):

```rust
use mm_parse::molfile::{self, Header};

let alanine = mm_parse::smiles::molecule("C[C@H](N)C(=O)O").unwrap();
let layout = mm_layout::layout(&alanine);
let header = Header { title: "L-alanine", ..Header::default() };
let text = molfile::write_flat(&layout, header).unwrap();
assert!(text.contains("V2000"));

let read = molfile::parse(&text).unwrap();
assert_eq!(read.title(), "L-alanine");
assert!(read.molecule().is_same_molecule(&alanine));
assert!(read.layout().is_some());
```

An XYZ file has only elements and positions. `guess_bonds` gets the bonds, the bond orders and the charges from the distances, and the stereochemistry from the positions (`mm-parse`, `mm-space`):

```rust
let xyz = "\
3
water
O   0.000   0.000   0.117
H   0.000   0.757  -0.467
H   0.000  -0.757  -0.467
";
let frame = &mm_parse::xyz::parse(xyz).unwrap()[0];
assert_eq!(frame.comment(), "water");
let guessed = mm_space::guess_bonds(frame.elements(), frame.points(), 0).unwrap();
let water = mm_parse::smiles::molecule("O").unwrap();
assert!(guessed.molecule().is_same_molecule(&water));
```

### Search, descriptors and standardisation

Substructure search (`mm-query`), descriptors (`mm-descriptors`) and standardisation (`mm-standardise`) follow the definitions of RDKit.

Find a pattern in a molecule. A pattern comes from SMARTS, from a molecule, or from code:

```rust
use mm_query::{MatchOptions, Query, Stereo, Target, Uniqueness};

let read = |s| mm_parse::smiles::molecule(s).unwrap();
let aspirin = read("CC(=O)Oc1ccccc1C(=O)O");
let target = Target::new(&aspirin);

// A carboxylic acid: a carbon with =O and an OH. Each match gives the
// molecule's atom for each atom of the pattern, in the pattern's order.
let acid = mm_parse::smarts::parse("[CX3](=O)[OX2H1]").unwrap();
let found: Vec<_> = acid.matches(&target, MatchOptions::default()).collect();
assert_eq!(found.len(), 1);
let ids: Vec<usize> = found[0].atoms().iter().map(|a| a.index()).collect();
assert_eq!(ids, [10, 11, 12]);

// The aromaticity comes from Hückel's rule, not from the input. A Kekulé
// benzene query matches the aromatic ring.
let benzene = Query::from_molecule(&read("C1=CC=CC=C1"));
assert!(benzene.has_match(&target));

// By default there is one match for each set of atoms, as in RDKit.
// `Uniqueness::Mapping` gives one match for each map.
let every = MatchOptions { uniqueness: Uniqueness::Mapping, ..MatchOptions::default() };
assert_eq!(benzene.matches(&target, MatchOptions::default()).count(), 1);
assert_eq!(benzene.matches(&target, every).count(), 12);

// Stereochemistry is tested only with `Stereo::Checked`. L-alanine does not match
// D-alanine.
let l_alanine = mm_parse::smarts::parse("N[C@@H](C)C(=O)O").unwrap();
let d_alanine = read("N[C@H](C)C(=O)O");
let target = Target::new(&d_alanine);
let checked = MatchOptions { stereo: Stereo::Checked, ..MatchOptions::default() };
assert!(l_alanine.has_match(&target));
assert_eq!(l_alanine.matches(&target, checked).count(), 0);
```

Calculate the descriptors of a molecule, with the definitions and values of RDKit (`mm-descriptors`):

```rust
use mm_descriptors::{Descriptors, QedWeights};

let aspirin = mm_parse::smiles::molecule("CC(=O)Oc1ccccc1C(=O)O").unwrap();
let d = Descriptors::new(&aspirin);

assert!((d.molecular_weight().unwrap() - 180.159).abs() < 1e-3);
assert_eq!((d.hbond_donors(), d.hbond_acceptors(), d.rotatable_bonds()), (1, 3, 2));
assert_eq!(d.lipinski_violations(), 0);
assert!((d.crippen_log_p() - 1.3101).abs() < 1e-4);
assert!((d.qed(QedWeights::Mean).unwrap() - 0.5501).abs() < 1e-4);

// Every descriptor, by name, as `mm descriptors` prints them.
let entries = d.entries();
assert_eq!(entries[0].name, "molecular_weight");
```

Standardise a molecule and list its tautomers, with the rules of RDKit (`mm-standardise`):

```rust
use mm_parse::smiles;
use mm_standardise::{StandardiseOptions, cleanup, super_parent, tautomers};

let options = StandardiseOptions::default();
let canonical = |m: &mm_core::Molecule| smiles::write_canonical(m.as_checked().unwrap());

// The standard form: metals disconnected, functional groups normalised,
// and the strongest acid ionised first.
let nitro = smiles::molecule("CN(=O)=O").unwrap();
assert_eq!(canonical(&cleanup(&nitro, options)), "C[N+]([O-])=O");

// The super parent: the largest fragment, with no charge, no isotope and
// no stereochemistry, as its canonical tautomer.
let salt = smiles::molecule("[Na+].[O-]c1ccccn1").unwrap();
assert_eq!(canonical(&super_parent(&salt, options)), "O=c1cccc[nH]1");

// Every tautomer, with its score. The canonical tautomer has the highest.
let pyridinol = smiles::molecule("Oc1ccccn1").unwrap();
let found = tautomers(&pyridinol, options);
assert_eq!(found.molecules().len(), 3);
assert_eq!(canonical(found.canonical()), "O=c1cccc[nH]1");
```

Take a molecule apart (`mm-fragment`). A wildcard atom `*` is an attachment point: the place where a bond was cut. Each function follows the RDKit function with the same purpose:

```rust
use mm_fragment::{
    BricsOptions, RGroupOptions, RecapOptions, brics, decompose_r_groups, generic_framework,
    murcko_scaffold, recap, replace_core, replace_side_chains,
};
use mm_parse::{smarts, smiles};
use mm_query::Target;

let written = |m: &mm_core::CheckedMolecule| smiles::write_canonical(m);

// The Murcko scaffold: the rings and the chains between them. The generic
// framework has a carbon atom for each atom and a single bond for each bond.
let molecule = smiles::molecule("Cc1ccc(cc1)C(=O)NCc1ccncc1").unwrap();
let scaffold = murcko_scaffold(&molecule).into_molecule();
assert_eq!(written(&scaffold), "O=C(NCc1ccncc1)c1ccccc1");
assert_eq!(written(&generic_framework(&scaffold).unwrap()), "CC(CCC1CCCCC1)C1CCCCC1");

// Cut a core out of a molecule. A wildcard atom with a label is at each
// place where a side chain was on the core.
let molecule = smiles::molecule("BrCCc1cncnc1C(=O)O").unwrap();
let core = smarts::parse("c1cncnc1").unwrap();
let found = core.first_match(&Target::new(&molecule)).unwrap();
assert_eq!(written(&replace_core(&molecule, found.atoms())), "[1*]CCBr.[2*]C(=O)O");
assert_eq!(written(&replace_side_chains(&molecule, found.atoms())), "[1*]c1cncnc1[2*]");

// RECAP and BRICS cut the bonds that common reactions make. The label of
// a BRICS wildcard is the kind of the atom that it is bonded to.
let molecule = smiles::molecule("CCCOCc1cc(c2ncccc2)ccc1").unwrap();
let leaves: Vec<String> = recap(&molecule, RecapOptions::default()).leaves().map(written).collect();
assert_eq!(leaves.len(), 2);
assert!(leaves.contains(&"*c1ccccn1".to_owned()));
let fragments: Vec<String> = brics(&molecule, BricsOptions::default()).iter().map(written).collect();
assert_eq!(fragments.len(), 5);
assert!(fragments.contains(&"[4*]CCC".to_owned()));

// The R groups of a series. In the core, a wildcard atom with a label is
// an attachment point. `[2*H]` is a hydrogen at R2.
let core = smiles::molecule("[1*]c1ccnc([2*])c1").unwrap();
let series = ["Cc1ccnc(O)c1", "CCc1ccncc1"].map(|s| smiles::molecule(s).unwrap());
let table = decompose_r_groups(&core, &series, RGroupOptions::default()).unwrap();
let row = table.rows()[1].as_ref().unwrap();
assert_eq!(written(row.group(1).unwrap()), "[1*]CC");
assert_eq!(written(row.group(2).unwrap()), "[2*H]");
```

Give the main protonation state of a molecule in water at a given pH (`mm-standardise`). The sites and their pKa values come from a table of ionisable groups. A charge shifts the pKa of the sites of the same kind near it:

```rust
use mm_parse::smiles;
use mm_standardise::{Ph, protonate};

let canonical = |m: &mm_core::Molecule| smiles::write_canonical(m.as_checked().unwrap());

// Lysine at pH 7.4: two ammonium groups and a carboxylate.
let lysine = smiles::molecule("NCCCC[C@H](N)C(=O)O").unwrap();
let found = protonate(&lysine, Ph::PHYSIOLOGICAL);
assert_eq!(canonical(found.molecule()), "[NH3+]CCCC[C@H]([NH3+])C([O-])=O");

// The first nitrogen of piperazine shifts the pKa of the second below 7.4.
let piperazine = smiles::molecule("C1CNCCN1").unwrap();
let found = protonate(&piperazine, Ph::PHYSIOLOGICAL);
assert_eq!(canonical(found.molecule()), "C1C[NH2+]CCN1");
assert_eq!(found.sites().iter().filter(|s| s.is_charged()).count(), 1);

// At pH 3, both nitrogens are protonated.
let found = protonate(&piperazine, Ph::new(3.0).unwrap());
assert_eq!(canonical(found.molecule()), "C1C[NH2+]CC[NH2+]1");
```

### Fingerprints and similarity

`mm-fingerprint` calculates the fingerprints of RDKit's `rdFingerprintGenerator` with the same bits, except where the aromaticity differs (`docs/validation.md` lists the tests). `mm-similarity` compares them and searches many at once:

```rust
use mm_fingerprint::{Environment, Library, Measure, Morgan, MorganOptions, Prepared, tanimoto};

let prepare = |s: &str| Prepared::new(&mm_parse::smiles::molecule(s).unwrap());
let ecfp4 = Morgan::new(MorganOptions::ecfp4()).unwrap();
let aspirin = ecfp4.bits(&prepare("CC(=O)Oc1ccccc1C(=O)O"));
let salicylic_acid = ecfp4.bits(&prepare("OC(=O)c1ccccc1O"));

// The same similarity as RDKit's TanimotoSimilarity.
assert_eq!(tanimoto(&aspirin, &salicylic_acid).unwrap(), 13.0 / 29.0);
// The hex text of the FPS format, as RDKit's BitVectToFPSText.
assert_eq!(aspirin.to_fps_hex().len(), 512);

// The environments that set each bit.
let (_, info) = ecfp4.explain(&prepare("CCO"));
let Environment::Morgan { radius, .. } = &info.get(1410)[0] else { unreachable!() };
assert_eq!(*radius, 1);

// One query against many fingerprints: the best k, the most similar first.
let paracetamol = ecfp4.bits(&prepare("CC(=O)Nc1ccc(O)cc1"));
let library = Library::from_fingerprints(2048, [&aspirin, &salicylic_acid, &paracetamol]).unwrap();
let best = library.best(&salicylic_acid, 2, Measure::Tanimoto).unwrap();
assert_eq!((best[0].index, best[1].index), (1, 0));
```

### Three dimensions

A molecule holds no coordinates. `mm-space` stores them separately, and `mm_bio::structure` reads whole structures from the PDB.

Give a molecule 3D coordinates. A `Conformer` must agree with the stereochemistry of its molecule. `Conformer::new` refuses the coordinates of the mirror image. A rigid motion keeps a conformer valid (`mm-space`):

```rust
use mm_core::Element::{Bromine, Chlorine, Fluorine, Iodine};
use mm_space::{Angle, Conformer, Direction, Point3, Positions, Rigid, perceive_stereo};

let read = |s| mm_parse::smiles::molecule(s).unwrap();

// A carbon at the origin, and four halogens at the corners of a tetrahedron.
let place = |mirror: f64| move |atom: mm_core::AtomRef<'_>| match atom.element() {
    Some(Fluorine) => Point3::new(mirror, 1.0, 1.0),
    Some(Chlorine) => Point3::new(mirror, -1.0, -1.0),
    Some(Bromine) => Point3::new(-mirror, 1.0, -1.0),
    Some(Iodine) => Point3::new(-mirror, -1.0, 1.0),
    _ => Point3::ORIGIN,
};
let molecule = read("F[C@](Cl)(Br)I");
let positions = Positions::new(&molecule, place(1.0)).unwrap();
let conformer = Conformer::new(&molecule, &positions).unwrap();
let mirror_image = Positions::new(&molecule, place(-1.0)).unwrap();
assert!(Conformer::new(&molecule, &mirror_image).is_err());

let ids: Vec<_> = molecule.atoms().map(|atom| atom.id()).collect();
let (f, c, cl) = (ids[0], ids[1], ids[2]);
assert_eq!(conformer.distance(f, c), 3f64.sqrt());
assert_eq!(conformer.angle(f, c, cl).unwrap().degrees().round(), 109.0);

// A rigid motion rotates and translates, but does not reflect. The moved conformer is valid.
let turned = conformer.moved(&Rigid::rotation(Direction::Z, Angle::from_degrees(70.0))).unwrap();
assert!((turned.conformer().distance(f, c) - 3f64.sqrt()).abs() < 1e-12);

// The reverse: record on a molecule the stereochemistry of the coordinates.
let unstated = read("FC(Cl)(Br)I");
let read_from = perceive_stereo(&unstated, &mirror_image, [c], []).unwrap();
assert!(read_from.molecule.is_same_molecule(&read("F[C@@](Cl)(Br)I")));
```

A CCD component has coordinates, and the reader gets its stereochemistry from them (`mm-space`):

```rust,no_run
use mm_parse::ccd::{self, CoordinateSet};

let cif = std::fs::read_to_string("ALA.cif").unwrap();
let alanine = &ccd::parse(&cif).unwrap()[0];
let [n, ca, c] = ["N", "CA", "C"].map(|name| alanine.atom(name).unwrap());

// The conformer from the ideal coordinates of the component.
let ideal = alanine.conformer(CoordinateSet::Ideal).unwrap();
println!("{:.2} Å", ideal.distance(ca, c));
println!("{:.1}°", ideal.angle(n, ca, c).unwrap().degrees());

// The CCD marks CA as a stereocentre. The coordinates give its configuration.
let l_alanine = mm_parse::smiles::molecule("C[C@H](N)C(=O)O").unwrap();
assert!(alanine.molecule().is_same_molecule(&l_alanine));
```

Read a structure from the PDB. The file gives atom positions but no bonds. The bonds come from the CCD definitions of the residues (`mm-bio`):

```rust,no_run
use mm_space::{CLASH_TOLERANCE, clashes};
use mm_bio::structure::{Library, Structure};

// The Chemical Component Dictionary, or only the components that the file uses.
let library = Library::parse(&std::fs::read_to_string("components.cif").unwrap()).unwrap();
let crambin = Structure::parse(&std::fs::read_to_string("1crn.cif").unwrap(), &library).unwrap();

// The whole file is one molecule. The formula includes the hydrogens that the file omits.
assert_eq!(crambin.molecule().formula().to_string(), "C202H317N55O64S6");

// Chains and residues index into the molecule. Atoms have the names from the file.
let chain = crambin.chain_named("A").unwrap();
let [third, fortieth] = [2, 39].map(|i| crambin.residue(chain.residues()[i]));
let [a, b] = [third, fortieth].map(|residue| crambin.atom(residue.id(), "SG").unwrap());
assert!(crambin.molecule().bond_between(a, b).is_some()); // a disulfide
println!("B = {:?} Å²", crambin.site(a).b_factor());

// The residues with missing atoms, and the stereocentres that differ from the CCD.
println!("{} residues with missing atoms", crambin.missing_atoms().len());
println!("{} inverted stereocentres", crambin.departures().centres.len());

// The first model is a conformer, so the functions of `mm-space` accept it.
let found = clashes(crambin.conformer(), CLASH_TOLERANCE);
```

Find clashes between atoms, and superpose one shape on another (`mm-space`):

```rust
use mm_space::{Angle, CLASH_TOLERANCE, Conformer, Direction, Grid, Point3, Positions, Rigid, clashes};

// Two water molecules with explicit hydrogens and a hydrogen bond of 1.9 Å.
// A hydrogen bond is not a clash.
let waters = mm_parse::smiles::molecule("[H]O[H].[H]O[H]").unwrap();
let place = |second: f64| {
    let points = [
        [0.96, 0.0, 0.0], [0.0, 0.0, 0.0], [-0.24, 0.93, 0.0],
        [second + 0.54, 0.0, 0.93], [second, 0.0, 0.0], [second + 0.54, 0.0, -0.93],
    ];
    Positions::from_points(points.map(Point3::from)).unwrap()
};
let bonded = place(2.86);
assert!(clashes(Conformer::new(&waters, &bonded).unwrap(), CLASH_TOLERANCE).is_empty());

// When the molecules are 1 Å closer, they clash.
let pushed = place(1.86);
let found = clashes(Conformer::new(&waters, &pushed).unwrap(), CLASH_TOLERANCE);
assert!(found[0].overlap > 1.0); // the largest overlap is first: the two oxygens

// The atoms within 2 Å of the first oxygen: the oxygen, its two hydrogens and the other oxygen.
let ids: Vec<_> = waters.atoms().map(|atom| atom.id()).collect();
let grid = Grid::new(&pushed);
assert_eq!(grid.within(pushed.position(ids[1]), 2.0).count(), 4);

// After superposition, the RMSD between two copies of one shape is zero.
let elsewhere = bonded.moved(&Rigid::rotation(Direction::Y, Angle::from_degrees(100.0))).unwrap();
assert!(elsewhere.rmsd(&bonded).unwrap() > 1.0);
let fit = elsewhere.superposition_onto(&bonded).unwrap();
assert!(fit.rmsd < 1e-9);
```

### Energy and quantum mechanics

`mm-sim` needs every hydrogen as an atom with a position (`mm_space::AllAtom`). `mm_space::add_hydrogens` adds them.

Add hydrogens to a molecule, minimise its energy, and run molecular dynamics (`mm-space`, `mm-sim`):

```rust
use mm_sim::{Limits, Potential, Simulation, Uff, minimise};
use mm_space::{AllAtom, Conformer, Point3, Positions, add_hydrogens};

// The three heavy atoms of ethanol. SMILES gives hydrogen counts but no hydrogen positions.
let ethanol = mm_parse::smiles::molecule("CCO").unwrap();
let points = [[-1.27, 0.25, 0.0], [0.0, -0.57, 0.0], [1.14, 0.29, 0.0]];
let positions = Positions::from_points(points.map(Point3::from)).unwrap();
let conformer = Conformer::new(&ethanol, &positions).unwrap();

// A force field needs every hydrogen as an atom. The type `AllAtom` enforces this.
assert!(AllAtom::new(conformer).is_err());
let ethanol = add_hydrogens(conformer).unwrap();
assert_eq!(ethanol.molecule().len(), 9);

// The Universal Force Field assigns a type to each atom, or returns the atoms that have no type.
let mut uff = Uff::assign(ethanol.all_atom()).unwrap();
assert_eq!(uff.types().values()[..3], ["C_3", "C_3", "O_3"]);
let rough = uff.terms(ethanol.positions().as_slice());
println!("{:.1} kcal/mol, {:.1} of it in angles", rough.total(), rough.angles);

// Minimise the energy until the forces are below the tolerance.
let settled = minimise(&mut uff, ethanol.positions(), Limits::default()).unwrap();
assert!(settled.converged && settled.energy < rough.total());

// Run 0.1 ps of molecular dynamics at 300 K, with a time step of 0.5 fs.
let start = ethanol.all_atom().with_positions(&settled.positions).unwrap();
let mut simulation = Simulation::new(&mut uff, start).unwrap();
simulation.heat(300.0, 42);
let energy = simulation.total_energy();
simulation.run(200, 0.5).unwrap();
assert!((simulation.total_energy() - energy).abs() < 0.1);

// Check that the result is finite and is still a valid conformer of the molecule.
let now = simulation.positions().unwrap();
assert!(Conformer::new(ethanol.molecule(), &now).is_ok());
```

Each part of a simulation is a trait, so you can replace it: the minimisation method (`Minimiser`), the integrator (`Integrator`), the pair terms (`PairTerm`) and the neighbour list (`Neighbours`). Use a neighbour list with a cutoff, a different minimiser and a thermostat (`mm-sim`):

```rust
use mm_sim::{
    Cutoff, Exclusions, Langevin, Limits, Simulation, SteepestDescent, Uff, VerletList, minimise_with,
};
use mm_space::{Conformer, add_hydrogens};

let decane = mm_parse::smiles::molecule("CCCCCCCCCC").unwrap();
let guess = mm_layout::layout(&decane).to_3d_guess().unwrap();
let decane = add_hydrogens(Conformer::new(&decane, &guess).unwrap()).unwrap();

// The list has a van der Waals term only for the pairs within 10 Å. The terms
// decrease to zero between 8 Å and 10 Å. The list updates as the atoms move.
let list = VerletList::new(Exclusions::of(decane.molecule()), Cutoff::new(8.0, 10.0).unwrap());
let mut uff = Uff::assign_over(decane.all_atom(), list).unwrap();

// Minimise by steepest descent. The default method is FIRE.
let limits = Limits { steps: 5000, ..Limits::default() };
let settled = minimise_with(SteepestDescent::new(), &mut uff, decane.positions(), limits).unwrap();

// Run dynamics at a constant temperature of 300 K, with a friction of 0.01 per fs.
let start = decane.all_atom().with_positions(&settled.positions).unwrap();
let thermostat = Langevin::new(300.0, 0.01, 42);
let mut simulation = Simulation::with(thermostat, &mut uff, start).unwrap();
simulation.run(200, 0.5).unwrap();
assert!(simulation.temperature() > 0.0);
```

Calculate the potential and the field of the partial charges, and compare them with Hartree–Fock (`mm-sim`, `mm-qm`):

```rust
use mm_qm::{E_ANGSTROM_IN_DEBYE, HARTREE_IN_KCAL_PER_MOL, HfOptions, System, calculate};
use mm_sim::{Contacts, Coulomb, Limits, PairTerm, PointCharges, Potential, Uff, minimise};
use mm_space::{Conformer, Point3, Positions, Vec3, add_hydrogens};

// Water: an oxygen at the origin. `add_hydrogens` places the two hydrogens.
let water = mm_parse::smiles::molecule("O").unwrap();
let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();

// The Gasteiger partial charges, and the field that they make.
let charges = PointCharges::gasteiger(water.all_atom());
let oxygen = water.molecule().atoms().next().unwrap().id();
assert!(charges.charge(oxygen) < -0.4 && charges.total().abs() < 1e-9);
// At 3 Å behind the oxygen, against the direction of the dipole, the potential
// is negative and the field points along the dipole.
let away = Vec3::from(charges.dipole().direction().unwrap());
let behind = Point3::ORIGIN - away * 3.0;
assert!(charges.potential_at(behind) < 0.0); // kcal/mol for one unit of charge
assert!(charges.field_at(behind).dot(away) > 0.0);

// Hartree–Fock does not use the bonds. It uses only the positions of the nuclei
// and the number of electrons.
let system = System::new(water.all_atom()).unwrap();
let calculated = calculate(system, &HfOptions::default()).unwrap();
assert!((calculated.energy() - -74.96).abs() < 0.01); // hartree
let found = calculated.hartree_fock;
// A closed-shell molecule has the same orbitals for the two spins.
let orbitals = found.orbitals(mm_qm::Spin::Alpha);
assert_eq!((orbitals.occupied, orbitals.energies.len()), (5, 7));
println!("{:.2} D", found.dipole().length() * E_ANGSTROM_IN_DEBYE);
// The Hartree–Fock potential has the same sign at that point.
assert!(found.potential_at(behind) * HARTREE_IN_KCAL_PER_MOL < 0.0);
// The Mulliken charges can replace the Gasteiger charges.
let mulliken = PointCharges::new(water.all_atom(), found.mulliken_charges());
assert!(mulliken.charge(oxygen) < -0.3);

// The Coulomb energy of the charges is a potential. Add it to the force field.
let glycine = mm_parse::smiles::molecule("[NH3+]CC(=O)[O-]").unwrap();
let points = [[-1.9, 0.3, 0.0], [-0.6, -0.5, 0.0], [0.6, 0.4, 0.0], [0.5, 1.6, 0.0], [1.7, -0.2, 0.0]];
let positions = Positions::from_points(points.map(Point3::from)).unwrap();
let glycine = add_hydrogens(Conformer::new(&glycine, &positions).unwrap()).unwrap();
let mut uff = Uff::assign(glycine.all_atom()).unwrap();
// A pair term has the charges. A neighbour list selects the pairs.
let charges = PointCharges::gasteiger(glycine.all_atom());
let mut coulomb = Coulomb::new(&charges).over(Contacts::All.pairs(glycine.all_atom()));
assert!(coulomb.energy(glycine.positions().as_slice()).unwrap() < 0.0); // the two charged ends attract
let settled = minimise((&mut uff, &mut coulomb), glycine.positions(), Limits::default()).unwrap();
assert!(Conformer::new(glycine.molecule(), &settled.positions).is_ok());
```

Calculate the electron density and an orbital in a larger basis set, make the surface of the density, and write a cube file (`mm-qm`, `mm-space`):

```rust
use mm_qm::{HfOptions, IncludedBasis, Spin, System, calculate, write_cube};
use mm_space::{Conformer, Lattice, Point3, Positions, Volume, add_hydrogens, isosurface};

let water = mm_parse::smiles::molecule("O").unwrap();
let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();

// 6-31G* has d functions on the oxygen. `BasisTable::parse` reads another
// basis set from a table of the Basis Set Exchange, and `.into()` makes it the
// basis of the options too.
let options = HfOptions { basis: IncludedBasis::Pople631gStar.into(), ..HfOptions::default() };
let found = calculate(System::new(water.all_atom()).unwrap(), &options).unwrap().hartree_fock;
assert!((found.energy - -76.01).abs() < 0.01); // hartree
assert_eq!(found.orbitals(Spin::Alpha).energies.len(), 19);

// A lattice of points 0.25 Å apart, to 3 Å from the atoms.
let atoms = water.positions().as_slice().iter().copied();
let lattice = Lattice::around(atoms, 3.0, 0.25).unwrap();
// The electron density at each point, in electrons per cubic bohr.
let density = Volume::of(lattice, |point| found.density_at(point));
assert_eq!(density.values().len(), lattice.len());
// The highest occupied orbital. Its sign differs on the two sides of the
// plane of the molecule.
let homo = found.orbitals(Spin::Alpha).occupied - 1;
let orbital = Volume::of(lattice, |point| found.orbital_at(Spin::Alpha, homo, point).unwrap());
assert!(orbital.values().iter().any(|&value| value > 0.1));
assert!(orbital.values().iter().any(|&value| value < -0.1));

// The surface where the density is 0.002 electrons per cubic bohr, as
// triangles. `Mesh::write_obj` writes it to a file in the OBJ format.
let surface = isosurface(&density, 0.002).unwrap();
assert!(surface.triangles().len() > 1000);

// A cube file of the density. `std::fs::File` is the usual destination.
let mut file = Vec::new();
write_cube(&mut file, "water", found.system(), lattice, |point| found.density_at(point)).unwrap();
assert!(file.starts_with(b"water\n"));
```

### Biomolecules

`mm-bio` recognises peptides, nucleic acids, sugars and lipids, and builds peptides and nucleic acids from a sequence. Its crate docs list what it recognises.

Classify a molecule and get its sequence (`mm-bio`):

```rust
use mm_bio::{Classification, classify, sequence::CodonTable};

let read = |s| mm_parse::smiles::molecule(s).unwrap();

// Gly-Ala-Val, written from each end.
for gly_ala_val in [
    "NCC(=O)N[C@@H](C)C(=O)N[C@@H](C(C)C)C(=O)O",
    "OC(=O)[C@H](C(C)C)NC(=O)[C@H](C)NC(=O)CN",
] {
    let Classification::Peptide(peptide) = classify(&read(gly_ala_val)).unwrap() else {
        panic!("not a peptide");
    };
    assert_eq!(peptide.sequence(), "GAV");
}

// Parse a DNA sequence, and translate it with the standard genetic code.
let dna: mm_bio::sequence::NucleicSequence = "ATGGCCTAA".parse().unwrap();
assert_eq!(dna.to_rna().to_string(), "AUGGCCUAA");
let read = dna.translate(&CodonTable::STANDARD);
assert_eq!(read, "MA*");
assert_eq!(read.protein(), "MA"); // an AminoSequence, up to the stop codon
```

Build the molecule for a sequence. The input is typed: each residue is an amino acid or a variant, and the ends are capped or joined into a ring. Each end has its own cap type. The result includes the chain, so atoms can be found by name immediately (`mm-bio`):

```rust
use mm_bio::AminoAcid::{Ala, Gly};
use mm_bio::build::{self, Ends, NucleicOptions, PeptideOptions};
use mm_bio::sequence::{AminoSequence, NucleicSequence};
use mm_bio::{AminoAtom, CCap, NCap, NucleotideAtom, Variant, peptides};

// Acetyl-Gly-phosphoSer-Ala amide.
let residues = [Gly.into(), Variant::Phosphoserine.into(), Ala.into()];
let options = PeptideOptions {
    ends: Ends::Linear { n_cap: Some(NCap::Acetyl), c_cap: Some(CCap::Amide) },
    ..PeptideOptions::default()
};
let built = build::peptide(&residues, options).unwrap();
let oxygen = built.chain.atom(2, AminoAtom::OG).unwrap();
assert_eq!(built.molecule.atom(oxygen).degree(), 2); // the serine oxygen, which now carries the phosphate
assert_eq!(peptides(&built.molecule).unwrap()[0], built.chain); // recognition gives the chain that was built

// Parse a sequence from text and build its monomers. An X has no monomer,
// so `monomers` fails for a sequence that contains an X.
let read: AminoSequence = "GSA".parse().unwrap();
let plain = build::peptide(&read.monomers().unwrap(), PeptideOptions::default()).unwrap();
assert_eq!(plain.chain.sequence(), read);
assert!("GXA".parse::<AminoSequence>().unwrap().monomers().is_err());

// DNA, with the stereochemistry of the sugars.
let dna: NucleicSequence = "GATTACA".parse().unwrap();
let strand = build::nucleic_acid(&dna, NucleicOptions::default()).unwrap();
assert_eq!(strand.chain.sequence(), dna);
assert!(strand.chain.atom(2, NucleotideAtom::P).is_some());
```

Inspect each residue: its variant, its ends and its side chain (`mm-bio`):

```rust
use mm_bio::{AminoAcid, CCap, End, NCap, SideChain, Variant, residues};

let read = |s| mm_parse::smiles::molecule(s).unwrap();

// Acetyl-phosphoserine amide, with the phosphate charged.
let found = residues(&read("CC(=O)N[C@@H](COP(=O)([O-])[O-])C(=O)N")).unwrap();
let serine = &found[0];
assert_eq!(serine.kind, Some(SideChain::Variant(Variant::Phosphoserine)));
assert_eq!(serine.amino_acid(), Some(AminoAcid::Ser));
assert_eq!(serine.side_chain_charge, -2);
assert_eq!((serine.n_end, serine.c_end), (End::Capped(NCap::Acetyl), End::Capped(CCap::Amide)));
assert!(serine.is_modified() && serine.is_capped());

assert!(AminoAcid::Ser.side_chain().is_same_molecule(&read("[CH2]O")));
```

Find atoms by their PDB names and by their position in a chain (`mm-bio`):

```rust
use mm_bio::{AminoAtom, NucleotideAtom, Unit, nucleic_acids, peptides};
use mm_core::Element;

let read = |s| mm_parse::smiles::molecule(s).unwrap();

// Gly-Ser: the side chain oxygen of residue 2.
let mol = read("NCC(=O)N[C@@H](CO)C(=O)O");
let peptide = &peptides(&mol).unwrap()[0];
let oxygen = peptide.atom(2, AminoAtom::OG).unwrap();
assert!(mol.atom(oxygen).is(Element::Oxygen));
assert_eq!(peptide.units[1].atom_name(oxygen), Some(AminoAtom::OG));
assert_eq!(peptide.atom(1, AminoAtom::CB), None); // glycine has no CB

// Adenosine: the amine on the base, and the 5′ oxygen.
let mol = read("Nc1ncnc2c1ncn2C1OC(CO)C(O)C1O");
let rna = &nucleic_acids(&mol).unwrap()[0];
assert_eq!(rna.atom(1, NucleotideAtom::N6).unwrap().index(), 0);
assert!(rna.atom(1, NucleotideAtom::O5Prime).is_some());
```

Find a DNA strand and its sequence (`mm-bio`):

```rust
use mm_bio::{nucleic_acids, sequence::NucleicKind};

// Two deoxyadenosines joined by a phosphate.
let da = "OCC1OC(n2cnc3c(N)ncnc23)CC1O";
let strand = format!("{da}P(=O)(O){da}");
let mol = mm_parse::smiles::molecule(&strand).unwrap();
let found = &nucleic_acids(&mol).unwrap()[0];
assert_eq!(found.kind(), NucleicKind::Dna);
assert_eq!(found.sequence().to_string(), "AA");
```

Classify a sugar and a fatty acid, and find the functional groups of another molecule (`mm-bio`, `mm-algo`):

```rust
use mm_algo::{Degree, GroupKind, functional_groups};
use mm_bio::{Classification, Lipid, classify};

let read = |s| mm_parse::smiles::molecule(s).unwrap();

// Sucrose: glucose and fructose joined at their anomeric carbons.
let sucrose =
    read("C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O[C@]2([C@H]([C@@H]([C@H](O2)CO)O)O)CO)O)O)O)O");
let Classification::Saccharide(sugar) = classify(&sucrose).unwrap() else {
    panic!("not a sugar");
};
let names: Vec<String> = sugar.units.iter().map(|unit| unit.name()).collect();
assert_eq!(names, ["α-D-glucopyranose", "β-D-fructofuranose"]);
assert_eq!((sugar.links[0].from, sugar.links[0].to, sugar.links[0].position), (0, 1, 2));

let Classification::Lipid(Lipid::FattyAcid(oleic)) = classify(&read(r"CCCCCCCC/C=C\CCCCCCCC(=O)O")).unwrap()
else {
    panic!("not a fatty acid");
};
assert_eq!(oleic.name(), Some("oleic acid"));
assert_eq!(oleic.shorthand(), "18:1 (9Z)");

// Isopropanol is not a biomolecule, but it has a functional group.
let isopropanol = read("CC(C)O");
assert_eq!(classify(&isopropanol).unwrap(), Classification::Other);
let groups = functional_groups(&isopropanol);
assert_eq!(groups[0].kind, GroupKind::Alcohol(Degree::Secondary));
```

### Reactivity

`mm-react` finds the atoms that are likely nucleophiles and electrophiles, the acids and bases, the leaving groups and the roles of a reagent. Its crate docs describe the method, how it is tested, and its known errors.

Find the atoms where a molecule is likely to react (`mm-react`, `mm-algo`):

```rust
use mm_algo::{Cost, partial_charges, pi_systems};
use mm_react::{Reactant, Role, SiteKind, reactive_sites};

let read = |s| mm_parse::smiles::molecule(s).unwrap();

// Acrylamide, C=C–C(=O)–N. A thiol adds at the far carbon of the double
// bond. The oxygen, not the nitrogen, is the strongest nucleophile.
let acrylamide = read("C=CC(=O)N");
let sites = reactive_sites(&Reactant::new(&acrylamide));
let electrophile = sites.strongest(Role::Electrophile).unwrap();
assert_eq!((electrophile.atom.index(), electrophile.kind), (0, SiteKind::ConjugateAcceptor));
assert_eq!(sites.strongest(Role::Nucleophile).unwrap().atom.index(), 3);
// Nucleophiles and electrophiles have different score scales, so they are
// in separate lists.
assert_eq!((sites.nucleophiles.len(), sites.electrophiles.len()), (2, 1));

// The scores use the Gasteiger partial charges, which come from the σ bonds,
let charges = partial_charges(&acrylamide);
assert!(charges.values()[2] > 0.2 && charges.values()[3] < -0.2);

// and Hückel's method for the π electrons. It gives the cost to the π system
// of a new bond at each atom. A lower cost means a more reactive atom.
let pi = pi_systems(&acrylamide);
let ids: Vec<_> = acrylamide.atoms().map(|atom| atom.id()).collect();
let taking = |atom: usize| pi.nucleophile_cost(ids[atom]).energy().unwrap();
assert!(taking(0) < taking(2) && taking(2) < taking(1));
// The nitrogen cannot accept a pair, because its lone pair is in the π system.
assert_eq!(pi.nucleophile_cost(ids[4]), Cost::NotPossible);
assert!(pi.pair_delocalisation(ids[4]).energy().unwrap() > 0.5);

// The localisation energy of benzene is 2.536 β, the value that Wheland gives.
let benzene = read("c1ccccc1");
let ring = &pi_systems(&benzene)[0];
assert_eq!((ring.electrons, ring.homo.map(f64::round)), (6, Some(1.0)));
assert_eq!(ring.atoms[0].electrophile_cost().energy().map(|cost| (cost * 1e3).round()), Some(2536.0));
```

Find the acids, the leaving groups and the roles of a reagent (`mm-react`):

```rust
use mm_react::{
    AcidClass, AlkeneSubstitution, KnownReagent, LeavingGroupKind, Reactant, ReagentRole,
    Strength, acidity, leaving_groups, reagent,
};

let read = |s| mm_parse::smiles::molecule(s).unwrap();

// 3-Bromobutanoic acid. The strongest acid is the O–H of the carboxylic acid.
let acid = read("CC(Br)CC(=O)O");
let reactant = Reactant::new(&acid);
let strongest = *acidity(&reactant).strongest_acid().unwrap();
assert_eq!((strongest.atom().index(), strongest.class()), (6, AcidClass::CarboxylicAcid));
assert!((strongest.pka().value() - 4.8).abs() < 0.1);

// The bromide can leave from C2. An elimination toward C1 or C3 gives a
// monosubstituted or a 1,2-disubstituted alkene.
let groups = leaving_groups(&reactant);
assert_eq!(groups[0].kind, LeavingGroupKind::Bromide);
let alkenes: Vec<_> = groups[0].beta.iter().map(|beta| beta.alkene).collect();
assert_eq!(alkenes, [AlkeneSubstitution::Mono, AlkeneSubstitution::Vicinal]);

// Potassium tert-butoxide is a strong, bulky base. The potassium ion is a
// spectator.
let found = reagent(&read("CC(C)(C)[O-].[K+]"));
assert_eq!(found.known(), Some(KnownReagent::PotassiumTertButoxide));
assert_eq!(found.roles(), [ReagentRole::Base { strength: Strength::Strong, bulky: true }]);
assert_eq!(found.spectators().len(), 1);
```

### Reactions

`mm-rxn` has three types. A `Reaction` is a record of one reaction, read from a reaction SMILES. A `ReactionQuery` is a pattern to find in reactions, and a `Transform` is a rule that makes products from molecules. Both are read from a reaction SMARTS. `docs/reactions.md` has the design.

Read a reaction, find its centre, and search in it (`mm-rxn`):

```rust
use mm_rxn::{MapNumber, Reaction, ReactionQuery, ReactionTarget};

// The atom maps (:1, :2) say which reactant atom becomes which product atom.
let reaction = Reaction::parse("[CH3:1][CH2:2]O.Br>>[CH3:1][CH2:2]Br.O").unwrap();
assert_eq!(reaction.reactants().len(), 2);
// The key is the same for every way to write the reaction.
assert_eq!(reaction.key(), "Br.CCO>>CCBr.O");
// The reaction changes the carbon with the atom map 2.
assert_eq!(reaction.centre().atoms(), [MapNumber::new(2).unwrap()]);

// The class :1 is on both sides of the pattern, so the alcohol carbon and
// the bromide carbon must be the same atom of the reaction.
let query = ReactionQuery::parse("[C:1][OH]>>[C:1]Br").unwrap();
assert!(query.has_match(&ReactionTarget::new(&reaction)));
let other = ReactionQuery::parse("[CH3:1]>>[C:1]Br").unwrap();
assert!(!other.has_match(&ReactionTarget::new(&reaction)));
```

Run a transform, and find a route to a molecule (`mm-rxn`):

```rust
use mm_parse::smiles;
use mm_rxn::{RouteOptions, Stock, Transform, TransformSet, routes};

let read = |input: &str| smiles::molecule(input).unwrap();

// An amide from an acid and an amine. The rules are those of RDKit.
let amide = Transform::parse("[C:1](=[O:2])[OH].[NX3;H2,H1;!$(NC=O):3]>>[C:1](=[O:2])[N:3]").unwrap();
let (acid, amine) = (read("CC(=O)O"), read("NCc1ccccc1"));
let outcomes: Vec<_> = amide.run(&[&acid, &amine]).unwrap().collect();
assert_eq!(outcomes.len(), 1);
assert_eq!(outcomes[0].reaction().products()[0].canonical_smiles(), "CC(=O)NCc1ccccc1");
// Each outcome is a reaction with atom maps, so it has a centre.
assert_eq!(outcomes[0].reaction().centre().atoms().len(), 2);

// The transform, reversed, finds how to make a molecule from a stock.
let transforms = TransformSet::forward(&[amide]).unwrap();
let stock = Stock::from_molecules(&[acid, amine]);
let target = read("CC(=O)NCc1ccccc1");
let found = routes(&target, &transforms, &stock, RouteOptions::default());
assert_eq!(found.len(), 1);
assert_eq!(found[0].reactions().len(), 1);
```

Predict the products of a flask, and the share of each (`mm-predict`):

```rust
use mm_parse::smiles;
use mm_predict::{Flask, PredictOptions, RuleSet, predict};

let read = |input: &str| smiles::molecule(input).unwrap();

// An acid and a diamine, with EDC as the coupling agent. The primary
// amine on the CH2 is less hindered than the one on the CH, so it reacts
// faster.
let (diamine, acid, edc) = (read("NCC(C)N"), read("CC(=O)O"), read("CCN=C=NCCCN(C)C"));
let flask = Flask::new([&diamine, &acid], [&edc]);
let found = predict(&flask, RuleSet::standard(), PredictOptions::default()).predictions;
assert_eq!(found.len(), 2);
assert_eq!(found[0].rule, "amide coupling");
assert_eq!(found[0].reaction.products()[0].canonical_smiles(), "CC(=O)NCC(C)N");
assert!(found[0].share.value() > 0.8);
// Each term of the score names its factor. The amine on the CH gets a
// negative term for steric hindrance.
assert!(found[1].terms.iter().any(|term| term.factor.name() == "steric hindrance" && term.value < -0.5));

// A rule runs only if the reagents have the roles that it needs. NaBH4
// reduces the ketone. It does not reduce the ester.
let keto_ester = read("CCOC(=O)CCC(C)=O");
let borohydride = read("[BH4-].[Na+]");
let flask = Flask::new([&keto_ester], [&borohydride]);
let found = predict(&flask, RuleSet::standard(), PredictOptions::default()).predictions;
assert_eq!(found.len(), 1);
assert_eq!(found[0].reaction.products()[0].canonical_smiles(), "CCOC(=O)CCC(C)O");

// NaBH4 among the molecules, not the reagents: the reduction does not run,
// and the result says which molecule is the missing reagent.
let flask = Flask::new([&keto_ester, &borohydride], []);
let predicted = predict(&flask, RuleSet::standard(), PredictOptions::default());
assert!(predicted.predictions.is_empty());
let reduction = predicted.unmet.iter().find(|unmet| unmet.rule == "carbonyl reduction").unwrap();
assert_eq!(reduction.as_reagents, [1]);
```

`Predicted::claim` gives the first product only if its share is at least `Share::AMBIGUOUS` (0.6) and its probability at least `Probability::LEAST_CLAIM` (0.7). An inorganic reaction needs only the share. An uncertain flask gives no claim, because no prediction is better than a wrong one. The CLI then prints the reason, such as "ambiguous, so no claim". On 4000 USPTO reactions that were not used to write the rules (`crates/predict/tests/data/uspto_heldout.tsv`), the rules make a claim for 1288 reactions, and 1026 of these claims are right (precision 0.797). `Predicted::probability` gives the probability that a product is the recorded product of a patent reaction, and `Competition::unlisted` gives the probability of a product that no rule lists. The two are not yields. `docs/validation.md` records each measurement and each change that was rejected because it lowered the precision.

```rust
use mm_predict::{Flask, PredictOptions, RuleSet, predict};

let read = |input: &str| mm_parse::smiles::molecule(input).unwrap();
// Two positions of 4-methoxyacetanilide have nearly equal shares.
let molecules = [read("COc1ccc(NC(C)=O)cc1"), read("O[N+](=O)[O-]")];
let reagents = [read("OS(=O)(=O)O")];
let found = predict(&Flask::new(&molecules, &reagents), RuleSet::standard(), PredictOptions::default());
assert!(found.first_product().is_some());
assert!(found.claim().is_none());
```

Inorganic reactions give a balanced equation, with the state of each species. They use standard reduction potentials and solubility products, and a reaction that is not favourable gives no prediction:

```rust
use mm_parse::smiles;
use mm_predict::{Condition, Flask, PredictOptions, RuleSet, predict};

let read = |input: &str| smiles::molecule(input).unwrap();
let first = |flask: &Flask| {
    let found = predict(flask, RuleSet::standard(), PredictOptions::default()).predictions;
    found.first().map(|prediction| (prediction.rule, prediction.equation_text()))
};

// A metal and an acid. Zinc is above hydrogen in the activity series, and
// copper is below it.
let (zinc, copper, acid) = (read("[Zn]"), read("[Cu]"), read("Cl"));
assert_eq!(
    first(&Flask::new([&zinc, &acid], [])),
    Some(("metal and acid", "[Zn](s) + 2 Cl -> [Zn+2](aq) + 2 [Cl-](aq) + [H][H](g)".to_owned()))
);
assert_eq!(first(&Flask::new([&copper, &acid], [])), None);

// Two soluble salts give an insoluble salt. The other ions stay in the water.
let (lead_nitrate, iodide) = (read("[Pb+2].[O-][N+](=O)[O-].[O-][N+](=O)[O-]"), read("[K+].[I-]"));
let (rule, equation) = first(&Flask::new([&lead_nitrate, &iodide], [])).unwrap();
assert_eq!(rule, "precipitation");
assert!(equation.ends_with("-> [I-].[I-].[Pb+2](s) + 2 [O-][N+]([O-])=O(aq) + 2 [K+](aq)"), "{equation}");

// A combustion needs ignition.
let (propane, oxygen) = (read("CCC"), read("O=O"));
let flask = Flask::new([&propane, &oxygen], []);
assert_eq!(first(&flask), None);
let (rule, equation) = first(&flask.meeting([Condition::Ignition])).unwrap();
assert_eq!((rule, equation.as_str()), ("combustion", "CCC(g) + 5 O=O(g) -> 3 O=C=O(g) + 4 O(l)"));
```

Two predictions compete if they use a common molecule of the flask, and a share is a fraction inside one competition. `course` follows a flask with amounts through rounds of predictions until nothing more reacts. In each round, the predictions of a competition divide the material by their shares and run until one reactant is used up:

```rust
use mm_parse::smiles;
use mm_predict::{Amount, CourseOptions, Mixture, RuleSet, course};

let read = |input: &str| smiles::molecule(input).unwrap();
// 1 mol of zinc, 1 mol of copper(II) sulfate and 2 mol of silver nitrate.
let mixture = Mixture {
    contents: vec![
        (read("[Zn]"), Amount::ONE),
        (read("[Cu+2].[O-]S(=O)(=O)[O-]"), Amount::ONE),
        (read("[Ag+].[O-][N+](=O)[O-]"), Amount::new(2.0).unwrap()),
    ],
    ..Mixture::default()
};
let found = course(&mixture, RuleSet::standard(), CourseOptions::default());
// Round 1: the zinc reduces the silver ions (share 0.86) and the copper
// ions (0.14) until it is used up. Round 2: the copper that formed reduces
// the silver ions that remain.
assert_eq!(found.rounds.len(), 2);
assert!(found.complete);
let amount = |input: &str| {
    let molecule = read(input);
    found.contents.iter()
        .find(|content| content.molecule.is_same_molecule(&molecule))
        .map_or(0.0, |content| content.amount.value())
};
assert!((amount("[Ag]") - 2.0).abs() < 1e-9);
assert!((amount("[Cu+2]") - 1.0).abs() < 1e-9);
assert!((amount("[Zn+2]") - 1.0).abs() < 1e-9);
assert_eq!(amount("[Zn]"), 0.0);
assert_eq!(amount("[Ag+]"), 0.0);
```

### Drawing

`mm-layout` computes 2D coordinates and `mm-draw` draws them. `mm-draw` also draws a conformer in 3D.

Draw a molecule: calculate a 2D layout, then draw the layout. A layout is the molecule with a 2D point for each atom. A layout from other coordinates draws in the same way:

```rust
let mol = mm_parse::smiles::molecule("CC(=O)Oc1ccccc1C(=O)O").unwrap(); // aspirin
let layout = mm_layout::layout(&mol);
let image: String = mm_draw::svg(&layout);
assert!(image.starts_with("<svg"));
let in_text: String = mm_draw::text(&layout);

// The layout borrows the molecule. `into_coordinates` keeps the coordinates
// without the molecule, and `for_molecule` makes a layout from them again.
let coordinates = layout.into_coordinates();
let layout = coordinates.for_molecule(&mol).unwrap();
assert_eq!(mm_draw::svg(&layout), image);
```

Draw a conformer in 3D as balls and sticks. The view is along the z axis, so rotate the conformer first (`mm-draw`, `mm-space`):

```rust
use mm_draw::{ModelStyle, Paint, Rgb};
use mm_space::{Conformer, Point3, Positions, WATER, add_hydrogens, surface};

let ethanol = mm_parse::smiles::molecule("CCO").unwrap();
let points = [[-1.27, 0.25, 0.0], [0.0, -0.57, 0.0], [1.14, 0.29, 0.0]];
let positions = Positions::from_points(points.map(Point3::from)).unwrap();
let ethanol = add_hydrogens(Conformer::new(&ethanol, &positions).unwrap()).unwrap();

// `broadside` puts the longest axis of the shape along x and the shortest
// axis along z, towards the viewer.
let shape = ethanol.all_atom();
let facing = shape.moved(&shape.broadside()).unwrap();
let conformer = facing.conformer();
let image: String = mm_draw::model(conformer);
assert_eq!(image.matches("<circle").count(), 9);

// Coloured by charge: red where negative, blue where positive.
let charges = mm_algo::partial_charges(shape.molecule());
let colours = charges.values().iter().map(|&q| Rgb::of_charge(q, 0.5)).collect();
let style = ModelStyle { paint: Paint::Each(colours), ..ModelStyle::default() };
let by_charge = mm_draw::model_with(conformer, &style);
assert_ne!(by_charge, image);

// The solvent-accessible surface for water, as dots. The sum of the dot areas
// is the surface area.
let dots = surface(conformer, WATER, 200);
let area: f64 = dots.iter().map(|dot| dot.area).sum();
assert!((area - 200.0).abs() < 30.0); // Å²
```

## Command line

`mm` gives the main functions of the crates on the command line.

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
$ mm classify 'C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O)O)O)O)O'
kind      monosaccharide
is        α-D-glucopyranose (aldohexose)
```

```console
$ mm classify 'CCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCC/C=C\CCCCCCCC'
kind      phospholipid
is        phosphatidylcholine
chains    palmitic acid, 16:0; oleic acid, 18:1 (9Z)
```

```console
$ mm classify 'OCC(O)CO'
kind      triol
groups    2 primary alcohols, secondary alcohol
```

```console
$ mm react 'CC(Br)CC(=O)O'
nucleophiles
  O#6   0.42  -0.25  hard        lone pair
  O#7   0.16  -0.48  hard        lone pair
electrophiles
  C#2   0.35  +0.02  soft        leaving group
  C#5   0.13  +0.30  hard        carbonyl carbon
acids (pKa)
    4.8  carboxylic acid  O#7
   50.0  alkane C–H  C#1 C#2 C#4
bases (pKa of the conjugate acid)
   -7.8  carboxylic acid C=O  O#6
leaving groups (pKa of the conjugate acid)
   -9.0  bromide  Br#3 on C#2, leaves as written
    β C#1  3 H  monosubstituted alkene  anti-periplanar H present
    β C#4  2 H  vicinal alkene  anti-periplanar H present
carbons of the sites and the leaving groups
  C#2   saturated, secondary, α to a heteroatom
  C#5   heteroatom
```

```console
$ mm react --reagent 'CC(C)(C)[O-].[K+]'
known reagent  potassium tert-butoxide
roles
  base, strong, bulky
spectators  K#6
```

```console
$ mm match '[OX2H][CX4]' 'OCC(O)CO'
3 matches
  O#1 C#2
  O#4 C#3
  O#6 C#5
```

```console
$ mm rxn run '[C:1][OH]>>[C:1]Br' 'OCC(C)O'
CC(O)CBr
CC(Br)CO
$ mm rxn match '[C:1][OH]>>[C:1]Br' '[CH3:1][CH2:2]O.Br>>[CH3:1][CH2:2]Br.O'
1 match
reaction: Br.[CH3:1][CH2:2]O>>[CH3:1][CH2:2]Br.O
changed atoms: :2
$ mm rxn predict 'NCC(C)N' 'CC(=O)O' --reagent 'CCN=C=NCCCN(C)C'
2 predictions
1  0.858  amide coupling  CC(=O)NCC(C)N.O
     score +3.10: nucleophile -0.90, steric hindrance +0.00, reference rate +4.00
     probability 0.75
2  0.142  amide coupling  CC(=O)NC(C)CN.O
     score +2.32: nucleophile -0.90, steric hindrance -0.78, reference rate +4.00
     probability 0.13
a product that no rule lists: probability 0.12
$ mm rxn predict '[Zn]' '[Cu+2].[O-]S(=O)(=O)[O-]'
1 prediction
1  1.000  metal displacement  [Zn+2].[Cu].[O-]S([O-])(=O)=O
     score +5.86: cell potential +1.86, surface reaction +4.00
     equation: [Zn](s) + [Cu+2].[O-]S([O-])(=O)=O(aq) -> [Zn+2](aq) + [Cu](s) + [O-]S([O-])(=O)=O(aq)
$ mm rxn predict '[Cu]' 'Cl'
no predictions
$ mm rxn course '[Na+].[OH-]' 2:Cl
1 round

round 1
1  1.000  neutralisation  extent 1.000
     equation: [OH-](aq) + Cl -> [Cl-](aq) + O(l)

at the end:
1.000  Cl
1.000  O  liquid
1.000  [Cl-]  aqueous
1.000  [Na+]  aqueous
$ mm rxn route 'CC(=O)NCC' --stock stock.smi --transform '[C:1](=[O:2])[OH].[NX3:3]>>[C:1](=[O:2])[N:3]'
1 route

route 1 (1 reactions)
CCNC(C)=O  (made by CC(=O)O.CCN>>CCNC(C)=O)
  CC(=O)O  (in stock)
  CCN  (in stock)
```

```console
$ mm descriptors 'CC(=O)Oc1ccccc1C(=O)O aspirin'
molecular_weight           180.1590
...
hbond_donors               1
hbond_acceptors            3
...
rotatable_bonds            2
tpsa                       63.6000
crippen_log_p              1.3101
...
qed                        0.5501
$ mm descriptors --json 'CCO'
{"molecular_weight":46.069,"exact_mass":46.041864812,...}
```

```console
$ mm standardise 'CN(=O)=O'
C[N+]([O-])=O
$ mm standardise --parent super --steps '[Na+].[O-]c1ccccn1'
input              [Na+].[O-]c1ccccn1
disconnect_metals  [Na+].[O-]c1ccccn1
normalise          [Na+].[O-]c1ccccn1
reionise           [Na+].[O-]c1ccccn1
largest_fragment   [O-]c1ccccn1
uncharge           Oc1ccccn1
cleanup            Oc1ccccn1
super_parent       O=c1cccc[nH]1
$ mm tautomers 'Oc1ccccn1'
102  O=c1cccc[nH]1
100  Oc1ccccn1
  6  O=C1CC=CC=N1
$ mm protonate --sites 'NCC(=O)O glycine'
[NH3+]CC([O-])=O
  N#1   base   9.6  +  0.99  α-amino acid
  O#5   acid   2.3  -  1.00  α-amino acid
```

```console
$ mm fragment scaffold 'CC(=O)Nc1ccc(O)cc1'
c1ccccc1
$ mm fragment scaffold --generic 'Cc1ccc(cc1)C(=O)NCc1ccncc1'
CC(CCC1CCCCC1)C1CCCCC1
$ mm fragment cut --core 'c1cncnc1' 'BrCCc1cncnc1C(=O)O'
side chains  [1*]CCBr.[2*]C(=O)O
core         [1*]c1cncnc1[2*]
$ mm fragment recap 'C1CC1Oc1ccccc1-c1ncc(OC)cc1'
*C1CC1
*c1ccc(cn1)OC
*c1ccccc1*
$ mm fragment brics 'CCCOCc1cc(c2ncccc2)ccc1'
[14*]c1ccccn1
[16*]c1cccc([16*])c1
[3*]O[3*]
[4*]CCC
[4*]C[8*]
$ mm fragment rgroups --core '[1*]c1ccnc([2*])c1' 'Cc1ccnc(O)c1' 'CCc1ccncc1' 'CCO'
core  [1*]c1ccnc([2*])c1

molecule      R1      R2
Cc1ccnc(O)c1  [1*]C   [2*]O
CCc1ccncc1    [1*]CC  [2*H]
CCO           -       -
```

```console
$ mm fingerprint 'CCO' morgan --radius 2 --explain
80: radius 0 at C#2: C#2
222: radius 1 at O#3: C#2 O#3
294: radius 1 at C#1: C#1 C#2
807: radius 0 at O#3: O#3
1057: radius 0 at C#1: C#1
1410: radius 1 at C#2: C#1 C#2 O#3
```

`mm similar` and `mm cluster` read a file of molecules (`.smi` or `.sdf`): the most similar to a query, the Butina clusters, or a diverse selection:

```console
$ mm similar 'CC(=O)Oc1ccccc1C(=O)O' drugs.smi --best 5
$ mm cluster drugs.sdf --distance 0.6
$ mm cluster drugs.sdf --pick 20
```

```console
$ mm locate 'NCC(=O)N[C@@H](CO)C(=O)O' S2.OG 1.CA
S2.OG     O#8
1.CA      C#2
$ mm locate 'Cn1cnc2c1c(=O)n(C)c(=O)n2C' N7 purine.C8
N7         N#2
purine.C8  C#3
```

```console
$ mm draw 'Cn1cnc2c1c(=O)n(C)c(=O)n2C' -o caffeine.svg
```

`mm convert` reads and writes SMILES (a `.smi` file with one molecule on each line), Molfile, SDF and XYZ files. With `--3d`, it calculates 3D positions for a molecule that has none, and minimises them with UFF. An XYZ file has no bonds, so `mm convert` guesses them from the distances. `--charge` sets the total charge:

```console
$ mm convert caffeine.smi -o caffeine.sdf --3d
$ mm convert water.xyz -o water.mol
```

`mm minimise` moves the atoms of a molecule to a local minimum of its energy, and `-o` writes the result. The energy is that of UFF or, with `--hartree-fock`, the Hartree–Fock energy, with the forces from its analytic gradient:

```console
$ mm minimise 'O water' --hartree-fock -o water.xyz
water
H2O, 3 atoms
start     made with UFF, because the input has no 3D coordinates
method    Hartree–Fock in the STO-3G basis, with the forces from the analytic gradient
before    energy -74.965002 hartree, largest force 17.05 kcal/mol/Å
after     energy -74.965901 hartree, largest force 0.03 kcal/mol/Å, after 43 steps
change    -0.56 kcal/mol; the atom that moved most moved 0.027 Å
written to water.xyz
```

`mm shape` reads a molecule with coordinates, for example a CCD component (<https://files.rcsb.org/ligands/download/ALA.cif>), and prints its 3D properties. With `-o`, it draws the molecule in 3D:

```console
$ mm shape ALA.cif --hartree-fock -o alanine.svg
ALA  ALANINE
C3H7NO2, 13 atoms
size      5.1 × 3.5 × 2.9 Å between the atoms furthest apart each way
surface   241 Å² that water can reach
clashes   none
energy    13.6 kcal/mol by UFF: bonds 6.3, angles 0.0, torsions 1.0, inversions 0.0, van der Waals 6.3
charges   from -0.48 on OXT to +0.32 on C, by Gasteiger's method; dipole 1.54 D
Hartree–Fock in the STO-3G basis
  energy    -317.678745 hartree after 16 rounds
  orbitals  24 of 37 filled; the highest filled at -0.323 hartree and the lowest empty at +0.318
  charges   from -0.40 on N to +0.33 on C, as Mulliken shares them; dipole 1.98 D
drawn to alanine.svg
```

`--basis` selects a larger basis set. `--density` writes the electron density to a cube file, which molecule viewers draw as a surface. `--surface` writes that surface as triangles in the OBJ format, which most 3D viewers read. `--level` sets the density on the surface:

```console
$ mm shape HOH.cif --hartree-fock --basis '6-31g*' --density water.cube --surface water.obj
HOH  WATER
H2O, 3 atoms
size      1.6 × 0.6 × 0.0 Å between the atoms furthest apart each way
surface   115 Å² that water can reach
clashes   none
energy    0.7 kcal/mol by UFF: bonds 0.6, angles 0.1, torsions 0.0, inversions 0.0, van der Waals 0.0
charges   from -0.41 on O to +0.21 on H1, by Gasteiger's method; dipole 1.14 D
Hartree–Fock in the 6-31G* basis
  energy    -76.009894 hartree after 10 rounds
  orbitals  5 of 19 filled; the highest filled at -0.496 hartree and the lowest empty at +0.209
  charges   from -0.87 on O to +0.44 on H1, as Mulliken shares them; dipole 2.19 D
  density   written to water.cube, in electrons per cubic bohr at 34 × 31 × 39 points 0.2 Å apart
  surface   written to water.obj, 8248 triangles where the density is 0.002 electrons per cubic bohr
```

`--multiplicity` sets the spin multiplicity, for example 3 for triplet O₂. The default is the lowest for the number of electrons. Every multiplicity other than a singlet uses unrestricted Hartree–Fock, and the report then also gives ⟨S²⟩ and the spin populations. `--mp2` adds a line with the MP2 energy and its same-spin and opposite-spin parts. `--mp2` and `--mp2 frozen` leave out the core electrons, and `--mp2 all` correlates all electrons. `--ccsd` adds a line with the energy of the coupled-cluster method with single and double excitations, and `--ccsd-t` adds the perturbative triples correction to it. The two options take `frozen` or `all`, as `--mp2` does. The line also has the T1 diagnostic: a value above about 0.02 for a closed-shell molecule shows that the result is less reliable.

When the output is a terminal, `mm draw` draws text, with the bonds in braille characters. `--format` selects SVG or text:

```console
$ mm draw 'CC(=O)Nc1ccc(O)cc1'
                            H
            ⡠⠔⠊⠒⠤⣀       ⢀⠤⠂N⠐⠤⣀     ⢀⡠⠔⠊⡁O
        ⢀⡠⠔⠉   ⠈⠒⠤⡑⠢⢄⡀⣀⠔⠊⠁      ⠉⠢⢄⡔⠊⢁⡠⠒⠉
        ⡇⢀        ⠈⠑ ⢸             ⢸⠊⠁
        ⡇⢸           ⢸             ⢸
        ⡇⢸           ⢸             ⢸
        ⡇⠘         ⢀ ⢸             ⢸
     ⣀⠤⠒⠑⠢⢄     ⣀⠔⢊⡡⠔⠊             ⠈
  ⠠⠒⠉      ⠉⠢⢄⡀⣈⠤⠒⠁
HO            ⠈
```

## In the browser

`mm-wasm` compiles the crates to one WebAssembly module with a JavaScript API. `describe` takes the same input as `mm` and returns one object with all the properties that the crates calculate. `crates/wasm/js/mini-mol.d.ts` gives the types:

```js
import { load } from "./crates/wasm/js/mini-mol.js";

const mm = await load();
const caffeine = mm.describe("Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine");
caffeine.formula.text;    // "C8H10N4O2"
caffeine.atoms[1].names;  // ["purine.N7"]
caffeine.drawing.svg;     // "<svg ..."

// The standard forms and the tautomers of a molecule, with the rules of RDKit.
const standard = mm.standardise("[Na+].[O-]c1ccccn1");
standard.standardised;    // "O=c1cccc[nH]1", the super parent
standard.steps[4];        // { name: "largest_fragment", smiles: "[O-]c1ccccn1" }
standard.tautomers.list;  // [{ smiles: ..., score: ..., svg: "<svg ..." }, ...]

// The scaffold and the fragments of a molecule, and the R groups of a series.
const parts = mm.fragments("CCCOCc1cc(c2ncccc2)ccc1");
parts.scaffold.smiles;    // "c1ccc(cc1)-c1ccccn1"
parts.brics;              // [{ smiles: "[14*]c1ccccn1", svg: "<svg ..." }, ...]
const table = mm.rGroups("[1*]c1ccnc([2*])c1", ["Cc1ccnc(O)c1", "CCc1ccncc1"]);
table.labels;             // [1, 2]
table.rows[1].groups[1];  // { smiles: "[2*H]", svg: "<svg ..." }, a hydrogen at R2

// A fingerprint with the environments of each bit, and the similarity of
// two molecules for each kind of fingerprint.
const ecfp = mm.fingerprint("CCO", "morgan");
ecfp.bits;                // [80, 222, 294, 807, 1057, 1410]
ecfp.info[0];             // { bit: 80, environments: [{ atoms: [1], bonds: [], centre: 1, radius: 0 }] }
mm.similarity("CCO", "CCN").kinds[0]; // { kind: "morgan", tanimoto: 0.333..., dice: 0.5, tversky: 0.5 }

// The products of a transform, and the matches of a reaction SMARTS in a
// reaction SMILES.
const bromide = mm.transform("[C:1][OH]>>[C:1]Br", ["CCO"]);
bromide.outcomes[0].products[0];  // { smiles: "CCBr", svg: "<svg ..." }
bromide.outcomes[0].reaction;     // "[CH3:1][CH2:2][OH:3]>>[CH3:1][CH2:2]Br"
mm.reactionSearch("[C:1][OH]>>[C:1]Br", "[CH3:1]O.Br>>[CH3:1]Br.O").matches; // 1

// The predicted products of a flask, the highest score first, with the
// terms of each score.
const predicted = mm.predict(["NCC(C)N", "CC(=O)O"], { reagents: ["CCN=C=NCCCN(C)C"] });
predicted.predictions[0].rule;   // "amide coupling"
predicted.predictions[0].share;  // 0.858...
predicted.predictions[0].probability;  // 0.755..., the probability on patent reactions, not a yield
predicted.claimed;                     // true: the share is at least 0.6 and the probability at least 0.7
predicted.competitions[0].unlisted;    // 0.12: the probability of a product that no rule lists
predicted.predictions[0].terms;  // [{ factor: "nucleophile", value: -0.90... }, { factor: "steric hindrance", value: 0 }]

// An inorganic reaction gives a balanced equation, with coefficients and states.
const burned = mm.predict(["CCC", "O=O"], { conditions: ["ignition"] });
burned.predictions[0].equation;     // "CCC(g) + 5 O=O(g) -> 3 O=C=O(g) + 4 O(l)"
burned.predictions[0].products[0];  // { smiles: "O=C=O", coefficient: 3, state: "g", svg: "<svg ..." }
mm.predict(["[Cu]", "Cl"]).predictions.length;  // 0: copper does not react with hydrochloric acid

// The course of a flask with amounts, round by round, and the contents at
// the end. A gas that forms leaves the flask.
const flask = mm.course(["[Zn]", "3:Cl"]);
flask.rounds[0].predictions[0].extent;  // 1
flask.contents[0];                      // { smiles: "[Cl-]", amount: 2, state: "aq", left: false, svg: "<svg ..." }

// The synthesis routes to a target with common named reactions, the
// cheapest first. A step costs 1 − ln(p), for the probability p of its product.
const found = mm.route("CC(=O)NCc1ccccc1", { start: "CC(=O)O", stock: ["NCc1ccccc1"] });
found.routes[0].reactions[0].name; // "amide coupling"
found.routes[0].cost;              // 1.12...

// A molecule with coordinates, from the text of a CCD file: the atom
// positions, the bonds, and the field of the partial charges.
const atp = mm.shape(await (await fetch("https://files.rcsb.org/ligands/download/ATP.cif")).text());
atp.atoms[0];             // { name: "PG", symbol: "P", x: ..., y: ..., z: ..., charge: ..., ... }
atp.field.dots[0];        // { x: ..., y: ..., z: ..., potential: ..., colour: "#..." }

// Relax a molecule from SMILES into 3D. The start is a guess from the 2D
// layout, with all hydrogens added. UFF minimises it in groups of steps.
// The minimisation converges when the largest force on an atom is at most
// `tolerance` kcal/mol/Å (default 0.01). `setTolerance` changes the
// tolerance during the run. UFF has no electrostatic term, so the
// relaxation adds the energy between the Gasteiger partial charges.
// `electrostatics` is "screened" (the default: a relative permittivity of
// 4 × the distance in Å), "vacuum" or "none".
const relaxation = mm.relax("C1CCCCC1 cyclohexane", { tolerance: 0.01, electrostatics: "screened" });
while (relaxation.frame.state === "running") relaxation.step(100);
relaxation.frame.energy;  // kcal/mol, for the chair conformation
relaxation.free();

// Run Hartree–Fock at a UFF geometry, and make the surfaces of its orbitals
// as triangles for WebGL. A molecule with more than 100 Cartesian basis
// functions is refused. An orbital gives two meshes: the positive and the
// negative lobe.
const ethene = mm.orbitals("C=C ethene", { basis: "sto-3g" });
ethene.energy;            // -77.07..., in hartree
const pi = ethene.surface(ethene.occupied - 1, { level: 0.05 });
pi.meshes[0];             // { sign: 1, positions: Float32Array, normals: Float32Array, triangles: Uint32Array }
ethene.surface("density").meshes.length; // 1
// The electrostatic potential at each vertex of the density, in kcal/mol.
ethene.surface("density", { potential: true }).meshes[0].potential; // Float32Array
ethene.free();

// A radical or a triplet uses unrestricted Hartree–Fock. The default
// multiplicity is the lowest: a doublet for an odd number of electrons.
const oxygen = mm.orbitals("O=O oxygen", { multiplicity: 3 });
oxygen.method;            // "unrestricted"
oxygen.spinSquared;       // 2.00...: ⟨S²⟩, the spin contamination is small
oxygen.beta.occupied;     // 7, and oxygen.occupied is 9
oxygen.surface(oxygen.beta.occupied - 1, { spin: "beta" });
oxygen.surface("spin density").meshes.length; // 2: positive and negative
oxygen.free();

// MP2 adds the correlation energy: "frozen" leaves out the core electrons.
const water = mm.orbitals("O water", { basis: "cc-pvdz", mp2: "frozen" });
water.mp2.energy;         // the Hartree–Fock energy plus water.mp2.correlation
water.free();

// CCSD(T) is more accurate and takes more time. `ccsd` gives CCSD only.
const accurate = mm.orbitals("O water", { basis: "cc-pvdz", ccsdT: "frozen" });
accurate.coupledCluster.energy;       // the Hartree–Fock energy plus the correlation energy
accurate.coupledCluster.triples;      // the perturbative triples correction, null for CCSD
accurate.coupledCluster.t1Diagnostic; // above about 0.02, the result is less reliable
accurate.free();
```

A minimisation can take seconds. On a page, run it in a web worker with `Relaxer` (`crates/wasm/js/relaxer.js`). `Relaxer` sends the positions of each frame to a callback:

```js
import { Relaxer } from "./crates/wasm/js/relaxer.js";

const run = new Relaxer().relax("CC(C)Cc1ccc(cc1)C(C)C(=O)O", {
  onFrame: (frame) => draw(frame.positions), // x, y, z of each atom, as a Float64Array
  maxSteps: 1_000_000,                       // the default; Infinity is no limit
});
const { frame, reason } = await run.done;    // reason: "converged", "maxSteps", "stopped", ...
```

A calculation of orbitals can also take seconds. `OrbitalsWorker` (`crates/wasm/js/orbitals.js`) runs it in a web worker. A new `start` stops the work in progress:

```js
import { OrbitalsWorker } from "./crates/wasm/js/orbitals.js";

const orbitals = new OrbitalsWorker();
const { value: benzene, seconds } = await orbitals.start("c1ccccc1 benzene");
const { value: homo } = await orbitals.surface(benzene.occupied - 1);
```

Build the module and serve the demo page. The page shows the properties of a molecule that you type, the relaxation of a molecule in a 3D view that you can rotate, the orbitals of a small molecule as surfaces, the similarity of two molecules with the atoms of each Morgan bit, and the products and the synthesis routes of reactions:

```console
$ rustup target add wasm32-unknown-unknown
$ crates/wasm/build.sh
$ python3 -m http.server --directory crates/wasm 8000
```

and open <http://localhost:8000/demo/>.

## Limitations

Each crate lists its limitations in its crate docs. The main ones are in `mm-bio` (molecules it does not recognise), `mm-algo` (functional groups it does not find), `mm-react` (the known errors of the reactivity scores) and `mm-descriptors` (aromaticity that differs from RDKit).
