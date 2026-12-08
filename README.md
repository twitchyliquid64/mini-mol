# mini-mol

A small library for chemistry and molecular work: representing molecules, naming them and rendering them.

## Crate map

| Crate     | Role |
|-----------|------|
| `mm-core` (`crates/core`) | The library: molecule representation, naming and rendering, canonical ranking and symmetry classes, and where stereo can be. Atoms have no names of their own; a numbering laid over a molecule is a `Locants`, a table from labels to atoms. |
| `mm-parse` (`crates/parse`) | Readers and writers for molecule formats, built on nom: SMILES (read, write and canonical), SMARTS (read, into a substructure query), CIF, and the PDB's Chemical Component Dictionary on top of CIF, with its coordinates and the stereo they show. Molfiles and SDF files (V2000), read and written in 2D, in 3D or with no coordinates, with stereo from wedges or from positions; and XYZ files. |
| `mm-space` (`crates/space`) | Molecules in three dimensions. A molecule holds no coordinates; `Positions` is a place for each of its atoms and a `Conformer` the two together, which exists only if the coordinates show the stereo the molecule states. Distances, angles and dihedrals, rigid motion, stereo read from coordinates, the atoms near a place, clashes, one shape laid over another with the RMSD between them, hydrogens given places, the surface a solvent can reach, and the turn that shows a shape broadside on. Bonds, bond orders and charges guessed from elements and positions alone, as an XYZ file gives them (`guess_bonds`). |
| `mm-structure` (`crates/structure`) | Structures as files of the PDB give them. An mmCIF file and the components its residues name become one `Molecule` for the whole file, bonded within residues, along chains and where the file connects them, with the models' coordinates, chains, residues, occupancies and temperature factors laid over it. Says what is missing from the model and where its stereo is not its components'. |
| `mm-sim` (`crates/sim`) | The energy of a shape and what follows from it. The Universal Force Field, with parameters for every element, assigned to a molecule or refused with the atoms it has none for; minimisation, all at once or a step at a time (`Fire`); molecular dynamics by velocity Verlet; and partial charges as points, with the electric field they make around the molecule and the energy they have from each other. Takes only molecules whose every hydrogen is an atom with a place (`mm_space::AllAtom`), which `mm_space::add_hydrogens` makes. |
| `mm-qm` (`crates/qm`) | Quantum mechanics, as a demonstration: restricted Hartree–Fock in the STO-3G basis, for hydrogen to argon, from where the nuclei are and how many electrons there are. Gives the energy, the orbitals' energies, Mulliken charges, the dipole and the electrostatic potential. The same numbers as PySCF to seven places. |
| `mm-query` (`crates/query`) | Substructure search, as RDKit's `GetSubstructMatches`: a query of atoms and bonds, each with a logical expression over tests such as element, hydrogen count, ring size and aromaticity; a target molecule with its aromaticity calculated by Hückel's rule; and the matches of the query in the target, one for each set of atoms or one for each map, with an option to test stereo. A query is read from SMARTS by `mm-parse`, built in code, or made from a molecule. |
| `mm-descriptors` (`crates/descriptors`) | Descriptors of a molecule with the definitions and values of RDKit, checked against RDKit for more than 700 molecules: average and exact mass, counts of atoms, hydrogen bond donors and acceptors, rotatable bonds, the topological polar surface area, the Wildman-Crippen log P and molar refractivity, the fraction of sp3 carbons, counts of rings and stereocentres, Lipinski's rule of five and QED. |
| `mm-standardise` (`crates/standardise`) | Standardisation of a molecule with the rules of RDKit's `rdMolStandardize`, checked against RDKit for more than 700 molecules: disconnection of metals, normalisation of functional groups, reionisation, removal of salts and solvents, the largest fragment, removal of charges, the tautomers of a molecule with their scores and the canonical tautomer, and the fragment, charge, tautomer and super parents. |
| `mm-algo` (`crates/algo`) | Algorithms over molecules, kept out of `mm-core` so it stays small: taking charges off, cutting out fragments, finding functional groups, numbering rings that have a numbering of their own, partial charges, the π electrons by Hückel's method, and which atoms are likely nucleophiles and electrophiles. |
| `mm-layout` (`crates/layout`) | Two-dimensional coordinates for drawing a molecule: rings as regular polygons, common cages and steroids drawn as chemists draw them, zigzag chains, cis and trans kept, and a wedge for each tetrahedral centre. Also a first 3D guess from a layout (`Layout::to_3d_guess`), as a start for minimisation. |
| `mm-draw` (`crates/draw`) | Drawing a molecule as a skeletal formula, from a layout: as SVG, or in braille characters for a terminal. And in three dimensions, from a conformer: balls and sticks in SVG. |
| `mm-bio` (`crates/bio`) | Recognising amino acids, peptides, DNA and RNA in a molecule, and their sequences; building a peptide or a strand from its sequence; simple sugars; fatty acids, glycerides, phospholipids and steroids. |
| `mm` (`crates/mm`) | A small command-line frontend over the others. `mm convert` turns SMILES, Molfiles, SDF and XYZ files into one another. `mm standardise` prints the standard form or a parent of a molecule, and `mm tautomers` lists its tautomers. |
| `mm-wasm` (`crates/wasm`) | The others compiled to one WebAssembly module, with a JavaScript layer over it and a page that shows everything about a molecule typed into it, finds a SMARTS pattern in it, and turns one with coordinates about in three dimensions with the field of its charges around it. It also relaxes a molecule from SMILES into 3D by energy minimisation, in a web worker. Molfiles go in and out of the page, a relaxed molecule comes out as SDF or XYZ, and the page standardises a molecule and draws its tautomers. |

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

Walk the atoms, bonds and rings:

```rust
use mm_core::{AtomMap, BondOrder, Element, Huckel};

let mol = mm_parse::smiles::parse("Oc1ccccc1").unwrap().into_molecule(); // phenol

for atom in mol.atoms() {
    let bonded: Vec<_> = atom.neighbours().map(|to| to.element.symbol()).collect();
    println!("{} {} H{:?} -> {bonded:?}", atom.id(), atom.element.symbol(), atom.hydrogens);
}
let oxygen = mol.atoms().find(|a| a.element == Element::Oxygen).unwrap();
assert_eq!((oxygen.degree(), oxygen.hydrogens, oxygen.is_in_ring()), (1, Some(1), false));

// Aromatic rings are held as single and double bonds, flagged aromatic.
let doubles = mol.bonds().filter(|b| b.order() == BondOrder::Double).count();
let aromatic = mol.bonds().filter(|b| b.is_aromatic()).count();
assert_eq!((doubles, aromatic), (3, 6));

let ring = &mol.rings()[0];
assert_eq!((ring.len(), ring.huckel()), (6, Huckel::Aromatic));
assert!(!ring.contains(oxygen.id()));

// A ring names its ring system by id, and the molecule gives it back.
let system = mol.ring_system(ring.system());
assert_eq!(system.rings(), [ring.id()]);

// An atom's bonds each come with the atom at the other end.
let (bond, carbon) = oxygen.bonds().next().unwrap();
assert_eq!((bond.order(), carbon.element), (BondOrder::Single, Element::Carbon));
assert!(!bond.is_in_ring() && carbon.is_in_ring());

// A table with something for each atom, looked up by the atom's id.
let mut on_ring = AtomMap::new(&mol, false);
for &id in ring.atoms() {
    on_ring[id] = true;
}
assert!(on_ring[carbon.id()] && !on_ring[oxygen.id()]);
```

Stereo is held against the molecule's own atoms, not as written:

```rust
use mm_core::{Geometry, Winding};

let mol = mm_parse::smiles::parse("C/C=C/[C@@H](O)Cl").unwrap().into_molecule();

// Seen from its first neighbour, the centre's other three run clockwise.
let centre = mol.stereocentres()[0];
assert_eq!(centre.winding(), Winding::Clockwise);
assert_eq!(mol.atom(centre.centre()).stereo(), Some(&centre));

let double = mol.bonds().find_map(|b| b.stereo()).unwrap();
assert_eq!(double.geometry(), Geometry::Trans);
```

Two ways to write one molecule give one canonical SMILES. Atoms that the
molecule's symmetry exchanges share a class, and `possible_stereo` finds the
centres and double bonds that can have a configuration:

```rust
use mm_parse::smiles;

let a = smiles::parse("OC(C)CC").unwrap().into_molecule();
let b = smiles::parse("CCC(C)O").unwrap().into_molecule();
assert_eq!(smiles::write_canonical(&a).unwrap(), smiles::write_canonical(&b).unwrap());

// Isopropanol: the two methyls are one class.
let ipa = smiles::parse("CC(C)O").unwrap().into_molecule();
let ranking = ipa.canonical_ranking().unwrap();
let ids: Vec<_> = ipa.atoms().map(|a| a.id()).collect();
let [methyl, centre, other] = [0, 1, 2].map(|i| ranking.class(ids[i]));
assert_eq!(methyl, other);
assert_ne!(methyl, centre);

// Butan-2-ol has one centre that the SMILES does not state.
let possible = a.possible_stereo().unwrap();
assert_eq!(possible.centres().len(), 1);
assert!(possible.bonds().is_empty());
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
let methyl = toluene.atoms().next().unwrap().id();
assert_eq!(map[methyl].unwrap().index(), 4);
```

Find a pattern in a molecule. A pattern comes from SMARTS, from a molecule, or from code:

```rust
use mm_query::{MatchOptions, Query, Stereo, Target, Uniqueness};

let read = |s| mm_parse::smiles::parse(s).unwrap().into_molecule();
let aspirin = read("CC(=O)Oc1ccccc1C(=O)O");
let target = Target::new(&aspirin).unwrap();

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

// Stereo is tested only with `Stereo::Checked`. L-alanine does not match
// D-alanine.
let l_alanine = mm_parse::smarts::parse("N[C@@H](C)C(=O)O").unwrap();
let d_alanine = read("N[C@H](C)C(=O)O");
let target = Target::new(&d_alanine).unwrap();
let checked = MatchOptions { stereo: Stereo::Checked, ..MatchOptions::default() };
assert!(l_alanine.has_match(&target));
assert_eq!(l_alanine.matches(&target, checked).count(), 0);
```

Calculate the descriptors of a molecule, with the definitions and values of RDKit (`mm-descriptors`):

```rust
use mm_descriptors::{Descriptors, QedWeights};

let aspirin = mm_parse::smiles::parse("CC(=O)Oc1ccccc1C(=O)O").unwrap().into_molecule();
let d = Descriptors::new(&aspirin).unwrap();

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
let canonical = |m: &mm_core::Molecule| smiles::write_canonical(m).unwrap();

// The standard form: metals disconnected, functional groups normalised,
// and the strongest acid ionised first.
let nitro = smiles::parse("CN(=O)=O").unwrap().into_molecule();
assert_eq!(canonical(&cleanup(&nitro, options).unwrap()), "C[N+]([O-])=O");

// The super parent: the largest fragment, with no charge, no isotope and
// no stereo, as its canonical tautomer.
let salt = smiles::parse("[Na+].[O-]c1ccccn1").unwrap().into_molecule();
assert_eq!(canonical(&super_parent(&salt, options).unwrap()), "O=c1cccc[nH]1");

// Every tautomer, with its score. The canonical tautomer has the highest.
let pyridinol = smiles::parse("Oc1ccccn1").unwrap().into_molecule();
let found = tautomers(&pyridinol, options).unwrap();
assert_eq!(found.molecules().len(), 3);
assert_eq!(canonical(found.canonical()), "O=c1cccc[nH]1");
```

Read a component of the PDB's Chemical Component Dictionary, and find atoms by their PDB names:

```rust,no_run
use mm_parse::ccd;

let cif = std::fs::read_to_string("GLY.cif").unwrap();
let glycine = &ccd::parse(&cif).unwrap()[0];
let alpha = glycine.atom("CA").unwrap();
assert_eq!(glycine.molecule().atom(alpha).degree(), 4);
```

A component comes with coordinates, and its stereo is read from them (`mm-space`):

```rust,no_run
use mm_parse::ccd::{self, Coordinates};

let cif = std::fs::read_to_string("ALA.cif").unwrap();
let alanine = &ccd::parse(&cif).unwrap()[0];
let [n, ca, c] = ["N", "CA", "C"].map(|name| alanine.atom(name).unwrap());

// The component in the shape its ideal coordinates give it.
let ideal = alanine.conformer(Coordinates::Ideal).unwrap();
println!("{:.2} Å", ideal.distance(ca, c));
println!("{:.1}°", ideal.angle(n, ca, c).unwrap().degrees());

// The CCD marks CA as a stereocentre, and the coordinates say which hand.
let l_alanine = mm_parse::smiles::parse("C[C@H](N)C(=O)O").unwrap().into_molecule();
assert!(alanine.molecule().is_same_molecule(&l_alanine));
```

Write a molecule as a Molfile, and read it back. A drawing gives 2D coordinates with a wedge at each stereocentre, and the stereo comes back from the wedges (`mm-parse`, `mm-layout`):

```rust
use mm_parse::molfile::{self, Header};

let alanine = mm_parse::smiles::parse("C[C@H](N)C(=O)O").unwrap().into_molecule();
let layout = mm_layout::layout(&alanine);
let header = Header { title: "L-alanine", ..Header::default() };
let text = molfile::write_flat(&layout, &header).unwrap();
assert!(text.contains("V2000"));

let read = molfile::parse(&text).unwrap();
assert_eq!(read.title(), "L-alanine");
assert!(read.molecule().is_same_molecule(&alanine));
assert!(read.layout().is_some());
```

An XYZ file has only elements and positions. Guess the bonds, their orders and the charges from the distances, and the stereo from the positions (`mm-parse`, `mm-space`):

```rust
let xyz = "\
3
water
O   0.000   0.000   0.117
H   0.000   0.757  -0.467
H   0.000  -0.757  -0.467
";
let frame = &mm_parse::xyz::parse(xyz).unwrap()[0];
assert_eq!(frame.comment, "water");
let guessed = mm_space::guess_bonds(&frame.elements, &frame.points, 0).unwrap();
let water = mm_parse::smiles::parse("O").unwrap().into_molecule();
assert!(guessed.molecule().is_same_molecule(&water));
```

Put a molecule in space. A conformer has the hand its molecule states, so coordinates of the mirror image are refused, and moving one changes nothing about it (`mm-space`):

```rust
use mm_core::Element::{Bromine, Chlorine, Fluorine, Iodine};
use mm_space::{Angle, Conformer, Direction, Point3, Positions, Rigid, perceive_stereo};

let read = |s| mm_parse::smiles::parse(s).unwrap().into_molecule();

// A carbon at the origin and four halogens at the corners of a tetrahedron.
let place = |mirror: f64| move |atom: mm_core::AtomRef<'_>| match atom.element {
    Fluorine => Point3::new(mirror, 1.0, 1.0),
    Chlorine => Point3::new(mirror, -1.0, -1.0),
    Bromine => Point3::new(-mirror, 1.0, -1.0),
    Iodine => Point3::new(-mirror, -1.0, 1.0),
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

// A rigid motion turns and shifts, and cannot mirror: a conformer moved is one still.
let turned = conformer.moved(&Rigid::rotation(Direction::Z, Angle::from_degrees(70.0))).unwrap();
assert!((turned.conformer().distance(f, c) - 3f64.sqrt()).abs() < 1e-12);

// The other way: state on a molecule the hand its coordinates show.
let unstated = read("FC(Cl)(Br)I");
let read_from = perceive_stereo(&unstated, &mirror_image, [c], []).unwrap();
assert!(read_from.molecule.is_same_molecule(&read("F[C@@](Cl)(Br)I")));
```

Read a structure from the PDB. The file places atoms and says nothing of bonds, which come from the components its residues name (`mm-structure`):

```rust,no_run
use mm_space::{CLASH_TOLERANCE, clashes};
use mm_structure::{Library, Structure};

// The Chemical Component Dictionary, or just the components the file uses.
let library = Library::parse(&std::fs::read_to_string("components.cif").unwrap()).unwrap();
let crambin = Structure::parse(&std::fs::read_to_string("1crn.cif").unwrap(), &library).unwrap();

// The whole file is one molecule, with the hydrogens the file leaves out counted.
assert_eq!(crambin.molecule().formula().to_string(), "C202H317N55O64S6");

// Chains and residues are tables over it, and atoms go by the file's names.
let chain = crambin.chain_named("A").unwrap();
let [third, fortieth] = [2, 39].map(|i| crambin.residue(chain.residues()[i]));
let [a, b] = [third, fortieth].map(|residue| crambin.atom(residue.id(), "SG").unwrap());
assert!(crambin.molecule().bond_between(a, b).is_some()); // a disulfide
println!("B = {:?} Å²", crambin.site(a).b_factor());

// What the model leaves out, and where its stereo is not its components'.
println!("{} residues short of atoms", crambin.missing_atoms().len());
println!("{} centres of the other hand", crambin.departures().centres.len());

// The first model is a conformer, as anything in `mm-space` takes.
let found = clashes(crambin.conformer(), CLASH_TOLERANCE);
```

Give a molecule its hydrogens, find the shape of lowest energy near where it is, and set it moving (`mm-space`, `mm-sim`):

```rust
use mm_sim::{Limits, Potential, Simulation, Uff, minimise};
use mm_space::{AllAtom, Conformer, Point3, Positions, add_hydrogens};

// Ethanol's three heavy atoms. SMILES counts the hydrogens and places none.
let ethanol = mm_parse::smiles::parse("CCO").unwrap().into_molecule();
let points = [[-1.27, 0.25, 0.0], [0.0, -0.57, 0.0], [1.14, 0.29, 0.0]];
let positions = Positions::from_points(points.map(Point3::from)).unwrap();
let conformer = Conformer::new(&ethanol, &positions).unwrap();

// A force field wants every hydrogen as an atom, and the types say so.
assert!(AllAtom::new(conformer).is_err());
let ethanol = add_hydrogens(conformer).unwrap();
assert_eq!(ethanol.molecule.len(), 9);

// The Universal Force Field: a type for each atom, or the atoms it has none for.
let uff = Uff::assign(ethanol.all_atom()).unwrap();
assert_eq!(uff.types().values()[..3], ["C_3", "C_3", "O_3"]);
let rough = uff.terms(ethanol.positions.as_slice());
println!("{:.1} kcal/mol, {:.1} of it in angles", rough.total(), rough.angles);

// Downhill until no atom has a force on it.
let settled = minimise(&uff, &ethanol.positions, Limits::default()).unwrap();
assert!(settled.converged && settled.energy < rough.total());

// Then a tenth of a picosecond at room temperature, in steps of half a femtosecond.
let start = Conformer::new(&ethanol.molecule, &settled.positions).unwrap();
let mut simulation = Simulation::new(&uff, AllAtom::new(start).unwrap());
simulation.heat(300.0, 42);
let energy = simulation.total_energy();
simulation.run(200, 0.5);
assert!((simulation.total_energy() - energy).abs() < 0.1);

// What comes back is checked: finite, and still the molecule that went in.
let now = simulation.positions().unwrap();
assert!(Conformer::new(&ethanol.molecule, &now).is_ok());
```

See what a molecule's charges do around it, and ask quantum mechanics the same (`mm-sim`, `mm-qm`):

```rust
use mm_qm::{DEBYE, HARTREE, hartree_fock};
use mm_sim::{Contacts, Coulomb, Limits, PointCharges, Potential, Uff, minimise};
use mm_space::{Conformer, Point3, Positions, Vec3, add_hydrogens};

// Water: an oxygen at the origin, and its two hydrogens placed for it.
let water = mm_parse::smiles::parse("O").unwrap().into_molecule();
let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();

// A partial charge on each atom, and the field they make together.
let charges = PointCharges::gasteiger(water.all_atom());
let oxygen = water.molecule.atoms().next().unwrap().id();
assert!(charges.charge(oxygen) < -0.4 && charges.total().abs() < 1e-9);
// Out past the oxygen a positive charge is drawn in, and pushed back on the way.
let away = Vec3::from(charges.dipole().direction().unwrap());
let behind = Point3::ORIGIN - away * 3.0;
assert!(charges.potential_at(behind) < 0.0); // kcal/mol for one unit of charge
assert!(charges.field_at(behind).dot(away) > 0.0);

// Hartree–Fock looks at no bonds: only where the nuclei are, and ten electrons.
let found = hartree_fock(water.all_atom(), mm_qm::Limits::default()).unwrap();
assert!(found.converged && (found.energy - -74.96).abs() < 0.01); // hartree
assert_eq!((found.occupied, found.orbital_energies.len()), (5, 7));
println!("{:.2} D", found.dipole().length() * DEBYE);
// Its electrons make a field the same way round.
assert!(found.potential_at(behind) * HARTREE < 0.0);
// Its charges, by another way of sharing the electrons out, can stand in for Gasteiger's.
let mulliken = PointCharges::new(water.all_atom(), found.mulliken_charges());
assert!(mulliken.charge(oxygen) < -0.3);

// The energy charges have from each other is a potential, to add to a force field's.
let glycine = mm_parse::smiles::parse("[NH3+]CC(=O)[O-]").unwrap().into_molecule();
let points = [[-1.9, 0.3, 0.0], [-0.6, -0.5, 0.0], [0.6, 0.4, 0.0], [0.5, 1.6, 0.0], [1.7, -0.2, 0.0]];
let positions = Positions::from_points(points.map(Point3::from)).unwrap();
let glycine = add_hydrogens(Conformer::new(&glycine, &positions).unwrap()).unwrap();
let uff = Uff::assign(glycine.all_atom()).unwrap();
let coulomb = Coulomb::new(&PointCharges::gasteiger(glycine.all_atom()), Contacts::All);
assert!(coulomb.energy(glycine.positions.as_slice()) < 0.0); // the two ends draw each other
let settled = minimise(&(&uff, &coulomb), &glycine.positions, Limits::default()).unwrap();
assert!(Conformer::new(&glycine.molecule, &settled.positions).is_ok());
```

Find the atoms in each other's way, and lay one shape over another (`mm-space`):

```rust
use mm_space::{Angle, CLASH_TOLERANCE, Conformer, Direction, Grid, Point3, Positions, Rigid, clashes};

// Two waters, each hydrogen an atom, with a hydrogen bond between them
// 1.9 Å long: nearer than a hydrogen and an oxygen otherwise come.
let waters = mm_parse::smiles::parse("[H]O[H].[H]O[H]").unwrap().into_molecule();
let place = |second: f64| {
    let points = [
        [0.96, 0.0, 0.0], [0.0, 0.0, 0.0], [-0.24, 0.93, 0.0],
        [second + 0.54, 0.0, 0.93], [second, 0.0, 0.0], [second + 0.54, 0.0, -0.93],
    ];
    Positions::from_points(points.map(Point3::from)).unwrap()
};
let bonded = place(2.86);
assert!(clashes(Conformer::new(&waters, &bonded).unwrap(), CLASH_TOLERANCE).is_empty());

// Pushed a further ångström together, they are in each other's way.
let pushed = place(1.86);
let found = clashes(Conformer::new(&waters, &pushed).unwrap(), CLASH_TOLERANCE);
assert!(found[0].overlap > 1.0); // the worst first: the two oxygens

// The atoms within 2 Å of the first oxygen: itself, its hydrogens and the other's oxygen.
let ids: Vec<_> = waters.atoms().map(|atom| atom.id()).collect();
let grid = Grid::new(&pushed);
assert_eq!(grid.within(pushed.position(ids[1]), 2.0).count(), 4);

// The same shape somewhere else is no distance away once laid over it.
let elsewhere = bonded.moved(&Rigid::rotation(Direction::Y, Angle::from_degrees(100.0))).unwrap();
assert!(elsewhere.rmsd(&bonded).unwrap() > 1.0);
let fit = elsewhere.superposition_onto(&bonded).unwrap();
assert!(fit.rmsd < 1e-9);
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
    let Classification::Peptide(peptide) = classify(&read(gly_ala_val)).unwrap() else {
        panic!("not a peptide");
    };
    assert_eq!(peptide.sequence(), "GAV");
}

// A sequence as text, translated with the standard genetic code.
let dna: mm_bio::sequence::NucleicSequence = "ATGGCCTAA".parse().unwrap();
assert_eq!(dna.to_rna().to_string(), "AUGGCCUAA");
let read = dna.translate(&CodonTable::STANDARD);
assert_eq!(read, "MA*");
assert_eq!(read.protein(), "MA"); // an AminoSequence, up to the stop
```

Go the other way, and build the molecule a sequence spells. What is asked for is typed: each residue an amino acid or a variant of one, and the ends capped or joined into a ring, each cap on the end it is for. The chain comes with the molecule, so its atoms can be asked for by name at once (`mm-bio`):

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
let built = build::peptide(&residues, &options).unwrap();
let oxygen = built.chain.atom(2, AminoAtom::OG).unwrap();
assert_eq!(built.molecule.atom(oxygen).degree(), 2); // the serine's, now carrying the phosphate
assert_eq!(peptides(&built.molecule).unwrap()[0], built.chain); // what is found is what was built

// A sequence read from text is a parse away, and its monomers are what is built;
// one with an X in it has none to build there.
let read: AminoSequence = "GSA".parse().unwrap();
let plain = build::peptide(&read.monomers().unwrap(), &PeptideOptions::default()).unwrap();
assert_eq!(plain.chain.sequence(), read);
assert!("GXA".parse::<AminoSequence>().unwrap().monomers().is_err());

// DNA, with its sugars' handedness stated.
let dna: NucleicSequence = "GATTACA".parse().unwrap();
let strand = build::nucleic_acid(&dna, &NucleicOptions::default()).unwrap();
assert_eq!(strand.chain.sequence(), dna);
assert!(strand.chain.atom(2, NucleotideAtom::P).is_some());
```

Look at each residue: its variant, its ends, its side chain (`mm-bio`):

```rust
use mm_bio::{AminoAcid, CCap, End, NCap, SideChain, Variant, residues};

let read = |s| mm_parse::smiles::parse(s).unwrap().into_molecule();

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

Find atoms by the names they go by, and by position in a chain:

```rust
use mm_bio::{AminoAtom, NucleotideAtom, Unit, nucleic_acids, peptides};
use mm_core::Element;

let read = |s| mm_parse::smiles::parse(s).unwrap().into_molecule();

// Gly-Ser: the side chain oxygen of residue 2.
let mol = read("NCC(=O)N[C@@H](CO)C(=O)O");
let peptide = &peptides(&mol).unwrap()[0];
let oxygen = peptide.atom(2, AminoAtom::OG).unwrap();
assert_eq!(mol.atom(oxygen).element, Element::Oxygen);
assert_eq!(peptide.units[1].atom_name(oxygen), Some(AminoAtom::OG));
assert_eq!(peptide.atom(1, AminoAtom::CB), None); // glycine has none

// Adenosine: the amine on the base, and the 5′ oxygen.
let mol = read("Nc1ncnc2c1ncn2C1OC(CO)C(O)C1O");
let rna = &nucleic_acids(&mol).unwrap()[0];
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
let found = &nucleic_acids(&mol).unwrap()[0];
assert_eq!(found.kind(), NucleicKind::Dna);
assert_eq!(found.sequence().to_string(), "AA");
```

Name a sugar, a fat, and the groups of anything else:

```rust
use mm_algo::{Degree, GroupKind, functional_groups};
use mm_bio::{Classification, Lipid, classify};

let read = |s| mm_parse::smiles::parse(s).unwrap().into_molecule();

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

// Isopropanol is none of these, but it has a group.
let isopropanol = read("CC(C)O");
assert_eq!(classify(&isopropanol).unwrap(), Classification::Other);
let groups = functional_groups(&isopropanol).unwrap();
assert_eq!(groups[0].kind, GroupKind::Alcohol(Degree::Secondary));
```

Find where a molecule is likely to react (`mm-algo`):

```rust
use mm_algo::{Cost, Role, SiteKind, partial_charges, pi_systems, reactive_sites};

let read = |s| mm_parse::smiles::parse(s).unwrap().into_molecule();

// Acrylamide, C=C–C(=O)–N. The far carbon of the double bond is where a
// thiol adds, and the oxygen, not the nitrogen, is what gives a pair.
let acrylamide = read("C=CC(=O)N");
let sites = reactive_sites(&acrylamide).unwrap();
let electrophile = sites.strongest(Role::Electrophile).unwrap();
assert_eq!((electrophile.atom.index(), electrophile.kind), (0, SiteKind::ConjugateAcceptor));
assert_eq!(sites.strongest(Role::Nucleophile).unwrap().atom.index(), 3);
// Nucleophiles and electrophiles are scored on scales of their own, and
// kept in lists of their own.
assert_eq!((sites.nucleophiles.len(), sites.electrophiles.len()), (2, 1));

// What the scores rest on. Gasteiger's partial charges, from the σ bonds:
let charges = partial_charges(&acrylamide);
assert!(charges.values()[2] > 0.2 && charges.values()[3] < -0.2);

// and Hückel's method for the π electrons, which gives what it costs the
// system to make a bond at each atom: the less, the readier.
let pi = pi_systems(&acrylamide).unwrap();
let ids: Vec<_> = acrylamide.atoms().map(|atom| atom.id()).collect();
let taking = |atom: usize| pi.nucleophile_cost(ids[atom]).energy().unwrap();
assert!(taking(0) < taking(2) && taking(2) < taking(1));
// The nitrogen has no room for a pair, having given its own to the system.
assert_eq!(pi.nucleophile_cost(ids[4]), Cost::NotPossible);
assert!(pi.pair_delocalisation(ids[4]).energy().unwrap() > 0.5);

// Benzene's 2.536 is Wheland's.
let benzene = read("c1ccccc1");
let ring = &pi_systems(&benzene).unwrap()[0];
assert_eq!((ring.electrons, ring.homo.map(f64::round)), (6, Some(1.0)));
assert_eq!(ring.atoms[0].electrophile_cost().energy().map(|cost| (cost * 1e3).round()), Some(2536.0));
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

Find atoms by the names chemists give them. Each numbering is a `Locants`, whatever it comes from: a ring numbered as its parent (`mm-algo`), a residue's or nucleotide's atom names (`mm-bio`), or a component's from the CCD (`mm-parse`):

```rust
use mm_algo::ring_numberings;
use mm_bio::peptides;
use mm_core::Element;

let read = |s| mm_parse::smiles::parse(s).unwrap().into_molecule();

// Caffeine is 1,3,7-trimethylpurine-2,6-dione, however it is written.
let caffeine = read("Cn1cnc2c1c(=O)n(C)c(=O)n2C");
let purine = &ring_numberings(&caffeine)[0];
assert_eq!(purine.parent, "purine");
let n7 = purine.locants.atom("7").unwrap();
assert_eq!(caffeine.atom(n7).element, Element::Nitrogen);
assert_eq!(purine.locants.label(n7), Some("7"));

// Gly-Ser: the serine's side chain oxygen.
let gly_ser = read("NCC(=O)N[C@@H](CO)C(=O)O");
let names = peptides(&gly_ser).unwrap()[0].locants();
let og = names.atom("2.OG").unwrap();
assert_eq!(gly_ser.atom(og).element, Element::Oxygen);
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
$ mm react 'C=CC(=O)N'
nucleophiles
  O#4   0.51  -0.27  lone pair
  N#5   0.30  -0.37  conjugated lone pair
electrophiles
  C#1   0.29  -0.09  conjugate acceptor
```

```console
$ mm match '[OX2H][CX4]' 'OCC(O)CO'
3 matches
  O#1 C#2
  O#4 C#3
  O#6 C#5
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

`mm convert` reads SMILES (a `.smi` file, one molecule to a line), a Molfile, an SDF file or an XYZ file, and writes any of them. With `--3d`, a molecule with no 3D positions gets them, minimised by UFF. An XYZ file has no bonds, so `mm convert` guesses them from the distances; `--charge` gives the total charge:

```console
$ mm convert caffeine.smi -o caffeine.sdf --3d
$ mm convert water.xyz -o water.mol
```

`mm shape` takes a molecule with coordinates, a component of the PDB's Chemical Component Dictionary (<https://files.rcsb.org/ligands/download/ALA.cif>), and draws it in three dimensions with `-o`:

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

To a terminal, `mm draw` draws in text instead, with the bonds in braille dots; `--format` asks for one or the other wherever it is going:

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

Draw a molecule from Rust: lay it out, then draw the layout. A layout is the molecule with a point for each atom, so one made from coordinates found elsewhere draws the same way:

```rust
let mol = mm_parse::smiles::parse("CC(=O)Oc1ccccc1C(=O)O").unwrap().into_molecule(); // aspirin
let layout = mm_layout::layout(&mol);
let image: String = mm_draw::svg(&layout);
assert!(image.starts_with("<svg"));
let in_text: String = mm_draw::text(&layout);

// The layout borrows the molecule. Its coordinates can be kept without it,
// and put back to it later.
let coordinates = layout.into_coordinates();
let layout = coordinates.for_molecule(&mol).unwrap();
assert_eq!(mm_draw::svg(&layout), image);
```

Draw one in three dimensions, from a conformer: balls and sticks, seen from along z, so turn it first to the side you want (`mm-draw`, `mm-space`):

```rust
use mm_draw::{ModelStyle, Paint, Rgb};
use mm_space::{Conformer, Point3, Positions, WATER, add_hydrogens, surface};

let ethanol = mm_parse::smiles::parse("CCO").unwrap().into_molecule();
let points = [[-1.27, 0.25, 0.0], [0.0, -0.57, 0.0], [1.14, 0.29, 0.0]];
let positions = Positions::from_points(points.map(Point3::from)).unwrap();
let ethanol = add_hydrogens(Conformer::new(&ethanol, &positions).unwrap()).unwrap();

// Broadside on: the long way across the page, the thin way towards the eye.
let shape = ethanol.all_atom();
let facing = shape.moved(&shape.broadside()).unwrap();
let conformer = facing.conformer();
let image: String = mm_draw::model(conformer);
assert_eq!(image.matches("<circle").count(), 9);

// Coloured by charge: red where negative, blue where positive.
let charges = mm_algo::partial_charges(&ethanol.molecule);
let colours = charges.values().iter().map(|&q| Rgb::of_charge(q, 0.5)).collect();
let style = ModelStyle { paint: Paint::Each(colours), ..ModelStyle::default() };
let by_charge = mm_draw::model_with(conformer, &style);
assert_ne!(by_charge, image);

// The surface water can reach, as dots, whose areas add up to its area.
let dots = surface(conformer, WATER, 200);
let area: f64 = dots.iter().map(|dot| dot.area).sum();
assert!((area - 200.0).abs() < 30.0); // Å²
```

In a browser, from JavaScript (`mm-wasm`). `describe` takes what `mm` takes and gives everything the other crates say about the molecule as one object; its shape is written down in `crates/wasm/js/mini-mol.d.ts`:

```js
import { load } from "./crates/wasm/js/mini-mol.js";

const mm = await load();
const caffeine = mm.describe("Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine");
caffeine.formula.text;    // "C8H10N4O2"
caffeine.atoms[1].names;  // ["purine.N7"]
caffeine.drawing.svg;     // "<svg ..."

// The standard forms and the tautomers of a molecule, with RDKit's rules.
const standard = mm.standardise("[Na+].[O-]c1ccccn1");
standard.standardised;    // "O=c1cccc[nH]1", the super parent
standard.steps[4];        // { name: "largest_fragment", smiles: "[O-]c1ccccn1" }
standard.tautomers.list;  // [{ smiles: ..., score: ..., svg: "<svg ..." }, ...]

// A molecule with coordinates, from the text of a component's CIF file:
// where its atoms are, its bonds, and the field of its charges.
const atp = mm.shape(await (await fetch("https://files.rcsb.org/ligands/download/ATP.cif")).text());
atp.atoms[0];             // { name: "PG", symbol: "P", x: ..., y: ..., z: ..., charge: ..., ... }
atp.field.dots[0];        // { x: ..., y: ..., z: ..., potential: ..., colour: "#..." }

// A molecule from SMILES, relaxed into 3D: a guess from its 2D layout,
// with every hydrogen added, minimised by UFF one group of steps at a time.
// It converges when the largest force on any atom is at most `tolerance`
// kcal/mol/Å (0.01 by default); setTolerance changes it as it runs.
const relaxation = mm.relax("C1CCCCC1 cyclohexane", { tolerance: 0.01 });
while (relaxation.frame.state === "running") relaxation.step(100);
relaxation.frame.energy;  // kcal/mol, at a chair
relaxation.free();
```

A minimisation can take seconds. On a page, run it in a web worker with `Relaxer` (`crates/wasm/js/relaxer.js`), which sends each frame of positions to a callback:

```js
import { Relaxer } from "./crates/wasm/js/relaxer.js";

const run = new Relaxer().relax("CC(C)Cc1ccc(cc1)C(C)C(=O)O", {
  onFrame: (frame) => draw(frame.positions), // x, y, z of each atom, as a Float64Array
});
const { frame, reason } = await run.done;    // reason: "converged", "maxSteps", "stopped", ...
```

Build the module, and see the page that shows all of it for a molecule you type, and a molecule in three dimensions to turn about:

```console
$ rustup target add wasm32-unknown-unknown
$ crates/wasm/build.sh
$ python3 -m http.server --directory crates/wasm 8000
```

and open <http://localhost:8000/demo/>.

## What `mm-bio` recognises

- **Amino acids and residues.** The twenty, L or D, free or with an end open as cut from a chain. Charges, Kekulé forms and hydrogens as atoms or counts do not matter.
- **Variants.** Each belongs to one of the twenty and reads as its letter: histidine's tautomers and protonated form, disulfide cysteine, phosphoserine, phosphothreonine, phosphotyrosine, selenocysteine, selenomethionine, methionine sulfoxide, hydroxyproline, acetyllysine, pyroglutamate, citrulline. A methyl on the backbone nitrogen is a flag on the residue.
- **Ends.** Free, open, a peptide bond, a named cap (acetyl, formyl, amide, N-methylamide, methyl ester), or other.
- **Peptides.** The sequence from N to C terminus, linear or cyclic, `X` for a residue not known.
- **Atom names.** The PDB's names for the heavy atoms of a residue (`CA`, `OG`, `NE2`) and of a nucleotide (`C5'`, `P`, `N9`), alone or by position in a chain. Atoms that cannot be told apart, such as valine's two methyls, are numbered by id.
- **DNA and RNA.** The sequence 5′ to 3′, `N` for a base not known; then complement, transcription and translation by any genetic code.
- **Sugars.** Monosaccharides of three to six carbons, open or as a furanose or pyranose ring, named from their stereo (glucose, galactose, fructose, ribose and the rest), D or L, α or β; deoxyribose, fucose and rhamnose; and the disaccharides and longer that glycosidic bonds make of them. Without stereo a sugar goes by its class, as `aldohexopyranose`.
- **Lipids.** Fatty acids, with their common names and shorthand (`18:1 (9Z)`); mono-, di- and triglycerides; glycerophospholipids by head group (choline, ethanolamine, serine, glycerol, inositol, or none); and steroids, by their four rings.

`classify` says which one of these a molecule is. A sugar, fatty acid, glyceride or phospholipid must be the whole molecule, as an amino acid must.

For anything else, `mm_algo::functional_groups` lists its groups: alcohols (primary, secondary, tertiary), phenols, enols, ethers, hemiacetals and acetals, aldehydes, ketones, carboxylic acids, esters, amides, amines, nitriles, nitro groups, thiols, sulfides, disulfides, halides, phosphates, alkenes, alkynes and aromatic rings. `mm classify` names a molecule by them where they are all of one kind: an alcohol, a diol, a ketone, an alkane.

## Nucleophiles and electrophiles

`mm_algo::reactive_sites` lists the atoms of a molecule likely to give a pair of electrons to a new bond and those likely to take one, each with why and a score from 0 to 1. `mm react` prints them, and the WebAssembly report has them as `reactivity`. The two roles come as two lists, their scores being on scales of their own.

The sites are found by rule, and scored by three things:

- **A lone pair** by its element and charge, less what a π system beside it holds it by: an amine over an aniline, far over an amide's nitrogen, which comes below the amide's own oxygen.
- **A carbon of a π system** by Hückel's method (`pi_systems`), as its localisation energy: what the system loses when the carbon leaves it to make the new bond, which is the stability of the intermediate a chemist would draw. That puts an electrophile on the less substituted carbon of propene, the 2 and 4 positions of anisole and the 3 position of indole, and a nucleophile on a C=O carbon (acyl chloride over aldehyde over ketone over ester over amide), the far carbon of an enone or an acrylamide, and the carbon bearing the halogen of 4-fluoronitrobenzene.
- **A carbon with a leaving group** by the group and by how crowded the carbon is; and likewise an epoxide's carbons, the sulfur of a sulfonyl halide and of a disulfide.

Two of the pieces stand on their own and are tested against others' numbers. `partial_charges` is Gasteiger and Marsili's method with RDKit's parameters, and agrees with RDKit's `ComputeGasteigerCharges` to four places on the molecules tested. `pi_systems` reproduces the orbital energies and Wheland localisation energies in print for benzene, naphthalene, anthracene, phenanthrene, biphenyl, pyrene and azulene. Past hydrocarbons its parameters are fitted to the order of things, not taken from a paper, and so are the scores.

What the score is not: a rate. Nothing is known of the solvent, the other reactant or its size, or whether the pair is hard or soft. Known to come out wrong or not at all:

- Benzofuran and benzothiophene are given an electrophile at the 3 position, where they take one at 2.
- Halogens on a benzene ring come out weakly activating, their pull through the σ bonds being left out of the ring.
- Acidic hydrogens, metals and anything bonded to one, radicals, and pericyclic reactions.
- A π system of more than 256 orbitals is too large for its carbons to be scored. Its atoms are listed as `unscored`, and their costs are `Cost::TooLarge`, which is not the `Cost::NotPossible` of a bond that cannot be made.

Every kind of chain is found the same way: find the units, say which follows which, and name each unit by comparing its variable part with one cut from a reference molecule. A new variant, noncanonical amino acid, cap or base is a row in a table.

Not yet told apart or handled:

- Stereo inside a side chain or sugar: allo-threonine reads as threonine, arabinose as ribose.
- Residues joined through their side chains other than by a disulfide read as `X`.
- Pyrrolysine, and bases joined through carbon such as pseudouridine.
- A charge on an atom whose hydrogens are all atoms is not taken off.
- Amino sugars, uronic acids, sugars of seven carbons or more, and sugars with anything on their oxygens other than another sugar: `saccharides` finds a glycoside's or a sugar phosphate's sugar, but `classify` says `Other`.
- Branched and hydroxy fatty acids, ether lipids, sphingolipids, waxes and cardiolipin.
- Functional groups not listed above, such as ureas, carbamates, anhydrides, acyl halides, sulfonates and nitrogens in aromatic rings.
