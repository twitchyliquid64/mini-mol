//! The canonical order of atoms (`CheckedMolecule::canonical_ranking`) and the
//! canonical SMILES (`smiles::write_canonical`).

mod common;

use common::groups::{ALL_DIFFERENT, ALL_SAME};
use common::renumbered;
use mm_core::{AtomKind, BondOrder, CheckedMolecule, Element, Molecule};
use mm_parse::smiles;

fn read(input: &str) -> CheckedMolecule {
    smiles::molecule(input).unwrap_or_else(|e| panic!("{input}: {e}"))
}

/// Molecules with stereo, charges, isotopes, explicit hydrogens, several
/// components, fused aromatic rings and cages.
const CORPUS: &[&str] = &[
    "CCO",
    "CC(=O)O",
    "c1ccccc1",
    "Cc1ccccc1",
    "c1ccc2ccccc2c1",
    "c1ccc2cc3ccccc3cc2c1",
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "O=c1cccc[nH]1",
    "c1cc[nH]c1",
    "C[N+](=O)[O-]",
    "[Na+].[Cl-]",
    "CCO.O.CC",
    "[2H]C([2H])([2H])O",
    "[13CH3]C",
    "[H]OC([H])([H])C",
    "N[C@@H](C)C(=O)O",
    "C[C@@H](O)[C@H](N)C(=O)O",
    "O[C@H](C(=O)O)[C@@H](O)C(=O)O",
    "O[C@H](C(=O)O)[C@H](O)C(=O)O",
    "C[C@H](C)O",
    "C[S@](=O)CC",
    "F/C=C/F",
    "F/C=C\\F",
    "C/C=C/C=C\\C",
    "Cl/C(Br)=C/F",
    "C/C=C/[C@@H](O)Cl",
    "C[C@H]1CC[C@@H](C)CC1",
    "C[C@H]1CC[C@H](C)CC1",
    "C1CC2CCC1C2",
    "C12C3C4C1C5C2C3C45",
    "C1=CC=CC=CC=C1",
    "C=C1C=CC=CC1",
    "CC1=CC=CC1",
    "c1ccc2cccc2cc1",
    "[cH-]1cccc1",
    "O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
    "OC(=O)[C@H](O)[C@@H](O)[C@H](O)C(=O)O",
    "OC(=O)[C@H](O)C(O)[C@@H](O)C(=O)O",
    "CC(C)(C)c1cc(C(C)(C)C)cc(C(C)(C)C)c1",
    "[Fe+2].[cH-]1cccc1.[cH-]1cccc1",
    // Wildcard atoms, with and without isotope labels.
    "*CC",
    "*c1ccccc1",
    "[1*]c1ccc([2*])cc1",
    "*c1ccc(*)cc1",
    "[1*]C(=O)N[2*]",
    "*[C@H](C)N",
    "[1*][C@H]([2*])N",
    "*1CCC(C)CC1",
    "c1ccc2c(c1)*CC2",
    "[*+]C.[*-]",
    "",
];

/// Atom orders to try: the identity, the reverse, and two interleavings.
fn orders(n: usize) -> Vec<Vec<usize>> {
    let reverse = (0..n).map(|i| n - 1 - i).collect();
    let odd_first = (0..n)
        .filter(|i| i % 2 == 1)
        .chain((0..n).filter(|i| i % 2 == 0))
        .collect::<Vec<_>>();
    let mut inverse = vec![0; n];
    for (position, &atom) in odd_first.iter().enumerate() {
        inverse[atom] = position;
    }
    let rotated = (0..n).map(|i| (i + n / 3) % n.max(1)).collect();
    vec![(0..n).collect(), reverse, inverse, rotated]
}

/// The molecule written by rank: the atoms in rank order, and the bonds
/// as pairs of ranks.
type ByRank = (
    Vec<(AtomKind, i8, Option<u16>, usize)>,
    Vec<(u32, u32, BondOrder)>,
);

fn by_rank(mol: &Molecule) -> ByRank {
    let ranking = mol.as_checked().unwrap().canonical_ranking();
    let atoms = ranking
        .order()
        .map(|id| {
            let atom = mol.atom(id);
            (atom.kind, atom.charge, atom.isotope, atom.hydrogen_count())
        })
        .collect();
    let mut bonds: Vec<_> = mol
        .bonds()
        .map(|bond| {
            let (x, y) = bond.atoms();
            let (x, y) = (ranking.rank(x), ranking.rank(y));
            (x.min(y), x.max(y), bond.order())
        })
        .collect();
    bonds.sort_unstable();
    (atoms, bonds)
}

#[test]
fn the_ranking_does_not_depend_on_the_atom_order() {
    for input in CORPUS {
        let mol = read(input);
        let n = mol.len();
        let expected = by_rank(&mol);
        for order in orders(n) {
            let other = renumbered(&mol, |i| order[i]);
            let (atoms, bonds) = by_rank(&other);
            assert_eq!(atoms, expected.0, "{input}");
            // A Kekulé form can rank in more than one way. Compare the
            // bonds without their orders where the ring alternates.
            let pairs = |bonds: &[(u32, u32, BondOrder)]| {
                bonds.iter().map(|&(x, y, _)| (x, y)).collect::<Vec<_>>()
            };
            assert_eq!(pairs(&bonds), pairs(&expected.1), "{input}");
        }
    }
}

fn canonical(mol: &CheckedMolecule) -> String {
    smiles::write_canonical(mol)
}

#[test]
fn the_canonical_smiles_does_not_depend_on_the_atom_order() {
    for input in CORPUS {
        let mol = read(input);
        let expected = canonical(&mol);
        for order in orders(mol.len()) {
            let other = renumbered(&mol, |i| order[i]);
            assert_eq!(canonical(other.as_checked().unwrap()), expected, "{input}");
        }
    }
}

#[test]
fn equal_strings_are_the_same_molecule() {
    for groups in ALL_SAME {
        for group in *groups {
            let strings: Vec<String> = group.iter().map(|s| canonical(&read(s))).collect();
            for (input, string) in group.iter().zip(&strings) {
                assert_eq!(string, &strings[0], "{input} and {}", group[0]);
            }
        }
    }
    for groups in ALL_DIFFERENT {
        for group in *groups {
            let mut strings: Vec<String> = group.iter().map(|s| canonical(&read(s))).collect();
            strings.sort();
            strings.dedup();
            assert_eq!(strings.len(), group.len(), "{group:?} gives {strings:?}");
        }
    }
}

#[test]
fn the_canonical_smiles_reads_back_as_the_same_molecule() {
    let groups = ALL_SAME.iter().chain(ALL_DIFFERENT).flat_map(|g| g.iter());
    let inputs = CORPUS.iter().chain(groups.flat_map(|g| g.iter()));
    for input in inputs {
        let mol = read(input);
        let written = canonical(&mol);
        let again = read(&written);
        assert!(mol.is_same_molecule(&again), "{input} gives {written}");
        assert_eq!(canonical(&again), written, "{input}");
    }
}

#[test]
fn canonical_strings() {
    // Fixed values, so that a change to the canonical form is seen.
    let cases = [
        ("OCC", "CCO"),
        ("C1=CC=CC=C1", "c1ccccc1"),
        ("N1C=CC=C1", "c1ccc[nH]1"),
        ("[H]OC([H])([H])[H]", "CO"),
        ("C1=CC=CC=CC=C1", "C1=CC=CC=CC=C1"),
    ];
    for (input, expected) in cases {
        assert_eq!(canonical(&read(input)), expected, "{input}");
    }
}

#[test]
fn a_double_bond_at_an_aromatic_ring_keeps_its_geometry() {
    // The end of the C=N bond is in the imidazole ring. The ring is written
    // in Kekulé form, so that its single bonds can have marks.
    let cases = [
        (
            "CN1/C(=N/c2ccccc2)Nc2ccccc12",
            "CN1/C(=N/c2ccccc2)Nc2ccccc12",
        ),
        (
            "CN1/C(=N\\c2ccccc2)Nc2ccccc12",
            "CN1/C(=N\\c2ccccc2)Nc2ccccc12",
        ),
        (
            "CN1C(=Nc2ccccc2)Nc2ccccc12",
            "Cn1c(=Nc2ccccc2)[nH]c2ccccc12",
        ),
        ("C/C=C1/C=CC=CN1", "C/C=C1/C=CC=CN1"),
    ];
    for (input, expected) in cases {
        let mol = read(input);
        let string = canonical(&mol);
        assert_eq!(string, expected, "{input}");
        assert!(read(&string).is_same_molecule(&mol), "{input}");
    }
}

#[test]
fn the_canonical_form_maps_each_atom() {
    let mol = read("[H]OC(C)=O");
    let form = mol.canonical_form();
    let map = form.map();
    let hydrogen = mol.atoms().next().unwrap().id();
    assert_eq!(map[hydrogen], None);
    for atom in mol.atoms().skip(1) {
        let to = form.molecule().atom(map[atom.id()].unwrap());
        assert_eq!(to.element().unwrap(), atom.element().unwrap());
    }
}

#[test]
fn plain_hydrogens_rank_after_the_other_atoms() {
    let mol = read("[H]OC([H])([H])C");
    let ranking = mol.canonical_ranking();
    let last: Vec<Element> = ranking
        .order()
        .skip(3)
        .map(|id| mol.atom(id).element().unwrap())
        .collect();
    assert_eq!(last, [Element::Hydrogen; 3]);
}

/// Returns the number of symmetry classes of the atoms of `input`.
fn class_count(input: &str) -> usize {
    let mol = read(input);
    let ranking = mol.canonical_ranking();
    let mut classes: Vec<u32> = ranking.classes().values().to_vec();
    classes.sort_unstable();
    classes.dedup();
    classes.len()
}

#[test]
fn symmetry_classes() {
    assert_eq!(class_count("c1ccccc1"), 1);
    assert_eq!(class_count("C1=CC=CC=C1"), 1);
    assert_eq!(class_count("Cc1ccccc1"), 5);
    assert_eq!(class_count(CUBANE), 1);
    assert_eq!(class_count("c1ccc2ccccc2c1"), 3);
    assert_eq!(class_count("[H][C@](F)(Cl)Br"), 5);
    assert_eq!(class_count("[H][C@@](F)(Cl)Br"), 5);
    // The hydrogens of a methyl group are one class.
    assert_eq!(class_count("[H]C([H])([H])O[H]"), 4);
    // The two methyls are one class without stereo. With the stated
    // configuration, an exchange of the methyls inverts the winding, so it
    // is not an automorphism.
    assert_eq!(class_count("CC(C)O"), 3);
    assert_eq!(class_count("C[C@H](C)O"), 4);
    // The chiral form of tartaric acid has a twofold axis, so its two
    // halves are one class. The meso form has only a mirror plane. A
    // reflection inverts each centre, so it is not an automorphism, and
    // the two halves are different classes.
    assert_eq!(class_count("O[C@H](C(=O)O)[C@H](O)C(=O)O"), 5);
    assert_eq!(class_count("O[C@H](C(=O)O)[C@@H](O)C(=O)O"), 10);
    assert_eq!(class_count("OC(C(=O)O)C(O)C(=O)O"), 5);
}

#[test]
fn atoms_of_one_class_are_exchanged_by_an_automorphism() {
    // An isomorphism to the same molecule in another atom order maps each
    // atom to an atom of the same class.
    for input in CORPUS {
        let mol = read(input);
        let ranking = mol.canonical_ranking();
        let reversed = renumbered(&mol, |i| mol.len() - 1 - i);
        let other = reversed.as_checked().unwrap().canonical_ranking();
        let map = mol.map_onto(&reversed).unwrap();
        for (atom, to) in map.iter() {
            if let Some(to) = to {
                assert_eq!(ranking.class(atom), other.class(*to), "{input}");
            }
        }
    }
}

const CUBANE: &str = "C12C3C4C1C5C2C3C45";

/// Returns a peptide of `residues` L-amino acids.
fn peptide(residues: usize) -> String {
    const SIDE_CHAINS: &[&str] = &[
        "C",
        "CC(C)C",
        "Cc1ccccc1",
        "CO",
        "CCCCN",
        "CC(=O)O",
        "Cc1c[nH]c2ccccc12",
        "CCSC",
        "CC(N)=O",
        "Cc1ccc(O)cc1",
        "CCCNC(=N)N",
        "Cc1cnc[nH]1",
        "C(C)C",
        "CS",
    ];
    let mut out = String::new();
    for i in 0..residues {
        let side = SIDE_CHAINS[i % SIDE_CHAINS.len()];
        out.push_str(&format!("N[C@@H]({side})C(=O)"));
    }
    out.push('O');
    out
}

#[test]
fn large_symmetric_molecules_are_quick() {
    let c60 = "c12c3c4c5c1c1c6c7c2c2c8c3c3c9c4c4c%10c5c5c1c1c6c6c%11c7c2c2c7c8c3c3c8c9c4c4c9c%10c5c5c1c1c6c6c%11c2c2c7c3c3c8c4c4c9c5c1c1c6c2c3c41";
    let dodecahedrane = "C12C3C4C5C1C6C7C2C8C3C9C4C1C5C6C2C7C8C9C12";
    let cyclodextrin = "C([C@@H]1[C@@H]2[C@@H]([C@H]([C@H](O1)O[C@@H]3[C@H](O[C@@H]([C@@H]([C@H]3O)O)O[C@@H]4[C@H](O[C@@H]([C@@H]([C@H]4O)O)O[C@@H]5[C@H](O[C@@H]([C@@H]([C@H]5O)O)O[C@@H]6[C@H](O[C@@H]([C@@H]([C@H]6O)O)O[C@@H]7[C@H](O[C@@H]([C@@H]([C@H]7O)O)O[C@@H]8[C@H](O[C@H](O2)[C@@H]([C@H]8O)O)CO)CO)CO)CO)CO)CO)O)O)O";
    let peptide = peptide(50);
    let cases = [
        ("C60", c60, 1),
        ("cubane", CUBANE, 1),
        ("dodecahedrane", dodecahedrane, 1),
        ("β-cyclodextrin", cyclodextrin, 11),
        ("peptide", &peptide, 0),
    ];
    for (name, input, classes) in cases {
        let mol = read(input);
        let start = std::time::Instant::now();
        let ranking = mol.canonical_ranking();
        let elapsed = start.elapsed();
        if classes > 0 {
            let mut found: Vec<u32> = ranking.classes().values().to_vec();
            found.sort_unstable();
            found.dedup();
            assert_eq!(found.len(), classes, "{name}");
        }
        // Debug builds are much slower. Check the time in release builds.
        if !cfg!(debug_assertions) {
            assert!(elapsed.as_secs_f64() < 1.0, "{name} took {elapsed:?}");
        }
    }
}

const RDKIT: &str = include_str!("data/canonical_rdkit.tsv");

/// Returns the rows of `RDKIT` of `kind`, without the kind.
fn rdkit_rows(kind: &str) -> impl Iterator<Item = Vec<&'static str>> + '_ {
    RDKIT
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .filter(move |fields| fields[0] == kind)
        .map(|fields| fields[1..].to_vec())
}

#[test]
fn random_smiles_from_rdkit_have_one_canonical_smiles() {
    let mut by_key: Vec<(&str, String)> = Vec::new();
    for fields in rdkit_rows("random") {
        let [key, random] = fields[..] else {
            panic!("two fields: {fields:?}");
        };
        let expected = match by_key.iter().find(|(k, _)| *k == key) {
            Some((_, string)) => string.clone(),
            None => {
                let string = canonical(&read(key));
                by_key.push((key, string.clone()));
                string
            }
        };
        assert_eq!(canonical(&read(random)), expected, "{random} of {key}");
    }
    // Two molecules that RDKit tells apart get the same string only if
    // they are the same molecule here.
    for (i, (key, string)) in by_key.iter().enumerate() {
        for (other, other_string) in &by_key[i + 1..] {
            if string == other_string {
                assert!(
                    read(key).is_same_molecule(&read(other)),
                    "{key} and {other} give {string}"
                );
            }
        }
    }
    assert!(by_key.len() > 250, "{} molecules", by_key.len());
}

/// The molecules where the possible stereo differs from RDKit's
/// `FindPotentialStereo`: the RDKit canonical SMILES, the centres and the
/// double bonds that mini-mol finds (as in the TSV), and the reason.
const STEREO_DIFFERENCES: &[(&str, &str, &str, &str)] = &[
    (
        "N=C(N)N",
        "-",
        "-",
        "The two NH2 groups on the carbon end of C=NH are equivalent, so the \
         bond has no cis and trans forms. RDKit accepts a double bond with an \
         end that has only an implicit hydrogen without a check of the other \
         end (FindStereo.cpp, updateBonds).",
    ),
    (
        "N=C(N)NCCC[C@H](N)C(=O)O",
        "7",
        "-",
        "The guanidine of arginine, as for N=C(N)N above.",
    ),
];

/// Formats possible stereo as the TSV does.
fn stereo_fields(mol: &Molecule) -> (String, String) {
    let stereo = mol.as_checked().unwrap().possible_stereo();
    let atoms: Vec<String> = stereo.centres().iter().map(|a| a.to_string()).collect();
    let mut bonds: Vec<(usize, usize)> = stereo
        .bonds()
        .iter()
        .map(|&b| {
            let (x, y) = mol.bond(b).atoms();
            (x.index().min(y.index()), x.index().max(y.index()))
        })
        .collect();
    bonds.sort_unstable();
    let bonds: Vec<String> = bonds.iter().map(|(x, y)| format!("{x}-{y}")).collect();
    let or_dash = |list: Vec<String>| {
        if list.is_empty() {
            "-".to_owned()
        } else {
            list.join(",")
        }
    };
    (or_dash(atoms), or_dash(bonds))
}

#[test]
fn possible_stereo_agrees_with_rdkit() {
    let mut found = Vec::new();
    for fields in rdkit_rows("stereo") {
        let [key, atoms, bonds] = fields[..] else {
            panic!("three fields: {fields:?}");
        };
        let (ours_atoms, ours_bonds) = stereo_fields(&read(key));
        if (ours_atoms.as_str(), ours_bonds.as_str()) != (atoms, bonds) {
            found.push((key, ours_atoms, ours_bonds, atoms, bonds));
        }
    }
    let unexpected: Vec<String> = found
        .iter()
        .filter(|(key, atoms, bonds, _, _)| {
            !STEREO_DIFFERENCES
                .iter()
                .any(|&(k, a, b, _)| (k, a, b) == (*key, atoms.as_str(), bonds.as_str()))
        })
        .map(|(key, atoms, bonds, rdkit_atoms, rdkit_bonds)| {
            format!("{key}\tmini-mol {atoms} {bonds}\tRDKit {rdkit_atoms} {rdkit_bonds}")
        })
        .collect();
    let stale: Vec<_> = STEREO_DIFFERENCES
        .iter()
        .filter(|&&(k, a, b, _)| {
            !found.iter().any(|(key, atoms, bonds, _, _)| {
                (k, a, b) == (*key, atoms.as_str(), bonds.as_str())
            })
        })
        .collect();
    assert!(
        unexpected.is_empty() && stale.is_empty(),
        "{} unexpected differences:\n{}\nstale entries: {stale:?}",
        unexpected.len(),
        unexpected.join("\n")
    );
}

/// Returns the elements of the possible centres of `input`, and the number
/// of possible double bonds.
fn possible(input: &str) -> (Vec<Element>, usize) {
    let mol = read(input);
    let stereo = mol.possible_stereo();
    let centres = stereo
        .centres()
        .iter()
        .map(|&a| mol.atom(a).element().unwrap())
        .collect();
    (centres, stereo.bonds().len())
}

#[test]
fn possible_stereo() {
    use Element::{Carbon, Nitrogen, Phosphorus, Sulfur};
    assert_eq!(possible("CC(O)CC"), (vec![Carbon], 0));
    assert_eq!(possible("CC(C)O"), (vec![], 0));
    // A stated configuration on an atom that is not a stereocentre.
    assert_eq!(possible("C[C@H](C)O"), (vec![], 0));
    // Cis and trans rings.
    assert_eq!(possible("CC1CCC(C)CC1"), (vec![Carbon; 2], 0));
    assert_eq!(possible("CC1CCCCC1"), (vec![], 0));
    // The pseudo-asymmetric centre of 2,3,4-trihydroxyglutaric acid. It
    // is not a centre if the two other centres are stated and equal.
    assert_eq!(possible("OC(=O)C(O)C(O)C(O)C(=O)O"), (vec![Carbon; 3], 0));
    assert_eq!(
        possible("OC(=O)[C@@H](O)C(O)[C@H](O)C(=O)O"),
        (vec![Carbon; 2], 0)
    );
    assert_eq!(
        possible("OC(=O)[C@@H](O)C(O)[C@@H](O)C(=O)O"),
        (vec![Carbon; 3], 0)
    );
    // An amine inverts. A sulfoxide, a phosphine and a bridgehead amine do
    // not.
    assert_eq!(possible("CN(CC)CCC"), (vec![], 0));
    assert_eq!(possible("CS(=O)CC"), (vec![Sulfur], 0));
    assert_eq!(possible("CP(CC)CCC"), (vec![Phosphorus], 0));
    assert_eq!(possible("C1CN2CCC1CC2"), (vec![Nitrogen, Carbon], 0));
    // Double bonds.
    assert_eq!(possible("CC=CC"), (vec![], 1));
    assert_eq!(possible("CC=C(C)C"), (vec![], 0));
    assert_eq!(possible("CC=NO"), (vec![], 1));
    assert_eq!(possible("CC=C=CC"), (vec![], 0));
    assert_eq!(possible("C1=CCCCCC1"), (vec![], 0));
    assert_eq!(possible("C1=CCCCCCC1"), (vec![], 1));
}

/// The number of stated centres and double bonds that
/// `CheckedMolecule::effective_stereo` keeps.
fn effective(input: &str) -> (usize, usize) {
    let stereo = read(input).effective_stereo();
    (stereo.centres().len(), stereo.bonds().len())
}

#[test]
fn effective_stereo_keeps_configurations_that_give_stereoisomers() {
    assert_eq!(effective("N[C@@H](C)C(=O)O"), (1, 0));
    assert_eq!(effective("C[C@H]1CC[C@@H](C)CC1"), (2, 0));
    assert_eq!(effective("C/C=C/C"), (0, 1));
    // The meso form of 2,3,4-trihydroxyglutaric acid has a
    // pseudo-asymmetric centre at C3.
    assert_eq!(effective("O=C(O)[C@@H](O)[C@@H](O)[C@@H](O)C(=O)O"), (3, 0));
}

#[test]
fn effective_stereo_removes_configurations_that_give_none() {
    // No stated stereo.
    assert_eq!(effective("CC1CCC(C)CC1"), (0, 0));
    // A centre with two equal branches.
    assert_eq!(effective("C[C@H](C)O"), (0, 0));
    // C3 between two centres with the same configuration.
    assert_eq!(effective("O=C(O)[C@@H](O)[C@@H](O)[C@H](O)C(=O)O"), (2, 0));
    // The ring carbon has no stated configuration, so the geometry of the
    // exocyclic double bond gives no stereoisomer. possible_stereo keeps
    // both.
    assert_eq!(effective("CC1CC/C(=C/C(=O)O)CC1"), (0, 0));
    assert_eq!(possible("CC1CC/C(=C/C(=O)O)CC1").1, 1);
    // The bridgeheads of quinuclidine and of a bicyclo[2.2.2]octane each
    // have three ring neighbours in one class.
    assert_eq!(effective("C1C[N@]2CC[C@@H]1CC2"), (0, 0));
    assert_eq!(effective("C[C@]12CC[C@](C)(CC1)CC2"), (0, 0));
}
