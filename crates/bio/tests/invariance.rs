//! Tests that what is recognised does not depend on how a molecule is
//! represented: the order of its atoms, explicit or implicit hydrogens, or
//! a round trip through SMILES.

use mm_algo::neutralise;
use mm_bio::sequence::NucleicKind;
use mm_bio::{
    AminoAcid, CCap, Carbonyl, Chirality, Classification, End, FattyAcid, Lipid, NCap,
    Noncanonical, Residue, Sugar, Unit, Variant, classify, nucleic_acids, peptides, residues,
};
use mm_core::{
    Atom, AtomId, BondOrder, CheckedMolecule, Element, Hydrogens, Molecule, MoleculeBuilder,
    Neighbour,
};
use mm_parse::smiles;

fn read(input: &str) -> CheckedMolecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_checked()
}

/// Returns the same molecule, represented in another way. Atom `i` becomes
/// atom `order(i)`. If `explicit` is true, each implicit hydrogen becomes
/// an explicit hydrogen atom, after the other atoms.
fn held(mol: &Molecule, order: impl Fn(usize) -> usize, explicit: bool) -> Molecule {
    let n = mol.len();
    let old: Vec<_> = mol.atoms().collect();
    let mut from = vec![0; n];
    for i in 0..n {
        from[order(i)] = i;
    }
    let mut b = MoleculeBuilder::new();
    let new: Vec<AtomId> = from
        .iter()
        .map(|&i| {
            let mut atom: Atom = *old[i];
            if explicit {
                atom.hydrogens = Some(0);
            }
            b.add_atom(atom)
        })
        .collect();
    let id = |old: AtomId| new[order(old.index())];
    for bond in mol.bonds() {
        let (x, y) = bond.atoms();
        if bond.is_stated_aromatic() {
            let order = bond.order().try_into().expect("single or double");
            b.add_aromatic_bond(id(x), id(y), order).unwrap();
        } else {
            b.add_bond(id(x), id(y), bond.order()).unwrap();
        }
    }
    // Record, for each atom, the explicit hydrogen that replaces its first
    // implicit hydrogen.
    let mut first_hydrogen = vec![None; n];
    if explicit {
        for atom in &old {
            for _ in 0..atom.hydrogens.unwrap_or(0) {
                let mut hydrogen: Atom = Element::Hydrogen.into();
                hydrogen.hydrogens = Some(0);
                let h = b.add_atom(hydrogen);
                b.add_bond(id(atom.id()), h, BondOrder::Single).unwrap();
                first_hydrogen[atom.id().index()].get_or_insert(h);
            }
        }
    }
    for centre in mol.stereocentres() {
        let neighbours = centre.neighbours().map(|n| match n {
            Neighbour::Atom(a) => Neighbour::Atom(id(a)),
            Neighbour::Hydrogen => {
                first_hydrogen[centre.centre().index()].map_or(Neighbour::Hydrogen, Neighbour::Atom)
            }
            other => other,
        });
        b.set_tetrahedral(id(centre.centre()), neighbours, centre.winding())
            .unwrap();
    }
    for bond in mol.bonds() {
        if let Some(stereo) = bond.stereo() {
            let (x, y) = bond.atoms();
            let (beside_x, beside_y) = stereo.references();
            b.set_bond_stereo(
                (id(x), id(beside_x)),
                (id(y), id(beside_y)),
                stereo.geometry(),
            )
            .unwrap();
        }
    }
    b.build(Hydrogens::AsStated).unwrap()
}

/// The new index of each atom when the atoms of a molecule are reordered.
type Order = Box<dyn Fn(usize) -> usize>;

/// Returns each representation of `mol` that the tests compare, with a
/// name for each. The representations differ in atom order, in explicit
/// or implicit hydrogens, and include a round trip through SMILES.
fn every_way(mol: &Molecule) -> Vec<(String, CheckedMolecule)> {
    let n = mol.len();
    // A step that is coprime with n visits every atom.
    let gcd = |mut a: usize, mut b: usize| {
        while b != 0 {
            (a, b) = (b, a % b);
        }
        a
    };
    let step = (7..).find(|&k| gcd(k, n.max(1)) == 1).unwrap();
    let orders: [(&str, Order); 3] = [
        ("as written", Box::new(|i| i)),
        ("backwards", Box::new(move |i| n - 1 - i)),
        ("scattered", Box::new(move |i| (i * step + 3) % n)),
    ];
    let mut ways = Vec::new();
    for (name, order) in &orders {
        for explicit in [false, true] {
            let hydrogens = if explicit { "hydrogen atoms" } else { "counts" };
            ways.push((
                format!("{name}, {hydrogens}"),
                held(mol, order, explicit).checked().unwrap(),
            ));
        }
    }
    ways.push((
        "through SMILES".to_owned(),
        read(&smiles::write(&held(mol, &orders[2].1, false))),
    ));
    ways
}

/// The properties of a residue, without its atom ids.
#[derive(Debug, Clone, PartialEq)]
struct Facts {
    amino_acid: Option<AminoAcid>,
    variant: Option<Variant>,
    chirality: Chirality,
    ends: (End<NCap>, End<CCap>),
    n_methyl: bool,
    charge: i8,
    side_chain_atoms: usize,
    /// The sorted names of the residue's atoms.
    names: Vec<&'static str>,
}

fn facts(mol: &Molecule, residue: &Residue) -> Facts {
    let heavy = |id: &&AtomId| !mol.atom(**id).is(Element::Hydrogen);
    Facts {
        amino_acid: residue.amino_acid(),
        variant: residue.variant(),
        chirality: residue.chirality,
        ends: (residue.n_end, residue.c_end),
        n_methyl: residue.n_methyl,
        charge: residue.side_chain_charge,
        side_chain_atoms: residue.side_chain.iter().filter(heavy).count(),
        names: {
            let mut names: Vec<_> = residue.names().iter().map(|n| n.0.name()).collect();
            names.sort();
            names
        },
    }
}

/// What is recognised in a molecule, in terms that do not depend on how
/// the molecule is represented.
#[derive(Debug, PartialEq)]
enum Reading {
    AminoAcid(Facts),
    Residue(Facts),
    Peptide(bool, Vec<Facts>),
    /// The variant also holds the sorted atom names of each nucleotide.
    Nucleic(
        NucleicKind,
        bool,
        String,
        Vec<Sugar>,
        Vec<Vec<&'static str>>,
    ),
    /// The name of each sugar, and the two ends of each bond between
    /// them: a sugar's name and the number of its carbon. The lists are
    /// sorted because the units are in atom order, which changes. A bond
    /// between two anomeric carbons is listed from the earlier unit.
    Sugar(Vec<String>, Vec<[(String, usize); 2]>),
    /// The kind of lipid, with its chains sorted.
    Lipid(String),
    Other,
}

/// Returns the cyclic rotation of the ring members that sorts first. A
/// ring can start at any member, so this gives one form to compare.
fn turned<T: Clone + std::fmt::Debug>(ring: &[T]) -> Vec<T> {
    (0..ring.len().max(1))
        .map(|by| {
            let mut turned = ring.to_vec();
            turned.rotate_left(by);
            turned
        })
        .min_by_key(|turned| format!("{turned:?}"))
        .unwrap()
}

fn reading(mol: &CheckedMolecule) -> Reading {
    match classify(mol).unwrap() {
        Classification::AminoAcid(residue) => Reading::AminoAcid(facts(mol, &residue)),
        Classification::AminoAcidResidue(residue) => Reading::Residue(facts(mol, &residue)),
        Classification::Peptide(peptide) => {
            let all: Vec<Facts> = peptide.units.iter().map(|r| facts(mol, r)).collect();
            let all = if peptide.cyclic { turned(&all) } else { all };
            Reading::Peptide(peptide.cyclic, all)
        }
        Classification::NucleicAcid(found) => {
            let letters: Vec<char> = found.units.iter().map(|n| n.letter()).collect();
            let sugars: Vec<Sugar> = found.units.iter().map(|n| n.sugar).collect();
            let names: Vec<Vec<&str>> = found
                .units
                .iter()
                .map(|n| {
                    let mut names: Vec<_> = n.names().iter().map(|a| a.0.name()).collect();
                    names.sort();
                    names
                })
                .collect();
            let (letters, sugars, names) = if found.cyclic {
                (turned(&letters), turned(&sugars), turned(&names))
            } else {
                (letters, sugars, names)
            };
            Reading::Nucleic(
                found.kind(),
                found.cyclic,
                letters.into_iter().collect(),
                sugars,
                names,
            )
        }
        Classification::Saccharide(sugar) => {
            let name = |unit: usize| sugar.units[unit].name();
            let mut names: Vec<String> = (0..sugar.units.len()).map(name).collect();
            let mut links: Vec<_> = sugar
                .links
                .iter()
                .map(|link| {
                    let anomeric = match sugar.units[link.from].carbonyl {
                        Carbonyl::Aldose => 1,
                        Carbonyl::Ketose => 2,
                    };
                    let mut ends = [(name(link.from), anomeric), (name(link.to), link.position)];
                    ends.sort();
                    ends
                })
                .collect();
            names.sort();
            links.sort();
            Reading::Sugar(names, links)
        }
        Classification::Lipid(found) => {
            let sorted = |chains: &[FattyAcid]| {
                let mut each: Vec<String> = chains.iter().map(|c| c.shorthand()).collect();
                each.sort();
                each.join(" ")
            };
            Reading::Lipid(match found {
                Lipid::FattyAcid(acid) => format!("fatty acid {:?}", acid.name()),
                Lipid::Glyceride(found) => format!("{} {}", found.name(), sorted(&found.chains)),
                Lipid::Phospholipid(found) => {
                    format!("{:?} {}", found.head, sorted(&found.chains))
                }
                Lipid::Steroid(found) => format!("steroid {}", found.nucleus.len()),
            })
        }
        Classification::Other => Reading::Other,
    }
}

/// Returns molecules with no charges. Explicit hydrogen atoms do not
/// change what is recognised in them.
fn neutral() -> Vec<String> {
    let mut all: Vec<String> = AminoAcid::ALL
        .iter()
        .map(|a| a.smiles().to_owned())
        .collect();
    all.extend(
        Variant::ALL
            .iter()
            .filter(|&&v| v != Variant::HisProtonated)
            .map(|v| v.smiles().to_owned()),
    );
    all.extend(Noncanonical::ALL.iter().map(|n| n.smiles().to_owned()));
    all.extend(
        [
            // These are D-alanine, alanine with no stereo, sarcosine and ornithine.
            "N[C@H](C)C(=O)O",
            "NC(C)C(=O)O",
            "CNCC(=O)O",
            "NCCC[C@H](N)C(=O)O",
            // These are residues with open ends.
            "[NH][C@@H](C)[C]=O",
            "[N]1CCC[C@H]1[C]=O",
            // These are Met-enkephalin and a chain of the difficult side chains.
            "N[C@@H](Cc1ccc(O)cc1)C(=O)NCC(=O)NCC(=O)N[C@@H](Cc1ccccc1)C(=O)N[C@@H](CCSC)C(=O)O",
            "N[C@@H](Cc1c[nH]cn1)C(=O)N1CCC[C@H]1C(=O)N[C@@H](CCCNC(=N)N)C(=O)N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O",
            // This chain is capped and has a phosphoserine and an N-methylalanine.
            "CC(=O)NCC(=O)N[C@@H](COP(=O)(O)O)C(=O)N(C)[C@@H](C)C(=O)N",
            // This chain has D and L residues, an ornithine, and a methyl ester.
            "N[C@H](C)C(=O)N[C@@H](CCCN)C(=O)N[C@@H](C)C(=O)OC",
            // These are cyclo(Gly-Ala), cyclo(Ala-Val-Ser-Phe), glutathione, and two
            // chains joined by a disulfide bridge.
            "C1C(=O)N[C@@H](C)C(=O)N1",
            "C[C@H]1NC(=O)[C@H](Cc2ccccc2)NC(=O)[C@H](CO)NC(=O)[C@H](C(C)C)NC1=O",
            "N[C@@H](CCC(=O)N[C@@H](CS)C(=O)NCC(=O)O)C(=O)O",
            "N[C@@H](CSSC[C@H](NC(=O)[C@H](C)N)C(=O)O)C(=O)NCC(=O)NCC(=O)O",
            // These are d(GAT), r(GAU), adenosine, ATP, aspirin and caffeine.
            "OCC1OC(n2cnc3c(=O)[nH]c(N)nc23)CC1OP(=O)(O)OCC1OC(n2cnc3c(N)ncnc23)CC1OP(=O)(O)OCC1OC(n2cc(C)c(=O)[nH]c2=O)CC1O",
            "OCC1OC(n2cnc3c(=O)[nH]c(N)nc23)C(O)C1OP(=O)(O)OCC1OC(n2cnc3c(N)ncnc23)C(O)C1OP(=O)(O)OCC1OC(n2ccc(=O)[nH]c2=O)C(O)C1O",
            "Nc1ncnc2c1ncn2[C@@H]1O[C@H](CO)[C@@H](O)[C@H]1O",
            "Nc1ncnc2c1ncn2C1OC(COP(=O)(O)OP(=O)(O)OP(=O)(O)O)C(O)C1O",
            "CC(=O)Oc1ccccc1C(=O)O",
            "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
            // These are α-D-glucose as a ring, open D-fructose, sucrose and lactose.
            "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O)O)O)O)O",
            "C([C@H]([C@H]([C@@H](C(=O)CO)O)O)O)O",
            "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O[C@]2([C@H]([C@@H]([C@H](O2)CO)O)O)CO)O)O)O)O",
            "C([C@@H]1[C@@H]([C@@H]([C@H]([C@@H](O1)O[C@@H]2[C@H](O[C@H]([C@@H]([C@H]2O)O)O)CO)O)O)O)O",
            // These are linoleic acid, a triglyceride, a phosphatidylethanolamine
            // and cholesterol.
            r"CCCCC/C=C\C/C=C\CCCCCCCC(=O)O",
            r"CCCCCCCCCCCC(=O)OCC(OC(=O)CCCCCCC/C=C\CCCCCCCC)COC(=O)CCCCCCCCCCCCCCC",
            "CCCCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)(O)OCCN)OC(=O)CCCCCCCCCCCCC",
            "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C",
        ]
        .map(str::to_owned),
    );
    all
}

/// Molecules with charges. Neutralisation removes a charge only from an
/// atom with implicit hydrogens. With explicit hydrogen atoms, these
/// molecules stay charged.
const CHARGED: [&str; 8] = [
    "CCCCCCCCCCCCCCCC(=O)[O-]",
    "CCCCCCCCCCCCCCCC(=O)OC[C@H](COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCC",
    "[NH3+][C@@H](C)C(=O)[O-]",
    "[NH3+][C@@H](CCCC[NH3+])C(=O)[O-]",
    "N[C@@H](Cc1c[nH]c[nH+]1)C(=O)O",
    "[NH3+][C@@H](COP(=O)([O-])[O-])C(=O)[O-]",
    "[NH3+]CC(=O)N[C@@H](CCCNC(N)=[NH2+])C(=O)N[C@@H](CC(=O)[O-])C(=O)[O-]",
    "OCC1OC(n2cnc3c(N)ncnc23)CC1OP(=O)([O-])OCC1OC(n2cc(C)c(=O)[nH]c2=O)CC1O",
];

#[test]
fn recognition_does_not_depend_on_the_representation() {
    for input in neutral() {
        let mol = read(&input);
        let expected = reading(&mol);
        for (way, other) in every_way(&mol) {
            assert_eq!(reading(&other), expected, "{input}, {way}");
        }
    }
    for input in CHARGED {
        let mol = read(input);
        let expected = reading(&mol);
        assert_ne!(expected, Reading::Other, "{input}");
        for (way, other) in every_way(&mol) {
            assert_eq!(reading(&other), expected, "{input}, {way}");
        }
    }
}

#[test]
fn the_finders_agree_with_each_other() {
    for input in neutral().iter().map(String::as_str).chain(CHARGED) {
        let mol = read(input);
        let found = residues(&mol).unwrap();
        // Every residue is in exactly one run. Except at a bridge, no atom is
        // in the backbone or side chain of two residues.
        let runs = peptides(&mol).unwrap();
        let in_runs: usize = runs.iter().map(|run| run.units.len()).sum();
        assert_eq!(in_runs, found.len(), "{input}");
        let mut backbone: Vec<AtomId> = found
            .iter()
            .flat_map(|r| [r.nitrogen, r.alpha, r.carbonyl])
            .collect();
        backbone.sort();
        backbone.dedup();
        assert_eq!(backbone.len(), 3 * found.len(), "{input}");
        for residue in &found {
            assert!(mol.atom(residue.nitrogen).is(Element::Nitrogen));
            assert!(mol.atom(residue.alpha).is(Element::Carbon));
            assert!(mol.atom(residue.carbonyl).is(Element::Carbon));
            assert!(mol.bond_between(residue.nitrogen, residue.alpha).is_some());
            assert!(mol.bond_between(residue.alpha, residue.carbonyl).is_some());
            assert!(residue.side_chain.iter().all(|id| !backbone.contains(id)));
            assert!(residue.side_chain.is_sorted());
            for (name, id) in residue.names().iter() {
                assert!(name.name().starts_with(mol.atom(id).symbol()));
                let in_residue = residue.side_chain.contains(&id) || backbone.contains(&id);
                assert!(in_residue || mol.bond_between(id, residue.carbonyl).is_some());
            }
        }
        // In a run, the C end of each residue joins the N end of the next one.
        for run in &runs {
            let n = run.units.len();
            for (i, residue) in run.units.iter().enumerate() {
                let joined_on = i + 1 < n || run.cyclic;
                assert_eq!(residue.c_end == End::Peptide, joined_on, "{input}");
                let next = &run.units[(i + 1) % n];
                if joined_on {
                    assert!(
                        mol.bond_between(residue.carbonyl, next.nitrogen).is_some(),
                        "{input}"
                    );
                    assert_eq!(next.n_end, End::Peptide, "{input}");
                }
            }
        }
        // Each nucleotide is also in one run, and its base is bonded to its
        // anomeric carbon.
        for run in nucleic_acids(&mol).unwrap() {
            for nucleotide in &run.units {
                assert!(mol.atom(nucleotide.anomeric).is(Element::Carbon));
                assert!(
                    nucleotide
                        .base_atoms
                        .iter()
                        .any(|&id| mol.bond_between(id, nucleotide.anomeric).is_some()),
                    "{input}"
                );
            }
        }
        // Removing the charges first changes only the charges.
        let neutral = neutralise(&mol).checked().unwrap();
        let letters = |mol: &CheckedMolecule| -> Vec<char> {
            residues(mol).unwrap().iter().map(Residue::letter).collect()
        };
        assert_eq!(letters(&neutral), letters(&mol), "{input}");
        assert!(
            residues(&neutral)
                .unwrap()
                .iter()
                .all(|r| r.side_chain_charge == 0)
        );
    }
}
