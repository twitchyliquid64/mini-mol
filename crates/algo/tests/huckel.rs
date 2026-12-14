//! Tests `pi_systems` against published values for hydrocarbons. For a
//! hydrocarbon, this method is the simple Hückel method.

use mm_algo::{Cost, Gives, PiSystem, PiSystems, pi_systems};
use mm_core::Molecule;
use mm_parse::smiles;

fn read(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

fn systems(input: &str) -> PiSystems {
    pi_systems(&read(input)).unwrap()
}

/// The one π system of `input`.
fn system(input: &str) -> PiSystem {
    let found = systems(input);
    assert_eq!(found.len(), 1, "{input}");
    found[0].clone()
}

fn close(found: Option<f64>, expected: f64, what: &str) {
    let found = found.unwrap_or_else(|| panic!("{what}: none"));
    assert!(
        (found - expected).abs() < 5e-4,
        "{what}: {found} {expected}"
    );
}

#[test]
fn frontier_orbitals_of_hydrocarbons() {
    let golden = (5.0_f64.sqrt() - 1.0) / 2.0;
    for (input, electrons, homo, lumo) in [
        ("C=C", 2, 1.0, -1.0),
        ("C=CC=C", 4, golden, -golden),
        // 2 cos(3π/7).
        ("C=CC=CC=C", 6, 0.4450, -0.4450),
        ("c1ccccc1", 6, 1.0, -1.0),
        ("C1=CC=CC=C1", 6, 1.0, -1.0),
        ("c1ccc2ccccc2c1", 10, golden, -golden),
        (
            "c1ccc2cc3ccccc3cc2c1",
            14,
            2.0_f64.sqrt() - 1.0,
            1.0 - 2.0_f64.sqrt(),
        ),
        // In cyclobutadiene, the two electrons after the first pair share
        // a nonbonding level.
        ("C1=CC=C1", 4, 0.0, 0.0),
    ] {
        let found = system(input);
        assert_eq!(found.electrons, electrons, "{input}");
        close(found.homo, homo, input);
        close(found.lumo, lumo, input);
    }
}

#[test]
fn allyl_as_radical_and_anion() {
    for (input, electrons, homo, lumo) in [
        ("C=C[CH2]", 3, 0.0, 0.0),
        ("C=C[CH2-]", 4, 0.0, -(2.0_f64.sqrt())),
    ] {
        let found = system(input);
        assert_eq!(found.electrons, electrons, "{input}");
        assert_eq!(found.atoms.len(), 3, "{input}");
        close(found.homo, homo, input);
        close(found.lumo, lumo, input);
    }
    // The empty orbital of the cation is the same orbital. Only the charge
    // on the central carbon shifts it a little.
    let cation = system("C=C[CH2+]");
    assert_eq!(cation.electrons, 2);
    assert!(cation.lumo.unwrap().abs() < 0.1);
}

/// Localisation energies of alternant hydrocarbons. For these molecules,
/// the energies for an electrophile and a nucleophile are equal. The
/// values are from Streitwieser, *Molecular Orbital Theory for Organic
/// Chemists* (1961), after Wheland, *J. Am. Chem. Soc.* 1942, **64**, 900.
/// Atoms are given by their position in the SMILES, from 0.
#[test]
fn localisation_energies_of_alternant_hydrocarbons() {
    for (input, atom, expected) in [
        ("C=C", 0, 2.0),
        // 2(√5 − √2) at the end, and 2√5 − 2 at the centre.
        ("C=CC=C", 0, 1.644),
        ("C=CC=C", 1, 2.472),
        // 8 − 2(1 + √3).
        ("c1ccccc1", 0, 2.536),
        // Naphthalene: positions 2 and 1.
        ("c1ccc2ccccc2c1", 1, 2.480),
        ("c1ccc2ccccc2c1", 2, 2.299),
        // Anthracene: positions 1 and 9.
        ("c1ccc2cc3ccccc3cc2c1", 2, 2.231),
        ("c1ccc2cc3ccccc3cc2c1", 4, 2.013),
        // Phenanthrene: position 9.
        ("c1ccc2c(c1)ccc1ccccc12", 6, 2.298),
        // Biphenyl: positions 2 and 4.
        ("c1ccc(cc1)-c1ccccc1", 2, 2.400),
        ("c1ccc(cc1)-c1ccccc1", 0, 2.447),
        // Pyrene: position 1.
        ("c1cc2ccc3cccc4ccc(c1)c2c34", 1, 2.190),
    ] {
        let found = system(input);
        let part = found
            .atoms
            .iter()
            .find(|part| part.atom.index() == atom)
            .unwrap_or_else(|| panic!("{input}: no atom {atom}"));
        let what = format!("{input}, atom {atom}");
        close(part.electrophile_cost().energy(), expected, &what);
        close(part.nucleophile_cost().energy(), expected, &what);
        assert_eq!(part.pair_delocalisation(), Cost::NotPossible, "{what}");
    }
}

#[test]
fn azulene_reacts_with_electrophiles_and_nucleophiles_on_different_rings() {
    // Azulene is not alternant. An electrophile goes to the five-membered
    // ring, at position 1. A nucleophile goes to the seven-membered ring.
    let azulene = system("c1ccc2cccc2cc1");
    let best = |cost: fn(&mm_algo::PiAtom) -> Cost| {
        let energy = |part| cost(part).energy().unwrap();
        azulene
            .atoms
            .iter()
            .min_by(|a, b| energy(a).total_cmp(&energy(b)))
            .map(|part| part.atom.index())
            .unwrap()
    };
    let five = [3, 4, 5, 6, 7];
    assert!([4, 6].contains(&best(|part| part.electrophile_cost())));
    assert!(!five.contains(&best(|part| part.nucleophile_cost())));
    close(
        azulene.atoms[4].electrophile_cost().energy(),
        1.924,
        "azulene, position 1",
    );
}

#[test]
fn the_same_however_the_ring_is_written() {
    let (aromatic, kekule) = (system("Cc1ccccc1"), system("CC1=CC=CC=C1"));
    for (a, b) in aromatic.atoms.iter().zip(&kekule.atoms) {
        assert_eq!(a.atom, b.atom);
        close(
            a.electrophile_cost().energy(),
            b.electrophile_cost().energy().unwrap(),
            "toluene",
        );
    }
    // A nitro group in the charge-separated form and with two double bonds.
    let (apart, doubled) = (system("C=C[N+](=O)[O-]"), system("C=CN(=O)=O"));
    assert_eq!(apart.electrons, doubled.electrons);
    close(apart.lumo, doubled.lumo.unwrap(), "nitroethene");
    close(
        apart.atoms[0].nucleophile_cost().energy(),
        doubled.atoms[0].nucleophile_cost().energy().unwrap(),
        "nitroethene",
    );
}

#[test]
fn which_atoms_are_in_a_system() {
    let atoms = |input: &str| -> Vec<Vec<(usize, u8)>> {
        systems(input)
            .iter()
            .map(|s| {
                s.atoms
                    .iter()
                    .map(|p| (p.atom.index(), p.electrons()))
                    .collect()
            })
            .collect()
    };
    assert!(atoms("CCO").is_empty());
    // An amide: the carbon, the oxygen, and the lone pair of the nitrogen.
    // The methyls are in the model but are not listed.
    assert_eq!(atoms("CC(=O)N(C)C"), [[(1, 1), (2, 1), (3, 2)]]);
    // Two C=O groups with a CH₂ between them are two systems.
    assert_eq!(atoms("CC(=O)CC(C)=O").len(), 2);
    // A triple bond gives two perpendicular systems, as do the two double
    // bonds of an allene.
    assert_eq!(atoms("C#C"), [[(0, 1), (1, 1)], [(0, 1), (1, 1)]]);
    assert_eq!(atoms("C=C=C"), [[(0, 1), (1, 1)], [(1, 1), (2, 1)]]);
    // A halogen lone pair joins a ring. An empty orbital is a system alone.
    assert_eq!(atoms("Clc1ccccc1")[0].len(), 7);
    assert_eq!(atoms("CB(C)C"), [[(1, 0)]]);
    // The S=O bonds of a sulfone are not π bonds.
    assert!(atoms("CS(C)(=O)=O").is_empty());
    // The sulfur of SO₂ is sp² and has a p orbital, but its S=O bonds are
    // not π bonds either.
    assert!(atoms("O=S=O").is_empty());
}

/// What it costs to make a bond at `atom`, by its place in `input`.
fn cost(input: &str, atom: usize, of: fn(&PiSystems, mm_core::AtomId) -> Cost) -> f64 {
    let mol = read(input);
    let id = mol.atoms().nth(atom).unwrap().id();
    of(&pi_systems(&mol).unwrap(), id)
        .energy()
        .unwrap_or_else(|| panic!("{input}: atom {atom} has none"))
}

#[test]
fn pi_systems_give_the_costs_of_one_atom() {
    let mol = read("CC(=O)N(C)C#C");
    let pi = pi_systems(&mol).unwrap();
    let ids: Vec<_> = mol.atoms().map(|atom| atom.id()).collect();
    // A methyl is not in a system, and it has no costs.
    assert!(!pi.contains(ids[0]));
    assert_eq!(pi.of(ids[0]).count(), 0);
    assert_eq!(pi.electrophile_cost(ids[0]), Cost::NotPossible);
    // The C=O carbon can accept or give a pair. The nitrogen pair is
    // delocalised, and the nitrogen cannot accept another pair.
    assert!(pi.contains(ids[1]));
    assert!(pi.nucleophile_cost(ids[1]).energy().is_some());
    assert!(pi.electrophile_cost(ids[1]).energy().is_some());
    assert_eq!(pi.pair_delocalisation(ids[1]), Cost::NotPossible);
    assert!(pi.pair_delocalisation(ids[3]).energy().is_some());
    assert_eq!(pi.electrophile_cost(ids[3]), Cost::NotPossible);
    assert_eq!(pi.nucleophile_cost(ids[3]), Cost::NotPossible);
    // A carbon of the triple bond is in two systems. Its cost is the lower
    // of the two costs.
    let parts: Vec<f64> = pi
        .of(ids[5])
        .map(|(_, part)| part.electrophile_cost().energy().unwrap())
        .collect();
    assert_eq!(parts.len(), 2);
    assert!(parts[0] != parts[1]);
    let least = parts[0].min(parts[1]);
    assert_eq!(pi.electrophile_cost(ids[5]), Cost::Energy(least));
    // `of` returns each part with the system that contains it.
    for (system, part) in pi.of(ids[5]) {
        assert!(system.atoms.contains(part));
    }
    // An empty orbital has no electrons to give.
    let borane = read("CB(C)C");
    let boron = borane.atoms().nth(1).unwrap().id();
    let pi = pi_systems(&borane).unwrap();
    assert_eq!(pi.electrophile_cost(boron), Cost::NotPossible);
    assert_eq!(pi.nucleophile_cost(boron), Cost::Energy(0.0));
}

#[test]
fn where_an_electrophile_goes() {
    let to_e = |input, atom| cost(input, atom, PiSystems::electrophile_cost);
    // Markovnikov: the terminal carbon of propene, not the central carbon.
    assert!(to_e("CC=C", 2) < to_e("CC=C", 1));
    // Toluene, anisole and aniline react at 2 and 4, not 3. Nitrobenzene
    // reacts at 3.
    for (input, ortho) in [("Cc1ccccc1", 2), ("COc1ccccc1", 3), ("Nc1ccccc1", 2)] {
        let (meta, para) = (ortho + 1, ortho + 2);
        assert!(to_e(input, ortho) < to_e(input, meta), "{input}");
        assert!(to_e(input, para) < to_e(input, meta), "{input}");
        assert!(to_e(input, para) < to_e("c1ccccc1", 0), "{input}");
    }
    let nitrobenzene = "O=[N+]([O-])c1ccccc1";
    assert!(to_e(nitrobenzene, 5) < to_e(nitrobenzene, 4));
    assert!(to_e(nitrobenzene, 5) < to_e(nitrobenzene, 6));
    assert!(to_e(nitrobenzene, 5) > to_e("c1ccccc1", 0));
    // Pyrrole, furan and thiophene react next to the heteroatom. Indole
    // reacts at 3.
    for input in ["c1cc[nH]c1", "c1ccoc1", "c1ccsc1"] {
        assert!(to_e(input, 2) < to_e(input, 1), "{input}");
    }
    let indole = "c1ccc2[nH]ccc2c1";
    for other in [0, 1, 2, 5, 8] {
        assert!(to_e(indole, 6) < to_e(indole, other), "indole, {other}");
    }
    // Naphthalene reacts at 1.
    assert!(to_e("c1ccc2ccccc2c1", 2) < to_e("c1ccc2ccccc2c1", 1));
    // A stronger donor makes the far carbon more reactive. An enolate is
    // not in the list: its O⁻ has the parameters of the O of a C=O, so that
    // both of its resonance forms give the same costs. `mm-react` adds the
    // effect of the negative charge.
    let far = ["C=C", "CC=C", "CC(C)=C", "C=COC", "C=CN(C)C"];
    let ends: Vec<usize> = vec![0, 2, 3, 0, 0];
    for pair in far.iter().zip(&ends).collect::<Vec<_>>().windows(2) {
        let ((less, &a), (more, &b)) = (pair[0], pair[1]);
        assert!(to_e(more, b) < to_e(less, a), "{more} before {less}");
    }
}

#[test]
fn where_a_nucleophile_goes() {
    let to_n = |input, atom| cost(input, atom, PiSystems::nucleophile_cost);
    // The carbon of a C=O is more reactive when its neighbours donate
    // less.
    let carbonyls = [
        "CC(=O)[O-]",
        "CC(=O)N(C)C",
        "CC(=O)OC",
        "CC(=O)SC",
        "CC(C)=O",
        "CC=O",
        "C=O",
    ];
    for pair in carbonyls.windows(2) {
        let (less, more) = (pair[0], pair[1]);
        let at = |input: &str| usize::from(input != "C=O");
        assert!(
            to_n(more, at(more)) < to_n(less, at(less)),
            "{more} before {less}"
        );
    }
    assert!(to_n("CC(=O)Cl", 1) <= to_n("CC=O", 1) + 0.01);
    assert!(to_n("CC(=O)C(F)(F)F", 1) < to_n("CC(C)=O", 1));
    // The far carbon of an enone, an acrylate, an acrylamide, acrylonitrile,
    // a nitroalkene and a vinyl sulfone reacts. The near carbon does not.
    for input in [
        "C=CC(C)=O",
        "C=CC(=O)OC",
        "C=CC(=O)N",
        "C=CC#N",
        "C=C[N+](=O)[O-]",
        "C=CS(C)(=O)=O",
    ] {
        assert!(to_n(input, 0) < to_n(input, 1), "{input}");
        assert!(to_n(input, 0) < to_n("C=C", 0) - 0.4, "{input}");
    }
    // Pyridine reacts at 2 and 4, not 3. Nitrobenzene reacts at 2 and 4.
    let pyridine = "n1ccccc1";
    assert!(to_n(pyridine, 1) < to_n(pyridine, 2));
    assert!(to_n(pyridine, 3) < to_n(pyridine, 2));
    let nitrobenzene = "O=[N+]([O-])c1ccccc1";
    assert!(to_n(nitrobenzene, 4) < to_n(nitrobenzene, 5));
    assert!(to_n(nitrobenzene, 6) < to_n(nitrobenzene, 5));
    // Methyls, phenyls and a nitrogen on a cation stabilise it.
    assert_eq!(to_n("[CH3+]", 0), 0.0);
    let cations = [
        ("[CH3+]", 0),
        ("C[C+](C)C", 1),
        ("c1ccccc1[CH+]c1ccccc1", 6),
    ];
    for pair in cations.windows(2) {
        assert!(to_n(pair[0].0, pair[0].1) < to_n(pair[1].0, pair[1].1));
    }
    assert!(to_n("C[C+](C)C", 1) < to_n("C=[N+](C)C", 0));
}

#[test]
fn lone_pair_delocalisation_energies_are_in_order() {
    let gain = |input, atom| cost(input, atom, PiSystems::pair_delocalisation);
    // A pair gains more from a C=O than from a ring. It gains most when it
    // is part of an aromatic sextet.
    let amide = gain("CC(=O)N(C)C", 3);
    let aniline = gain("Nc1ccccc1", 0);
    let pyrrole = gain("c1cc[nH]c1", 3);
    assert!(aniline < amide && amide < pyrrole);
    assert!(aniline > 0.2);
    // A chlorine pair gains almost nothing.
    assert!(gain("Clc1ccccc1", 0) < 0.15);
}

#[test]
fn a_large_system() {
    // A chain of 300 carbons is larger than the limit for per-atom costs.
    // The orbitals are calculated, but the costs are not.
    let polyene = system(&"C=C".repeat(150));
    assert_eq!(polyene.atoms.len(), 300);
    assert!(polyene.homo.unwrap() > 0.0 && polyene.homo.unwrap() < 0.02);
    for part in &polyene.atoms {
        assert_eq!(part.electrophile_cost(), Cost::TooLarge);
        assert_eq!(part.nucleophile_cost(), Cost::TooLarge);
        // This is not because of size: a C=C carbon has no lone pair.
        assert_eq!(part.pair_delocalisation(), Cost::NotPossible);
    }
    // The 60 atoms of fullerene are within the limit.
    let c60 = "c12c3c4c5c1c1c6c7c2c2c8c3c3c9c4c4c%10c5c5c1c1c6c6c%11c7c2c2c7c8c3c3c8c9c4c4c9c%10c5c5c1c1c6c6c%11c2c2c7c3c3c8c4c4c9c5c1c1c6c2c3c41";
    let c60 = system(c60);
    assert_eq!(c60.atoms.len(), 60);
    // All atoms are equivalent.
    let first = c60.atoms[0].electrophile_cost().energy().unwrap();
    for part in &c60.atoms {
        close(part.electrophile_cost().energy(), first, "fullerene");
    }
    close(c60.homo, 0.618, "fullerene");
    close(c60.lumo, -0.139, "fullerene");
}

#[test]
fn the_electrons_an_atom_contributes_decide_which_costs_it_has() {
    // An amide: the carbonyl carbon and oxygen give one electron each, and
    // the nitrogen gives its pair. The pair has a delocalisation energy
    // instead of the two bond costs.
    let amide = system("CC(=O)N(C)C");
    let gives: Vec<Gives> = amide.atoms.iter().map(|part| part.gives).collect();
    let [carbon, oxygen, nitrogen] = gives[..] else {
        panic!("{gives:?}");
    };
    for one in [carbon, oxygen] {
        let Gives::One {
            electrophile_cost,
            nucleophile_cost,
        } = one
        else {
            panic!("{one:?}");
        };
        assert!(electrophile_cost.energy().is_some());
        assert!(nucleophile_cost.energy().is_some());
    }
    let Gives::Pair { delocalisation } = nitrogen else {
        panic!("{nitrogen:?}");
    };
    assert!(delocalisation.energy().unwrap() > 0.5);
    let pair = amide.atoms[2];
    assert_eq!(pair.electrons(), 2);
    assert_eq!(pair.electrophile_cost(), Cost::NotPossible);
    assert_eq!(pair.nucleophile_cost(), Cost::NotPossible);
    assert_eq!(pair.pair_delocalisation(), delocalisation);

    // The allyl cation: its empty end gives no electrons. But the system
    // can give a pair at that atom, and it accepts a pair there easily.
    let allyl = system("[CH2+]C=C");
    let empty = allyl.atoms[0];
    assert_eq!(empty.electrons(), 0);
    let Gives::Nothing {
        electrophile_cost,
        nucleophile_cost,
    } = empty.gives
    else {
        panic!("{:?}", empty.gives);
    };
    assert!(electrophile_cost.energy().is_some());
    assert!(nucleophile_cost.energy().unwrap() < 1.5);
    assert_eq!(empty.pair_delocalisation(), Cost::NotPossible);
}

/// Returns the electrophile cost, the nucleophile cost and the pair
/// delocalisation of each atom of `input`, in order of atom. An atom that
/// gives a pair has its delocalisation in place of its electrophile cost,
/// because the two are the same localisation energy.
fn costs(input: &str) -> Vec<(Option<f64>, Option<f64>)> {
    let mol = read(input);
    let pi = pi_systems(&mol).unwrap();
    mol.atoms()
        .map(|atom| {
            let giving = pi
                .electrophile_cost(atom.id())
                .energy()
                .or(pi.pair_delocalisation(atom.id()).energy());
            (giving, pi.nucleophile_cost(atom.id()).energy())
        })
        .collect()
}

/// Returns `true` if the two lists of costs are equal to 1e-9. An atom
/// that gives a pair in one form has no nucleophile cost in that form, so a
/// missing nucleophile cost matches any value.
fn same_costs(a: &[(Option<f64>, Option<f64>)], b: &[(Option<f64>, Option<f64>)]) -> bool {
    let close = |x: Option<f64>, y: Option<f64>| match (x, y) {
        (Some(x), Some(y)) => (x - y).abs() < 1e-9,
        (None, None) => true,
        _ => false,
    };
    let close_or_missing =
        |x: Option<f64>, y: Option<f64>| x.is_none() || y.is_none() || close(x, y);
    a.len() == b.len()
        && a.iter()
            .zip(b)
            .all(|(x, y)| close(x.0, y.0) && close_or_missing(x.1, y.1))
}

#[test]
fn the_costs_do_not_depend_on_the_resonance_form() {
    // Each pair writes one molecule with the same order of atoms.
    let pairs = [
        ("[CH2-]C(C)=O", "C=C(C)[O-]"),
        ("C=C[CH2+]", "[CH2+]C=C"),
        ("C=C[CH2-]", "[CH2-]C=C"),
        ("NC(C)=[NH2+]", "[NH2+]=C(C)N"),
        ("CO[CH+]c1ccccc1", "C[O+]=Cc1ccccc1"),
        ("[n-]1ccnc1", "n1cc[n-]c1"),
    ];
    for (a, b) in pairs {
        assert!(
            same_costs(&costs(a), &costs(b)),
            "{a} and {b}: {:?} {:?}",
            costs(a),
            costs(b)
        );
    }
}

#[test]
fn the_carbons_of_tropylium_have_one_cost() {
    // The SMILES write the charge on a different atom of the ring.
    for input in [
        "[CH+]1C=CC=CC=C1",
        "C1=C[CH+]C=CC=C1",
        "C1=CC=C[CH+]C=C1",
        "C1=CC=CC=C[CH+]1",
    ] {
        let found = costs(input);
        assert!(
            found.iter().all(|c| same_costs(&[*c], &[found[0]])),
            "{input}: {found:?}"
        );
    }
}
