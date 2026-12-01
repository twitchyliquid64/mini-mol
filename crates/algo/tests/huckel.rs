//! `pi_systems`, against the values in print for hydrocarbons, which the
//! method here treats as plain Hückel theory does.

use mm_algo::{PiSystem, pi_systems};
use mm_core::Molecule;
use mm_parse::smiles;

fn read(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

fn systems(input: &str) -> Vec<PiSystem> {
    pi_systems(&read(input))
}

/// The one π system of `input`.
fn system(input: &str) -> PiSystem {
    let mut found = systems(input);
    assert_eq!(found.len(), 1, "{input}");
    found.remove(0)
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
        // Cyclobutadiene's two electrons past the first pair share a level
        // that neither bonds nor antibonds.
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
    // The cation's empty orbital is the same one, but for the pull of the
    // charge on the carbon between.
    let cation = system("C=C[CH2+]");
    assert_eq!(cation.electrons, 2);
    assert!(cation.lumo.unwrap().abs() < 0.1);
}

/// Localisation energies of alternant hydrocarbons, for which that to an
/// electrophile and that to a nucleophile are one number. As tabulated by
/// Streitwieser, *Molecular Orbital Theory for Organic Chemists* (1961),
/// after Wheland, *J. Am. Chem. Soc.* 1942, **64**, 900. Atoms are
/// given by their place in the SMILES, from 0.
#[test]
fn localisation_energies_of_alternant_hydrocarbons() {
    for (input, atom, expected) in [
        ("C=C", 0, 2.0),
        // 2(√5 − √2) at the end, and 2√5 − 2 inside.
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
        close(part.to_electrophile, expected, &what);
        close(part.to_nucleophile, expected, &what);
    }
}

#[test]
fn azulene_takes_each_at_a_different_ring() {
    // Not alternant: an electrophile goes to the ring of five, at position
    // 1, and a nucleophile to the ring of seven, at 4 or 6.
    let azulene = system("c1ccc2cccc2cc1");
    let best = |cost: fn(&mm_algo::PiAtom) -> Option<f64>| {
        azulene
            .atoms
            .iter()
            .min_by(|a, b| cost(a).partial_cmp(&cost(b)).unwrap())
            .map(|part| part.atom.index())
            .unwrap()
    };
    let five = [3, 4, 5, 6, 7];
    assert!([4, 6].contains(&best(|part| part.to_electrophile)));
    assert!(!five.contains(&best(|part| part.to_nucleophile)));
    close(
        azulene.atoms[4].to_electrophile,
        1.924,
        "azulene, position 1",
    );
}

#[test]
fn the_same_however_the_ring_is_written() {
    let (aromatic, kekule) = (system("Cc1ccccc1"), system("CC1=CC=CC=C1"));
    for (a, b) in aromatic.atoms.iter().zip(&kekule.atoms) {
        assert_eq!(a.atom, b.atom);
        close(a.to_electrophile, b.to_electrophile.unwrap(), "toluene");
    }
    // A nitro group with its charges apart, and with two double bonds.
    let (apart, doubled) = (system("C=C[N+](=O)[O-]"), system("C=CN(=O)=O"));
    assert_eq!(apart.electrons, doubled.electrons);
    close(apart.lumo, doubled.lumo.unwrap(), "nitroethene");
    close(
        apart.atoms[0].to_nucleophile,
        doubled.atoms[0].to_nucleophile.unwrap(),
        "nitroethene",
    );
}

#[test]
fn which_atoms_are_in_a_system() {
    let atoms = |input: &str| -> Vec<Vec<(usize, u8)>> {
        systems(input)
            .iter()
            .map(|s| s.atoms.iter().map(|p| (p.atom.index(), p.gives)).collect())
            .collect()
    };
    assert!(atoms("CCO").is_empty());
    // An amide: the carbon, the oxygen, and the nitrogen's pair. The
    // methyls are not listed, though they are reckoned with.
    assert_eq!(atoms("CC(=O)N(C)C"), [[(1, 1), (2, 1), (3, 2)]]);
    // Two C=O with a CH₂ between are two systems.
    assert_eq!(atoms("CC(=O)CC(C)=O").len(), 2);
    // A triple bond is two, at right angles, as an allene's two double
    // bonds are.
    assert_eq!(atoms("C#C"), [[(0, 1), (1, 1)], [(0, 1), (1, 1)]]);
    assert_eq!(atoms("C=C=C"), [[(0, 1), (1, 1)], [(1, 1), (2, 1)]]);
    // A halogen's pair on a ring, and an empty orbital on its own.
    assert_eq!(atoms("Clc1ccccc1")[0].len(), 7);
    assert_eq!(atoms("CB(C)C"), [[(1, 0)]]);
    // The S=O of a sulfone are not π bonds.
    assert!(atoms("CS(C)(=O)=O").is_empty());
}

/// The lower of an atom's costs across the systems it is in.
fn cost(input: &str, atom: usize, to_nucleophile: bool) -> f64 {
    systems(input)
        .iter()
        .flat_map(|s| &s.atoms)
        .filter(|part| part.atom.index() == atom)
        .filter_map(|part| {
            if to_nucleophile {
                part.to_nucleophile
            } else {
                part.to_electrophile
            }
        })
        .min_by(f64::total_cmp)
        .unwrap_or_else(|| panic!("{input}: atom {atom} has none"))
}

#[test]
fn where_an_electrophile_goes() {
    let to_e = |input, atom| cost(input, atom, false);
    // Markovnikov: the end of propene, not the middle.
    assert!(to_e("CC=C", 2) < to_e("CC=C", 1));
    // Toluene, anisole and aniline at 2 and 4, not 3; nitrobenzene at 3.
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
    // Pyrrole, furan and thiophene beside the heteroatom; indole at 3.
    for input in ["c1cc[nH]c1", "c1ccoc1", "c1ccsc1"] {
        assert!(to_e(input, 2) < to_e(input, 1), "{input}");
    }
    let indole = "c1ccc2[nH]ccc2c1";
    for other in [0, 1, 2, 5, 8] {
        assert!(to_e(indole, 6) < to_e(indole, other), "indole, {other}");
    }
    // Naphthalene at 1.
    assert!(to_e("c1ccc2ccccc2c1", 2) < to_e("c1ccc2ccccc2c1", 1));
    // The more a donor gives, the readier the far carbon.
    let far = ["C=C", "CC=C", "CC(C)=C", "C=COC", "C=CN(C)C", "C=C(C)[O-]"];
    let ends: Vec<usize> = vec![0, 2, 3, 0, 0, 0];
    for pair in far.iter().zip(&ends).collect::<Vec<_>>().windows(2) {
        let ((less, &a), (more, &b)) = (pair[0], pair[1]);
        assert!(to_e(more, b) < to_e(less, a), "{more} before {less}");
    }
}

#[test]
fn where_a_nucleophile_goes() {
    let to_n = |input, atom| cost(input, atom, true);
    // The carbon of a C=O, the readier the less its neighbours give it.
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
    // a nitroalkene and a vinyl sulfone, and not the near one.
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
    // Pyridine at 2 and 4, not 3; nitrobenzene at 2 and 4.
    let pyridine = "n1ccccc1";
    assert!(to_n(pyridine, 1) < to_n(pyridine, 2));
    assert!(to_n(pyridine, 3) < to_n(pyridine, 2));
    let nitrobenzene = "O=[N+]([O-])c1ccccc1";
    assert!(to_n(nitrobenzene, 4) < to_n(nitrobenzene, 5));
    assert!(to_n(nitrobenzene, 6) < to_n(nitrobenzene, 5));
    // A cation is steadied by what is on it: methyls, phenyls, a nitrogen.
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
fn what_a_lone_pair_gains() {
    let to_e = |input, atom| cost(input, atom, false);
    // More from a C=O than from a ring, and most as part of an aromatic
    // six electrons.
    let amide = to_e("CC(=O)N(C)C", 3);
    let aniline = to_e("Nc1ccccc1", 0);
    let pyrrole = to_e("c1cc[nH]c1", 3);
    assert!(aniline < amide && amide < pyrrole);
    assert!(aniline > 0.2);
    // A chlorine's hardly any.
    assert!(to_e("Clc1ccccc1", 0) < 0.15);
}

#[test]
fn a_large_system() {
    // A chain of 300 carbons: over the size that is worked through atom by
    // atom, so the orbitals are found and the costs are not.
    let polyene = system(&"C=C".repeat(150));
    assert_eq!(polyene.atoms.len(), 300);
    assert!(polyene.homo.unwrap() > 0.0 && polyene.homo.unwrap() < 0.02);
    assert!(
        polyene
            .atoms
            .iter()
            .all(|part| part.to_electrophile.is_none())
    );
    // Fullerene's 60, which is.
    let c60 = "c12c3c4c5c1c1c6c7c2c2c8c3c3c9c4c4c%10c5c5c1c1c6c6c%11c7c2c2c7c8c3c3c8c9c4c4c9c%10c5c5c1c1c6c6c%11c2c2c7c3c3c8c4c4c9c5c1c1c6c2c3c41";
    let c60 = system(c60);
    assert_eq!(c60.atoms.len(), 60);
    // Every atom is alike.
    let first = c60.atoms[0].to_electrophile.unwrap();
    for part in &c60.atoms {
        close(part.to_electrophile, first, "fullerene");
    }
    close(c60.homo, 0.618, "fullerene");
    close(c60.lumo, -0.139, "fullerene");
}
