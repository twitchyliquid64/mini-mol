//! Rings, ring systems, Kekulé forms and Hückel's rule, on molecules whose
//! answers are known.

use mm_core::{
    AromaticOrder, Aromaticity, Atom, BondOrder, BuildError, Element, Huckel, Hydrogens, Molecule,
    MoleculeBuilder, RingMap, RingSystemMap,
};

/// Builds a molecule from a compact description.
///
/// `atoms` is space-separated: an element symbol, then optionally `H` and a
/// count of hydrogens (`NH`, `CH2`), then optionally `+` or `-`. Without an
/// `H` the hydrogens are left unknown. `bonds` is space-separated pairs of
/// atom indices joined by `-` (single), `=` (double), `#` (triple), or `:`
/// (aromatic, order left open).
fn build(atoms: &str, bonds: &str) -> Result<Molecule, BuildError> {
    let mut b = MoleculeBuilder::new();
    let ids: Vec<_> = atoms
        .split_whitespace()
        .map(|a| b.add_atom(atom(a)))
        .collect();
    for bond in bonds.split_whitespace() {
        let at = bond.find(['-', '=', '#', ':']).unwrap();
        let x = ids[bond[..at].parse::<usize>().unwrap()];
        let y = ids[bond[at + 1..].parse::<usize>().unwrap()];
        match &bond[at..=at] {
            "-" => b.add_bond(x, y, BondOrder::Single),
            "=" => b.add_bond(x, y, BondOrder::Double),
            "#" => b.add_bond(x, y, BondOrder::Triple),
            _ => b.add_aromatic_bond(x, y, AromaticOrder::Open),
        }
        .unwrap();
    }
    b.build(Hydrogens::AsStated)
}

fn atom(token: &str) -> Atom {
    let (token, charge) = match token.strip_suffix(['+', '-']) {
        Some(rest) => (rest, if token.ends_with('+') { 1 } else { -1 }),
        None => (token, 0),
    };
    let (symbol, hydrogens) = match token.find('H').filter(|&i| i > 0) {
        Some(i) => (&token[..i], Some(token[i + 1..].parse().unwrap_or(1))),
        None => (token, None),
    };
    Atom {
        charge,
        hydrogens,
        ..Atom::new(Element::from_symbol(symbol).unwrap())
    }
}

fn molecule(atoms: &str, bonds: &str) -> Molecule {
    build(atoms, bonds).unwrap()
}

/// Returns the bonds of a ring through atoms `0..n` in order, all of `kind`.
fn cycle(n: usize, kind: char) -> String {
    (0..n)
        .map(|i| format!("{i}{kind}{}", (i + 1) % n))
        .collect::<Vec<_>>()
        .join(" ")
}

/// Returns the bonds of a ring through atoms `0..n`, alternately double and
/// single.
fn kekule_cycle(n: usize) -> String {
    (0..n)
        .map(|i| format!("{i}{}{}", if i % 2 == 0 { '=' } else { '-' }, (i + 1) % n))
        .collect::<Vec<_>>()
        .join(" ")
}

fn ring_sizes(mol: &Molecule) -> Vec<usize> {
    mol.rings().iter().map(|r| r.len()).collect()
}

fn huckels(mol: &Molecule) -> Vec<Huckel> {
    mol.rings().iter().map(|r| r.huckel()).collect()
}

fn pi_counts(mol: &Molecule) -> Vec<Option<u32>> {
    mol.rings().iter().map(|r| r.pi_electrons()).collect()
}

fn doubles(mol: &Molecule) -> usize {
    mol.bonds()
        .filter(|b| b.order() == BondOrder::Double)
        .count()
}

/// Checks the invariants that hold for the rings of every molecule.
fn check_invariants(mol: &Molecule) {
    for ring in mol.rings() {
        assert!(ring.len() >= 3);
        for (i, &bond) in ring.bonds().iter().enumerate() {
            let (a, b) = (ring.atoms()[i], ring.atoms()[(i + 1) % ring.len()]);
            assert!(mol.bond(bond).joins(a, b));
            assert!(mol.ring_system_of(bond).is_some());
        }
        let system = mol.ring_system(ring.system());
        assert!(ring.atoms().iter().all(|a| system.atoms().contains(a)));
        // A ring and its system refer to each other. `Molecule::ring` returns
        // the same ring for its id.
        assert!(system.rings().contains(&ring.id()));
        assert!(std::ptr::eq(mol.ring(ring.id()), ring));
        for &atom in ring.atoms() {
            assert!(mol.atom(atom).rings().any(|r| r.id() == ring.id()));
            assert!(mol.atom(atom).ring_systems().any(|s| s.id() == system.id()));
        }
    }
    for (i, ring) in mol.rings().iter().enumerate() {
        assert_eq!(ring.id().index(), i);
    }
    // There is at least one ring per independent cycle: bonds - atoms +
    // components.
    let ring_bonds: usize = mol.ring_systems().iter().map(|s| s.bonds().len()).sum();
    let ring_atoms: usize = mol.ring_systems().iter().map(|s| s.atoms().len()).sum();
    let rank = ring_bonds + mol.ring_systems().len() - ring_atoms;
    assert!(
        mol.rings().len() >= rank,
        "{} rings, rank {rank}",
        mol.rings().len()
    );
    for (i, system) in mol.ring_systems().iter().enumerate() {
        assert!(!system.rings().is_empty());
        assert_eq!(system.id().index(), i);
        assert!(std::ptr::eq(mol.ring_system(system.id()), system));
        let rings: Vec<_> = mol.rings_of(system.id()).map(|r| r.id()).collect();
        assert_eq!(rings, system.rings());
        assert!(mol.rings_of(system.id()).all(|r| r.system() == system.id()));
        for &bond in system.bonds() {
            assert_eq!(
                mol.bond(bond).ring_system().map(|s| s.id()),
                Some(system.id())
            );
        }
    }
    // An atom that is not in a ring is in no system. Other atoms are in
    // each system that contains them.
    for atom in mol.atoms() {
        let holding = mol
            .ring_systems()
            .iter()
            .filter(|s| s.atoms().contains(&atom.id()));
        assert_eq!(atom.ring_systems().count(), holding.count());
        assert_eq!(atom.ring_systems().count() > 0, atom.is_in_ring());
    }
    // Make one map with an entry per ring, and one with an entry per system.
    let sizes = RingMap::from_fn(mol, |id| mol.ring(id).len());
    let counts = RingSystemMap::from_fn(mol, |id| mol.rings_of(id).count());
    assert_eq!(sizes.len(), mol.rings().len());
    assert_eq!(counts.values().iter().sum::<usize>(), mol.rings().len());
    for ring in mol.rings() {
        assert_eq!(sizes[ring.id()], ring.len());
    }
}

#[test]
fn chains_have_no_rings() {
    let hexane = molecule("C C C C C C", "0-1 1-2 2-3 3-4 4-5");
    assert!(hexane.rings().is_empty());
    assert!(hexane.ring_systems().is_empty());
    assert!(hexane.atoms().all(|a| !a.is_in_ring()));
}

#[test]
fn benzene_from_aromatic_bonds() {
    let benzene = molecule("C C C C C C", &cycle(6, ':')).infer_hydrogens();
    check_invariants(&benzene);
    assert_eq!(doubles(&benzene), 3);
    assert!(
        benzene
            .atoms()
            .all(|a| a.hydrogens == Some(1) && a.is_stated_aromatic())
    );

    let [ring] = benzene.rings() else { panic!() };
    let atoms: Vec<_> = ring.atoms().iter().map(|a| a.index()).collect();
    assert_eq!(atoms, [0, 1, 2, 3, 4, 5]);
    assert!(ring.is_stated_aromatic());
    assert_eq!(ring.huckel(), Huckel::Aromatic);
}

#[test]
fn benzene_in_kekule_form_is_aromatic_without_being_told() {
    let benzene = molecule("C C C C C C", &kekule_cycle(6));
    let [ring] = benzene.rings() else { panic!() };
    assert!(!ring.is_stated_aromatic());
    // Each atom has a double bond in the ring, so hydrogens have no effect.
    assert_eq!(ring.huckel(), Huckel::Aromatic);
}

#[test]
fn heteroaromatic_five_and_six_rings() {
    for (name, atoms, ring) in [
        ("pyridine", "N C C C C C", 6),
        ("pyrrole", "NH C C C C", 5),
        ("furan", "O C C C C", 5),
        ("thiophene", "S C C C C", 5),
        ("cyclopentadienyl anion", "CH- C C C C", 5),
    ] {
        let mol = molecule(atoms, &cycle(ring, ':')).infer_hydrogens();
        check_invariants(&mol);
        assert_eq!(huckels(&mol), [Huckel::Aromatic], "{name}");
        assert_eq!(doubles(&mol), if ring == 6 { 3 } else { 2 }, "{name}");
    }
    // The heteroatom keeps its lone pair. Pyridine N gets no hydrogen.
    // Pyrrole N keeps its given hydrogen.
    let pyridine = molecule("N C C C C C", &cycle(6, ':')).infer_hydrogens();
    assert_eq!(pyridine.atoms().next().unwrap().hydrogens, Some(0));
    let pyrrole = molecule("NH C C C C", &cycle(5, ':')).infer_hydrogens();
    assert_eq!(pyrrole.atoms().next().unwrap().hydrogens, Some(1));
}

#[test]
fn aromatic_cations_have_a_kekule_form() {
    // The N⁺ of pyridinium has the valence of carbon, so it needs a double
    // bond. The C⁺ of tropylium has the valence of boron, so it needs none
    // and its p orbital is empty.
    for (name, atoms, ring) in [
        ("pyridinium", "NH+ C C C C C", 6),
        ("tropylium", "CH+ C C C C C C", 7),
    ] {
        let mol = molecule(atoms, &cycle(ring, ':')).infer_hydrogens();
        check_invariants(&mol);
        assert_eq!(doubles(&mol), 3, "{name}");
        assert_eq!(pi_counts(&mol), [Some(6)], "{name}");
        assert_eq!(huckels(&mol), [Huckel::Aromatic], "{name}");
    }
}

#[test]
fn a_kekule_error_names_the_group_that_has_no_form() {
    // Benzene (atoms 0 to 5) has a Kekulé form. The pyrrole ring without
    // its hydrogen (atoms 6 to 10) has none.
    let Err(BuildError::Kekule(err)) = build(
        "C C C C C C N C C C C",
        "0:1 1:2 2:3 3:4 4:5 5:0 6:7 7:8 8:9 9:10 10:6",
    ) else {
        panic!("built, or refused for something else");
    };
    assert_eq!(err.atom.index(), 6);
}

#[test]
fn pyrrole_needs_its_hydrogen_to_have_a_kekule_form() {
    // `n1cccc1`: five atoms need a double bond. An odd number of atoms has
    // no perfect matching.
    let Err(BuildError::Kekule(err)) = build("N C C C C", &cycle(5, ':')) else {
        panic!("built, or refused for something else");
    };
    assert_eq!(err.atom.index(), 0);
    assert!(build("C C C C C", &cycle(5, ':')).is_err());
}

#[test]
fn antiaromatic_and_non_aromatic_rings() {
    let cyclobutadiene = molecule("C C C C", &kekule_cycle(4));
    assert_eq!(huckels(&cyclobutadiene), [Huckel::NotAromatic]);
    let cyclooctatetraene = molecule("C C C C C C C C", &kekule_cycle(8));
    assert_eq!(huckels(&cyclooctatetraene), [Huckel::NotAromatic]);

    // Benzoquinone: two exocyclic C=O bonds leave 4 π electrons.
    let quinone = molecule("C O C C C O C C", "0=1 0-2 2=3 3-4 4=5 4-6 6=7 7-0");
    assert_eq!(huckels(&quinone), [Huckel::NotAromatic]);
}

#[test]
fn a_ring_carbon_with_a_double_bond_to_an_outside_carbon_is_not_aromatic() {
    // 2-Methylene-imidazoline, C=C1NC=CN1. The two nitrogens and the ring
    // C=C bond have 6 π electrons, but the carbon of the outside C=C bond
    // interrupts the loop.
    let methylene = molecule("C C N C C N", "0=1 1-2 2-3 3=4 4-5 5-1");
    assert_eq!(huckels(&methylene), [Huckel::NotAromatic]);
}

#[test]
fn the_aromaticity_rule_decides_a_ring_written_aromatic_that_fails_huckels_rule() {
    // Cyclooctatetraene written with aromatic bonds has 8 π electrons.
    let written = molecule("C C C C C C C C", &cycle(8, ':')).infer_hydrogens();
    let [ring] = written.rings() else { panic!() };
    assert!(ring.is_stated_aromatic());
    assert_eq!(ring.huckel(), Huckel::NotAromatic);
    assert!(!ring.is_aromatic(Aromaticity::Huckel));
    assert!(ring.is_aromatic(Aromaticity::StatedOrHuckel));
    assert!(!ring.is_aromatic(Aromaticity::default()));
    assert_eq!(
        ring.aromaticity_description(),
        "written aromatic, though not by Hückel's rule"
    );
    let atom = written.atoms().next().unwrap();
    assert!(!atom.in_aromatic_ring(Aromaticity::Huckel));
    assert!(atom.in_aromatic_ring(Aromaticity::StatedOrHuckel));
}

#[test]
fn both_aromaticity_rules_accept_a_kekule_benzene() {
    let benzene = molecule("C C C C C C", &kekule_cycle(6));
    let [ring] = benzene.rings() else { panic!() };
    assert!(ring.is_aromatic(Aromaticity::Huckel));
    assert!(ring.is_aromatic(Aromaticity::StatedOrHuckel));
}

#[test]
fn a_pyrrole_nitrogen_bound_to_a_metal_keeps_its_lone_pair_in_the_ring() {
    // The pyrrolide ring of a heme. N⁻ bonds to iron and to its ring.
    let heme_ring = molecule("NH0- C C C C Fe", "0-1 1=2 2-3 3=4 4-0 0-5");
    assert_eq!(huckels(&heme_ring), [Huckel::Aromatic]);
    // The same ring with a neutral nitrogen. The CCD often draws it so.
    let drawn_neutral = molecule("NH0 C C C C Fe", "0-1 1=2 2-3 3=4 4-0 0-5");
    assert_eq!(huckels(&drawn_neutral), [Huckel::Aromatic]);
}

#[test]
fn a_ring_with_a_ch2_is_not_aromatic_once_its_hydrogens_are_known() {
    let cyclopentadiene = molecule("C C C C C", "0=1 1-2 2=3 3-4 4-0");
    assert_eq!(huckels(&cyclopentadiene), [Huckel::Unknown]);
    let cyclopentadiene = cyclopentadiene.infer_hydrogens();
    assert_eq!(huckels(&cyclopentadiene), [Huckel::NotAromatic]);
}

#[test]
fn two_pyridone_counts_its_carbonyl_carbon_as_empty() {
    // N-H gives 2, C=O gives 0, and two C=C give 4. The total is 6.
    let pyridone = molecule("NH C O C C C C", "0-1 1=2 1-3 3=4 4-5 5=6 6-0");
    assert_eq!(huckels(&pyridone), [Huckel::Aromatic]);
}

#[test]
fn ring_sulfone_sulfur_interrupts_the_loop() {
    // 2H-1,2-thiazine 1,1-dioxide. N-H gives 2 and two C=C give 4, but the
    // sulfur has no p orbital for the ring.
    let sultam = molecule("S O O NH C C C C", "0=1 0=2 0-3 3-4 4=5 5-6 6=7 7-0");
    assert_eq!(huckels(&sultam), [Huckel::NotAromatic]);
}

#[test]
fn pi_electron_counts_of_single_rings() {
    for (name, atoms, bonds, count) in [
        ("benzene", "C C C C C C", kekule_cycle(6), 6),
        ("cyclobutadiene", "C C C C", kekule_cycle(4), 4),
        ("cyclooctatetraene", "C C C C C C C C", kekule_cycle(8), 8),
        ("pyridine", "N C C C C C", cycle(6, ':'), 6),
        ("pyrrole", "NH C C C C", cycle(5, ':'), 6),
        ("thiophene", "S C C C C", cycle(5, ':'), 6),
        ("cyclopentadienyl anion", "CH- C C C C", cycle(5, ':'), 6),
        // Each exocyclic C=O gives 0.
        (
            "benzoquinone",
            "C O C C C O C C",
            "0=1 0-2 2=3 3-4 4=5 4-6 6=7 7-0".to_owned(),
            4,
        ),
        // Heme pyrrolide. The bond to iron is not counted.
        (
            "heme ring",
            "NH0- C C C C Fe",
            "0-1 1=2 2-3 3=4 4-0 0-5".to_owned(),
            6,
        ),
    ] {
        let mol = molecule(atoms, &bonds).infer_hydrogens();
        let [ring] = mol.rings() else {
            panic!("{name}")
        };
        assert_eq!(ring.pi_electrons(), Some(count), "{name}");
        assert_eq!(mol.ring_systems()[0].pi_electrons(), Some(count), "{name}");
    }
}

#[test]
fn rings_with_an_sp3_carbon_or_unknown_hydrogens_have_no_pi_count() {
    let cyclopentadiene = molecule("C C C C C", "0=1 1-2 2=3 3-4 4-0");
    assert_eq!(pi_counts(&cyclopentadiene), [None]);
    assert_eq!(pi_counts(&cyclopentadiene.infer_hydrogens()), [None]);
    // Cyclohexane has no π electrons to count.
    let cyclohexane = molecule("C C C C C C", &cycle(6, '-')).infer_hydrogens();
    assert_eq!(pi_counts(&cyclohexane), [None]);
}

#[test]
fn naphthalene_is_two_rings_in_one_system() {
    let naphthalene = molecule(
        "C C C C C C C C C C",
        &format!("{} 4:6 6:7 7:8 8:9 9:5", cycle(6, ':')),
    )
    .infer_hydrogens();
    check_invariants(&naphthalene);
    assert_eq!(ring_sizes(&naphthalene), [6, 6]);
    assert_eq!(naphthalene.ring_systems().len(), 1);
    assert_eq!(doubles(&naphthalene), 5);
    assert_eq!(huckels(&naphthalene), [Huckel::Aromatic, Huckel::Aromatic]);
    // The double bond between the fusion atoms counts in each ring, but
    // only once in the system.
    assert_eq!(pi_counts(&naphthalene), [Some(6), Some(6)]);
    assert_eq!(naphthalene.ring_systems()[0].pi_electrons(), Some(10));
    // The two fusion atoms are in both rings and have no hydrogen.
    for fusion in [4, 5] {
        let atom = naphthalene.atoms().nth(fusion).unwrap();
        assert_eq!(atom.rings().count(), 2);
        assert_eq!(atom.hydrogens, Some(0));
    }
}

#[test]
fn azulene_is_aromatic_only_as_a_whole() {
    // A 7-ring and a 5-ring share the 0-6 bond. They have 7 and 5 π
    // electrons separately, and 10 together.
    let azulene = molecule(
        "C C C C C C C C C C",
        &format!("{} 0:7 7:8 8:9 9:6", cycle(7, ':')),
    );
    check_invariants(&azulene);
    assert_eq!(ring_sizes(&azulene), [5, 7]);
    let [system] = azulene.ring_systems() else {
        panic!()
    };
    assert_eq!(system.huckel(), Huckel::Aromatic);
    assert_eq!(huckels(&azulene), [Huckel::Aromatic, Huckel::Aromatic]);
    assert_eq!(pi_counts(&azulene), [Some(5), Some(7)]);
    assert_eq!(system.pi_electrons(), Some(10));
}

#[test]
fn indolizine_rings_are_aromatic_as_a_pair() {
    // A 6-ring 0-5 and a 5-ring 0, 5-8 share the 0-5 bond. The bridgehead
    // N at 0 gives its lone pair to both. The 6-ring alone has 7; the pair
    // has 10. A fused CH2 ring on the 5-ring makes the complete ring system not aromatic.
    // Drugs that contain this pattern often have such a ring.
    let fused = molecule(
        "N C C C C C C C C CH2 CH2 CH2",
        "0-1 1=2 2-3 3=4 4-5 5-0 5=6 6-7 7=8 8-0 7-9 9-10 10-11 11-8",
    )
    .infer_hydrogens();
    check_invariants(&fused);
    assert_eq!(ring_sizes(&fused), [5, 5, 6]);
    let [system] = fused.ring_systems() else {
        panic!()
    };
    assert_eq!(system.huckel(), Huckel::NotAromatic);
    let aromatic: Vec<_> = fused
        .rings()
        .iter()
        .map(|r| (r.len(), r.huckel()))
        .collect();
    assert!(aromatic.contains(&(6, Huckel::Aromatic)));
    let six = fused.rings().iter().find(|r| r.len() == 6).unwrap();
    assert_eq!(six.pi_electrons(), Some(7));
    // Because of the CH2 atoms, the full system has no count.
    assert_eq!(system.pi_electrons(), None);
    assert_eq!(
        aromatic.iter().filter(|r| r.1 == Huckel::Aromatic).count(),
        2,
        "{aromatic:?}"
    );
}

#[test]
fn spiro_rings_are_two_systems_sharing_an_atom() {
    // Spiro[4.5]decane: atom 0 is on a 5-ring and a 6-ring.
    let spiro = molecule(
        "C C C C C C C C C C",
        "0-1 1-2 2-3 3-4 4-0 0-5 5-6 6-7 7-8 8-9 9-0",
    );
    check_invariants(&spiro);
    assert_eq!(ring_sizes(&spiro), [5, 6]);
    assert_eq!(spiro.ring_systems().len(), 2);
    assert_eq!(spiro.atoms().next().unwrap().rings().count(), 2);
}

#[test]
fn the_bond_between_the_rings_of_biphenyl_is_not_in_a_ring() {
    let biphenyl = molecule(
        "C C C C C C C C C C C C",
        &format!("{} 0-6 6:7 7:8 8:9 9:10 10:11 11:6", cycle(6, ':')),
    );
    check_invariants(&biphenyl);
    assert_eq!(biphenyl.ring_systems().len(), 2);
    let link = biphenyl
        .bond_between(
            biphenyl.atoms().next().unwrap().id(),
            biphenyl.atoms().nth(6).unwrap().id(),
        )
        .unwrap();
    assert!(!link.is_in_ring());
    assert!(biphenyl.ring_system_of(link.id()).is_none());
}

#[test]
fn norbornane_keeps_its_two_five_rings_not_the_six() {
    // The outer 6-ring is the sum of the two 5-rings.
    let norbornane = molecule("C C C C C C C", "0-1 1-2 2-3 3-4 4-5 5-0 0-6 6-3");
    check_invariants(&norbornane);
    assert_eq!(ring_sizes(&norbornane), [5, 5]);
    assert_eq!(norbornane.ring_systems().len(), 1);
}

#[test]
fn bicyclooctane_has_more_rings_than_independent_cycles() {
    // Three bridges of two atoms connect atoms 0 and 1. This gives three
    // equal 6-rings. Any two sum to the third. An SSSR drops one of them.
    let octane = molecule("C C C C C C C C", "0-2 2-3 3-1 0-4 4-5 5-1 0-6 6-7 7-1");
    check_invariants(&octane);
    assert_eq!(ring_sizes(&octane), [6, 6, 6]);
}

#[test]
fn cubane_has_all_six_faces() {
    // Corners 0..8 of a cube. An edge joins corners that differ in one bit.
    let bonds: Vec<_> = (0..8)
        .flat_map(|a| [1, 2, 4].map(move |bit| (a, a ^ bit)))
        .filter(|(a, b)| a < b)
        .map(|(a, b)| format!("{a}-{b}"))
        .collect();
    let cubane = molecule("C C C C C C C C", &bonds.join(" "));
    check_invariants(&cubane);
    assert_eq!(ring_sizes(&cubane), [4; 6]);
    assert!(cubane.atoms().all(|a| a.rings().count() == 3));
}

/// Returns naphthalene from aromatic bonds, with the bonds as pairs of atom
/// indices. Atoms 4 and 5 are the fusion atoms.
fn naphthalene() -> (Molecule, Vec<(usize, usize)>) {
    let bonds = [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 4),
        (4, 5),
        (5, 0),
        (4, 6),
        (6, 7),
        (7, 8),
        (8, 9),
        (9, 5),
    ];
    let text: Vec<_> = bonds.iter().map(|(a, b)| format!("{a}:{b}")).collect();
    let mol = molecule("C C C C C C C C C C", &text.join(" ")).infer_hydrogens();
    (mol, bonds.to_vec())
}

#[test]
fn skeleton_mappings_return_each_symmetry_of_the_system() {
    let (mol, skeleton) = naphthalene();
    let [system] = mol.ring_systems() else {
        panic!()
    };
    // The graph of naphthalene has four symmetries: the identity, two
    // reflections and a rotation by 180°.
    let mappings = system.skeleton_mappings(&mol, &skeleton, 100);
    assert_eq!(mappings.len(), 4);
    let atoms = system.atoms();
    for mapping in &mappings {
        assert!(skeleton.iter().all(|&(a, b)| {
            mol.bond_between(atoms[mapping[a]], atoms[mapping[b]])
                .is_some()
        }));
    }
    assert_eq!(system.skeleton_mappings(&mol, &skeleton, 1).len(), 1);
}

#[test]
fn a_skeleton_of_a_different_shape_has_no_mappings() {
    let (mol, _) = naphthalene();
    let [system] = mol.ring_systems() else {
        panic!()
    };
    let benzene: Vec<_> = (0..6).map(|i| (i, (i + 1) % 6)).collect();
    assert!(system.skeleton_mappings(&mol, &benzene, 100).is_empty());
    // This skeleton has ten atoms and eleven bonds, as naphthalene has, but
    // it has two parts: a complete graph of four atoms and a chain of six
    // atoms.
    let parts = [
        (0, 1),
        (0, 2),
        (0, 3),
        (1, 2),
        (1, 3),
        (2, 3),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 8),
        (8, 9),
    ];
    assert!(system.skeleton_mappings(&mol, &parts, 100).is_empty());
}
