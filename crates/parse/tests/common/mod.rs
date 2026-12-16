//! Code shared by the tests that read molecules from SMILES and from the
//! CCD: checks of the valence orbitals of atoms and of rings against the
//! orbitals of their atoms, a molecule with its atoms in another order, and
//! groups of SMILES for the tests of molecule identity.

// Each test binary that includes this uses only some of it.
#![allow(dead_code)]

pub mod groups;

use mm_core::{
    AtomId, AtomRef, Block, Huckel, Hybridisation, Hydrogens, Molecule, MoleculeBuilder, Neighbour,
    Occupant,
};

/// Checks every atom of `mol` that has orbitals (see [`check_atom`]), and
/// gives how many were checked.
pub fn check(mol: &Molecule) -> usize {
    mol.atoms().filter(|&atom| check_atom(mol, atom)).count()
}

/// Checks the orbitals of one atom, if the atom has orbitals. Returns
/// `true` if the atom has orbitals.
pub fn check_atom(mol: &Molecule, atom: AtomRef<'_>) -> bool {
    let Some(orbitals) = atom.valence_orbitals() else {
        return false;
    };
    let name = format!(
        "{:?} {} in {:?}",
        atom.element().unwrap(),
        atom.id(),
        mol.formula()
    );
    // The orbitals hold all of the atom's valence electrons.
    assert_eq!(
        i16::from(orbitals.electrons()),
        i16::from(atom.element().unwrap().valence_electrons()) - i16::from(atom.charge),
        "{name}: {orbitals}"
    );
    // Count the hybrids and p orbitals for each hybridisation.
    let (hybrids, p) = match orbitals.hybridisation() {
        Hybridisation::S => (1, 0),
        Hybridisation::Sp => (2, 2),
        Hybridisation::Sp2 => (3, 1),
        Hybridisation::Sp3 => (4, 0),
    };
    assert_eq!(orbitals.hybrids().len(), hybrids, "{name}: {orbitals}");
    assert_eq!(orbitals.p().len(), p, "{name}: {orbitals}");
    assert_eq!(Some(orbitals.hybridisation()), atom.hybridisation());
    // σ bonds are in hybrids and π bonds are in p orbitals. The reverse
    // never occurs.
    assert!(
        orbitals
            .hybrids()
            .iter()
            .all(|o| !matches!(o, Occupant::Pi(_))),
        "{name}: {orbitals}"
    );
    assert!(
        orbitals.p().iter().all(|o| !matches!(
            o,
            Occupant::Sigma(_) | Occupant::Dative(_) | Occupant::Hydrogen
        )),
        "{name}: {orbitals}"
    );
    // Each bond of this atom has one σ, and one π for each order above
    // single.
    for (bond, _) in atom.bonds() {
        let id = bond.id();
        let sigma = orbitals
            .all()
            .filter(|o| matches!(o, Occupant::Sigma(b) | Occupant::Dative(b) if *b == id))
            .count();
        let pi = orbitals
            .all()
            .filter(|o| matches!(o, Occupant::Pi(b) if *b == id))
            .count();
        let order = usize::from(bond.order().valence());
        assert_eq!((sigma, pi), (1, order - 1), "{name}: {orbitals}");
    }
    assert_eq!(
        orbitals.count(Occupant::Hydrogen),
        usize::from(atom.hydrogens.unwrap()),
        "{name}: {orbitals}"
    );
    assert_eq!(
        orbitals.count(Occupant::LonePair),
        usize::from(atom.lone_pairs().unwrap()),
        "{name}: {orbitals}"
    );
    true
}

/// Returns the number of π electrons that the p orbitals of `atom` give to
/// the ring system of the atoms in `system`: two for a lone pair, one for
/// each π bond inside the system, and none for an empty orbital or a π bond
/// that leaves the system.
pub fn p_electrons(mol: &Molecule, atom: AtomId, system: &[AtomId]) -> u32 {
    let orbitals = mol
        .atom(atom)
        .valence_orbitals()
        .unwrap_or_else(|| panic!("{atom} has no orbitals"));
    orbitals
        .p()
        .iter()
        .map(|occupant| match occupant {
            Occupant::Pi(bond) => {
                let bond = mol.bond(*bond);
                let (a, b) = (bond.atoms().0, bond.atoms().1);
                u32::from(system.contains(&a) && system.contains(&b))
            }
            other => u32::from(other.electrons()),
        })
        .sum()
}

/// Checks that every atom of an aromatic ring or ring system of `mol` is
/// sp², and gives how many ring atoms were checked.
pub fn check_aromatic_atoms_are_sp2(mol: &Molecule, label: &str) -> usize {
    let mut checked = 0;
    for ring in mol.rings() {
        if ring.huckel() != Huckel::Aromatic {
            continue;
        }
        for &atom in ring.atoms() {
            assert_eq!(
                mol.atom(atom).hybridisation(),
                Some(Hybridisation::Sp2),
                "{label}: {atom}"
            );
            checked += 1;
        }
    }
    for system in mol.ring_systems() {
        if system.huckel() != Huckel::Aromatic {
            continue;
        }
        for &atom in system.atoms() {
            assert_eq!(
                mol.atom(atom).hybridisation(),
                Some(Hybridisation::Sp2),
                "{label}: {atom}"
            );
        }
    }
    checked
}

/// Checks that each ring's and ring system's π count is the sum of its
/// atoms' p-orbital electrons, and gives how many counts were checked.
pub fn check_ring_pi_counts(mol: &Molecule, label: &str) -> usize {
    let mut checked = 0;
    for system in mol.ring_systems() {
        let atoms = system.atoms();
        if let Some(count) = system.pi_electrons() {
            let sum: u32 = atoms.iter().map(|&a| p_electrons(mol, a, atoms)).sum();
            assert_eq!(sum, count, "{label}: the system of {atoms:?}");
            checked += 1;
        }
        for ring in mol.rings_of(system.id()) {
            if let Some(count) = ring.pi_electrons() {
                let sum: u32 = ring
                    .atoms()
                    .iter()
                    .map(|&a| p_electrons(mol, a, atoms))
                    .sum();
                assert_eq!(sum, count, "{label}: the ring {:?}", ring.atoms());
                checked += 1;
            }
        }
    }
    checked
}

/// Checks that each aromatic ring has 4n + 2 π electrons of its own or
/// shares a bond with another ring. The 5-ring and the 7-ring of azulene
/// share a bond and have 10 π electrons together. Also checks that a ring
/// system is aromatic if and only if its π count is 4n + 2.
pub fn check_aromatic_rings_follow_huckels_rule(mol: &Molecule, label: &str) {
    for ring in mol.rings() {
        if ring.huckel() != Huckel::Aromatic {
            continue;
        }
        let alone = ring.pi_electrons().is_some_and(|n| n % 4 == 2);
        let fused = mol
            .rings()
            .iter()
            .filter(|other| !std::ptr::eq(*other, ring))
            .any(|other| other.bonds().iter().any(|b| ring.bonds().contains(b)));
        assert!(alone || fused, "{label}: {:?}", ring.atoms());
    }
    for system in mol.ring_systems() {
        let passes = system.pi_electrons().is_some_and(|n| n % 4 == 2);
        assert_eq!(passes, system.huckel() == Huckel::Aromatic, "{label}");
    }
}

/// Checks that each s- or p-block atom with orbitals holds in them the
/// electrons of its free ion's outer shell, and gives how many were checked.
pub fn check_ion_shells(mol: &Molecule, label: &str) -> usize {
    let mut checked = 0;
    for atom in mol.atoms() {
        if !matches!(atom.element().unwrap().block(), Block::S | Block::P) {
            continue;
        }
        let Some(orbitals) = atom.valence_orbitals() else {
            continue;
        };
        let ion = atom.electron_configuration().unwrap();
        let shell = atom.element().unwrap().period().number();
        assert_eq!(
            ion.shell_electrons(shell),
            orbitals.electrons(),
            "{label}: {:?} {} is {ion} but holds {orbitals}",
            atom.element().unwrap(),
            atom.charge
        );
        checked += 1;
    }
    checked
}

/// The same molecule with its atoms in another order: atom `i` becomes
/// atom `order(i)`.
pub fn renumbered(mol: &Molecule, order: impl Fn(usize) -> usize) -> Molecule {
    let n = mol.len();
    let old: Vec<_> = mol.atoms().collect();
    let mut from = vec![0; n];
    for i in 0..n {
        from[order(i)] = i;
    }
    let mut b = MoleculeBuilder::new();
    let new: Vec<AtomId> = from.iter().map(|&i| b.add_atom(*old[i])).collect();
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
    for centre in mol.stereocentres() {
        let neighbours = centre.neighbours().map(|n| match n {
            Neighbour::Atom(a) => Neighbour::Atom(id(a)),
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
