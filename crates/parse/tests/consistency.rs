//! Checks that what is worked out in different places agrees: Hückel's
//! rule on rings against the hybridisation and orbitals of their atoms, and
//! a free ion's electron configuration against an atom's orbitals in a
//! molecule. Each is written without the other, so agreement between them
//! is evidence that both are right.

use mm_core::{AtomId, Block, Huckel, Molecule, Occupant};
use mm_parse::smiles;

fn read(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

/// Molecules with rings of every kind Hückel's rule meets: neutral and
/// charged, fused, with exocyclic π bonds, with heteroatoms giving one or
/// two electrons, and some that are not aromatic at all.
const RINGED: &[&str] = &[
    "c1ccccc1",
    "c1ccncc1",
    "c1cc[nH]c1",
    "c1ccoc1",
    "c1ccsc1",
    "c1cnc[nH]1",
    "c1ncncn1",
    "O=c1cc[nH]cc1",
    "O=c1cccc[nH]1",
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "c1ccc2ccccc2c1",
    "c1ccc2cc3ccccc3cc2c1",
    "c1ccc2cccc2cc1",
    "c1ccc2[nH]ccc2c1",
    "c1ncc2nc[nH]c2n1",
    "c1ccn2cccc2c1",
    "[cH+]1cc1",
    "[cH-]1cccc1",
    "[cH+]1cccccc1",
    "C1=CC=C1",
    "C1=CC=CC=CC=C1",
    "C1=CC=CC1",
    "C1=CCC=C1",
    "O=C1C=CC(=O)C=C1",
    "C1=CC=CC1=C1C=CC=C1",
    "C1=CC=CC1=C1C=CC=CC=C1",
    "c1ccccc1-c1ccccc1",
    "C1CCCCC1",
    "B1C=CC=C1",
    "OC(=O)c1ccccc1O",
    "CC(=O)Oc1ccccc1C(=O)O",
    "Nc1ncnc2[nH]cnc12",
    "O=c1[nH]cnc2[nH]cnc12",
    "Cc1c[nH]c(=O)[nH]c1=O",
    "c1ccc2c(c1)[nH]c1ccccc12",
];

/// The π electrons an atom's p orbitals give the ring system made of
/// `system`'s atoms: two for a lone pair, one for each π bond within the
/// system, and none for an empty orbital or a π bond leaving it.
fn p_electrons(mol: &Molecule, atom: AtomId, system: &[AtomId]) -> u32 {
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

#[test]
fn every_atom_of_an_aromatic_ring_is_sp2() {
    let mut checked = 0;
    for input in RINGED {
        let mol = read(input);
        for ring in mol.rings() {
            if ring.huckel() != Huckel::Aromatic {
                continue;
            }
            for &atom in ring.atoms() {
                assert_eq!(
                    mol.atom(atom).hybridisation().map(|h| h.to_string()),
                    Some("sp2".to_owned()),
                    "{input}: {atom}"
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
                    mol.atom(atom).hybridisation().map(|h| h.to_string()),
                    Some("sp2".to_owned()),
                    "{input}: {atom}"
                );
            }
        }
    }
    assert!(checked > 150, "only {checked} atoms checked");
}

#[test]
fn ring_pi_counts_are_the_sums_of_their_atoms_p_orbitals() {
    let mut checked = 0;
    for input in RINGED {
        let mol = read(input);
        for system in mol.ring_systems() {
            let atoms = system.atoms();
            if let Some(count) = system.pi_electrons() {
                let sum: u32 = atoms.iter().map(|&a| p_electrons(&mol, a, atoms)).sum();
                assert_eq!(sum, count, "{input}: the system of {atoms:?}");
                checked += 1;
            }
            for &ring in system.rings() {
                let ring = &mol.rings()[ring];
                if let Some(count) = ring.pi_electrons() {
                    let sum: u32 = ring
                        .atoms()
                        .iter()
                        .map(|&a| p_electrons(&mol, a, atoms))
                        .sum();
                    assert_eq!(sum, count, "{input}: the ring {:?}", ring.atoms());
                    checked += 1;
                }
            }
        }
    }
    assert!(checked > 60, "only {checked} counts checked");
}

#[test]
fn aromatic_rings_pass_alone_or_fused() {
    // An aromatic ring either has 4n + 2 π electrons of its own, or shares
    // a bond with a ring it passes with, as azulene's 5 and 7 make 10.
    for input in RINGED {
        let mol = read(input);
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
            assert!(alone || fused, "{input}: {:?}", ring.atoms());
        }
        for system in mol.ring_systems() {
            let passes = system.pi_electrons().is_some_and(|n| n % 4 == 2);
            assert_eq!(passes, system.huckel() == Huckel::Aromatic, "{input}");
        }
    }
}

/// Molecules whose atoms, each charged or not, cover the main-group
/// elements a molecule commonly holds.
const MAIN_GROUP: &[&str] = &[
    "C",
    "N",
    "O",
    "F",
    "[OH-]",
    "[NH4+]",
    "[CH3+]",
    "[CH3-]",
    "[CH3]",
    "[NH2-]",
    "[H-]",
    "[H+]",
    "[Cl-]",
    "[Br-]",
    "[I-]",
    "[O-2]",
    "[S-2]",
    "CC#N",
    "C[N+](=O)[O-]",
    "CC(=O)[O-]",
    "C[O+](C)C",
    "C[S+](C)C",
    "CB(C)C",
    "C[B-](C)(C)C",
    "FB(F)F",
    "[BH4-]",
    "C[Si](C)(C)C",
    "P(C)(C)C",
    "C[P+](C)(C)C",
    "CSC",
    "CSSC",
    "C[Se]C",
    "[Li+]",
    "[Na+]",
    "[Mg+2]",
    "[Al+3]",
    "[Ca+2]",
    "C[Ge](C)(C)C",
    "C[Sn](C)(C)C",
    "C[As](C)C",
    "[C-]#[O+]",
    "[N-]=[N+]=[N-]",
    "c1ccncc1",
    "c1cc[nH]c1",
    "c1cc[cH-]c1",
    "[cH+]1cccccc1",
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
];

#[test]
fn orbitals_hold_the_ions_valence_shell() {
    // An atom's electrons in its orbitals are those of its free ion's
    // outer shell, for an element whose valence is its s and p.
    let mut checked = 0;
    for input in MAIN_GROUP.iter().chain(RINGED) {
        let mol = read(input);
        for atom in mol.atoms() {
            if !matches!(atom.element.block(), Block::S | Block::P) {
                continue;
            }
            let Some(orbitals) = atom.valence_orbitals() else {
                continue;
            };
            let ion = atom.electron_configuration().unwrap();
            let shell = atom.element.period().number();
            assert_eq!(
                ion.shell_electrons(shell),
                orbitals.electrons(),
                "{input}: {:?} {} is {ion} but holds {orbitals}",
                atom.element,
                atom.charge
            );
            checked += 1;
        }
    }
    assert!(checked > 200, "only {checked} atoms checked");
}
