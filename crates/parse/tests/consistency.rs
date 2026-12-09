//! Checks that what is worked out in different places agrees: Hückel's
//! rule on rings against the hybridisation and orbitals of their atoms, and
//! a free ion's electron configuration against an atom's orbitals in a
//! molecule. Each is written without the other, so agreement between them
//! is evidence that both are right.

mod common;

use common::{
    check_aromatic_atoms_are_sp2, check_aromatic_rings_follow_huckels_rule, check_ion_shells,
    check_ring_pi_counts,
};
use mm_core::Molecule;
use mm_parse::smiles;

fn read(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

/// Molecules with every kind of ring to which Hückel's rule applies:
/// neutral and charged, fused, with exocyclic π bonds, with heteroatoms
/// that give one or two electrons, and some that are not aromatic.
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

#[test]
fn every_atom_of_an_aromatic_ring_is_sp2() {
    let checked: usize = RINGED
        .iter()
        .map(|input| check_aromatic_atoms_are_sp2(&read(input), input))
        .sum();
    assert!(checked > 150, "only {checked} atoms checked");
}

#[test]
fn ring_pi_counts_are_the_sums_of_their_atoms_p_orbitals() {
    let checked: usize = RINGED
        .iter()
        .map(|input| check_ring_pi_counts(&read(input), input))
        .sum();
    assert!(checked > 60, "only {checked} counts checked");
}

#[test]
fn aromatic_rings_follow_huckels_rule_alone_or_fused() {
    for input in RINGED {
        check_aromatic_rings_follow_huckels_rule(&read(input), input);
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
    // For an element whose valence shell is s and p, the electrons in the
    // atom's orbitals are the outer-shell electrons of its free ion.
    let checked: usize = MAIN_GROUP
        .iter()
        .chain(RINGED)
        .map(|input| check_ion_shells(&read(input), input))
        .sum();
    assert!(checked > 200, "only {checked} atoms checked");
}
