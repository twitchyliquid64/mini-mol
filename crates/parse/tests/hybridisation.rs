//! Lone pairs, steric numbers and hybridisation of atoms in well-known
//! molecules, read from SMILES.

use mm_core::{Element, Hybridisation, Hydrogens, Molecule};
use mm_parse::smiles;

use Hybridisation::{S, Sp, Sp2, Sp3};

fn read(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

/// Each heavy atom's hybridisation, in SMILES order.
fn hybridisations(input: &str) -> Vec<Option<Hybridisation>> {
    read(input).atoms().map(|a| a.hybridisation()).collect()
}

#[test]
fn lone_pairs_and_steric_numbers() {
    for (input, lone_pairs, steric) in [
        ("C", 0, 4),
        ("N", 1, 4),
        ("O", 2, 4),
        ("[OH-]", 3, 4),
        ("[NH4+]", 0, 4),
        ("[CH3+]", 0, 3),
        ("[CH3-]", 1, 4),
        // The unpaired electron of a radical is not a lone pair.
        ("[CH3]", 0, 3),
        // A singlet carbene.
        ("[CH2]", 1, 3),
        ("[Cl-]", 4, 4),
    ] {
        let mol = read(input);
        let atom = mol.atoms().next().unwrap();
        assert_eq!(atom.lone_pairs(), Some(lone_pairs), "{input}");
        assert_eq!(atom.steric_number(), Some(steric), "{input}");
    }
}

#[test]
fn steric_numbers_past_four_have_no_hybridisation() {
    for (input, steric) in [
        ("FP(F)(F)(F)F", 5),
        ("FS(F)(F)(F)(F)F", 6),
        // ClF₃'s chlorine has three bonds and two lone pairs. It is T-shaped.
        ("FCl(F)F", 5),
    ] {
        let mol = read(input);
        let centre = mol.atoms().nth(1).unwrap();
        assert_eq!(centre.steric_number(), Some(steric), "{input}");
        assert_eq!(centre.hybridisation(), None, "{input}");
    }
}

#[test]
fn hydrocarbons_by_their_pi_bonds() {
    assert_eq!(hybridisations("CC"), [Some(Sp3); 2]);
    assert_eq!(hybridisations("C=C"), [Some(Sp2); 2]);
    assert_eq!(hybridisations("C#C"), [Some(Sp); 2]);
    // Allene's middle carbon has two double bonds.
    assert_eq!(hybridisations("C=C=C"), [Some(Sp2), Some(Sp), Some(Sp2)]);
    assert_eq!(hybridisations("c1ccccc1"), [Some(Sp2); 6]);
}

#[test]
fn heteroatoms_by_their_count() {
    assert_eq!(hybridisations("CC#N"), [Some(Sp3), Some(Sp), Some(Sp)]);
    assert_eq!(hybridisations("O=C=O"), [Some(Sp2), Some(Sp), Some(Sp2)]);
    // Acetone's carbonyl oxygen, and the imine nitrogen of methanimine.
    assert_eq!(hybridisations("CC(=O)C")[2], Some(Sp2));
    assert_eq!(hybridisations("C=N")[1], Some(Sp2));
    // Pyridine's nitrogen keeps its lone pair in the plane.
    assert_eq!(hybridisations("c1ccncc1")[3], Some(Sp2));
    // Saturated amines, ethers and alcohols are sp3.
    assert_eq!(hybridisations("CN(C)C")[1], Some(Sp3));
    assert_eq!(hybridisations("COC")[1], Some(Sp3));
    assert_eq!(hybridisations("CCO")[2], Some(Sp3));
}

#[test]
fn lone_pairs_beside_a_pi_system_conjugate() {
    // Acetamide's nitrogen.
    assert_eq!(hybridisations("CC(=O)N")[3], Some(Sp2));
    // Aniline's nitrogen and phenol's oxygen.
    assert_eq!(hybridisations("Nc1ccccc1")[0], Some(Sp2));
    assert_eq!(hybridisations("Oc1ccccc1")[0], Some(Sp2));
    // Both oxygens of methyl acetate and of acetate.
    assert_eq!(hybridisations("CC(=O)OC")[3], Some(Sp2));
    assert_eq!(hybridisations("CC(=O)[O-]")[3], Some(Sp2));
    // Nitromethane's oxygens, drawn with separated charges.
    assert_eq!(
        hybridisations("C[N+](=O)[O-]"),
        [Some(Sp3), Some(Sp2), Some(Sp2), Some(Sp2)]
    );
    // An allyl anion's end carbon, and the nitrogen of an aminoborane.
    // The boron next to the nitrogen has an empty p orbital.
    assert_eq!(hybridisations("C=C[CH2-]")[2], Some(Sp2));
    assert_eq!(hybridisations("CB(C)N(C)C")[3], Some(Sp2));
}

#[test]
fn a_lone_pair_donor_in_an_aromatic_ring_is_sp2() {
    assert_eq!(hybridisations("c1cc[nH]c1")[3], Some(Sp2));
    assert_eq!(hybridisations("c1ccoc1")[3], Some(Sp2));
    // Sulfur is not in the second period, but it gives its lone pair to
    // the ring.
    assert_eq!(hybridisations("c1ccsc1")[3], Some(Sp2));
}

#[test]
fn atoms_with_lone_pairs_that_do_not_conjugate_are_sp3() {
    // Triphenylphosphine's phosphorus is pyramidal.
    assert_eq!(
        hybridisations("P(c1ccccc1)(c1ccccc1)c1ccccc1")[0],
        Some(Sp3)
    );
    // Thioanisole's sulfur, and chlorobenzene's chlorine.
    assert_eq!(hybridisations("CSc1ccccc1")[1], Some(Sp3));
    assert_eq!(hybridisations("Clc1ccccc1")[0], Some(Sp3));
    // Two adjacent lone pairs do not make a π system, as in hydrazine.
    assert_eq!(hybridisations("NN"), [Some(Sp3); 2]);
    // A neighbour of a carbocation with no lone pair also stays sp3.
    assert_eq!(hybridisations("C[CH2+]")[0], Some(Sp3));
}

#[test]
fn hydrogens_as_atoms_are_s() {
    let mol = read("[H]O[H]");
    let hybridisations: Vec<_> = mol.atoms().map(|a| a.hybridisation()).collect();
    assert_eq!(hybridisations, [Some(S), Some(Sp3), Some(S)]);
}

#[test]
fn bonds_to_metals() {
    // A Grignard reagent's carbon keeps its four bonds. The magnesium has
    // no hybridisation.
    let grignard = hybridisations("C[Mg]Br");
    assert_eq!(grignard[..2], [Some(Sp3), None]);
    // A metal carbonyl's carbon and oxygen.
    assert_eq!(hybridisations("[Ni]C#O")[1..], [Some(Sp), Some(Sp)]);
    // Ammonia and water bound to a metal: the donated lone pair is the
    // bond.
    let ammine = read("[NH3][Cu]");
    let n = ammine.atoms().next().unwrap();
    assert_eq!(
        (n.lone_pairs(), n.steric_number(), n.hybridisation()),
        (Some(0), Some(4), Some(Sp3))
    );
    assert_eq!(hybridisations("[OH2][Cu]")[0], Some(Sp3));
}

#[test]
fn unknown_hydrogens_give_no_answer() {
    let mut b = mm_core::MoleculeBuilder::new();
    let c = b.add_atom(Element::Carbon);
    let mol = b.build(Hydrogens::AsStated).unwrap();
    let atom = mol.atom(c);
    assert_eq!(atom.lone_pairs(), None);
    assert_eq!(atom.steric_number(), None);
    assert_eq!(atom.hybridisation(), None);
}
