//! What the valence orbitals of atoms in well-known molecules hold.

mod common;

use common::check;
use mm_core::{
    Atom, BondOrder, Element, Hydrogens, Molecule, MoleculeBuilder, Occupant, ValenceOrbitals,
};
use mm_parse::smiles;

fn read(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

fn orbitals_of(mol: &Molecule, index: usize) -> Option<ValenceOrbitals> {
    mol.atoms().nth(index).unwrap().valence_orbitals()
}

/// Returns the valence orbitals of atom `index` of `input` as text, or
/// "none" if the atom has none.
fn orbitals(input: &str, index: usize) -> String {
    orbitals_of(&read(input), index).map_or("none".to_owned(), |o| o.to_string())
}

#[test]
fn the_invariants_hold_across_many_molecules() {
    for input in [
        "C",
        "N",
        "O",
        "[OH-]",
        "[NH4+]",
        "[CH3+]",
        "[CH3-]",
        "[CH3]",
        "[CH2]",
        "[NH2]",
        "[H-]",
        "[Cl-]",
        "CC",
        "C=C",
        "C#C",
        "C=C=C",
        "O=C=O",
        "C=O",
        "CC#N",
        "C=N",
        "c1ccccc1",
        "c1ccncc1",
        "c1cc[nH]c1",
        "c1ccoc1",
        "c1ccsc1",
        "CC(=O)N",
        "CC(=O)O",
        "CC(=O)[O-]",
        "C[N+](=O)[O-]",
        "Nc1ccccc1",
        "Oc1ccccc1",
        "C=C[CH2-]",
        "CB(C)C",
        "CB(C)N(C)C",
        "FB(F)F",
        "C[S+]([O-])C",
        "P(c1ccccc1)(c1ccccc1)c1ccccc1",
        "[H]O[H]",
        "[H][H]",
        "C[Mg]Br",
        "[Ni]C#O",
        "[NH3][Cu]",
        "[OH2][Cu]",
        "CS(=O)C",
        "CS(=O)(=O)C",
        "CN(=O)=O",
        "[O-]S([O-])=O",
        "OS([O-])=O",
        "CS(=O)[O-]",
        "[O-]S([O-])(=O)=S",
        "CP(=O)(O)O",
        "[O-][Se]([O-])=O",
        "O=S=O",
        "O=S(=O)=O",
        "FS(F)(F)(F)(F)F",
        "C=C[CH2+]",
        "[C-]#[O+]",
        "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
        "NCC(=O)O",
        "OC(=O)c1ccccc1O",
        "C1CC1",
        "c1ccc2ccccc2c1",
        "C/C=C/C",
        "N#N",
        "[N-]=[N+]=[N-]",
        "CN=C=O",
        "c1ccc2[nH]ccc2c1",
        "O=c1cc[nH]cc1",
    ] {
        check(&read(input));
    }
}

#[test]
fn saturated_atoms_are_four_hybrids() {
    assert_eq!(orbitals("C", 0), "sp3 (σH, σH, σH, σH)");
    assert_eq!(orbitals("N", 0), "sp3 (σH, σH, σH, lone pair)");
    assert_eq!(orbitals("O", 0), "sp3 (σH, σH, lone pair, lone pair)");
    assert_eq!(
        orbitals("[OH-]", 0),
        "sp3 (σH, lone pair, lone pair, lone pair)"
    );
    assert_eq!(orbitals("[NH4+]", 0), "sp3 (σH, σH, σH, σH)");
    assert_eq!(orbitals("[CH3-]", 0), "sp3 (σH, σH, σH, lone pair)");
    assert_eq!(orbitals("CC", 0), "sp3 (σ, σH, σH, σH)");
    assert_eq!(orbitals("CN(C)C", 1), "sp3 (σ, σ, σ, lone pair)");
    assert_eq!(orbitals("COC", 1), "sp3 (σ, σ, lone pair, lone pair)");
    assert_eq!(
        orbitals("CCl", 1),
        "sp3 (σ, lone pair, lone pair, lone pair)"
    );
    assert_eq!(
        orbitals("[Cl-]", 0),
        "sp3 (lone pair, lone pair, lone pair, lone pair)"
    );
}

#[test]
fn double_bonds_put_a_pi_bond_in_the_p_orbital() {
    assert_eq!(orbitals("C=C", 0), "sp2 (σ, σH, σH) p (π)");
    assert_eq!(orbitals("C=O", 0), "sp2 (σ, σH, σH) p (π)");
    assert_eq!(orbitals("C=O", 1), "sp2 (σ, lone pair, lone pair) p (π)");
    assert_eq!(orbitals("C=N", 1), "sp2 (σ, σH, lone pair) p (π)");
    assert_eq!(orbitals("CC(=O)C", 1), "sp2 (σ, σ, σ) p (π)");
}

#[test]
fn triple_bonds_and_cumulenes_use_both_p_orbitals() {
    assert_eq!(orbitals("C#C", 0), "sp (σ, σH) p (π, π)");
    assert_eq!(orbitals("CC#N", 2), "sp (σ, lone pair) p (π, π)");
    assert_eq!(orbitals("N#N", 0), "sp (σ, lone pair) p (π, π)");
    assert_eq!(orbitals("C=C=C", 1), "sp (σ, σ) p (π, π)");
    assert_eq!(orbitals("O=C=O", 1), "sp (σ, σ) p (π, π)");
    assert_eq!(orbitals("O=C=O", 0), "sp2 (σ, lone pair, lone pair) p (π)");
}

#[test]
fn both_pi_bonds_of_a_triple_bond_refer_to_the_same_bond() {
    let ethyne = read("C#C");
    let orbitals = orbitals_of(&ethyne, 0).unwrap();
    let bond = ethyne.bonds().next().unwrap().id();
    assert_eq!(orbitals.p(), [Occupant::Pi(bond), Occupant::Pi(bond)]);
    assert_eq!(orbitals.hybrids()[0], Occupant::Sigma(bond));
}

#[test]
fn an_allenes_middle_carbon_has_a_pi_bond_to_each_side() {
    let allene = read("C=C=C");
    let middle = orbitals_of(&allene, 1).unwrap();
    let left = allene.bond_between(
        allene.atoms().next().unwrap().id(),
        allene.atoms().nth(1).unwrap().id(),
    );
    let right = allene.bond_between(
        allene.atoms().nth(1).unwrap().id(),
        allene.atoms().nth(2).unwrap().id(),
    );
    assert_eq!(
        middle.p(),
        [
            Occupant::Pi(left.unwrap().id()),
            Occupant::Pi(right.unwrap().id())
        ]
    );
}

#[test]
fn sigma_bonds_name_their_bonds_in_neighbour_order() {
    let ethanol = read("CCO");
    let carbon = ethanol.atoms().nth(1).unwrap();
    let orbitals = carbon.valence_orbitals().unwrap();
    let bonds: Vec<_> = carbon.bonds().map(|(bond, _)| Some(bond.id())).collect();
    let named: Vec<_> = orbitals.hybrids().iter().map(|o| o.bond()).collect();
    assert_eq!(named[..2], bonds[..]);
    assert_eq!(named[2..], [None, None]);
}

#[test]
fn conjugated_lone_pairs_are_in_the_p_orbital() {
    // Pyrrole's and an amide's nitrogen.
    assert_eq!(orbitals("c1cc[nH]c1", 3), "sp2 (σ, σ, σH) p (lone pair)");
    assert_eq!(orbitals("CC(=O)N", 3), "sp2 (σ, σH, σH) p (lone pair)");
    assert_eq!(orbitals("Nc1ccccc1", 0), "sp2 (σ, σH, σH) p (lone pair)");
    // Furan's oxygen has one lone pair in the π system and one in the plane.
    assert_eq!(
        orbitals("c1ccoc1", 3),
        "sp2 (σ, σ, lone pair) p (lone pair)"
    );
    assert_eq!(
        orbitals("c1ccsc1", 3),
        "sp2 (σ, σ, lone pair) p (lone pair)"
    );
    assert_eq!(
        orbitals("Oc1ccccc1", 0),
        "sp2 (σ, σH, lone pair) p (lone pair)"
    );
    // An ester's single-bonded oxygen, and acetate's charged one.
    assert_eq!(
        orbitals("CC(=O)OC", 3),
        "sp2 (σ, σ, lone pair) p (lone pair)"
    );
    assert_eq!(
        orbitals("CC(=O)[O-]", 3),
        "sp2 (σ, lone pair, lone pair) p (lone pair)"
    );
    // The allyl anion's end carbon.
    assert_eq!(orbitals("C=C[CH2-]", 2), "sp2 (σ, σH, σH) p (lone pair)");
}

#[test]
fn pyridines_lone_pair_stays_in_the_plane() {
    assert_eq!(orbitals("c1ccncc1", 3), "sp2 (σ, σ, lone pair) p (π)");
}

#[test]
fn an_aromatic_carbon_has_its_kekule_double_bond_as_its_pi_bond() {
    let benzene = read("c1ccccc1");
    for atom in benzene.atoms() {
        let orbitals = atom.valence_orbitals().unwrap();
        assert_eq!(orbitals.to_string(), "sp2 (σ, σ, σH) p (π)");
        let Occupant::Pi(bond) = orbitals.p()[0] else {
            panic!()
        };
        assert!(benzene.bond(bond).is_stated_aromatic());
        assert_eq!(benzene.bond(bond).order(), BondOrder::Double);
    }
}

#[test]
fn empty_orbitals() {
    assert_eq!(orbitals("[CH3+]", 0), "sp2 (σH, σH, σH) p (empty)");
    assert_eq!(orbitals("FB(F)F", 1), "sp2 (σ, σ, σ) p (empty)");
    assert_eq!(orbitals("CB(C)C", 1), "sp2 (σ, σ, σ) p (empty)");
    // A singlet carbene has its lone pair in a hybrid and an empty p orbital.
    assert_eq!(orbitals("[CH2]", 0), "sp2 (σH, σH, lone pair) p (empty)");
}

#[test]
fn radicals() {
    assert_eq!(orbitals("[CH3]", 0), "sp2 (σH, σH, σH) p (radical)");
    assert_eq!(orbitals("[NH2]", 0), "sp2 (σH, σH, lone pair) p (radical)");
    // The vinyl radical's unpaired electron is alone in the free p orbital.
    assert_eq!(orbitals("C=[CH]", 1), "sp (σ, σH) p (π, radical)");
}

#[test]
fn hydrogens_as_atoms_have_a_1s() {
    assert_eq!(orbitals("[H]O[H]", 0), "s (σ)");
    assert_eq!(orbitals("[H]O[H]", 1), "sp3 (σ, σ, lone pair, lone pair)");
    assert_eq!(orbitals("[H][H]", 0), "s (σ)");
    assert_eq!(orbitals("[H-]", 0), "s (lone pair)");
    // A proton and a hydrogen atom have no electron domains to hybridise.
    assert_eq!(orbitals("[H+]", 0), "none");
    assert_eq!(orbitals("[H]", 0), "none");
}

#[test]
fn charge_separated_groups() {
    assert_eq!(orbitals("C[N+](=O)[O-]", 1), "sp2 (σ, σ, σ) p (π)");
    assert_eq!(
        orbitals("C[N+](=O)[O-]", 2),
        "sp2 (σ, lone pair, lone pair) p (π)"
    );
    assert_eq!(
        orbitals("C[N+](=O)[O-]", 3),
        "sp2 (σ, lone pair, lone pair) p (lone pair)"
    );
    assert_eq!(orbitals("C[S+]([O-])C", 1), "sp3 (σ, σ, σ, lone pair)");
    // Carbon monoxide, C⁻≡O⁺, has a lone pair on each atom.
    assert_eq!(orbitals("[C-]#[O+]", 0), "sp (σ, lone pair) p (π, π)");
    assert_eq!(orbitals("[C-]#[O+]", 1), "sp (σ, lone pair) p (π, π)");
    // Azide's middle nitrogen.
    assert_eq!(orbitals("[N-]=[N+]=[N-]", 1), "sp (σ, σ) p (π, π)");
}

#[test]
fn an_expanded_octet_holds_its_extra_pi_bonds_apart() {
    // DMSO and dimethyl sulfone drawn with S=O. The sulfur has the s and p
    // orbitals of the charge-separated form, and each S=O π bond is part
    // of an expanded octet.
    assert_eq!(
        orbitals("CS(=O)C", 1),
        "sp3 (σ, σ, σ, lone pair) expanded octet (π)"
    );
    assert_eq!(
        orbitals("CS(=O)(=O)C", 1),
        "sp3 (σ, σ, σ, σ) expanded octet (π, π)"
    );
    // Sulfur dioxide's sulfur is sp². One π bond is in its p orbital.
    assert_eq!(
        orbitals("O=S=O", 1),
        "sp2 (σ, σ, lone pair) p (π) expanded octet (π)"
    );
    // A nitrogen cannot expand its octet. Nitromethane drawn with two N=O
    // gets no orbital assignment at the nitrogen.
    assert_eq!(orbitals("CN(=O)=O", 1), "none");
    // Their oxygens are still ordinary carbonyl-like oxygens.
    assert_eq!(
        orbitals("CS(=O)C", 2),
        "sp2 (σ, lone pair, lone pair) p (π)"
    );
    // The sulfur of SF₆ has six electron domains. mini-mol has no
    // hybridisation for six domains.
    assert_eq!(orbitals("FS(F)(F)(F)(F)F", 1), "none");
}

#[test]
fn bonds_to_metals() {
    // A Grignard reagent's carbon has a σ bond to magnesium.
    assert_eq!(orbitals("C[Mg]Br", 0), "sp3 (σ, σH, σH, σH)");
    assert_eq!(orbitals("C[Mg]Br", 1), "none");
    // Ammonia and water donate a lone pair to copper.
    assert_eq!(orbitals("[NH3][Cu]", 0), "sp3 (dative, σH, σH, σH)");
    assert_eq!(orbitals("[OH2][Cu]", 0), "sp3 (dative, σH, σH, lone pair)");
    // A metal carbonyl as drawn, with a σ bond to nickel and C≡O.
    assert_eq!(orbitals("[Ni]C#O", 1), "sp (σ, σ) p (π, π)");
}

#[test]
fn a_pyridine_nitrogen_bound_to_a_metal_has_a_dative_sp2_hybrid() {
    let mut b = MoleculeBuilder::new();
    // The hydrogens are inferred. The bond to copper is dative, so the
    // nitrogen gets no hydrogens.
    let mut ring = vec![b.add_atom(Element::Nitrogen)];
    ring.extend((0..5).map(|_| b.add_atom(Element::Carbon)));
    for i in 0..6 {
        let order = if i % 2 == 0 {
            BondOrder::Double
        } else {
            BondOrder::Single
        };
        b.add_bond(ring[i], ring[(i + 1) % 6], order).unwrap();
    }
    let copper = b.add_atom(Atom {
        hydrogens: Some(0),
        ..Atom::new(Element::Copper)
    });
    b.add_bond(ring[0], copper, BondOrder::Single).unwrap();
    let mol = b.build(Hydrogens::Infer).unwrap();
    check(&mol);
    assert_eq!(mol.atom(ring[0]).hydrogens, Some(0));
    let nitrogen = mol.atom(ring[0]).valence_orbitals().unwrap();
    assert_eq!(nitrogen.to_string(), "sp2 (σ, σ, dative) p (π)");
    let copper_bond = mol.bond_between(ring[0], copper).unwrap().id();
    assert_eq!(nitrogen.hybrids()[2], Occupant::Dative(copper_bond));
    assert_eq!(nitrogen.hybrids()[2].electrons(), 2);
}

#[test]
fn metal_bound_ligands_read_from_smiles() {
    // σ bonds are in the written order: ring, copper, then ring again.
    assert_eq!(orbitals("C1=CC=N([Cu])C=C1", 3), "sp2 (σ, dative, σ) p (π)");
    assert_eq!(orbitals("CN(C)(C)[Cu]", 1), "sp3 (σ, σ, σ, dative)");
    assert_eq!(orbitals("CP(C)(C)[Pd]", 1), "sp3 (σ, σ, σ, dative)");
    assert_eq!(orbitals("CS(C)[Fe]", 1), "sp3 (σ, σ, dative, lone pair)");
    // An amido ligand has a σ bond to copper and keeps its lone pair.
    assert_eq!(orbitals("N[Cu]", 0), "sp3 (σ, σH, σH, lone pair)");
    for input in [
        "C1=CC=N([Cu])C=C1",
        "CN(C)(C)[Cu]",
        "CP(C)(C)[Pd]",
        "CS(C)[Fe]",
    ] {
        check(&read(input));
    }
}

#[test]
fn unknown_hydrogens_give_no_answer() {
    let mut b = MoleculeBuilder::new();
    let c = b.add_atom(Element::Carbon);
    let mol = b.build(Hydrogens::AsStated).unwrap();
    assert_eq!(mol.atom(c).valence_orbitals(), None);
    assert!(mol.infer_hydrogens().atom(c).valence_orbitals().is_some());
}

#[test]
fn occupant_electrons_and_bonds() {
    let mol = read("CC");
    let bond = mol.bonds().next().unwrap().id();
    for (occupant, electrons, has_bond) in [
        (Occupant::Sigma(bond), 1, true),
        (Occupant::Hydrogen, 1, false),
        (Occupant::Dative(bond), 2, true),
        (Occupant::Pi(bond), 1, true),
        (Occupant::LonePair, 2, false),
        (Occupant::Radical, 1, false),
        (Occupant::Empty, 0, false),
    ] {
        assert_eq!(occupant.electrons(), electrons, "{occupant}");
        assert_eq!(occupant.bond().is_some(), has_bond, "{occupant}");
    }
}

#[test]
fn counting_occupants() {
    let water = orbitals_of(&read("O"), 0).unwrap();
    assert_eq!(water.count(Occupant::LonePair), 2);
    assert_eq!(water.count(Occupant::Hydrogen), 2);
    assert_eq!(water.count(Occupant::Empty), 0);
    assert_eq!(water.electrons(), 6);
    let acetylene = read("C#C");
    let bond = acetylene.bonds().next().unwrap().id();
    let carbon = orbitals_of(&acetylene, 0).unwrap();
    // The count uses only the occupant kind, so any bond id works.
    assert_eq!(carbon.count(Occupant::Pi(bond)), 2);
    assert_eq!(carbon.all().count(), 4);
}
