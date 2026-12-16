//! `neutralise` and `fragment`, on molecules read from SMILES.

use mm_algo::{fragment, neutralise};
use mm_core::{AtomId, Molecule};
use mm_parse::smiles;

fn read(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

#[test]
fn neutralise_removes_charges_by_adding_or_removing_hydrogens() {
    for (charged, neutral) in [
        ("[NH3+]CC(=O)[O-]", "NCC(=O)O"),
        ("CC(=O)[O-]", "CC(=O)O"),
        ("C[NH3+]", "CN"),
        ("[NH4+]", "N"),
        ("[OH-]", "O"),
        ("c1cc[nH+]cc1", "c1ccncc1"),
        ("NC(=[NH2+])NC", "NC(=N)NC"),
        ("OP(=O)([O-])[O-]", "OP(=O)(O)O"),
        ("[O-]c1ccccc1", "Oc1ccccc1"),
        ("C[S-]", "CS"),
        ("[CH3-]", "C"),
        // Each ion is neutralised separately. The acetate changes, and the
        // sodium does not.
        ("CC(=O)[O-].[Na+]", "CC(=O)O.[Na+]"),
    ] {
        let made = neutralise(&read(charged));
        assert!(
            made.is_same_molecule(&read(neutral)),
            "{charged} gave {}, not {neutral}",
            smiles::write(&made)
        );
    }
}

#[test]
fn charges_that_are_part_of_the_bonding_stay() {
    for input in [
        "C[N+](C)(C)C",
        "C[N+](=O)[O-]",
        "c1cc[n+]([O-])cc1",
        "[Na+].[Cl-]",
        "[Fe+2]",
        "[BH4-]",
        "F[B-](F)(F)F",
        "CCO",
    ] {
        let mol = read(input);
        assert_eq!(neutralise(&mol), mol, "{input}");
    }
}

#[test]
fn neutralising_keeps_ids_and_stereo() {
    let mol = read("[NH3+][C@@H](C)C(=O)[O-]");
    let made = neutralise(&mol);
    assert!(made.is_same_molecule(&read("N[C@@H](C)C(=O)O")));
    for (old, new) in mol.atoms().zip(made.atoms()) {
        assert_eq!(old.element().unwrap(), new.element().unwrap());
        assert_eq!(old.degree(), new.degree());
    }
    assert_eq!(mol.bonds().len(), made.bonds().len());

    // A stereocentre that loses its hydrogen has a lone pair in its place.
    let made = neutralise(&read("C[N@H+](CC)CCC"));
    assert_eq!(made.stereocentres().len(), 1);
    assert!(made.is_same_molecule(&read("C[N@](CC)CCC")));
    assert!(!made.is_same_molecule(&read("C[N@@](CC)CCC")));
}

#[test]
fn a_fragment_is_the_atoms_and_the_bonds_between_them() {
    // The ring of toluene. It has no hydrogen where the methyl was.
    let toluene = read("Cc1ccccc1");
    let ids: Vec<AtomId> = toluene.atoms().map(|a| a.id()).collect();
    let ring = fragment(&toluene, &ids[1..]);
    assert_eq!(ring.formula().to_string(), "C6H5");
    assert_eq!(ring.rings().len(), 1);
    assert!(ring.is_same_molecule(&read("[c]1ccccc1")));
    assert!(!ring.is_same_molecule(&read("c1ccccc1")));

    // The atoms can be in any order, and an atom can occur more than once.
    let methyl = fragment(&toluene, &[ids[0], ids[0]]);
    assert!(methyl.is_same_molecule(&read("[CH3]")));
    assert!(fragment(&toluene, &[]).is_empty());
    let all: Vec<AtomId> = ids.iter().rev().copied().collect();
    assert_eq!(fragment(&toluene, &all), toluene);
}

#[test]
fn a_fragment_keeps_only_the_stereo_whose_atoms_it_contains() {
    let mol = read("C/C=C/[C@@H](O)Cl");
    let ids: Vec<AtomId> = mol.atoms().map(|a| a.id()).collect();
    assert_eq!(fragment(&mol, &ids), mol);

    // Without the chlorine, the stereocentre is lost but the double bond
    // keeps its stereo.
    let cut = fragment(&mol, &ids[..5]);
    assert!(cut.stereocentres().is_empty());
    assert!(cut.bonds().any(|b| b.stereo().is_some()));
    // Without the methyl, the double bond has no reference atom for its
    // stereo.
    let cut = fragment(&mol, &ids[1..]);
    assert_eq!(cut.stereocentres().len(), 1);
    assert!(cut.bonds().all(|b| b.stereo().is_none()));
}

#[test]
fn neutralise_removes_more_kinds_of_charge() {
    for (charged, neutral) in [
        // More than one charge, and more than one charge on an atom.
        ("[NH3+]CCC[NH3+]", "NCCCN"),
        ("[O-]C(=O)CC(=O)[O-]", "OC(=O)CC(=O)O"),
        ("[OH3+]", "O"),
        ("[NH2-]", "N"),
        // Sulfur and phosphorus acids, and aromatic ions.
        ("CS(=O)(=O)[O-]", "CS(=O)(=O)O"),
        ("[O-]P(=O)([O-])OC", "OP(=O)(O)OC"),
        ("c1nnn[n-]1", "c1nnn[nH]1"),
        ("c1c[nH]c[nH+]1", "c1c[nH]cn1"),
        ("[CH2-]C(C)=O", "CC(C)=O"),
        // A salt of two ions that each have a neutral form.
        ("CC(=O)[O-].C[NH3+]", "CC(=O)O.CN"),
        // A betaine: the acid forms. The ammonium has no hydrogen to lose.
        ("C[N+](C)(C)CC(=O)[O-]", "C[N+](C)(C)CC(=O)O"),
        // Explicit hydrogens on the neighbours of an anion change nothing.
        ("[H]C([H])([H])C(=O)[O-]", "CC(=O)O"),
    ] {
        let made = neutralise(&read(charged));
        assert!(
            made.is_same_molecule(&read(neutral)),
            "{charged} gave {}, not {neutral}",
            smiles::write(&made)
        );
    }
}

#[test]
fn neutralise_keeps_charges_that_it_cannot_remove() {
    for input in [
        // Adjacent charges that balance.
        "CN=[N+]=[N-]",
        "C[N+]#[C-]",
        "C[S+]([O-])C",
        "C[N+](C)(C)[CH2-]",
        "C[N+](C)(C)[O-]",
        // No hydrogen to remove, or no atom to add a hydrogen to.
        "N#[N+]c1ccccc1",
        "c1cc[n+](C)cc1",
        // A single atom with no hydrogen stays an ion, as in a salt.
        "[Cl-]",
        "[O-2]",
        "[H+]",
        "[Ca+2].[Cl-].[Cl-]",
        "[O-][Cl+3]([O-])([O-])[O-]",
        "",
    ] {
        let mol = read(input);
        assert_eq!(neutralise(&mol), mol, "{input}");
    }
}

/// Varied molecules for checks that apply to all molecules.
const MIXED: [&str; 14] = [
    "[NH3+][C@@H](C)C(=O)[O-]",
    "C[N@H+](CC)CCC",
    "CC(=O)[O-].[Na+]",
    "C[N+](C)(C)CC(=O)[O-]",
    "c1cc[nH+]cc1",
    "NC(=[NH2+])NCCC[C@H]([NH3+])C(=O)[O-]",
    "OP(=O)([O-])OP(=O)([O-])[O-]",
    "C/C=C/[C@@H](O)Cl",
    "c1ccc2ccccc2c1",
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "CC(=O)Oc1ccccc1C(=O)O",
    "C[N+](=O)[O-]",
    "[H]C([H])([H])[N+]([H])([H])[H]",
    "O",
];

#[test]
fn neutralising_changes_only_charges_and_hydrogens() {
    for input in MIXED {
        let mol = read(input);
        let made = neutralise(&mol);
        assert_eq!(made.len(), mol.len(), "{input}");
        assert_eq!(made.bonds().len(), mol.bonds().len(), "{input}");
        assert_eq!(made.stereocentres().len(), mol.stereocentres().len());
        for (old, new) in mol.atoms().zip(made.atoms()) {
            assert_eq!(
                (old.element().unwrap(), old.isotope),
                (new.element().unwrap(), new.isotope)
            );
            assert_eq!(old.degree(), new.degree());
            // A charge can only be removed. Each unit of charge removes or
            // adds one hydrogen.
            assert!(new.charge == old.charge || new.charge == 0, "{input}");
            let moved = i16::from(new.hydrogens.unwrap()) - i16::from(old.hydrogens.unwrap());
            assert_eq!(
                moved,
                i16::from(old.charge - new.charge).abs() * -i16::from(old.charge.signum()),
                "{input}"
            );
        }
        for (old, new) in mol.bonds().zip(made.bonds()) {
            assert_eq!((old.atoms(), old.order()), (new.atoms(), new.order()));
            assert_eq!(
                old.is_stated_aromatic(),
                new.is_stated_aromatic(),
                "{input}"
            );
        }
        // A second neutralisation changes nothing.
        assert_eq!(neutralise(&made), made, "{input}");
    }
}

#[test]
fn a_charge_stays_when_the_hydrogens_are_explicit_atoms() {
    // Removing the charge would remove an atom, but every atom keeps its
    // id. The same ion with implicit hydrogens is neutralised.
    let mol = read("[H]C([H])([H])[N+]([H])([H])[H]");
    assert_eq!(neutralise(&mol), mol);
    assert!(neutralise(&read("C[NH3+]")).is_same_molecule(&read("CN")));
}

#[test]
fn fragments_of_every_sort() {
    for input in MIXED {
        let mol = read(input);
        let ids: Vec<AtomId> = mol.atoms().map(|a| a.id()).collect();
        // Test these atom sets: every third atom, the first half of the
        // atoms, all atoms except the first, and each atom alone.
        let mut picks: Vec<Vec<AtomId>> = vec![
            ids.iter().copied().step_by(3).collect(),
            ids[..ids.len() / 2].to_vec(),
            ids[1..].to_vec(),
        ];
        picks.extend(ids.iter().map(|&id| vec![id]));
        for pick in picks {
            let cut = fragment(&mol, &pick);
            assert_eq!(cut.len(), pick.len(), "{input}");
            // Each atom is unchanged and keeps its order.
            for (new, &old) in cut.atoms().zip(&pick) {
                let old = mol.atom(old);
                assert_eq!(
                    (new.element().unwrap(), new.charge),
                    (old.element().unwrap(), old.charge)
                );
                assert_eq!((new.isotope, new.hydrogens), (old.isotope, old.hydrogens));
                assert!(new.degree() <= old.degree());
            }
            // The fragment has each bond between two picked atoms, and no
            // other bond.
            let inside = mol
                .bonds()
                .filter(|b| pick.contains(&b.atoms().0) && pick.contains(&b.atoms().1))
                .count();
            assert_eq!(cut.bonds().len(), inside, "{input}");
            assert!(cut.stereocentres().len() <= mol.stereocentres().len());
            // A fragment of all atoms of a fragment is that fragment.
            let all: Vec<AtomId> = cut.atoms().map(|a| a.id()).collect();
            assert_eq!(fragment(&cut, &all), cut, "{input}");
        }
    }
}

#[test]
fn fragments_of_rings() {
    // One ring of naphthalene. It is still a ring, and two of its atoms
    // each lose one bond.
    let naphthalene = read("c1ccc2ccccc2c1");
    let ring = naphthalene.rings()[0].atoms().to_vec();
    let cut = fragment(&naphthalene, &ring);
    assert_eq!(cut.formula().to_string(), "C6H4");
    assert_eq!(cut.rings().len(), 1);
    assert!(cut.bonds().all(|b| b.is_stated_aromatic()));
    // An opened ring is a chain. Its bonds keep their original orders.
    let benzene = read("c1ccccc1");
    let ids: Vec<AtomId> = benzene.atoms().map(|a| a.id()).collect();
    let chain = fragment(&benzene, &ids[..5]);
    assert!(chain.rings().is_empty());
    assert_eq!(chain.bonds().len(), 4);
    // Atoms that are not bonded to each other give a disconnected fragment.
    let pieces = fragment(&benzene, &[ids[0], ids[2], ids[4]]);
    assert_eq!(pieces.len(), 3);
    assert_eq!(pieces.bonds().len(), 0);
    assert!(pieces.is_same_molecule(&read("[CH].[CH].[CH]")));
}

#[test]
fn unknown_hydrogen_counts_are_an_error() {
    use mm_algo::{functional_groups, pi_systems};
    use mm_core::{BondOrder, Element, Hydrogens, MoleculeBuilder};

    // C–O can be methanol, half of dimethyl ether or a methoxide. The
    // hydrogen counts decide which.
    let mut b = MoleculeBuilder::new();
    let carbon = b.add_atom(Element::Carbon);
    let oxygen = b.add_atom(Element::Oxygen);
    b.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
    let skeleton = b.clone().build(Hydrogens::AsStated).unwrap();
    let unknown = [carbon, oxygen];
    assert_eq!(functional_groups(&skeleton).unwrap_err().atoms(), unknown);
    assert_eq!(pi_systems(&skeleton).unwrap_err().atoms(), unknown);

    let methanol = b.build(Hydrogens::Infer).unwrap();
    assert_eq!(methanol, read("CO"));
    assert_eq!(functional_groups(&methanol).unwrap().len(), 1);
    assert!(pi_systems(&methanol).unwrap().is_empty());
}

#[test]
fn a_pka_is_finite() {
    use mm_algo::Pka;

    let acetic = Pka::new(4.76).unwrap();
    assert_eq!(acetic.value(), 4.76);
    assert_eq!(acetic.to_string(), "4.8");
    assert!(acetic < Pka::new(15.7).unwrap());
    assert_eq!(Pka::new(f64::NAN), None);
    assert_eq!(Pka::new(f64::INFINITY), None);
}
