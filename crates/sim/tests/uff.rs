//! Tests that compare UFF with the RDKit implementation, and that compare
//! its forces with its energy.

mod common;

use common::{Reference, references};
use mm_core::{Atom, BondOrder, Element, Hydrogens, MoleculeBuilder};
use mm_sim::{Contacts, Limits, Potential, Uff, minimise};
use mm_space::{AllAtom, Conformer, Point3, Positions, Vec3, add_hydrogens};

fn assign(reference: &Reference) -> Uff {
    let conformer = Conformer::new(&reference.molecule, &reference.positions).unwrap();
    Uff::assign(AllAtom::new(conformer).unwrap()).unwrap()
}

/// Returns the UFF types of the atoms that are not hydrogens.
fn heavy_types(smiles: &str) -> Vec<&'static str> {
    let reference = references()
        .into_iter()
        .find(|reference| reference.smiles == smiles)
        .unwrap();
    let types = assign(&reference).types().values().to_vec();
    types.into_iter().filter(|&label| label != "H_").collect()
}

/// RDKit leaves an amide's C-N bond at order 1, where the paper has
/// 1.41, so there the two are not expected to agree.
const AMIDES: &[&str] = &["CC(N)=O"];

#[test]
fn energies_are_the_ones_rdkit_gives() {
    let references = references();
    assert_eq!(references.len(), 25);
    for reference in &references {
        let ours = assign(reference)
            .energy(reference.positions.as_slice())
            .unwrap();
        let difference = (ours - reference.energy).abs();
        if AMIDES.contains(&reference.smiles.as_str()) {
            assert!(difference > 1.0, "{}", reference.smiles);
        } else {
            let allowed = 1e-6 * reference.energy.abs().max(1.0);
            assert!(
                difference < allowed,
                "{}: {ours} and not {}",
                reference.smiles,
                reference.energy
            );
        }
    }
}

#[test]
fn forces_are_the_ones_rdkit_gives() {
    for reference in references() {
        if AMIDES.contains(&reference.smiles.as_str()) {
            continue;
        }
        let mut uff = assign(&reference);
        let mut forces = vec![Vec3::ZERO; uff.atoms()];
        uff.add_forces(reference.positions.as_slice(), &mut forces)
            .unwrap();
        for (force, gradient) in forces.iter().zip(&reference.gradient) {
            // A force is the negative of the gradient.
            let off = (*force + *gradient).length();
            assert!(
                off < 1e-5 * gradient.length().max(1.0),
                "{}: {force:?} and {gradient:?}",
                reference.smiles
            );
        }
    }
}

#[test]
fn each_force_is_the_negative_gradient_of_the_energy() {
    const STEP: f64 = 1e-5;
    for reference in references() {
        let mut uff = assign(&reference);
        let at = reference.positions.as_slice().to_vec();
        let mut forces = vec![Vec3::ZERO; at.len()];
        let energy = uff.add_forces(&at, &mut forces).unwrap();
        assert_eq!(energy, uff.energy(&at).unwrap());
        assert!((energy - uff.terms(&at).total()).abs() < 1e-12);
        for atom in 0..at.len() {
            let axes = [[STEP, 0.0, 0.0], [0.0, STEP, 0.0], [0.0, 0.0, STEP]];
            let slope = axes.map(|axis| {
                let (mut up, mut down) = (at.clone(), at.clone());
                up[atom] += Vec3::from(axis);
                down[atom] -= Vec3::from(axis);
                (uff.energy(&up).unwrap() - uff.energy(&down).unwrap()) / (2.0 * STEP)
            });
            let off = (forces[atom] + Vec3::from(slope)).length();
            assert!(
                off < 1e-4 * forces[atom].length().max(1.0),
                "{} atom {atom}: {:?} and {slope:?}",
                reference.smiles,
                forces[atom]
            );
        }
        // The net force on the molecule is zero.
        let net = forces.iter().fold(Vec3::ZERO, |sum, &force| sum + force);
        assert!(net.length() < 1e-8, "{}", reference.smiles);
    }
}

#[test]
fn atoms_are_typed_by_element_and_surroundings() {
    assert_eq!(heavy_types("CCO"), ["C_3", "C_3", "O_3"]);
    assert_eq!(heavy_types("C=CC"), ["C_2", "C_2", "C_3"]);
    // Conjugated atoms get resonant types, in a ring or not in a ring.
    assert_eq!(heavy_types("c1ccccc1"), ["C_R"; 6]);
    assert_eq!(heavy_types("C=CC=C"), ["C_R"; 4]);
    assert_eq!(heavy_types("CC(N)=O"), ["C_3", "C_R", "N_R", "O_R"]);
    assert_eq!(heavy_types("CC(C)=O"), ["C_3", "C_2", "C_3", "O_2"]);
    assert_eq!(heavy_types("N#CC"), ["N_1", "C_1", "C_3"]);
    // The types of sulfur and phosphorus depend on their number of bonds.
    assert_eq!(heavy_types("CSC"), ["C_3", "S_3+2", "C_3"]);
    assert_eq!(heavy_types("CS(C)=O"), ["C_3", "S_3+4", "C_3", "O_2"]);
    assert_eq!(
        heavy_types("COP(=O)(O)O"),
        ["C_3", "O_3", "P_3+5", "O_2", "O_3", "O_3"]
    );
    assert_eq!(heavy_types("CCl"), ["C_3", "Cl"]);
}

/// Returns the UFF types of the atoms of `smiles` that are not hydrogens.
/// The hydrogens are added to the 3D guess of the layout.
fn heavy_types_from_smiles(smiles: &str) -> Vec<&'static str> {
    let molecule = mm_parse::smiles::parse(smiles).unwrap().into_molecule();
    let guess = mm_layout::layout(&molecule).to_3d_guess().unwrap();
    let all = add_hydrogens(Conformer::new(&molecule, &guess).unwrap()).unwrap();
    let uff = Uff::assign(all.all_atom()).unwrap();
    let types = uff.types().values().to_vec();
    types.into_iter().filter(|&label| label != "H_").collect()
}

#[test]
fn halogens_boron_and_ions_have_types() {
    assert_eq!(heavy_types_from_smiles("CF"), ["C_3", "F_"]);
    assert_eq!(heavy_types_from_smiles("CBr"), ["C_3", "Br"]);
    assert_eq!(heavy_types_from_smiles("CI"), ["C_3", "I_"]);
    assert_eq!(heavy_types_from_smiles("[Na+].[Cl-]"), ["Na", "Cl"]);
    // Boron has no resonant type. The boron of phenylboronic acid is B_2.
    assert_eq!(heavy_types_from_smiles("OB(O)c1ccccc1")[1], "B_2");
}

#[test]
fn an_amide_bond_is_shorter_than_a_single_bond() {
    // With the UFF bond order of 1.41, the natural length of the C–N bond
    // of an amide is 1.357 Å. With order 1, it is 1.422 Å.
    let references = references();
    let acetamide = references.iter().find(|r| r.smiles == "CC(N)=O").unwrap();
    let mut uff = assign(acetamide);
    let found = minimise(&mut uff, &acetamide.positions, Limits::default()).unwrap();
    assert!(found.converged);
    let ids: Vec<_> = acetamide.molecule.atoms().map(|atom| atom.id()).collect();
    let length = found
        .positions
        .position(ids[1])
        .distance(found.positions.position(ids[2]));
    assert!((length - 1.357).abs() < 0.02, "{length}");
}

#[test]
fn each_kind_of_term_is_present_only_where_it_applies() {
    let references = references();
    let terms = |smiles: &str| {
        let reference = references.iter().find(|r| r.smiles == smiles).unwrap();
        assign(reference).terms(reference.positions.as_slice())
    };
    let ethane = terms("CC");
    assert!(ethane.bonds > 0.0 && ethane.angles > 0.0 && ethane.torsions > 0.0);
    assert_eq!(ethane.inversions, 0.0);
    // An inversion term keeps acetone's carbon in the plane of its three
    // neighbours.
    assert!(terms("CC(C)=O").inversions > 0.0);
    // Chloromethane has no pair of atoms three or more bonds apart.
    let chloromethane = terms("CCl");
    assert_eq!(chloromethane.van_der_waals, 0.0);
    assert_eq!(chloromethane.torsions, 0.0);
    // A triple bond has no torsion term.
    assert_eq!(terms("C#CC").torsions, 0.0);
}

#[test]
fn an_atom_with_no_type_is_named_before_anything_is_worked_out() {
    // Make a carbon with five hydrogens.
    let mut builder = MoleculeBuilder::new();
    let bare = |element| Atom {
        hydrogens: Some(0),
        ..Atom::from(element)
    };
    let carbon = builder.add_atom(bare(Element::Carbon));
    for _ in 0..5 {
        let hydrogen = builder.add_atom(bare(Element::Hydrogen));
        builder
            .add_bond(carbon, hydrogen, BondOrder::Single)
            .unwrap();
    }
    let molecule = builder.build(Hydrogens::AsStated).unwrap();
    let positions = Positions::new(&molecule, |atom| {
        Point3::new(atom.id().index() as f64, 0.0, 0.0)
    })
    .unwrap();
    let conformer = Conformer::new(&molecule, &positions).unwrap();
    let error = Uff::assign(AllAtom::new(conformer).unwrap()).unwrap_err();
    assert_eq!(error.atoms, [carbon]);
}

#[test]
fn contacts_within_a_reach_are_the_near_ones() {
    let references = references();
    let toluene = references.iter().find(|r| r.smiles == "Cc1ccccc1").unwrap();
    let conformer = Conformer::new(&toluene.molecule, &toluene.positions).unwrap();
    let all_atom = AllAtom::new(conformer).unwrap();
    let at = toluene.positions.as_slice();
    let every = Uff::assign(all_atom).unwrap().terms(at);
    // No two atoms in toluene are 20 Å apart.
    let far = Uff::assign_with(all_atom, Contacts::Within(20.0))
        .unwrap()
        .terms(at);
    assert!((every.van_der_waals - far.van_der_waals).abs() < 1e-9);
    assert_eq!(every.bonds, far.bonds);
    // A 3 Å cutoff removes some pairs. It changes only the van der Waals
    // term.
    let near = Uff::assign_with(all_atom, Contacts::Within(3.0))
        .unwrap()
        .terms(at);
    assert_ne!(every.van_der_waals, near.van_der_waals);
    assert_eq!(every.torsions, near.torsions);
}
