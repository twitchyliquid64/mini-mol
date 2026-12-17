//! Tests of the calculations that start from an earlier result.

use mm_core::{Atom, Element, Hydrogens, MoleculeBuilder};
use mm_qm::{
    BasisTable, Calculation, GaussianIntegrals, HartreeFock, Limits, Method, NotComputed, Sto3g,
    System, hartree_fock_with,
};
use mm_space::{AllAtom, Conformer, Point3, Positions};

/// Returns the system of H₂ with the two atoms `distance` ångströms apart,
/// as a singlet with the singlet method `method`.
fn hydrogen_molecule(distance: f64, method: Method) -> System {
    let mut builder = MoleculeBuilder::new();
    let hydrogen = Atom {
        hydrogens: Some(0),
        ..Atom::new(Element::Hydrogen)
    };
    builder.add_atom(hydrogen);
    builder.add_atom(hydrogen);
    let molecule = builder.build(Hydrogens::AsStated).unwrap();
    let points = [Point3::ORIGIN, Point3::new(distance, 0.0, 0.0)];
    let positions = Positions::from_points(points).unwrap();
    let conformer = Conformer::new(&molecule, &positions).unwrap();
    System::new(AllAtom::new(conformer).unwrap())
        .unwrap()
        .with_singlet_method(method)
}

/// Returns the result for `system` in cc-pVDZ, from the guess of the method.
fn from_guess(system: System) -> HartreeFock {
    let integrals = GaussianIntegrals::new(&system, &BasisTable::cc_pvdz()).unwrap();
    hartree_fock_with(system, integrals, Limits::default()).unwrap()
}

/// Returns the result for `system` in cc-pVDZ, from `start`.
fn from_start(system: System, start: &HartreeFock) -> Result<HartreeFock, NotComputed> {
    let integrals = GaussianIntegrals::new(&system, &BasisTable::cc_pvdz()).unwrap();
    Calculation::with(system, integrals)
        .run_from(start)
        .map(|found| found.hartree_fock)
}

/// Returns the system of water with the second hydrogen moved by `shift`
/// ångströms along x.
fn water(shift: f64) -> System {
    let mut builder = MoleculeBuilder::new();
    for element in [Element::Oxygen, Element::Hydrogen, Element::Hydrogen] {
        builder.add_atom(Atom {
            hydrogens: Some(0),
            ..Atom::new(element)
        });
    }
    let molecule = builder.build(Hydrogens::AsStated).unwrap();
    let points = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.96, 0.0, 0.0),
        Point3::new(-0.24 + shift, 0.93, 0.0),
    ];
    let positions = Positions::from_points(points).unwrap();
    let conformer = Conformer::new(&molecule, &positions).unwrap();
    System::new(AllAtom::new(conformer).unwrap()).unwrap()
}

#[test]
fn a_start_from_a_near_geometry_gives_the_same_result_in_fewer_rounds() {
    let near = from_guess(water(0.0));
    let guessed = from_guess(water(0.01));
    let started = from_start(water(0.01), &near).unwrap();
    assert!(started.converged);
    assert!((started.energy - guessed.energy).abs() < 1e-9);
    assert!(
        started.rounds < guessed.rounds,
        "{} and {}",
        started.rounds,
        guessed.rounds
    );
}

#[test]
fn a_start_keeps_the_broken_symmetry_of_a_stretched_bond() {
    let near = from_guess(hydrogen_molecule(2.0, Method::Unrestricted));
    assert!(near.spin_squared() > 0.5);
    let guessed = from_guess(hydrogen_molecule(1.9, Method::Unrestricted));
    let started = from_start(hydrogen_molecule(1.9, Method::Unrestricted), &near).unwrap();
    assert!((started.energy - guessed.energy).abs() < 1e-9);
    assert!((started.spin_squared() - guessed.spin_squared()).abs() < 1e-6);
    assert!(started.rounds < guessed.rounds);
}

#[test]
fn a_restricted_result_is_a_start_for_the_unrestricted_method() {
    let restricted = from_guess(hydrogen_molecule(0.74, Method::Restricted));
    let started = from_start(hydrogen_molecule(0.74, Method::Unrestricted), &restricted).unwrap();
    assert_eq!(started.method(), Method::Unrestricted);
    assert!((started.energy - restricted.energy).abs() < 1e-9);
}

#[test]
fn a_start_with_other_basis_functions_or_electrons_is_an_error() {
    let start = from_guess(hydrogen_molecule(0.74, Method::Restricted));
    // STO-3G has 2 functions for H₂, and cc-pVDZ has 10.
    let system = hydrogen_molecule(0.74, Method::Restricted);
    let integrals = GaussianIntegrals::new(&system, &Sto3g).unwrap();
    let found = Calculation::with(system, integrals).run_from(&start);
    assert!(matches!(
        found,
        Err(NotComputed::Start {
            start_functions: 10,
            functions: 2,
            ..
        })
    ));
    let triplet = hydrogen_molecule(0.74, Method::Restricted)
        .with_multiplicity(mm_qm::Multiplicity::TRIPLET)
        .unwrap();
    assert!(matches!(
        from_start(triplet, &start),
        Err(NotComputed::Start {
            start_spins: (1, 1),
            spins: (2, 0),
            ..
        })
    ));
}

#[test]
fn without_the_stability_analysis_a_restricted_start_keeps_the_two_spins_equal() {
    // The unrestricted iteration keeps equal densities of the two spins
    // equal. Only the stability analysis finds the lower result of the
    // stretched bond, in which the two spins separate.
    let restricted = from_guess(hydrogen_molecule(2.0, Method::Restricted));
    let system = || hydrogen_molecule(2.0, Method::Unrestricted);
    let integrals = || GaussianIntegrals::new(&system(), &BasisTable::cc_pvdz()).unwrap();
    let limits = Limits {
        instabilities: 0,
        ..Limits::default()
    };
    let without = Calculation::with(system(), integrals())
        .with_limits(limits)
        .run_from(&restricted)
        .unwrap()
        .hartree_fock;
    let with = from_start(system(), &restricted).unwrap();
    assert!((without.energy - restricted.energy).abs() < 1e-9);
    assert!(without.spin_squared().abs() < 1e-9);
    assert!(with.energy < restricted.energy - 0.05);
    assert!(with.spin_squared() > 0.5);
}
