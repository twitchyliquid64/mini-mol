//! Tests of the Hartree–Fock potential of `mm-sim`.
#![cfg(feature = "sim")]

use mm_core::{Atom, Element, Hydrogens, Molecule, MoleculeBuilder};
use mm_qm::{
    CalculationError, Core, Correlation, FailureReason, Forces, HARTREE_IN_KCAL_PER_MOL,
    HartreeFockPotential, HfOptions, MethodChoice, NotComputed, PotentialFailure, System,
    calculate,
};
use mm_sim::{Dynamics, Integrator, Limits, Potential, VelocityVerlet, minimise};
use mm_space::{AllAtom, Conformer, Point3, Positions, Vec3};

/// Returns a molecule of the atoms of `elements`, with no bonds and no
/// implicit hydrogens.
fn molecule(elements: &[Element]) -> Molecule {
    let mut builder = MoleculeBuilder::new();
    for &element in elements {
        builder.add_atom(Atom {
            hydrogens: Some(0),
            ..Atom::new(element)
        });
    }
    builder.build(Hydrogens::AsStated).unwrap()
}

/// Returns the positions of two atoms `distance` ångströms apart along x.
fn pair(distance: f64) -> Positions {
    Positions::from_points([Point3::ORIGIN, Point3::new(distance, 0.0, 0.0)]).unwrap()
}

/// Returns the positions of a bent water molecule, with no symmetry.
fn water_positions() -> Positions {
    let points = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.97, 0.05, -0.02),
        Point3::new(-0.27, 0.91, 0.04),
    ];
    Positions::from_points(points).unwrap()
}

/// The water molecule of [`water_positions`].
fn water() -> Molecule {
    molecule(&[Element::Oxygen, Element::Hydrogen, Element::Hydrogen])
}

/// Returns the system of [`water`] at [`water_positions`].
fn system_of_water() -> System {
    let (water, positions) = (water(), water_positions());
    let all_atom = AllAtom::new(Conformer::new(&water, &positions).unwrap()).unwrap();
    System::new(all_atom).unwrap()
}

/// Returns the energy in kcal/mol and the forces of `potential` at
/// `positions`, or the error of the potential.
fn energy_and_forces<P: Potential>(
    potential: &mut P,
    positions: &[Point3],
) -> Result<(f64, Vec<Vec3>), P::Error> {
    let mut forces = vec![Vec3::ZERO; positions.len()];
    let energy = potential.add_forces(positions, &mut forces)?;
    Ok((energy, forces))
}

#[test]
fn the_energy_is_the_hartree_fock_energy_in_kcal_per_mol() {
    let (water, positions) = (water(), water_positions());
    let all_atom = AllAtom::new(Conformer::new(&water, &positions).unwrap()).unwrap();
    let options = HfOptions::default();
    let system = System::new(all_atom).unwrap();
    let mut potential = HartreeFockPotential::new(system.clone(), &options).unwrap();
    let (energy, _) = energy_and_forces(&mut potential, positions.as_slice()).unwrap();
    let found = calculate(system, &options).unwrap().hartree_fock;
    assert!((energy - found.energy * HARTREE_IN_KCAL_PER_MOL).abs() < 1e-5);
    assert!(potential.last().is_some());
}

#[test]
fn the_forces_sum_to_zero_and_agree_with_a_small_movement() {
    let (water, positions) = (water(), water_positions());
    let all_atom = AllAtom::new(Conformer::new(&water, &positions).unwrap()).unwrap();
    let mut potential =
        HartreeFockPotential::new(System::new(all_atom).unwrap(), &HfOptions::default()).unwrap();
    let (energy, forces) = energy_and_forces(&mut potential, positions.as_slice()).unwrap();
    // A translation does not change the energy, so the forces sum to zero.
    let total = forces.iter().fold(Vec3::ZERO, |sum, &force| sum + force);
    assert!(total.length() < 1e-3, "{total:?}");

    // The energy difference between movements of 10⁻⁴ Å along and against
    // the forces is the product of the forces and twice the movement. The
    // central difference has no error of the second order.
    let length = forces
        .iter()
        .map(|f| f.length_squared())
        .sum::<f64>()
        .sqrt();
    let moved = |sign: f64| -> Vec<Point3> {
        let scale = sign * 1e-4 / length;
        positions
            .as_slice()
            .iter()
            .zip(&forces)
            .map(|(&point, &force)| point + force * scale)
            .collect()
    };
    let (along, _) = energy_and_forces(&mut potential, &moved(1.0)).unwrap();
    let (against, _) = energy_and_forces(&mut potential, &moved(-1.0)).unwrap();
    let expected = -2.0 * length * 1e-4;
    assert!(
        ((along - against) - expected).abs() < 1e-3 * expected.abs(),
        "{} and not {expected}",
        along - against
    );
    assert!(along < energy && energy < against);
}

#[test]
fn the_minimum_of_hydrogen_is_the_minimum_of_pyscf() {
    // PySCF 2.15.0 with a minimiser of one variable: 0.712230 Å.
    let hydrogen = molecule(&[Element::Hydrogen; 2]);
    let start = pair(0.8);
    let all_atom = AllAtom::new(Conformer::new(&hydrogen, &start).unwrap()).unwrap();
    let potential =
        HartreeFockPotential::new(System::new(all_atom).unwrap(), &HfOptions::default()).unwrap();
    let limits = Limits {
        force: 0.01,
        ..Limits::default()
    };
    let found = minimise(potential, &start, limits).unwrap();
    assert!(found.converged);
    let [a, b] = found.positions.as_slice() else {
        panic!()
    };
    assert!(((*b - *a).length() - 0.712230).abs() < 1e-4);
}

/// Returns the distance between the atoms of H₂ after 40 fs of dynamics,
/// and the largest change of the total energy, in kcal/mol. The atoms start
/// 0.712 Å apart and move apart with a kinetic energy of 150 kcal/mol, more
/// than the bond energy. `method` selects the method for the singlet.
fn hydrogen_after_a_push(method: MethodChoice) -> (f64, f64) {
    let hydrogen = molecule(&[Element::Hydrogen; 2]);
    let start = pair(0.712);
    let all_atom = AllAtom::new(Conformer::new(&hydrogen, &start).unwrap()).unwrap();
    let system = System::new(all_atom).unwrap();
    let options = HfOptions {
        method,
        ..HfOptions::default()
    };
    let potential = HartreeFockPotential::new(system, &options).unwrap();
    let mut dynamics = Dynamics::new(potential, all_atom).unwrap();
    dynamics
        .move_atoms(|_, velocities, masses| {
            // ½ m v² is 75 kcal/mol for each atom. One kcal/mol per atomic
            // mass unit is 4.184 × 10⁻⁴ Å²/fs².
            for ((velocity, &mass), sign) in velocities.iter_mut().zip(masses).zip([-1.0, 1.0]) {
                *velocity = Vec3::new(sign * (2.0 * 75.0 * 4.184e-4 / mass).sqrt(), 0.0, 0.0);
            }
        })
        .unwrap();
    let initial = dynamics.total_energy();
    let mut drift: f64 = 0.0;
    // The atoms move fast, so the time step is short: 800 steps of 0.05 fs.
    for _ in 0..800 {
        VelocityVerlet.step(&mut dynamics, 0.05).unwrap();
        drift = drift.max((dynamics.total_energy() - initial).abs());
    }
    let positions = dynamics.positions().unwrap();
    let [a, b] = positions.as_slice() else {
        panic!()
    };
    ((*b - *a).length(), drift)
}

#[test]
fn a_push_breaks_the_bond_of_hydrogen_with_the_unrestricted_method() {
    // The bond energy of H₂ in STO-3G is 116 kcal/mol, so the atoms
    // separate. The total energy is conserved.
    let (distance, drift) = hydrogen_after_a_push(MethodChoice::Unrestricted);
    assert!(distance > 4.0, "{distance}");
    assert!(drift < 0.15, "{drift}");
}

#[test]
fn the_restricted_method_does_not_let_the_bond_of_hydrogen_break() {
    // The restricted energy of two separate atoms is too high by more than
    // 200 kcal/mol, so the atoms come back.
    let (distance, _) = hydrogen_after_a_push(MethodChoice::Automatic);
    assert!(distance < 2.5, "{distance}");
}

#[test]
fn the_potential_needs_a_basis_for_every_element() {
    // STO-3G covers hydrogen to argon only.
    let molecule = molecule(&[Element::Bromine]);
    let positions = Positions::from_points([Point3::ORIGIN]).unwrap();
    let all_atom = AllAtom::new(Conformer::new(&molecule, &positions).unwrap()).unwrap();
    assert!(
        HartreeFockPotential::new(System::new(all_atom).unwrap(), &HfOptions::default()).is_err()
    );
}

#[test]
fn the_error_gives_the_calculation_that_failed_and_the_reason() {
    let (water, positions) = (water(), water_positions());
    let all_atom = AllAtom::new(Conformer::new(&water, &positions).unwrap()).unwrap();
    let system = System::new(all_atom).unwrap();
    let mut potential = HartreeFockPotential::new(system.clone(), &HfOptions::default()).unwrap();

    // The two hydrogens at the same position.
    let [oxygen, hydrogen, _] = positions.as_slice() else {
        panic!()
    };
    let failed = energy_and_forces(&mut potential, &[*oxygen, *hydrogen, *hydrogen]);
    assert!(matches!(
        failed,
        Err(PotentialFailure::Positions(FailureReason::NotComputed(
            NotComputed::Coincident { .. }
        )))
    ));
    assert!(potential.last().is_none());

    // The next call at a valid position succeeds again.
    let (energy, _) = energy_and_forces(&mut potential, positions.as_slice()).unwrap();
    assert!(energy.is_finite());
}

#[test]
fn the_potential_calculates_the_result_at_the_positions_of_the_system() {
    let (water, positions) = (water(), water_positions());
    let all_atom = AllAtom::new(Conformer::new(&water, &positions).unwrap()).unwrap();
    let system = System::new(all_atom).unwrap();
    let potential = HartreeFockPotential::new(system.clone(), &HfOptions::default()).unwrap();
    let found = calculate(system_of_water(), &HfOptions::default()).unwrap();
    assert_eq!(
        potential.last().map(|last| last.energy),
        Some(found.energy())
    );

    // Two rounds are not enough to converge, so the potential is not made.
    let options = HfOptions {
        limits: mm_qm::ScfLimits {
            rounds: 2,
            ..mm_qm::ScfLimits::default()
        },
        ..HfOptions::default()
    };
    assert!(matches!(
        HartreeFockPotential::new(system, &options),
        Err(CalculationError::NotConverged(_))
    ));
    assert_eq!(
        FailureReason::from(calculate(system_of_water(), &options).unwrap_err()),
        FailureReason::NotConverged { rounds: 2 }
    );
}

#[test]
fn the_forces_are_analytic_without_mp2_and_finite_differences_with_mp2() {
    let options = HfOptions::default();
    let analytic = HartreeFockPotential::new(system_of_water(), &options).unwrap();
    assert_eq!(analytic.forces(), Forces::Analytic);
    let differences =
        HartreeFockPotential::with_finite_differences(system_of_water(), &options).unwrap();
    assert_eq!(differences.forces(), Forces::FiniteDifference);
    let mp2 = HfOptions {
        correlation: Correlation::Mp2(Core::Frozen),
        ..HfOptions::default()
    };
    let correlated = HartreeFockPotential::new(system_of_water(), &mp2).unwrap();
    assert_eq!(correlated.forces(), Forces::FiniteDifference);
}

#[test]
fn the_analytic_forces_agree_with_the_finite_differences() {
    let positions = water_positions();
    for method in [MethodChoice::Automatic, MethodChoice::Unrestricted] {
        let options = HfOptions {
            method,
            ..HfOptions::default()
        };
        let mut analytic = HartreeFockPotential::new(system_of_water(), &options).unwrap();
        let mut differences =
            HartreeFockPotential::with_finite_differences(system_of_water(), &options).unwrap();
        let (energy, forces) = energy_and_forces(&mut analytic, positions.as_slice()).unwrap();
        let (expected_energy, expected) =
            energy_and_forces(&mut differences, positions.as_slice()).unwrap();
        assert_eq!(energy, expected_energy);
        // Each method has an error of about 10⁻³ kcal/mol/Å with the
        // default limits.
        let error = forces
            .iter()
            .zip(&expected)
            .map(|(&found, &expected)| (found - expected).length())
            .fold(0.0, f64::max);
        println!("{method:?}: the largest difference is {error:e} kcal/mol/Å");
        assert!(error < 5e-3, "{method:?}: {error}");
        assert!(forces.iter().all(|force| force.length() > 1.0));
    }
}

#[test]
fn the_forces_with_mp2_are_the_slope_of_the_energy_with_mp2() {
    let hydrogen = molecule(&[Element::Hydrogen; 2]);
    let start = pair(0.8);
    let all_atom = AllAtom::new(Conformer::new(&hydrogen, &start).unwrap()).unwrap();
    let system = System::new(all_atom).unwrap();
    let options = HfOptions {
        correlation: Correlation::Mp2(Core::All),
        ..HfOptions::default()
    };
    let mut potential = HartreeFockPotential::new(system.clone(), &options).unwrap();
    let (energy, forces) = energy_and_forces(&mut potential, start.as_slice()).unwrap();
    let found = calculate(system, &options).unwrap();
    assert!(found.correlation.mp2().is_some());
    assert!((energy - found.energy() * HARTREE_IN_KCAL_PER_MOL).abs() < 1e-5);

    // The energy difference between two bond lengths 2 × 10⁻⁴ Å apart.
    let energy_at = |potential: &mut HartreeFockPotential, distance: f64| {
        energy_and_forces(potential, pair(distance).as_slice())
            .unwrap()
            .0
    };
    let slope = (energy_at(&mut potential, 0.8001) - energy_at(&mut potential, 0.7999)) / 2e-4;
    assert!(
        (forces[1].x + slope).abs() < 1e-2,
        "{} and {slope}",
        forces[1].x
    );
    assert!((forces[0].x - slope).abs() < 1e-2);
    assert!(slope.abs() > 10.0);
}

/// Returns the largest change of the total energy and the largest kinetic
/// energy, in kcal/mol, of water in `steps` steps of velocity Verlet with
/// a time step of `femtoseconds`. The atoms start at rest at
/// [`water_positions`], 0.02 Å and 0.04 Å from the bond lengths of the
/// minimum, so the bonds vibrate.
fn drift_of_water(steps: usize, femtoseconds: f64) -> (f64, f64) {
    let (water, positions) = (water(), water_positions());
    let all_atom = AllAtom::new(Conformer::new(&water, &positions).unwrap()).unwrap();
    let system = System::new(all_atom).unwrap();
    let potential = HartreeFockPotential::new(system, &HfOptions::default()).unwrap();
    let mut dynamics = Dynamics::new(potential, all_atom).unwrap();
    let initial = dynamics.total_energy();
    (0..steps).fold((0.0_f64, 0.0_f64), |(drift, kinetic), _| {
        VelocityVerlet.step(&mut dynamics, femtoseconds).unwrap();
        (
            drift.max((dynamics.total_energy() - initial).abs()),
            kinetic.max(dynamics.kinetic_energy()),
        )
    })
}

#[test]
fn velocity_verlet_conserves_the_total_energy_of_water() {
    // 40 fs are about four periods of the O–H stretch.
    let (coarse, kinetic) = drift_of_water(200, 0.2);
    let (fine, _) = drift_of_water(400, 0.1);
    println!("the largest changes are {coarse:e} and {fine:e} kcal/mol of {kinetic}");
    // The atoms move: the kinetic energy reaches more than 1 kcal/mol.
    assert!(kinetic > 1.0, "{kinetic}");
    // The limit of the change of the total energy is 0.02 kcal/mol for a
    // time step of 0.2 fs.
    assert!(coarse < 0.02, "{coarse}");
    // The error of velocity Verlet is proportional to the square of the
    // time step. If the forces were not the slope of the energy, the
    // change would not decrease with the time step.
    assert!(fine < coarse / 3.0, "{fine} and {coarse}");
}
