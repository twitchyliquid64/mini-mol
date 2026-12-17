//! Tests for energy minimisation and molecular dynamics.

mod common;

use common::{Reference, references};
use mm_bio::structure::{Library, Structure};
use mm_core::Element;
use mm_sim::{
    Contacts, Langevin, Limits, Minimisation, Potential, Simulation, SteepestDescent, Uff,
    minimise, minimise_with,
};
use mm_space::{
    AllAtom, CLASH_TOLERANCE, Conformer, Point3, Positions, Vec3, add_hydrogens, clashes,
};

fn reference(smiles: &str) -> Reference {
    references()
        .into_iter()
        .find(|reference| reference.smiles == smiles)
        .unwrap()
}

fn all_atom(reference: &Reference) -> AllAtom<'_> {
    let conformer = Conformer::new(&reference.molecule, &reference.positions).unwrap();
    AllAtom::new(conformer).unwrap()
}

#[test]
fn ethane_minimises_to_the_uff_bond_lengths_and_angles() {
    let ethane = reference("CC");
    let mut uff = Uff::assign(all_atom(&ethane)).unwrap();
    let found = minimise(&mut uff, &ethane.positions, Limits::default()).unwrap();
    assert!(found.converged);
    assert!(found.force <= 0.01);
    assert!(found.energy < uff.energy(ethane.positions.as_slice()).unwrap());
    assert_eq!(
        found.energy,
        uff.energy(found.positions.as_slice()).unwrap()
    );

    let settled = Conformer::new(&ethane.molecule, &found.positions).unwrap();
    let ids: Vec<_> = ethane.molecule.atoms().map(|atom| atom.id()).collect();
    // Check the UFF C–C and C–H bond lengths and the tetrahedral angle at
    // carbon.
    assert!((settled.distance(ids[0], ids[1]) - 1.514).abs() < 0.01);
    assert!((settled.distance(ids[0], ids[2]) - 1.11).abs() < 0.01);
    let angle = settled.angle(ids[2], ids[0], ids[1]).unwrap().degrees();
    assert!((angle - 110.0).abs() < 2.0, "{angle}");
    // The conformation is staggered. Each hydrogen is opposite one
    // hydrogen across the bond.
    let turn = settled.dihedral(ids[2], ids[0], ids[1], ids[5]).unwrap();
    let from_staggered = (turn.degrees().abs() - 60.0).rem_euclid(120.0);
    assert!(from_staggered < 1.0 || from_staggered > 119.0, "{turn:?}");
}

#[test]
fn a_minimisation_stepped_by_hand_matches_minimise() {
    let ethanol = reference("CCO");
    let mut uff = Uff::assign(all_atom(&ethanol)).unwrap();
    let limits = Limits {
        force: 0.01,
        steps: 300,
    };
    let found = minimise(&mut uff, &ethanol.positions, limits).unwrap();

    let mut fire = Minimisation::new(&mut uff, &ethanol.positions).unwrap();
    while fire.steps() < found.steps {
        fire.step().unwrap();
    }
    assert_eq!(fire.positions().unwrap(), found.positions);
    assert_eq!((fire.energy(), fire.force()), (found.energy, found.force));
}

#[test]
fn steepest_descent_finds_the_minimum_that_fire_finds() {
    let ethanol = reference("CCO");
    let mut uff = Uff::assign(all_atom(&ethanol)).unwrap();
    let limits = Limits {
        steps: 100_000,
        ..Limits::default()
    };
    let fire = minimise(&mut uff, &ethanol.positions, limits).unwrap();
    let descent =
        minimise_with(SteepestDescent::new(), &mut uff, &ethanol.positions, limits).unwrap();
    assert!(fire.converged && descent.converged);
    assert!((fire.energy - descent.energy).abs() < 1e-3);
    // Steepest descent needs more steps near the minimum.
    assert!(descent.steps > fire.steps);
}

#[test]
fn steepest_descent_never_increases_the_energy() {
    let toluene = reference("Cc1ccccc1");
    let mut uff = Uff::assign(all_atom(&toluene)).unwrap();
    let method = SteepestDescent::new();
    let mut descent = Minimisation::with(method, &mut uff, &toluene.positions).unwrap();
    let mut energy = descent.energy();
    for _ in 0..200 {
        descent.step().unwrap();
        assert!(descent.energy() <= energy);
        energy = descent.energy();
    }
    assert_eq!(descent.steps(), 200);
}

#[test]
fn bonded_atoms_at_one_position_do_not_converge() {
    // Move the second carbon of ethane onto the first. The bond between
    // them has no direction, so the force on them is undefined.
    let ethane = reference("CC");
    let mut uff = Uff::assign(all_atom(&ethane)).unwrap();
    let mut points = ethane.positions.as_slice().to_vec();
    points[1] = points[0];
    let collapsed = Positions::from_points(points).unwrap();
    let found = minimise(&mut uff, &collapsed, Limits::default()).unwrap();
    assert!(!found.converged);
    assert!(found.force.is_nan());
    assert_eq!(found.steps, 0);
}

#[test]
fn heating_gives_the_centre_of_mass_no_velocity() {
    let ethanol = reference("CCO");
    let mut uff = Uff::assign(all_atom(&ethanol)).unwrap();
    let masses: Vec<f64> = ethanol
        .molecule
        .atoms()
        .map(|atom| atom.element().unwrap().atomic_weight())
        .collect();
    let centre = |positions: &Positions| {
        let total: f64 = masses.iter().sum();
        positions
            .as_slice()
            .iter()
            .zip(&masses)
            .fold(Vec3::ZERO, |sum, (point, &mass)| {
                sum + point.from_origin() * mass
            })
            / total
    };
    let mut simulation = Simulation::new(&mut uff, all_atom(&ethanol)).unwrap();
    simulation.heat(300.0, 7);
    simulation.run(200, 0.5).unwrap();
    let moved = centre(&simulation.positions().unwrap()) - centre(&ethanol.positions);
    assert!(moved.length() < 1e-9, "{moved:?}");
}

#[test]
fn an_isotope_has_the_mass_of_its_mass_number() {
    // The HD molecule is stretched beyond its natural length. The bond
    // pulls both atoms with equal force, so each atom moves by a distance
    // inversely proportional to its mass.
    let molecule = mm_parse::smiles::parse("[2H][H]").unwrap().into_molecule();
    let start = Positions::from_points([Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)]).unwrap();
    let all = AllAtom::new(Conformer::new(&molecule, &start).unwrap()).unwrap();
    let mut uff = Uff::assign(all).unwrap();
    let mut simulation = Simulation::new(&mut uff, all).unwrap();
    simulation.step(0.1).unwrap();
    let now = simulation.positions().unwrap();
    let [deuterium, hydrogen] = [0, 1].map(|i| now.as_slice()[i].distance(start.as_slice()[i]));
    let expected = 2.0 / Element::Hydrogen.atomic_weight();
    assert!((hydrogen / deuterium - expected).abs() < 1e-9);
}

#[test]
fn benzene_minimises_to_a_flat_regular_ring() {
    let benzene = reference("c1ccccc1");
    let mut uff = Uff::assign(all_atom(&benzene)).unwrap();
    let found = minimise(&mut uff, &benzene.positions, Limits::default()).unwrap();
    assert!(found.converged);
    let settled = Conformer::new(&benzene.molecule, &found.positions).unwrap();
    let ids: Vec<_> = benzene.molecule.atoms().map(|atom| atom.id()).collect();
    for i in 0..6 {
        let (a, b, c, d) = (ids[i], ids[(i + 1) % 6], ids[(i + 2) % 6], ids[(i + 3) % 6]);
        // Each bond is a little longer than the natural length of 1.379 Å.
        // The van der Waals terms between atoms across the ring push them
        // apart.
        assert!((settled.distance(a, b) - 1.40).abs() < 0.01);
        assert!((settled.angle(a, b, c).unwrap().degrees() - 120.0).abs() < 0.5);
        assert!(settled.dihedral(a, b, c, d).unwrap().degrees().abs() < 0.5);
    }
}

#[test]
fn a_minimised_centre_keeps_its_chirality() {
    let alanine = reference("C[C@H](N)C(=O)O");
    assert_eq!(alanine.molecule.stereocentres().len(), 0);
    // The reference has no stated stereo. Read it from the shape.
    let centre = alanine.molecule.atoms().nth(1).unwrap().id();
    let read =
        mm_space::perceive_stereo(&alanine.molecule, &alanine.positions, [centre], []).unwrap();
    assert!(read.unclear_centres.is_empty());
    let conformer = Conformer::new(&read.molecule, &alanine.positions).unwrap();
    let mut uff = Uff::assign(AllAtom::new(conformer).unwrap()).unwrap();
    let found = minimise(&mut uff, &alanine.positions, Limits::default()).unwrap();
    assert!(found.converged);
    // The result is still a conformer of the molecule with that chirality.
    assert!(Conformer::new(&read.molecule, &found.positions).is_ok());
}

#[test]
fn steps_running_out_is_not_convergence() {
    let toluene = reference("Cc1ccccc1");
    let mut uff = Uff::assign(all_atom(&toluene)).unwrap();
    let limits = Limits {
        steps: 3,
        ..Limits::default()
    };
    let found = minimise(&mut uff, &toluene.positions, limits).unwrap();
    assert!(!found.converged);
    assert_eq!(found.steps, 3);
    assert!(found.force > limits.force);
}

#[test]
fn a_molecule_in_motion_keeps_its_energy() {
    let ethanol = reference("CCO");
    let mut uff = Uff::assign(all_atom(&ethanol)).unwrap();
    let settled = minimise(&mut uff, &ethanol.positions, Limits::default()).unwrap();
    let conformer = Conformer::new(&ethanol.molecule, &settled.positions).unwrap();
    let mut simulation = Simulation::new(&mut uff, AllAtom::new(conformer).unwrap()).unwrap();
    assert_eq!(simulation.kinetic_energy(), 0.0);
    assert_eq!(simulation.potential_energy(), settled.energy);

    simulation.heat(300.0, 1);
    assert!((simulation.temperature() - 300.0).abs() < 1e-9);
    let start = simulation.total_energy();
    let mut coldest = f64::INFINITY;
    for _ in 0..40 {
        simulation.run(50, 0.5).unwrap();
        coldest = coldest.min(simulation.temperature());
        let drift = simulation.total_energy() - start;
        // The total energy varies by less than 0.1 and does not drift.
        assert!(drift.abs() < 0.1, "drifted {drift} from {start}");
    }
    // 2,000 steps of 0.5 fs give 1 ps.
    assert_eq!(simulation.time(), 1000.0);
    // Some heat moved into the bonds and angles. Some is still kinetic.
    assert!(simulation.potential_energy() > settled.energy);
    assert!(coldest > 20.0 && coldest < 300.0, "{coldest}");
    // It is still ethanol, and it is near its start position.
    let now = simulation.positions().unwrap();
    assert!(Conformer::new(&ethanol.molecule, &now).is_ok());
    assert!(now.superposition_onto(&settled.positions).unwrap().rmsd < 1.5);
}

#[test]
fn a_langevin_run_keeps_the_target_temperature() {
    let ethanol = reference("CCO");
    let mut uff = Uff::assign(all_atom(&ethanol)).unwrap();
    let settled = minimise(&mut uff, &ethanol.positions, Limits::default()).unwrap();
    let conformer = Conformer::new(&ethanol.molecule, &settled.positions).unwrap();
    let start = AllAtom::new(conformer).unwrap();

    // The atoms start at rest. The thermostat heats them to 300 K.
    let thermostat = Langevin::new(300.0, 0.05, 3);
    let mut simulation = Simulation::with(thermostat, &mut uff, start).unwrap();
    assert_eq!(simulation.temperature(), 0.0);
    simulation.run(2_000, 0.5).unwrap();
    // The temperature of 9 atoms has large fluctuations. Use the mean of
    // a long run.
    let samples = 20_000;
    let mean = (0..samples)
        .map(|_| {
            simulation.step(0.5).unwrap();
            simulation.temperature()
        })
        .sum::<f64>()
        / f64::from(samples);
    assert!((mean - 300.0).abs() < 15.0, "{mean}");
    let now = simulation.positions().unwrap();
    assert!(Conformer::new(&ethanol.molecule, &now).is_ok());
}

#[test]
fn langevin_without_friction_is_velocity_verlet() {
    let ethane = reference("CC");
    let mut uff = Uff::assign(all_atom(&ethane)).unwrap();
    let mut plain = Simulation::new(&mut uff, all_atom(&ethane)).unwrap();
    plain.heat(300.0, 9);
    plain.run(50, 0.5).unwrap();
    let expected = plain.positions().unwrap();

    let mut langevin =
        Simulation::with(Langevin::new(300.0, 0.0, 1), &mut uff, all_atom(&ethane)).unwrap();
    langevin.heat(300.0, 9);
    langevin.run(50, 0.5).unwrap();
    let found = langevin.positions().unwrap();
    let apart = expected
        .as_slice()
        .iter()
        .zip(found.as_slice())
        .map(|(a, b)| a.distance(*b))
        .fold(0.0, f64::max);
    assert!(apart < 1e-9, "{apart}");
}

#[test]
fn the_same_seed_gives_the_same_run() {
    let ethane = reference("CC");
    let mut uff = Uff::assign(all_atom(&ethane)).unwrap();
    let mut run = |seed| {
        let mut simulation = Simulation::new(&mut uff, all_atom(&ethane)).unwrap();
        simulation.heat(300.0, seed);
        simulation.run(20, 0.5).unwrap();
        simulation.positions().unwrap()
    };
    assert_eq!(run(5), run(5));
    assert_ne!(run(5), run(6));
}

#[test]
fn a_step_far_too_long_ends_in_no_positions() {
    let ethane = reference("CC");
    let mut uff = Uff::assign(all_atom(&ethane)).unwrap();
    let mut simulation = Simulation::new(&mut uff, all_atom(&ethane)).unwrap();
    simulation.heat(300.0, 1);
    simulation.run(200, 500.0).unwrap();
    // The atoms moved without limit. Either reading the positions fails,
    // or the atoms are too far apart to be ethane.
    match simulation.positions() {
        Err(_) => {}
        Ok(positions) => {
            let (low, high) = positions.bounds().unwrap();
            assert!(low.distance(high) > 100.0);
        }
    }
}

#[test]
fn crambin_from_its_file_to_a_lower_energy() {
    let data = concat!(env!("CARGO_MANIFEST_DIR"), "/../");
    let mut library = Library::new();
    for entry in std::fs::read_dir(format!("{data}parse/tests/data")).unwrap() {
        let path = entry.unwrap().path();
        if path.extension().is_some_and(|extension| extension == "cif") {
            let text = std::fs::read_to_string(&path).unwrap();
            library.extend(mm_parse::ccd::parse(&text).unwrap());
        }
    }
    let file = std::fs::read_to_string(format!("{data}bio/tests/data/1CRN.cif")).unwrap();
    let crambin = Structure::parse(&file, &library).unwrap();

    // The file has no hydrogens. Add them.
    let with_hydrogens = add_hydrogens(crambin.conformer()).unwrap();
    let all = with_hydrogens.all_atom();
    assert_eq!(all.molecule().len(), 327 + 317);
    assert_eq!(all.molecule().formula(), crambin.molecule().formula());
    // The heavy atoms are those of the structure, with the same ids.
    for atom in crambin.molecule().atoms() {
        assert_eq!(
            all.position(atom.id()),
            crambin.positions().position(atom.id())
        );
    }

    let mut uff = Uff::assign_with(all, Contacts::Within(12.0)).unwrap();
    let before = uff.terms(with_hydrogens.positions().as_slice());
    let limits = Limits {
        steps: 300,
        ..Limits::default()
    };
    let found = minimise(&mut uff, with_hydrogens.positions(), limits).unwrap();
    let after = uff.terms(found.positions.as_slice());
    assert!(after.total() < before.total());
    assert!(after.bonds < before.bonds && after.angles < before.angles);

    // It is still crambin with the same chirality, and near the crystal.
    let settled = Conformer::new(with_hydrogens.molecule(), &found.positions).unwrap();
    let heavy: Vec<(Point3, Point3)> = crambin
        .molecule()
        .atoms()
        .map(|atom| {
            (
                crambin.positions().position(atom.id()),
                settled.position(atom.id()),
            )
        })
        .collect();
    assert!(mm_space::rmsd(&heavy).unwrap() < 0.5);
    let worst = clashes(settled, CLASH_TOLERANCE)
        .first()
        .map_or(0.0, |c| c.overlap);
    assert!(worst < 0.8, "{worst}");
}
