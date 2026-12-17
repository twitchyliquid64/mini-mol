//! Tests for neighbour lists, cutoffs and non-bonded pair terms.

mod common;

use common::{Reference, references};
use mm_bio::structure::{Library, Structure};
use mm_core::Element;
use mm_sim::{
    Coulomb, Cutoff, Exclusions, FixedPairs, InvalidCutoff, LennardJones, Limits, Neighbours,
    PairTerm, PointCharges, Potential, Simulation, Uff, VerletList, minimise,
};
use mm_space::{AllAtom, Conformer, Point3, Vec3, add_hydrogens};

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

/// Returns a Verlet list for the atoms of `all_atom` that switches each
/// term off between `on` and `off` ångströms.
fn list(all_atom: AllAtom<'_>, on: f64, off: f64) -> VerletList {
    VerletList::new(
        Exclusions::of(all_atom.molecule()),
        Cutoff::new(on, off).unwrap(),
    )
}

#[test]
fn bonded_atoms_and_atoms_with_a_common_neighbour_are_excluded() {
    let peroxide = reference("OO");
    let exclusions = Exclusions::of(&peroxide.molecule);
    let hydrogens: Vec<usize> = peroxide
        .molecule
        .atoms()
        .filter(|atom| atom.is(Element::Hydrogen))
        .map(|atom| atom.id().index())
        .collect();
    let [a, b] = hydrogens[..] else { panic!() };
    // The two hydrogens are three bonds apart. Every other pair is
    // closer.
    assert_eq!(FixedPairs::all(&exclusions).pairs(), [(a, b)]);
    assert!(!exclusions.excludes(a, b) && !exclusions.excludes(b, a));
    assert_eq!(FixedPairs::all(&Exclusions::none(4)).pairs().len(), 6);
}

#[test]
fn a_cutoff_needs_a_switch_range_of_finite_distances() {
    assert_eq!(Cutoff::new(8.0, 8.0), Err(InvalidCutoff::NoSwitchRange));
    assert_eq!(Cutoff::new(9.0, 8.0), Err(InvalidCutoff::NoSwitchRange));
    assert_eq!(Cutoff::new(-1.0, 8.0), Err(InvalidCutoff::OutOfRange));
    assert_eq!(
        Cutoff::new(8.0, f64::INFINITY),
        Err(InvalidCutoff::OutOfRange)
    );
    assert_eq!(Cutoff::new(f64::NAN, 8.0), Err(InvalidCutoff::OutOfRange));
    let cutoff = Cutoff::new(0.0, 8.0).unwrap();
    assert_eq!((cutoff.on(), cutoff.off()), (0.0, 8.0));
}

#[test]
fn a_cutoff_longer_than_the_molecule_gives_the_energy_of_all_pairs() {
    let toluene = reference("Cc1ccccc1");
    let all = all_atom(&toluene);
    let at = toluene.positions.as_slice();
    let mut every = Uff::assign(all).unwrap();
    let mut listed = Uff::assign_over(all, list(all, 50.0, 60.0)).unwrap();
    assert!((every.energy(at).unwrap() - listed.energy(at).unwrap()).abs() < 1e-9);
    assert_eq!(listed.neighbours().len(), every.neighbours().pairs().len());

    let mut forces = vec![Vec3::ZERO; at.len()];
    let mut expected = vec![Vec3::ZERO; at.len()];
    listed.add_forces(at, &mut forces).unwrap();
    every.add_forces(at, &mut expected).unwrap();
    for (force, expected) in forces.iter().zip(&expected) {
        assert!((*force - *expected).length() < 1e-9);
    }
}

#[test]
fn forces_in_the_switch_range_are_the_negative_gradient_of_the_energy() {
    let toluene = reference("Cc1ccccc1");
    let all = all_atom(&toluene);
    let at = toluene.positions.as_slice().to_vec();
    // Many pairs of toluene are between 3 Å and 5 Å apart.
    let mut uff = Uff::assign_over(all, list(all, 3.0, 5.0)).unwrap();
    let mut every = Uff::assign(all).unwrap();
    assert!((uff.energy(&at).unwrap() - every.energy(&at).unwrap()).abs() > 0.01);

    let mut forces = vec![Vec3::ZERO; at.len()];
    let energy = uff.add_forces(&at, &mut forces).unwrap();
    assert_eq!(energy, uff.energy(&at).unwrap());
    let axes = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    for (atom, force) in forces.iter().enumerate() {
        for axis in axes {
            let h = 1e-5;
            let (mut up, mut down) = (at.clone(), at.clone());
            up[atom] += axis * h;
            down[atom] -= axis * h;
            let slope = (uff.energy(&up).unwrap() - uff.energy(&down).unwrap()) / (2.0 * h);
            assert!((force.dot(axis) + slope).abs() < 1e-5, "atom {atom}");
        }
    }
}

#[test]
fn a_verlet_list_finds_atoms_that_approach_each_other() {
    let argon = LennardJones::new([(3.868, 0.185); 2]);
    let cutoff = Cutoff::new(8.0, 10.0).unwrap();
    let mut potential = argon.over(VerletList::new(Exclusions::none(2), cutoff));
    let apart = [Point3::ORIGIN, Point3::new(20.0, 0.0, 0.0)];
    let near = [Point3::ORIGIN, Point3::new(3.868, 0.0, 0.0)];

    assert_eq!(potential.energy(&apart).unwrap(), 0.0);
    assert!(potential.neighbours().is_empty());
    // At the distance of minimum energy, the energy is the well depth.
    assert!((potential.energy(&near).unwrap() + 0.185).abs() < 1e-12);
    assert_eq!(potential.neighbours().builds(), 2);
    // The atoms did not move, so the list is not made again.
    potential.energy(&near).unwrap();
    assert_eq!(potential.neighbours().builds(), 2);
}

#[test]
fn a_pair_just_beyond_the_cutoff_enters_without_a_new_list() {
    let argon = LennardJones::new([(3.868, 0.185); 2]);
    let cutoff = Cutoff::new(8.0, 10.0).unwrap();
    let mut potential = argon.over(VerletList::new(Exclusions::none(2), cutoff));
    let at = |distance: f64| [Point3::ORIGIN, Point3::new(distance, 0.0, 0.0)];

    // The pair is beyond the cutoff but inside the skin.
    assert_eq!(potential.energy(&at(10.5)).unwrap(), 0.0);
    assert_eq!(potential.neighbours().len(), 1);
    // The atom moves less than half of the skin.
    assert!(potential.energy(&at(9.6)).unwrap() < 0.0);
    assert_eq!(potential.neighbours().builds(), 1);
    // In the switch range, the magnitude of the energy is smaller than
    // that of the full energy. Below the range, the two are equal.
    let mut full =
        LennardJones::new([(3.868, 0.185); 2]).over(FixedPairs::all(&Exclusions::none(2)));
    assert!(potential.energy(&at(9.6)).unwrap() > full.energy(&at(9.6)).unwrap());
    assert_eq!(
        potential.energy(&at(7.9)).unwrap(),
        full.energy(&at(7.9)).unwrap()
    );
}

#[test]
fn a_position_that_is_not_finite_gives_no_panic() {
    let ethanol = reference("CCO");
    let all = all_atom(&ethanol);
    let mut uff = Uff::assign_over(all, list(all, 8.0, 10.0)).unwrap();
    let mut at = ethanol.positions.as_slice().to_vec();
    assert!(uff.energy(&at).unwrap().is_finite());
    at[0] = Point3::new(f64::NAN, 0.0, 0.0);
    assert!(uff.energy(&at).unwrap().is_nan());
    at[0] = Point3::new(f64::INFINITY, 0.0, 0.0);
    assert!(!uff.energy(&at).unwrap().is_finite());
    // The list is complete again when the position is finite.
    let at = ethanol.positions.as_slice();
    let mut fresh = Uff::assign_over(all, list(all, 8.0, 10.0)).unwrap();
    assert_eq!(uff.energy(at).unwrap(), fresh.energy(at).unwrap());
}

#[test]
fn a_tuple_of_pair_terms_is_the_sum_of_the_terms() {
    let alanine = reference("C[C@H](N)C(=O)O");
    let all = all_atom(&alanine);
    let at = alanine.positions.as_slice();
    let (_, van_der_waals) = Uff::assign(all).unwrap().into_parts();
    let (lennard_jones, pairs) = van_der_waals.into_parts();
    let coulomb = Coulomb::new(&PointCharges::gasteiger(all));

    let mut apart = (
        (&lennard_jones).over(pairs.clone()),
        (&coulomb).over(pairs.clone()),
    );
    let mut together = (&lennard_jones, Some(&coulomb)).over(pairs.clone());
    assert!((together.energy(at).unwrap() - apart.energy(at).unwrap()).abs() < 1e-9);

    let mut forces = vec![Vec3::ZERO; at.len()];
    let mut expected = vec![Vec3::ZERO; at.len()];
    together.add_forces(at, &mut forces).unwrap();
    apart.add_forces(at, &mut expected).unwrap();
    for (force, expected) in forces.iter().zip(&expected) {
        assert!((*force - *expected).length() < 1e-9);
    }

    // A term that is `None` adds nothing.
    let mut alone = (&lennard_jones, None::<&Coulomb>).over(pairs);
    assert_eq!(alone.energy(at).unwrap(), apart.0.energy(at).unwrap());
}

#[test]
#[should_panic(expected = "pair term for other atoms")]
fn a_pair_term_and_a_list_for_other_atoms_panic() {
    let argon = LennardJones::new([(3.868, 0.185); 2]);
    let _ = argon.over(FixedPairs::all(&Exclusions::none(3)));
}

#[test]
fn a_molecule_in_motion_with_a_cutoff_keeps_its_energy() {
    let toluene = reference("Cc1ccccc1");
    let all = all_atom(&toluene);
    // Returns the change of the total energy in 1 ps of dynamics, and
    // the number of times that the list was made.
    let run = |skin: f64| {
        let list = list(all, 3.0, 5.0).with_skin(skin);
        let mut uff = Uff::assign_over(all, list).unwrap();
        let found = minimise(&mut uff, &toluene.positions, Limits::default()).unwrap();
        assert!(found.converged);
        let start = Conformer::new(&toluene.molecule, &found.positions).unwrap();
        let mut simulation = Simulation::new(&mut uff, AllAtom::new(start).unwrap()).unwrap();
        simulation.heat(600.0, 7);
        let energy = simulation.total_energy();
        simulation.run(2000, 0.5).unwrap();
        let drift = simulation.total_energy() - energy;
        (drift, uff.neighbours().builds())
    };
    let (drift, builds) = run(0.5);
    assert!(drift.abs() < 0.25, "{drift}");
    assert!(builds > 2 && builds < 1000, "{builds}");
    // A list that is made at each step gives the same trajectory, so the
    // list with a skin has every pair within the cutoff.
    let (each_step, _) = run(0.0);
    assert!((drift - each_step).abs() < 1e-6);
}

#[test]
fn crambin_minimises_with_a_list_that_updates() {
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
    let with_hydrogens = add_hydrogens(crambin.conformer()).unwrap();
    let all = with_hydrogens.all_atom();

    let mut uff = Uff::assign_over(all, list(all, 8.0, 10.0)).unwrap();
    let before = uff.energy(with_hydrogens.positions().as_slice()).unwrap();
    let limits = Limits {
        steps: 300,
        ..Limits::default()
    };
    let found = minimise(&mut uff, with_hydrogens.positions(), limits).unwrap();
    assert!(found.energy < before);

    // The list was made again as the atoms moved, but not at each step.
    let builds = uff.neighbours().builds();
    assert!(builds > 1 && builds < found.steps / 5, "{builds}");
    // The list has far fewer pairs than all pairs of the 644 atoms.
    assert!(uff.neighbours().len() < 644 * 643 / 4);
    // The list that the minimisation ends with is complete: a new list
    // gives the same energy.
    let mut fresh = Uff::assign_over(all, list(all, 8.0, 10.0)).unwrap();
    let again = fresh.energy(found.positions.as_slice()).unwrap();
    assert!((again - found.energy).abs() < 1e-9 * found.energy.abs().max(1.0));
}
