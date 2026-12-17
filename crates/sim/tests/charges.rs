//! Tests for point charges: their electric field and their electrostatic
//! energy.

mod common;

use common::{Reference, references};
use mm_core::AtomMap;
use mm_sim::{
    COULOMB, Contacts, Coulomb, FixedPairs, Limits, NonBonded, PairTerm, PointCharges, Potential,
    Uff, minimise,
};
use mm_space::{AllAtom, Conformer, Point3, Rigid, Vec3};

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

/// The energy of a molecule's Gasteiger charges, between every pair.
fn gasteiger(all_atom: AllAtom<'_>) -> NonBonded<Coulomb, FixedPairs> {
    Coulomb::new(&PointCharges::gasteiger(all_atom)).over(Contacts::All.pairs(all_atom))
}

const AXES: [Vec3; 3] = [
    Vec3::new(1.0, 0.0, 0.0),
    Vec3::new(0.0, 1.0, 0.0),
    Vec3::new(0.0, 0.0, 1.0),
];

#[test]
fn all_atom_gasteiger_charges_sum_to_the_molecular_charge() {
    for (smiles, charge) in [("CCO", 0.0), ("CC(=O)[O-]", -1.0), ("C[N+](C)(C)C", 1.0)] {
        let molecule = reference(smiles);
        let charges = PointCharges::gasteiger(all_atom(&molecule));
        assert!((charges.total() - charge).abs() < 1e-9, "{smiles}");
        assert_eq!(charges.charges().len(), molecule.molecule.len());
    }
}

#[test]
fn the_field_is_the_negative_gradient_of_the_potential() {
    let acid = reference("CC(=O)O");
    let charges = PointCharges::gasteiger(all_atom(&acid));
    let centre = acid.positions.centroid().unwrap();
    for step in [Vec3::new(4.0, 0.5, -1.0), Vec3::new(-2.0, 3.0, 2.5)] {
        let point = centre + step;
        let field = charges.field_at(point);
        for axis in AXES {
            let h = 1e-5;
            let slope = (charges.potential_at(point + axis * h)
                - charges.potential_at(point - axis * h))
                / (2.0 * h);
            assert!((field.dot(axis) + slope).abs() < 1e-6, "{field:?} {slope}");
        }
    }
}

#[test]
fn far_away_an_ion_is_a_point_charge_and_a_molecule_is_a_dipole() {
    let acetate = reference("CC(=O)[O-]");
    let charges = PointCharges::gasteiger(all_atom(&acetate));
    let centre = acetate.positions.centroid().unwrap();
    let far = centre + Vec3::new(300.0, 400.0, 0.0);
    let potential = charges.potential_at(far);
    assert!((potential - -COULOMB / 500.0).abs() < 0.01, "{potential}");
    // At an atom, the potential is infinite because the charges are points.
    assert!(
        charges
            .potential_at(acetate.positions.as_slice()[0])
            .is_infinite()
    );

    let ethanol = reference("CCO");
    let charges = PointCharges::gasteiger(all_atom(&ethanol));
    let dipole = charges.dipole();
    // The dipole is about 1.5 debye. Ethanol's dipole is 1.7 debye, but charges at the
    // atoms cannot show all of it.
    let debye = dipole.length() * 4.803;
    assert!((1.0..2.2).contains(&debye), "{debye}");
    let centre = ethanol.positions.centroid().unwrap();
    let out = dipole * (200.0 / dipole.length());
    let expected = COULOMB * dipole.dot(out) / out.length().powi(3);
    let potential = charges.potential_at(centre + out);
    assert!(
        (potential - expected).abs() < 0.05 * expected,
        "{potential}"
    );
}

#[test]
fn given_charges_give_the_coulomb_potential_and_field() {
    let water = reference("OO");
    let conformer = all_atom(&water);
    let ids: Vec<_> = water.molecule.atoms().map(|atom| atom.id()).collect();
    let mut given = AtomMap::new(&water.molecule, 0.0);
    given[ids[0]] = 2.0;
    let charges = PointCharges::new(conformer, given);
    assert_eq!((charges.charge(ids[0]), charges.charge(ids[1])), (2.0, 0.0));
    let point = conformer.position(ids[0]) + Vec3::new(0.0, 4.0, 0.0);
    assert!((charges.potential_at(point) - 2.0 * COULOMB / 4.0).abs() < 1e-9);
    let field = charges.field_at(point);
    assert!((field - Vec3::new(0.0, 2.0 * COULOMB / 16.0, 0.0)).length() < 1e-9);
}

#[test]
fn each_force_is_the_negative_gradient_of_the_energy() {
    let cases = ["CC(=O)[O-]", "NCC(=O)O", "C[N+](C)(C)C"]
        .into_iter()
        .flat_map(|smiles| [(smiles, false), (smiles, true)]);
    for (smiles, screened) in cases {
        let molecule = reference(smiles);
        let (vacuum, pairs) = gasteiger(all_atom(&molecule)).into_parts();
        let term = if screened {
            vacuum.in_distance_dielectric(4.0)
        } else {
            vacuum
        };
        let mut coulomb = term.over(pairs);
        let at = molecule.positions.as_slice().to_vec();
        let mut forces = vec![Vec3::ZERO; at.len()];
        let energy = coulomb.add_forces(&at, &mut forces).unwrap();
        assert_eq!(energy, coulomb.energy(&at).unwrap());
        for atom in 0..at.len() {
            for axis in AXES {
                let h = 1e-5;
                let (mut up, mut down) = (at.clone(), at.clone());
                up[atom] += axis * h;
                down[atom] -= axis * h;
                let slope =
                    (coulomb.energy(&up).unwrap() - coulomb.energy(&down).unwrap()) / (2.0 * h);
                assert!(
                    (forces[atom].dot(axis) + slope).abs() < 1e-5,
                    "{smiles} atom {atom} screened {screened}"
                );
            }
        }
        // Each force between two atoms has an equal and opposite force.
        let net = forces.iter().fold(Vec3::ZERO, |sum, &force| sum + force);
        assert!(net.length() < 1e-9);
    }
}

#[test]
fn atoms_a_bond_or_two_apart_are_left_to_the_bonded_terms() {
    // In the four atoms of a peroxide, only the two hydrogens are three
    // bonds apart.
    let peroxide = reference("OO");
    let all = all_atom(&peroxide);
    let charges = PointCharges::gasteiger(all);
    let hydrogens: Vec<_> = peroxide
        .molecule
        .atoms()
        .filter(|atom| atom.is(mm_core::Element::Hydrogen))
        .map(|atom| atom.id())
        .collect();
    let [a, b] = hydrogens[..] else { panic!() };
    let expected = COULOMB * charges.charge(a) * charges.charge(b) / all.distance(a, b);
    let pairs = Contacts::All.pairs(all);
    let mut coulomb = Coulomb::new(&charges).over(pairs.clone());
    let energy = coulomb.energy(peroxide.positions.as_slice()).unwrap();
    assert!((energy - expected).abs() < 1e-9 && energy > 0.0);

    // In water, the energy is 80 times smaller.
    let mut in_water = Coulomb::new(&charges)
        .in_dielectric(80.0)
        .over(pairs.clone());
    let wet = in_water.energy(peroxide.positions.as_slice()).unwrap();
    assert!((wet - energy / 80.0).abs() < 1e-12);

    // In a medium whose permittivity is twice the distance, the energy
    // is smaller by that factor.
    let mut screened = Coulomb::new(&charges)
        .in_distance_dielectric(2.0)
        .over(pairs);
    let damped = screened.energy(peroxide.positions.as_slice()).unwrap();
    assert!((damped - energy / (2.0 * all.distance(a, b))).abs() < 1e-12);

    // The potential ignores pairs beyond the cutoff.
    let mut near = Coulomb::new(&charges).over(Contacts::Within(0.5).pairs(all));
    assert_eq!(near.energy(peroxide.positions.as_slice()).unwrap(), 0.0);
    assert_eq!(coulomb.atoms(), 4);
}

#[test]
fn a_pair_of_potentials_adds_their_energies_and_forces() {
    let alanine = reference("C[C@H](N)C(=O)O");
    let all = all_atom(&alanine);
    let (mut uff, mut coulomb) = (Uff::assign(all).unwrap(), gasteiger(all));
    let at = alanine.positions.as_slice();
    let apart_energy = uff.energy(at).unwrap() + coulomb.energy(at).unwrap();

    let mut forces = vec![Vec3::ZERO; at.len()];
    let mut apart = vec![Vec3::ZERO; at.len()];
    uff.add_forces(at, &mut apart).unwrap();
    coulomb.add_forces(at, &mut apart).unwrap();
    let atoms = uff.atoms();
    let mut both = (&mut uff, &mut coulomb);
    assert_eq!(both.atoms(), atoms);
    assert_eq!(both.energy(at).unwrap(), apart_energy);
    let energy = both.add_forces(at, &mut forces).unwrap();
    assert_eq!(energy, both.energy(at).unwrap());
    assert_eq!(forces, apart);

    // Minimising the sum lowers the energy, and the result is L-alanine.
    let found = minimise(&mut both, &alanine.positions, Limits::default()).unwrap();
    assert!(found.converged && found.energy < energy);
    assert!(Conformer::new(&alanine.molecule, &found.positions).is_ok());
    // The result differs from the minimum of UFF alone.
    let alone = minimise(&mut uff, &alanine.positions, Limits::default()).unwrap();
    let moved = alone
        .positions
        .as_slice()
        .iter()
        .zip(found.positions.as_slice())
        .map(|(a, b)| a.distance(*b))
        .fold(0.0, f64::max);
    assert!(moved > 0.01, "{moved}");
}

#[test]
#[should_panic(expected = "potentials for other atoms")]
fn potentials_for_different_molecules_do_not_add() {
    let (ethane, ethanol) = (reference("CC"), reference("CCO"));
    let a = Uff::assign(all_atom(&ethane)).unwrap();
    let b = gasteiger(all_atom(&ethanol));
    (a, b).atoms();
}

#[test]
fn a_symmetric_molecule_has_almost_no_dipole() {
    // The dipole is not zero because the shape is not exactly symmetric.
    let ethane = reference("CC");
    let charges = PointCharges::gasteiger(all_atom(&ethane));
    assert!(charges.dipole().length() * 4.803 < 0.2);
}

#[test]
fn a_dipole_about_a_fixed_point_depends_on_position_only_for_an_ion() {
    let acetate = reference("CC(=O)[O-]");
    let here = PointCharges::gasteiger(all_atom(&acetate));
    let shift = Vec3::new(30.0, -8.0, 5.0);
    let motion = Rigid::translation(shift);
    let moved = all_atom(&acetate).moved(&motion).unwrap();
    let there = PointCharges::gasteiger(AllAtom::new(moved.conformer()).unwrap());
    // About the centre of the atoms, the dipole does not depend on the
    // position of the ion.
    assert!((here.dipole() - there.dipole()).length() < 1e-9);
    assert!(here.dipole().length() > 0.1);
    // About a fixed point, it changes by the charge times the translation.
    let fixed = Point3::ORIGIN;
    let change = there.dipole_about(fixed) - here.dipole_about(fixed);
    assert!((change - shift * -1.0).length() < 1e-9);

    // For a neutral molecule, the dipole is the same about every point.
    let ethanol = reference("CCO");
    let ethanol = PointCharges::gasteiger(all_atom(&ethanol));
    let far = Point3::new(100.0, 200.0, -50.0);
    assert!((ethanol.dipole() - ethanol.dipole_about(far)).length() < 1e-9);
}
