//! Tests that compare the Hartree–Fock results with those of PySCF.

use std::time::Instant;

use mm_core::{Atom, Element, Hydrogens, Molecule, MoleculeBuilder};
use mm_qm::{
    BOHR_IN_ANGSTROM, BasisSet, BasisTable, Calculation, CalculationError, E_ANGSTROM_IN_DEBYE,
    Form, GaussianIntegrals, HartreeFock, HfOptions, Integrals, Method, Multiplicity, NotComputed,
    ScfLimits, Spin, Sto3g, System, calculate,
};
use mm_space::{AllAtom, Conformer, Point3, Positions, Vec3};

/// Returns the reason of `error`. Panics if the iteration did not
/// converge.
fn not_computed(error: CalculationError) -> NotComputed {
    match error {
        CalculationError::NotComputed(reason) => reason,
        CalculationError::NotConverged(_) | CalculationError::ClusterNotConverged { .. } => {
            panic!("the iteration did not converge")
        }
    }
}

/// Calculates `all_atom` in STO-3G with the lowest multiplicity.
fn hartree_fock(all_atom: AllAtom<'_>, limits: ScfLimits) -> Result<HartreeFock, NotComputed> {
    hartree_fock_in(all_atom, &Sto3g, limits)
}

/// Calculates `all_atom` in `basis` with the lowest multiplicity.
fn hartree_fock_in(
    all_atom: AllAtom<'_>,
    basis: &impl BasisSet,
    limits: ScfLimits,
) -> Result<HartreeFock, NotComputed> {
    let system = System::new(all_atom)?;
    Calculation::with(system, |system| GaussianIntegrals::new(system, basis))?
        .with_limits(limits)
        .run()
        .map(|found| found.hartree_fock)
        .map_err(not_computed)
}

/// One molecule of `tests/data/hf_reference.txt`. Every hydrogen is an
/// explicit atom. The other fields are the results from PySCF.
struct Reference {
    smiles: String,
    /// The atoms, with their charges and no bonds: Hartree–Fock does not
    /// use bonds.
    molecule: Molecule,
    positions: Positions,
    /// The total energy, in hartree.
    energy: f64,
    nuclear_repulsion: f64,
    /// The dipole moment about the origin, in debye.
    dipole: Vec3,
    /// The electrostatic potential at [`probe`](Reference::probe), in
    /// hartree per elementary charge.
    potential: f64,
    charges: Vec<f64>,
    orbital_energies: Vec<f64>,
    /// The electron density at [`probe`](Reference::probe), in electrons
    /// per cubic bohr.
    density: f64,
}

impl Reference {
    fn all_atom(&self) -> AllAtom<'_> {
        AllAtom::new(Conformer::new(&self.molecule, &self.positions).unwrap()).unwrap()
    }

    fn solve(&self) -> HartreeFock {
        hartree_fock(self.all_atom(), ScfLimits::default()).unwrap()
    }

    fn solve_in(&self, basis: &impl BasisSet) -> HartreeFock {
        // The orbital energies need a smaller residual than the default to
        // agree with PySCF within 10⁻⁵ in the larger basis sets. The energy
        // agrees with the default limits.
        let limits = ScfLimits {
            residual: 1e-8,
            ..ScfLimits::default()
        };
        hartree_fock_in(self.all_atom(), basis, limits).unwrap()
    }

    /// Returns the point at which PySCF calculated the potential.
    fn probe(&self) -> Point3 {
        self.positions.as_slice()[0] + Vec3::new(2.5, -1.5, 1.0) * BOHR_IN_ANGSTROM
    }
}

/// Returns the reference values in the STO-3G basis set.
fn references() -> Vec<Reference> {
    references_in(include_str!("data/hf_reference.txt"))
}

fn references_in(text: &str) -> Vec<Reference> {
    let number = |text: &str| text.parse::<f64>().unwrap();
    let mut all = Vec::new();
    let mut lines = text.lines();
    while let Some(header) = lines.next() {
        let fields: Vec<&str> = header.split_whitespace().collect();
        let [
            "molecule",
            smiles,
            atoms,
            energy,
            repulsion,
            dx,
            dy,
            dz,
            potential,
        ] = fields[..]
        else {
            panic!("not a molecule: {header}")
        };
        let mut builder = MoleculeBuilder::new();
        let (mut points, mut charges) = (Vec::new(), Vec::new());
        for _ in 0..atoms.parse().unwrap() {
            let fields: Vec<&str> = lines.next().unwrap().split_whitespace().collect();
            let ["atom", symbol, charge, x, y, z, mulliken] = fields[..] else {
                panic!("not an atom")
            };
            builder.add_atom(Atom {
                kind: Element::from_symbol(symbol).unwrap().into(),
                charge: charge.parse().unwrap(),
                isotope: None,
                hydrogens: Some(0),
            });
            points.push(Point3::new(number(x), number(y), number(z)));
            charges.push(number(mulliken));
        }
        let orbitals = lines.next().unwrap().strip_prefix("orbitals ").unwrap();
        let density = lines.next().unwrap().strip_prefix("density ").unwrap();
        all.push(Reference {
            smiles: smiles.to_owned(),
            molecule: builder.build(Hydrogens::AsStated).unwrap(),
            positions: Positions::from_points(points).unwrap(),
            energy: number(energy),
            nuclear_repulsion: number(repulsion),
            dipole: Vec3::new(number(dx), number(dy), number(dz)),
            potential: number(potential),
            charges,
            orbital_energies: orbitals.split_whitespace().map(number).collect(),
            density: number(density),
        });
    }
    all
}

fn reference(smiles: &str) -> Reference {
    references()
        .into_iter()
        .find(|reference| reference.smiles == smiles)
        .unwrap()
}

/// Asserts that the results for every molecule of `references` in `basis`
/// agree with the results of PySCF.
fn assert_matches_pyscf(references: &[Reference], basis: &impl BasisSet) {
    for reference in references {
        let name = &reference.smiles;
        let start = Instant::now();
        let found = reference.solve_in(basis);
        println!(
            "{name}: {} functions, {} rounds, {:?}",
            found.orbitals(Spin::Alpha).energies.len(),
            found.rounds,
            start.elapsed()
        );
        let close = |ours: f64, theirs: f64, within: f64| (ours - theirs).abs() < within;
        assert!(
            close(found.energy, reference.energy, 1e-7),
            "{name}: {} and not {}",
            found.energy,
            reference.energy
        );
        assert!(close(
            found.nuclear_repulsion,
            reference.nuclear_repulsion,
            1e-8
        ));

        assert_eq!(
            found.orbitals(Spin::Alpha).energies.len(),
            reference.orbital_energies.len()
        );
        for (ours, theirs) in found
            .orbitals(Spin::Alpha)
            .energies
            .iter()
            .zip(&reference.orbital_energies)
        {
            assert!(
                close(*ours, *theirs, 1e-5),
                "{name}: {ours} and not {theirs}"
            );
        }
        let charges = found.mulliken_charges();
        for (ours, theirs) in charges.values().iter().zip(&reference.charges) {
            assert!(
                close(*ours, *theirs, 1e-5),
                "{name}: {ours} and not {theirs}"
            );
        }
        // PySCF measures the dipole of an ion from the origin.
        let dipole = found.dipole_about(Point3::ORIGIN) * E_ANGSTROM_IN_DEBYE;
        assert!(
            (dipole - reference.dipole).length() < 1e-4,
            "{name}: {dipole:?} and not {:?}",
            reference.dipole
        );
        let potential = found.potential_at(reference.probe());
        assert!(
            close(potential, reference.potential, 1e-6),
            "{name}: {potential} and not {}",
            reference.potential
        );
        // An error in the orbitals changes the density in the first order
        // and the energy in the second order. Therefore the density agrees
        // to fewer decimal places than the energy.
        let density = found.density_at(reference.probe());
        assert!(
            close(density, reference.density, 1e-6),
            "{name}: {density} and not {}",
            reference.density
        );
    }
}

#[test]
fn every_reference_molecule_matches_pyscf() {
    let references = references();
    assert_eq!(references.len(), 23);
    assert_matches_pyscf(&references, &Sto3g);
}

#[test]
fn every_reference_molecule_matches_pyscf_in_6_31g() {
    // 6-31G has contractions of one, three and six primitives.
    let references = references_in(include_str!("data/hf_reference_6-31g.txt"));
    assert_eq!(references.len(), 23);
    assert_matches_pyscf(&references, &BasisTable::pople_6_31g());
}

#[test]
fn every_reference_molecule_matches_pyscf_in_6_31g_star() {
    // 6-31G* has d functions on each atom from lithium to argon.
    let mut references = references_in(include_str!("data/hf_reference_6-31g_star.txt"));
    assert_eq!(references.len(), 23);
    // The two largest molecules take most of the time, and the other
    // molecules contain the same elements.
    references.retain(|reference| !["CC(=O)[O-]", "CS"].contains(&reference.smiles.as_str()));
    assert_matches_pyscf(&references, &BasisTable::pople_6_31g_star());
}

#[test]
fn every_reference_matches_pyscf_in_cc_pvdz() {
    // cc-pVDZ has spherical d functions and p functions on hydrogen.
    let references = references_in(include_str!("data/hf_reference_cc-pvdz.txt"));
    assert_eq!(references.len(), 23);
    assert_matches_pyscf(&references, &BasisTable::cc_pvdz());
}

/// Returns the references of `text` without the molecules of `omitted`.
fn references_without(text: &str, omitted: &[&str]) -> Vec<Reference> {
    let all = references_in(text);
    let count = all.len();
    let kept: Vec<Reference> = all
        .into_iter()
        .filter(|reference| !omitted.contains(&reference.smiles.as_str()))
        .collect();
    assert_eq!(kept.len(), count - omitted.len());
    kept
}

#[test]
fn most_references_match_pyscf_in_cc_pvtz() {
    // cc-pVTZ has spherical f functions and general contractions. The
    // omitted molecules take 21 of the 28 seconds of all 23 molecules.
    let omitted = ["C=O", "C=C", "CO", "[Na+].[Cl-]", "CS", "CC(=O)[O-]"];
    let references = references_without(include_str!("data/hf_reference_cc-pvtz.txt"), &omitted);
    assert_matches_pyscf(&references, &BasisTable::cc_pvtz());
}

#[test]
fn most_references_match_pyscf_in_def2_tzvp() {
    // def2-TZVP has spherical f functions. The omitted molecules take 7 of
    // the 11 seconds of all 23 molecules.
    let omitted = ["CS", "CC(=O)[O-]"];
    let references = references_without(include_str!("data/hf_reference_def2-tzvp.txt"), &omitted);
    assert_matches_pyscf(&references, &BasisTable::def2_tzvp());
}

#[test]
fn the_density_is_two_electrons_in_each_occupied_orbital() {
    let formaldehyde = reference("C=O");
    let found = formaldehyde.solve_in(&BasisTable::pople_6_31g_star());
    let carbon = formaldehyde.positions.as_slice()[0];
    for step in [Vec3::new(0.3, 0.2, -0.4), Vec3::new(-1.0, 0.7, 1.5)] {
        let point = carbon + step;
        let orbitals: f64 = (0..found.orbitals(Spin::Alpha).occupied)
            .map(|orbital| {
                2.0 * found
                    .orbital_at(Spin::Alpha, orbital, point)
                    .unwrap()
                    .powi(2)
            })
            .sum();
        let density = found.density_at(point);
        assert!(
            (density - orbitals).abs() < 1e-6 * density,
            "{density} and not {orbitals}"
        );
    }
    let count = found.orbitals(Spin::Beta).energies.len();
    assert!(found.orbital_at(Spin::Beta, count - 1, carbon).is_some());
    assert_eq!(found.orbital_at(Spin::Beta, count, carbon), None);
    // The restricted method gives the two spins the same orbitals.
    assert_eq!(found.method(), Method::Restricted);
    assert_eq!(found.orbitals(Spin::Alpha), found.orbitals(Spin::Beta));
    assert_eq!(
        (found.spin_density_at(carbon), found.spin_squared()),
        (0.0, 0.0)
    );
}

#[test]
fn the_highest_occupied_orbital_of_water_is_a_p_orbital_of_the_oxygen() {
    // This orbital changes sign across the plane of the molecule, and it
    // is zero in that plane.
    let water = reference("O");
    let found = water.solve();
    let [oxygen, first, second] = water.positions.as_slice() else {
        panic!("water has three atoms")
    };
    let normal = (*first - *oxygen).cross(*second - *oxygen);
    let normal = normal * (1.0 / normal.length());
    let homo = found.orbitals(Spin::Alpha).occupied - 1;
    let at = |point| found.orbital_at(Spin::Alpha, homo, point).unwrap();
    let above = at(*oxygen + normal * 0.5);
    let below = at(*oxygen - normal * 0.5);
    assert!(above.abs() > 0.1 && (above + below).abs() < 1e-6);
    let in_plane = *oxygen + (*first - *oxygen) * 0.5;
    assert!(at(in_plane).abs() < 1e-6);
}

#[test]
fn the_density_on_a_lattice_sums_to_the_number_of_electrons() {
    use mm_space::{Lattice, Volume};

    let hydrogen = reference("[H][H]");
    let found = hydrogen.solve_in(&BasisTable::pople_6_31g());
    let atoms = hydrogen.positions.as_slice().iter().copied();
    let lattice = Lattice::around(atoms, 4.0, 0.15).unwrap();
    let volume = Volume::of(lattice, |point| found.density_at(point));
    // The density is in electrons per cubic bohr.
    let cell = (lattice.spacing() / BOHR_IN_ANGSTROM).powi(3);
    let electrons = volume.values().iter().sum::<f64>() * cell;
    assert!((electrons - 2.0).abs() < 0.01, "{electrons}");
}

#[test]
fn the_density_surface_of_water_is_closed() {
    use std::collections::HashMap;

    use mm_space::{Lattice, Volume, isosurface};

    let water = reference("O");
    let found = water.solve();
    let atoms = water.positions.as_slice().iter().copied();
    let lattice = Lattice::around(atoms, 3.0, 0.2).unwrap();
    let volume = Volume::of(lattice, |point| found.density_at(point));
    let mesh = isosurface(&volume, 0.002).unwrap();
    // Each edge is in two triangles, which go along it in opposite
    // directions.
    let edges = mesh
        .triangles()
        .iter()
        .flat_map(|&[a, b, c]| [(a, b), (b, c), (c, a)])
        .fold(HashMap::new(), |mut counts, edge| {
            *counts.entry(edge).or_insert(0) += 1;
            counts
        });
    assert!(
        edges
            .iter()
            .all(|(&(a, b), &count)| count == 1 && edges.get(&(b, a)) == Some(&1))
    );
    // The volume inside the surface, from the divergence theorem. It is
    // positive because the triangles face out.
    let enclosed: f64 = mesh
        .triangles()
        .iter()
        .map(|triangle| {
            let [a, b, c] = triangle.map(|v| mesh.vertices()[v] - Point3::ORIGIN);
            a.dot(b.cross(c)) / 6.0
        })
        .sum();
    assert!((15.0..30.0).contains(&enclosed), "{enclosed}");
}

#[test]
fn a_cube_file_contains_the_atoms_and_the_density() {
    use mm_qm::write_cube;
    use mm_space::Lattice;

    let water = reference("O");
    let found = water.solve();
    let atoms = water.positions.as_slice().iter().copied();
    let lattice = Lattice::around(atoms, 2.0, 0.6).unwrap();
    let mut file = Vec::new();
    write_cube(
        &mut file,
        "water\ndensity",
        found.system(),
        lattice,
        |point| found.density_at(point),
    )
    .unwrap();
    let text = String::from_utf8(file).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    let numbers = |line: &str| -> Vec<f64> {
        line.split_whitespace()
            .map(|word| word.parse().unwrap())
            .collect()
    };

    assert_eq!(lines[0], "water density");
    // The third line is the number of atoms and the origin in bohr.
    let origin: [f64; 3] = lattice.origin().into();
    let header = numbers(lines[2]);
    assert_eq!(header[0], 3.0);
    for (ours, expected) in header[1..].iter().zip(origin) {
        assert!((ours - expected / BOHR_IN_ANGSTROM).abs() < 1e-6);
    }
    // The next three lines are the number of points and the step of each
    // axis, in bohr.
    let [nx, ny, nz] = lattice.counts();
    assert_eq!(numbers(lines[3])[0], nx as f64);
    assert!((numbers(lines[4])[2] - 0.6 / BOHR_IN_ANGSTROM).abs() < 1e-6);
    assert_eq!(numbers(lines[5])[..3], [nz as f64, 0.0, 0.0]);
    // Each atom has its atomic number, its charge and its position in bohr.
    let oxygen: [f64; 3] = water.positions.as_slice()[0].into();
    let atom = numbers(lines[6]);
    assert_eq!(atom[..2], [8.0, 8.0]);
    assert!((atom[2] - oxygen[0] / BOHR_IN_ANGSTROM).abs() < 1e-6);
    assert_eq!(numbers(lines[8])[0], 1.0);

    // Each row along z starts on a new line, with six values in a line.
    let rows = &lines[9..];
    assert_eq!(rows.len(), nx * ny * nz.div_ceil(6));
    assert!(rows.iter().all(|line| numbers(line).len() <= 6));
    let values: Vec<f64> = rows.iter().flat_map(|line| numbers(line)).collect();
    assert_eq!(values.len(), lattice.len());
    for (value, point) in values.iter().zip(lattice.points()) {
        let density = found.density_at(point);
        assert!(
            (value - density).abs() <= 1e-5 * density,
            "{value} {density}"
        );
    }
}

#[test]
fn charges_sum_to_the_charge_of_the_molecule() {
    for (smiles, charge) in [("O", 0.0), ("[OH3+]", 1.0), ("CC(=O)[O-]", -1.0)] {
        let found = reference(smiles).solve();
        let sum: f64 = found.mulliken_charges().values().iter().sum();
        assert!((sum - charge).abs() < 1e-9, "{smiles}: {sum}");
    }
}

#[test]
fn a_rigid_motion_does_not_change_the_energy() {
    use mm_space::{Angle, Rigid};

    let water = reference("O");
    let axis = Vec3::new(1.0, -2.0, 0.5).direction().unwrap();
    let motion = Rigid::rotation(axis, Angle::from_degrees(77.0))
        .then(Rigid::translation(Vec3::new(3.0, -8.0, 5.0)));
    let moved = water.positions.moved(&motion).unwrap();
    let conformer = Conformer::new(&water.molecule, &moved).unwrap();
    let there = hartree_fock(AllAtom::new(conformer).unwrap(), ScfLimits::default()).unwrap();
    let here = water.solve();
    assert!((there.energy - here.energy).abs() < 1e-9);
    // The dipole of a neutral molecule rotates with the molecule. Its
    // length does not change.
    assert!((there.dipole().length() - here.dipole().length()).abs() < 1e-7);
}

#[test]
fn the_cartesian_form_of_a_spherical_basis_set_has_more_functions_and_a_lower_energy() {
    // The six Cartesian d functions of a shell contain the five spherical d
    // functions and one s function. A larger space of functions gives an
    // energy that is lower or equal.
    let water = reference("O");
    let system = System::new(water.all_atom()).unwrap();
    let spherical = BasisTable::cc_pvdz();
    assert_eq!(spherical.form(), Form::Spherical);
    let integrals = GaussianIntegrals::new(&system, &spherical).unwrap();
    assert_eq!((integrals.size(), integrals.cartesian_size()), (24, 25));
    let cartesian = spherical.with_form(Form::Cartesian);
    let more = GaussianIntegrals::new(&system, &cartesian).unwrap();
    assert_eq!((more.size(), more.cartesian_size()), (25, 25));
    let run = |integrals: GaussianIntegrals| {
        Calculation::with(system.clone(), |_| Ok::<_, NotComputed>(integrals))
            .unwrap()
            .run()
            .unwrap()
            .hartree_fock
    };
    let (fewer, more) = (run(integrals), run(more));
    assert!(
        more.energy < fewer.energy - 1e-5,
        "{} {}",
        more.energy,
        fewer.energy
    );
}

#[test]
fn the_potential_far_from_water_is_that_of_its_dipole() {
    let water = reference("O");
    let found = water.solve();
    let dipole = found.dipole();
    let centre = water.positions.centroid().unwrap();
    // Points in both directions along the dipole. At this distance the
    // higher multipoles decrease faster and add only a few percent.
    let along = dipole * (100.0 / dipole.length());
    for step in [along, -along] {
        // The potential of a dipole in atomic units: its component along
        // the direction, divided by the distance squared.
        let expected = dipole.dot(step) / step.length().powi(3) * BOHR_IN_ANGSTROM;
        let potential = found.potential_at(centre + step);
        assert!(
            (potential - expected).abs() < 0.05 * expected.abs(),
            "{potential} and not {expected}"
        );
    }
    // The potential is infinite at a nucleus.
    assert!(
        found
            .potential_at(water.positions.as_slice()[0])
            .is_infinite()
    );
}

#[test]
fn hartree_fock_returns_an_error_for_each_case_it_cannot_compute() {
    let build = |atoms: &[(Element, i8)]| {
        let mut builder = MoleculeBuilder::new();
        for &(element, charge) in atoms {
            builder.add_atom(Atom {
                kind: element.into(),
                charge,
                isotope: None,
                hydrogens: Some(0),
            });
        }
        builder.build(Hydrogens::AsStated).unwrap()
    };
    let line = |molecule: &Molecule| {
        Positions::new(molecule, |atom| {
            Point3::new(atom.id().index() as f64, 0.0, 0.0)
        })
        .unwrap()
    };
    let solve = |molecule: &Molecule, positions: &Positions| {
        let conformer = Conformer::new(molecule, positions).unwrap();
        hartree_fock(AllAtom::new(conformer).unwrap(), ScfLimits::default())
    };

    let iron = build(&[(Element::Hydrogen, 0), (Element::Iron, 0)]);
    let ids: Vec<_> = iron.atoms().map(|atom| atom.id()).collect();
    assert_eq!(
        solve(&iron, &line(&iron)).unwrap_err(),
        NotComputed::NoBasis {
            atoms: vec![ids[1]]
        }
    );

    // One electron cannot make a singlet or a triplet.
    let atom = build(&[(Element::Hydrogen, 0)]);
    let positions = line(&atom);
    let conformer = Conformer::new(&atom, &positions).unwrap();
    let system = System::new(AllAtom::new(conformer).unwrap()).unwrap();
    assert_eq!(system.multiplicity(), Multiplicity::DOUBLET);
    for multiplicity in [Multiplicity::SINGLET, Multiplicity::TRIPLET] {
        assert_eq!(
            system.clone().with_multiplicity(multiplicity).unwrap_err(),
            NotComputed::Multiplicity {
                electrons: 1,
                multiplicity
            }
        );
    }
    // A quartet needs at least three electrons of one spin, and helium in
    // STO-3G has one orbital.
    let helium = build(&[(Element::Helium, -1)]);
    let positions = line(&helium);
    let conformer = Conformer::new(&helium, &positions).unwrap();
    let system = System::new(AllAtom::new(conformer).unwrap())
        .unwrap()
        .with_multiplicity(Multiplicity::new(4).unwrap())
        .unwrap();
    assert_eq!(
        calculate(system, &HfOptions::default())
            .unwrap_err()
            .to_string(),
        "the number of electrons (3) does not fit the number of orbitals (1)"
    );

    let stripped = build(&[(Element::Hydrogen, 2)]);
    assert_eq!(
        solve(&stripped, &line(&stripped)).unwrap_err().to_string(),
        "the charge +2 is larger than the sum of the atomic numbers"
    );
    let crowded = build(&[(Element::Hydrogen, -3)]);
    assert!(matches!(
        solve(&crowded, &line(&crowded)),
        Err(NotComputed::Electrons {
            electrons: 4,
            orbitals: 1
        })
    ));

    let hydrogen = build(&[(Element::Hydrogen, 0), (Element::Hydrogen, 0)]);
    let ids: Vec<_> = hydrogen.atoms().map(|atom| atom.id()).collect();
    let heap = Positions::new(&hydrogen, |_| Point3::ORIGIN).unwrap();
    assert_eq!(
        solve(&hydrogen, &heap).unwrap_err(),
        NotComputed::Coincident {
            a: ids[0],
            b: ids[1]
        }
    );

    // Two oxygens 0.01 Å apart have almost the same basis functions in
    // 6-31G.
    let oxygens = build(&[(Element::Oxygen, 0), (Element::Oxygen, 0)]);
    let close = Positions::new(&oxygens, |atom| {
        Point3::new(atom.id().index() as f64 * 0.01, 0.0, 0.0)
    })
    .unwrap();
    let conformer = Conformer::new(&oxygens, &close).unwrap();
    let basis = BasisTable::pople_6_31g();
    let found = hartree_fock_in(
        AllAtom::new(conformer).unwrap(),
        &basis,
        ScfLimits::default(),
    );
    assert_eq!(found.unwrap_err(), NotComputed::DependentBasis);

    // A proton has no electrons, so its energy is zero.
    let proton = build(&[(Element::Hydrogen, 1)]);
    let found = solve(&proton, &line(&proton)).unwrap();
    let occupied = found.orbitals(Spin::Alpha).occupied;
    assert_eq!((found.energy, occupied, found.homo()), (0.0, 0, None));
    assert!(found.lumo().is_some());
}

#[test]
fn the_calculation_stops_unconverged_at_the_round_limit() {
    let water = reference("O");
    let options = HfOptions {
        limits: ScfLimits {
            rounds: 2,
            ..ScfLimits::default()
        },
        ..HfOptions::default()
    };
    let error = calculate(System::new(water.all_atom()).unwrap(), &options).unwrap_err();
    assert_eq!(
        error.to_string(),
        "the iteration did not converge in 2 rounds"
    );
    let CalculationError::NotConverged(last) = error else {
        panic!("{error}")
    };
    let found = last.hartree_fock;
    assert_eq!(found.rounds, 2);
    // The calculation has not converged, and its energy is above the
    // final energy. Orbitals that are not optimal never give an energy
    // below that of the optimal orbitals.
    assert!(found.energy > water.energy);
}

#[test]
fn mulliken_point_charges_give_a_weaker_potential_of_the_same_sign() {
    use mm_qm::HARTREE_IN_KCAL_PER_MOL;
    use mm_sim::PointCharges;

    // Charges at the atoms are a rough model of the electron density.
    // Five ångströms along the dipole, they give the correct sign of the
    // potential, at about half the strength. A lone pair puts electrons
    // to one side of an atom, and a charge at the atom cannot show this.
    for smiles in ["O", "C=O", "N"] {
        let molecule = reference(smiles);
        let found = molecule.solve();
        let points = PointCharges::new(molecule.all_atom(), found.mulliken_charges());
        let centre = molecule.positions.centroid().unwrap();
        let along = found.dipole() * (5.0 / found.dipole().length());
        for step in [along, -along] {
            let quantum = found.potential_at(centre + step) * HARTREE_IN_KCAL_PER_MOL;
            let classical = points.potential_at(centre + step);
            let share = classical / quantum;
            assert!(
                (0.3..1.5).contains(&share),
                "{smiles}: {classical} and {quantum}"
            );
        }
        assert!(found.potential_at(centre + along) > 0.0);
    }
}
