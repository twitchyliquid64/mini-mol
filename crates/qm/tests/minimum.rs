//! Tests of the minimum of the Hartree–Fock energy: the minimisation of
//! `mm-sim` with the analytic forces, against the minima that other
//! programs find from the same start positions.
//!
//! `tests/data/README.md` describes the reference files.
#![cfg(feature = "sim")]

use mm_core::{Atom, Element, Hydrogens, Molecule, MoleculeBuilder};
use mm_qm::{
    Basis, HARTREE_IN_KCAL_PER_MOL, HartreeFockPotential, HfOptions, IncludedBasis, Multiplicity,
    ScfLimits, System,
};
use mm_sim::{Limits, Potential, minimise};
use mm_space::{AllAtom, Conformer, Point3, Positions, Vec3};

/// The limits of the calculations of these tests. The error of the forces
/// is proportional to the residual, so the residual is smaller than the
/// default.
const SCF: ScfLimits = ScfLimits {
    energy: 1e-11,
    residual: 1e-9,
    rounds: 200,
};

/// The limits of the minimisations of these tests. The force limit is
/// 1.4 × 10⁻⁶ hartree for each bohr.
const LIMITS: Limits = Limits {
    force: 1.7e-3,
    steps: 5000,
};

/// The values of another program at the start positions of a molecule.
struct Start {
    /// The energy, in hartree.
    energy: f64,
    /// The gradient of the energy, in hartree for each bohr, if the
    /// reference file has it.
    gradient: Option<Vec<Vec3>>,
}

/// One molecule of a reference file.
struct Reference {
    smiles: String,
    multiplicity: Multiplicity,
    molecule: Molecule,
    positions: Positions,
    start: Start,
    /// The energy at the minimum of the other program, in hartree.
    energy: f64,
    /// The positions at the minimum of the other program.
    minimum: Vec<Point3>,
}

impl Reference {
    /// Returns the system of the molecule at the start positions.
    fn system(&self) -> System {
        let conformer = Conformer::new(&self.molecule, &self.positions).unwrap();
        System::new(AllAtom::new(conformer).unwrap())
            .unwrap()
            .with_multiplicity(self.multiplicity)
            .unwrap()
    }
}

/// Returns the molecules of a reference file. An atom line has the start
/// position and the position at the minimum. If it has nine numbers, the
/// three numbers between the two positions are the gradient at the start.
fn references_in(text: &str) -> Vec<Reference> {
    let number = |text: &str| text.parse::<f64>().unwrap();
    let point =
        |fields: &[&str]| Point3::new(number(fields[0]), number(fields[1]), number(fields[2]));
    let mut all = Vec::new();
    // The first line is a comment with the versions of the programs.
    let mut lines = text.lines().filter(|line| !line.starts_with('#'));
    while let Some(header) = lines.next() {
        let fields: Vec<&str> = header.split_whitespace().collect();
        let [
            "molecule",
            smiles,
            atoms,
            multiplicity,
            start_energy,
            energy,
        ] = fields[..]
        else {
            panic!("not a molecule: {header}")
        };
        let mut builder = MoleculeBuilder::new();
        let (mut points, mut minimum, mut gradient) = (Vec::new(), Vec::new(), Vec::new());
        for _ in 0..atoms.parse().unwrap() {
            let fields: Vec<&str> = lines.next().unwrap().split_whitespace().collect();
            let ["atom", symbol, charge, numbers @ ..] = &fields[..] else {
                panic!("not an atom")
            };
            builder.add_atom(Atom {
                kind: Element::from_symbol(symbol).unwrap().into(),
                charge: charge.parse().unwrap(),
                isotope: None,
                hydrogens: Some(0),
            });
            points.push(point(&numbers[..3]));
            match numbers.len() {
                6 => minimum.push(point(&numbers[3..])),
                9 => {
                    let slope = point(&numbers[3..6]);
                    gradient.push(slope - Point3::ORIGIN);
                    minimum.push(point(&numbers[6..]));
                }
                count => panic!("an atom line with {count} numbers"),
            }
        }
        all.push(Reference {
            smiles: smiles.to_owned(),
            multiplicity: Multiplicity::new(multiplicity.parse().unwrap()).unwrap(),
            molecule: builder.build(Hydrogens::AsStated).unwrap(),
            positions: Positions::from_points(points).unwrap(),
            start: Start {
                energy: number(start_energy),
                gradient: (!gradient.is_empty()).then_some(gradient),
            },
            energy: number(energy),
            minimum,
        });
    }
    all
}

/// Returns the distance between each two points of `points`, in the order
/// of the pairs.
fn distances(points: &[Point3]) -> Vec<f64> {
    points
        .iter()
        .enumerate()
        .flat_map(|(k, &a)| points[..k].iter().map(move |&b| (a - b).length()))
        .collect()
}

/// The largest differences between the crate and a reference file.
#[derive(Debug, Default, Clone, Copy)]
struct Differences {
    /// The energy at the start, in hartree.
    start: f64,
    /// The gradient at the start, in hartree for each bohr.
    gradient: f64,
    /// The energy at the minimum, in hartree.
    energy: f64,
    /// A distance between two atoms at the minimum, in ångströms.
    distance: f64,
}

/// The largest differences that [`assert_minima_match`] accepts.
#[derive(Debug, Clone, Copy)]
struct Tolerance {
    /// For the energies, in hartree.
    energy: f64,
    /// For the gradient at the start, in hartree for each bohr.
    gradient: f64,
    /// For each distance between two atoms at the minimum, in ångströms.
    distance: f64,
}

/// The tolerance for a program that uses the same basis set table as the
/// crate.
const SAME_TABLE: Tolerance = Tolerance {
    energy: 1e-7,
    gradient: 1e-6,
    distance: 1e-3,
};

/// Minimises the energy of every molecule of `references` in `basis` from
/// its start positions. Asserts that the energy at the start, the gradient
/// at the start (if the file has it), the energy at the minimum and each
/// distance between two atoms at the minimum agree with the reference
/// within `tolerance`. Returns the largest differences.
fn assert_minima_match(
    references: &[Reference],
    basis: Basis,
    tolerance: Tolerance,
) -> Differences {
    let options = HfOptions {
        basis,
        limits: SCF,
        ..HfOptions::default()
    };
    references
        .iter()
        .fold(Differences::default(), |largest, reference| {
            let name = &reference.smiles;
            let mut potential = HartreeFockPotential::new(reference.system(), &options).unwrap();
            let start = reference.positions.as_slice();
            let mut forces = vec![Vec3::ZERO; start.len()];
            let energy =
                potential.add_forces(start, &mut forces).unwrap() / HARTREE_IN_KCAL_PER_MOL;
            let start_error = (energy - reference.start.energy).abs();
            assert!(
                start_error < tolerance.energy,
                "{name}: the energy at the start is {energy} and not {}",
                reference.start.energy
            );
            // The force in kcal/mol/Å is the negative of the gradient.
            let to_gradient = -mm_qm::BOHR_IN_ANGSTROM / HARTREE_IN_KCAL_PER_MOL;
            let gradient_error = reference.start.gradient.as_ref().map_or(0.0, |gradient| {
                forces
                    .iter()
                    .zip(gradient)
                    .map(|(&force, &slope)| (force * to_gradient - slope).length())
                    .fold(0.0, f64::max)
            });
            assert!(
                gradient_error < tolerance.gradient,
                "{name}: the gradient at the start differs by {gradient_error}"
            );

            let found = minimise(&mut potential, &reference.positions, LIMITS).unwrap();
            assert!(
                found.converged,
                "{name}: the force is {} after {} steps",
                found.force, found.steps
            );
            let energy = found.energy / HARTREE_IN_KCAL_PER_MOL;
            let energy_error = (energy - reference.energy).abs();
            assert!(
                energy_error < tolerance.energy,
                "{name}: the energy at the minimum is {energy} and not {}",
                reference.energy
            );
            let distance_error = distances(found.positions.as_slice())
                .iter()
                .zip(distances(&reference.minimum))
                .map(|(found, expected)| (found - expected).abs())
                .fold(0.0, f64::max);
            assert!(
                distance_error < tolerance.distance,
                "{name}: a distance at the minimum differs by {distance_error} Å"
            );
            Differences {
                start: largest.start.max(start_error),
                gradient: largest.gradient.max(gradient_error),
                energy: largest.energy.max(energy_error),
                distance: largest.distance.max(distance_error),
            }
        })
}

/// Returns the references of `text` that are singlets, or those that are
/// not.
fn with_spin(text: &str, singlet: bool) -> Vec<Reference> {
    references_in(text)
        .into_iter()
        .filter(|reference| (reference.multiplicity == Multiplicity::SINGLET) == singlet)
        .collect()
}

/// The tolerance for PyQInt. Its table of STO-3G differs from the table of
/// the crate in the last digits, and its minima have a gradient of up to
/// 10⁻⁶ hartree for each bohr.
const OTHER_TABLE: Tolerance = Tolerance {
    energy: 2e-7,
    gradient: 1e-6,
    distance: 1e-3,
};

const STO_3G: &str = include_str!("data/minimum_reference.txt");
const POPLE_6_31G_STAR: &str = include_str!("data/minimum_reference_6-31g_star.txt");
const PYQINT_STO_3G: &str = include_str!("data/minimum_reference_pyqint.txt");

#[test]
fn the_reference_files_have_the_closed_and_the_open_shell_molecules() {
    for text in [STO_3G, POPLE_6_31G_STAR] {
        assert_eq!(with_spin(text, true).len(), 19);
        assert_eq!(with_spin(text, false).len(), 9);
    }
}

#[test]
fn every_restricted_minimum_matches_pyscf_in_sto_3g() {
    let largest = assert_minima_match(
        &with_spin(STO_3G, true),
        IncludedBasis::Sto3g.into(),
        SAME_TABLE,
    );
    println!("the largest differences are {largest:?}");
}

#[test]
fn every_unrestricted_minimum_matches_pyscf_in_sto_3g() {
    let largest = assert_minima_match(
        &with_spin(STO_3G, false),
        IncludedBasis::Sto3g.into(),
        SAME_TABLE,
    );
    println!("the largest differences are {largest:?}");
}

#[test]
fn every_restricted_minimum_matches_pyscf_in_6_31g_star() {
    let basis = IncludedBasis::Pople631gStar.into();
    let largest = assert_minima_match(&with_spin(POPLE_6_31G_STAR, true), basis, SAME_TABLE);
    println!("the largest differences are {largest:?}");
}

#[test]
fn every_unrestricted_minimum_matches_pyscf_in_6_31g_star() {
    let basis = IncludedBasis::Pople631gStar.into();
    let largest = assert_minima_match(&with_spin(POPLE_6_31G_STAR, false), basis, SAME_TABLE);
    println!("the largest differences are {largest:?}");
}

#[test]
fn every_restricted_minimum_and_start_gradient_matches_pyqint_in_sto_3g() {
    let references = references_in(PYQINT_STO_3G);
    assert_eq!(references.len(), 19);
    assert!(references.iter().all(|r| r.start.gradient.is_some()));
    let largest = assert_minima_match(&references, IncludedBasis::Sto3g.into(), OTHER_TABLE);
    println!("the largest differences are {largest:?}");
}
