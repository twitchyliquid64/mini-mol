//! Tests of the analytic gradient of the Hartree–Fock energy: against the
//! gradients of PySCF, and against finite differences of the energy.

use mm_core::{Atom, Element, Hydrogens, Molecule, MoleculeBuilder};
use mm_qm::{
    BOHR_IN_ANGSTROM, Basis, Calculation, HartreeFock, HfOptions, IncludedBasis, Method,
    MethodChoice, Multiplicity, ScfLimits, System,
};
use mm_space::{AllAtom, Conformer, Point3, Positions, Vec3};

/// The limits of the calculations of these tests. The error of the
/// gradient is proportional to the residual, so the residual is smaller
/// than the default.
const LIMITS: ScfLimits = ScfLimits {
    energy: 1e-11,
    residual: 1e-9,
    rounds: 200,
};

/// One molecule of `tests/data/gradient_reference.txt`.
struct Reference {
    smiles: String,
    multiplicity: Multiplicity,
    molecule: Molecule,
    positions: Positions,
    energy: f64,
    /// The gradient of PySCF, in hartree for each bohr.
    gradient: Vec<Vec3>,
}

impl Reference {
    /// Returns the system of the molecule.
    fn system(&self) -> System {
        let conformer = Conformer::new(&self.molecule, &self.positions).unwrap();
        System::new(AllAtom::new(conformer).unwrap())
            .unwrap()
            .with_multiplicity(self.multiplicity)
            .unwrap()
    }
}

fn references_in(text: &str) -> Vec<Reference> {
    let number = |text: &str| text.parse::<f64>().unwrap();
    let mut all = Vec::new();
    // The first line is a comment with the version of PySCF.
    let mut lines = text.lines().filter(|line| !line.starts_with('#'));
    while let Some(header) = lines.next() {
        let fields: Vec<&str> = header.split_whitespace().collect();
        let ["molecule", smiles, atoms, multiplicity, energy] = fields[..] else {
            panic!("not a molecule: {header}")
        };
        let mut builder = MoleculeBuilder::new();
        let mut points = Vec::new();
        let mut gradient = Vec::new();
        for _ in 0..atoms.parse().unwrap() {
            let fields: Vec<&str> = lines.next().unwrap().split_whitespace().collect();
            let ["atom", symbol, charge, x, y, z, gx, gy, gz] = fields[..] else {
                panic!("not an atom")
            };
            builder.add_atom(Atom {
                kind: Element::from_symbol(symbol).unwrap().into(),
                charge: charge.parse().unwrap(),
                isotope: None,
                hydrogens: Some(0),
            });
            points.push(Point3::new(number(x), number(y), number(z)));
            gradient.push(Vec3::new(number(gx), number(gy), number(gz)));
        }
        all.push(Reference {
            smiles: smiles.to_owned(),
            multiplicity: Multiplicity::new(multiplicity.parse().unwrap()).unwrap(),
            molecule: builder.build(Hydrogens::AsStated).unwrap(),
            positions: Positions::from_points(points).unwrap(),
            energy: number(energy),
            gradient,
        });
    }
    all
}

/// Returns the result of `system` with `options` and the limits
/// [`LIMITS`].
fn solve(system: System, options: &HfOptions) -> HartreeFock {
    let options = HfOptions {
        limits: LIMITS,
        ..options.clone()
    };
    Calculation::new(system, &options)
        .unwrap()
        .run()
        .unwrap()
        .hartree_fock
}

/// Returns the largest length of the difference between two vectors of
/// `found` and `expected` with the same index.
fn largest_difference(found: &[Vec3], expected: &[Vec3]) -> f64 {
    assert_eq!(found.len(), expected.len());
    found
        .iter()
        .zip(expected)
        .map(|(&found, &expected)| (found - expected).length())
        .fold(0.0, f64::max)
}

/// Asserts that the gradient of every molecule of `references` in `basis`
/// agrees with the gradient of PySCF within 10⁻⁶ hartree for each bohr.
fn assert_matches_pyscf(references: &[Reference], basis: Basis) {
    let options = HfOptions {
        basis,
        ..HfOptions::default()
    };
    let mut largest = 0.0_f64;
    for reference in references {
        let name = &reference.smiles;
        let found = solve(reference.system(), &options);
        assert!(
            (found.energy - reference.energy).abs() < 1e-7,
            "{name}: energy {} and {}",
            found.energy,
            reference.energy
        );
        let error = largest_difference(&found.gradient(), &reference.gradient);
        assert!(error < 1e-6, "{name}: the gradient differs by {error}");
        largest = largest.max(error);
    }
    println!("the largest difference is {largest:e} hartree/bohr");
}

#[test]
fn every_gradient_matches_pyscf_in_sto_3g() {
    // 23 closed-shell molecules with the restricted method, and 11
    // open-shell molecules with the unrestricted method.
    let references = references_in(include_str!("data/gradient_reference.txt"));
    assert_eq!(references.len(), 34);
    assert_matches_pyscf(&references, IncludedBasis::Sto3g.into());
}

#[test]
fn every_gradient_matches_pyscf_in_6_31g_star() {
    // Cartesian d functions.
    let references = references_in(include_str!("data/gradient_reference_6-31g_star.txt"));
    assert_eq!(references.len(), 34);
    assert_matches_pyscf(&references, IncludedBasis::Pople631gStar.into());
}

#[test]
fn every_gradient_matches_pyscf_in_cc_pvdz() {
    // Spherical d functions, and p functions on hydrogen.
    let references = references_in(include_str!("data/gradient_reference_cc-pvdz.txt"));
    assert_eq!(references.len(), 34);
    assert_matches_pyscf(&references, IncludedBasis::CcPvdz.into());
}

/// Returns a system of atoms with no bonds. Each atom is an element and a
/// position in ångströms.
fn system_of(atoms: &[(Element, [f64; 3])]) -> System {
    let mut builder = MoleculeBuilder::new();
    for &(element, _) in atoms {
        builder.add_atom(Atom {
            hydrogens: Some(0),
            ..Atom::new(element)
        });
    }
    let molecule = builder.build(Hydrogens::AsStated).unwrap();
    let points = atoms.iter().map(|&(_, [x, y, z])| Point3::new(x, y, z));
    let positions = Positions::from_points(points).unwrap();
    System::new(AllAtom::new(Conformer::new(&molecule, &positions).unwrap()).unwrap()).unwrap()
}

/// A bent water molecule with no symmetry.
const WATER: [(Element, [f64; 3]); 3] = [
    (Element::Oxygen, [0.0, 0.0, 0.0]),
    (Element::Hydrogen, [0.97, 0.05, -0.02]),
    (Element::Hydrogen, [-0.27, 0.91, 0.04]),
];

/// The radical NH₂, with no symmetry.
const AMINO: [(Element, [f64; 3]); 3] = [
    (Element::Nitrogen, [0.01, 0.0, -0.02]),
    (Element::Hydrogen, [0.0, 0.8, 0.61]),
    (Element::Hydrogen, [0.03, -0.81, 0.58]),
];

/// Returns the gradient of the energy of `found` by central finite
/// differences, in hartree for each bohr. Each calculation with a moved
/// nucleus starts from `found`, so that it stays on the same solution, and
/// does not use the stability analysis.
fn gradient_by_differences(found: &HartreeFock, options: &HfOptions) -> Vec<Vec3> {
    // The movement of a nucleus, in bohr.
    let step = 5e-4;
    let options = HfOptions {
        limits: LIMITS,
        instabilities: 0,
        ..options.clone()
    };
    let positions: Vec<Point3> = found.system().positions().collect();
    let energy = |atom: usize, axis: usize, sign: f64| {
        let mut moved = positions.clone();
        let mut shift = [0.0; 3];
        shift[axis] = sign * step * BOHR_IN_ANGSTROM;
        moved[atom] += Vec3::from(shift);
        let system = found.system().with_positions(&moved).unwrap();
        Calculation::new(system, &options)
            .unwrap()
            .run_from(found)
            .unwrap()
            .energy()
    };
    (0..positions.len())
        .map(|atom| {
            Vec3::from(
                [0, 1, 2].map(|axis| {
                    (energy(atom, axis, 1.0) - energy(atom, axis, -1.0)) / (2.0 * step)
                }),
            )
        })
        .collect()
}

/// Asserts that the analytic gradient of `found` agrees with the finite
/// differences of its energy within 10⁻⁶ hartree for each bohr, and that
/// the gradient is not near zero.
fn assert_matches_differences(name: &str, found: &HartreeFock, options: &HfOptions) {
    let gradient = found.gradient();
    let expected = gradient_by_differences(found, options);
    let error = largest_difference(&gradient, &expected);
    println!("{name}: the largest difference is {error:e} hartree/bohr");
    assert!(error < 1e-6, "{name}: the gradient differs by {error}");
    assert!(gradient.iter().any(|vector| vector.length() > 1e-3));
}

#[test]
fn the_restricted_gradient_is_the_slope_of_the_energy() {
    for basis in [IncludedBasis::Sto3g, IncludedBasis::Pople631gStar] {
        let options = HfOptions {
            basis: basis.into(),
            ..HfOptions::default()
        };
        let found = solve(system_of(&WATER), &options);
        assert_eq!(found.method(), Method::Restricted);
        assert_matches_differences("water", &found, &options);
    }
}

#[test]
fn the_unrestricted_gradient_is_the_slope_of_the_energy() {
    for basis in [IncludedBasis::Sto3g, IncludedBasis::CcPvdz] {
        let options = HfOptions {
            basis: basis.into(),
            ..HfOptions::default()
        };
        let found = solve(system_of(&AMINO), &options);
        assert_eq!(found.method(), Method::Unrestricted);
        assert_matches_differences("NH2", &found, &options);
    }
}

#[test]
fn the_gradient_of_a_broken_symmetry_solution_is_the_slope_of_its_energy() {
    // H₂ stretched to 1.6 Å. The unrestricted method puts the two electrons
    // on different atoms, so ⟨S²⟩ is not zero.
    let hydrogen = [
        (Element::Hydrogen, [0.0, 0.0, 0.0]),
        (Element::Hydrogen, [1.55, 0.3, -0.25]),
    ];
    let options = HfOptions {
        method: MethodChoice::Unrestricted,
        ..HfOptions::default()
    };
    let found = solve(system_of(&hydrogen), &options);
    assert!(found.spin_squared() > 0.5, "{}", found.spin_squared());
    assert_matches_differences("stretched H2", &found, &options);
}

#[test]
fn the_gradient_has_no_net_force_and_no_net_torque() {
    // The energy does not change if the molecule moves or turns as a whole.
    // The analytic gradient gets the derivative about one centre of each
    // integral from the other centres, so the zero sum is exact. The zero
    // torque is not: it tests the derivatives.
    let cases = [
        ("water", &WATER, IncludedBasis::Pople631gStar),
        ("NH2", &AMINO, IncludedBasis::CcPvdz),
    ];
    for (name, atoms, basis) in cases {
        let options = HfOptions {
            basis: basis.into(),
            ..HfOptions::default()
        };
        let found = solve(system_of(atoms), &options);
        let gradient = found.gradient();
        let force = gradient.iter().fold(Vec3::ZERO, |sum, &term| sum + term);
        assert!(force.length() < 1e-10, "{name}: {force:?}");
        let torque = found
            .system()
            .nuclei()
            .iter()
            .zip(&gradient)
            .map(|(nucleus, &slope)| Vec3::from(nucleus.at_bohr).cross(slope))
            .fold(Vec3::ZERO, |sum, term| sum + term);
        println!("{name}: the net torque is {:e}", torque.length());
        assert!(torque.length() < 1e-7, "{name}: {torque:?}");
        assert!(gradient.iter().any(|vector| vector.length() > 1e-3));
    }
}
