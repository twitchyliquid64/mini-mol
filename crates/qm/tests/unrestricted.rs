//! Tests that compare the unrestricted Hartree–Fock results with those of
//! PySCF.

use std::time::Instant;

use mm_core::{Atom, Element, Hydrogens, Molecule, MoleculeBuilder};
use mm_qm::{
    BOHR, BasisSet, BasisTable, DEBYE, GaussianIntegrals, HartreeFock, Limits, Method,
    Multiplicity, Spin, Sto3g, System, hartree_fock_with,
};
use mm_space::{AllAtom, Conformer, Point3, Positions, Vec3};

/// One molecule of `tests/data/uhf_reference.txt`. The fields other than
/// the molecule and its positions are the results from PySCF.
struct Reference {
    smiles: String,
    multiplicity: Multiplicity,
    molecule: Molecule,
    positions: Positions,
    energy: f64,
    nuclear_repulsion: f64,
    /// The dipole moment about the origin, in debye.
    dipole: Vec3,
    /// The electrostatic potential at the probe point, in hartree per
    /// elementary charge.
    potential: f64,
    spin_squared: f64,
    charges: Vec<f64>,
    spins: Vec<f64>,
    alpha: Vec<f64>,
    beta: Vec<f64>,
    /// The density and the spin density at the probe point, in electrons
    /// per cubic bohr.
    density: f64,
    spin_density: f64,
}

impl Reference {
    fn solve_in(&self, basis: &impl BasisSet) -> HartreeFock {
        let conformer = Conformer::new(&self.molecule, &self.positions).unwrap();
        let system = System::new(AllAtom::new(conformer).unwrap())
            .unwrap()
            .with_multiplicity(self.multiplicity)
            .unwrap();
        let integrals = GaussianIntegrals::new(&system, basis).unwrap();
        // The orbital energies of the unrestricted method need a smaller
        // residual than the default to agree with PySCF within 10⁻⁵. The
        // energy agrees with the default limits. The result of O₂ in STO-3G
        // after its instability needs more than the default number of
        // iterations to reach this residual.
        let limits = Limits {
            residual: 1e-9,
            rounds: 300,
            ..Limits::default()
        };
        hartree_fock_with(system, integrals, limits).unwrap()
    }

    /// Returns the point at which PySCF calculated the potential and the
    /// densities.
    fn probe(&self) -> Point3 {
        self.positions.as_slice()[0] + Vec3::new(2.5, -1.5, 1.0) * BOHR
    }
}

fn references_in(text: &str) -> Vec<Reference> {
    let number = |text: &str| text.parse::<f64>().unwrap();
    let numbers = |text: &str| text.split_whitespace().map(number).collect::<Vec<f64>>();
    let mut all = Vec::new();
    let mut lines = text.lines();
    while let Some(header) = lines.next() {
        let fields: Vec<&str> = header.split_whitespace().collect();
        let [
            "molecule",
            smiles,
            atoms,
            multiplicity,
            energy,
            repulsion,
            dx,
            dy,
            dz,
            potential,
            spin_squared,
        ] = fields[..]
        else {
            panic!("not a molecule: {header}")
        };
        let mut builder = MoleculeBuilder::new();
        let (mut points, mut charges, mut spins) = (Vec::new(), Vec::new(), Vec::new());
        for _ in 0..atoms.parse().unwrap() {
            let fields: Vec<&str> = lines.next().unwrap().split_whitespace().collect();
            let ["atom", symbol, charge, x, y, z, mulliken, spin] = fields[..] else {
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
            spins.push(number(spin));
        }
        let alpha = lines.next().unwrap().strip_prefix("alpha ").unwrap();
        let beta = lines.next().unwrap().strip_prefix("beta ").unwrap();
        let densities = numbers(lines.next().unwrap().strip_prefix("density ").unwrap());
        all.push(Reference {
            smiles: smiles.to_owned(),
            multiplicity: Multiplicity::new(multiplicity.parse().unwrap()).unwrap(),
            molecule: builder.build(Hydrogens::AsStated).unwrap(),
            positions: Positions::from_points(points).unwrap(),
            energy: number(energy),
            nuclear_repulsion: number(repulsion),
            dipole: Vec3::new(number(dx), number(dy), number(dz)),
            potential: number(potential),
            spin_squared: number(spin_squared),
            charges,
            spins,
            alpha: numbers(alpha),
            beta: numbers(beta),
            density: densities[0],
            spin_density: densities[1],
        });
    }
    all
}

/// Asserts that the results for every molecule of `references` in `basis`
/// agree with the results of PySCF. The values at the probe point are not
/// compared for the molecules of `soft`.
fn assert_matches_pyscf(references: &[Reference], basis: &impl BasisSet, soft: &[&str]) {
    for reference in references {
        let name = &reference.smiles;
        let start = Instant::now();
        let found = reference.solve_in(basis);
        println!(
            "{name}: {} rounds, {:?}, energy {} and {}",
            found.rounds,
            start.elapsed(),
            found.energy,
            reference.energy
        );
        assert!(found.converged, "{name}");
        assert_eq!(found.method(), Method::Unrestricted, "{name}");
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
        for (spin, theirs) in [
            (Spin::Alpha, &reference.alpha),
            (Spin::Beta, &reference.beta),
        ] {
            let ours = &found.orbitals(spin).energies;
            assert_eq!(ours.len(), theirs.len());
            for (ours, theirs) in ours.iter().zip(theirs) {
                assert!(
                    close(*ours, *theirs, 1e-5),
                    "{name} {spin:?}: {ours} and not {theirs}"
                );
            }
        }
        let pairs = [
            (found.mulliken_charges(), &reference.charges),
            (found.mulliken_spins(), &reference.spins),
        ];
        for (ours, theirs) in pairs {
            for (ours, theirs) in ours.values().iter().zip(theirs) {
                assert!(
                    close(*ours, *theirs, 1e-5),
                    "{name}: {ours} and not {theirs}"
                );
            }
        }
        let spin_squared = found.spin_squared();
        assert!(
            close(spin_squared, reference.spin_squared, 1e-6),
            "{name}: ⟨S²⟩ {spin_squared} and not {}",
            reference.spin_squared
        );
        let dipole = found.dipole_about(Point3::ORIGIN) * DEBYE;
        assert!(
            (dipole - reference.dipole).length() < 1e-4,
            "{name}: {dipole:?} and not {:?}",
            reference.dipole
        );
        if soft.contains(&name.as_str()) {
            continue;
        }
        let probe = reference.probe();
        let values = [
            (found.potential_at(probe), reference.potential),
            (found.density_at(probe), reference.density),
            (found.spin_density_at(probe), reference.spin_density),
        ];
        for (ours, theirs) in values {
            assert!(close(ours, theirs, 1e-6), "{name}: {ours} and not {theirs}");
        }
    }
}

#[test]
fn every_open_shell_reference_matches_pyscf() {
    let references = references_in(include_str!("data/uhf_reference.txt"));
    assert_eq!(references.len(), 11);
    // The lowest state of O₂ in STO-3G breaks the symmetry of the two spins.
    // A rotation of that state about the bond changes the energy by almost
    // nothing. Therefore the density at a point depends on the residual at
    // which the iteration stops, by more than 10⁻⁴.
    assert_matches_pyscf(&references, &Sto3g, &["O=O"]);
}

#[test]
fn every_open_shell_reference_matches_pyscf_in_6_31g_star() {
    let references = references_in(include_str!("data/uhf_reference_6-31g_star.txt"));
    assert_eq!(references.len(), 11);
    assert_matches_pyscf(&references, &BasisTable::pople_6_31g_star(), &[]);
}

#[test]
fn every_open_shell_reference_matches_pyscf_in_cc_pvdz() {
    // Spherical functions and the unrestricted method together.
    let references = references_in(include_str!("data/uhf_reference_cc-pvdz.txt"));
    assert_eq!(references.len(), 11);
    assert_matches_pyscf(&references, &BasisTable::cc_pvdz(), &[]);
}

/// Returns the result for one atom of `element` with `charge` at the origin,
/// in STO-3G, with the lowest multiplicity.
fn atom(element: Element, charge: i8) -> HartreeFock {
    let mut builder = MoleculeBuilder::new();
    builder.add_atom(Atom {
        kind: element.into(),
        charge,
        isotope: None,
        hydrogens: Some(0),
    });
    let molecule = builder.build(Hydrogens::AsStated).unwrap();
    let positions = Positions::from_points([Point3::ORIGIN]).unwrap();
    let conformer = Conformer::new(&molecule, &positions).unwrap();
    let system = System::new(AllAtom::new(conformer).unwrap()).unwrap();
    let integrals = GaussianIntegrals::new(&system, &Sto3g).unwrap();
    hartree_fock_with(system, integrals, Limits::default()).unwrap()
}

#[test]
fn a_hydrogen_atom_has_one_unpaired_electron() {
    let hydrogen = atom(Element::Hydrogen, 0);
    assert_eq!(hydrogen.system().multiplicity(), Multiplicity::DOUBLET);
    assert_eq!(hydrogen.method(), Method::Unrestricted);
    // The energy of the one basis function of STO-3G, from PySCF.
    assert!((hydrogen.energy - -0.4665818495572752).abs() < 1e-8);
    assert!((hydrogen.spin_squared() - 0.75).abs() < 1e-12);
    // The one electron has alpha spin, so the spin density is the density.
    let point = Point3::new(0.3, -0.2, 0.1);
    assert!((hydrogen.spin_density_at(point) - hydrogen.density_at(point)).abs() < 1e-12);
    let beta = hydrogen.orbitals(Spin::Beta);
    assert_eq!((beta.occupied, beta.energies.len()), (0, 1));
}

#[test]
fn the_spin_populations_sum_to_the_number_of_unpaired_electrons() {
    // The default multiplicity is the lowest. For nitrogen and O⁺ it is a
    // doublet, not the quartet of the ground state.
    for (element, charge, unpaired) in [
        (Element::Lithium, 0, 1.0),
        (Element::Nitrogen, 0, 1.0),
        (Element::Oxygen, 1, 1.0),
        (Element::Carbon, 0, 0.0),
    ] {
        let found = atom(element, charge);
        let spins: f64 = found.mulliken_spins().values().iter().sum();
        assert!((spins - unpaired).abs() < 1e-9, "{element:?}: {spins}");
        let charges: f64 = found.mulliken_charges().values().iter().sum();
        assert!((charges - f64::from(charge)).abs() < 1e-9);
    }
}

/// Returns the result for H₂ with the two atoms `distance` ångströms apart,
/// as a singlet with the singlet method `method`, in `basis`.
fn hydrogen_molecule(distance: f64, basis: &impl BasisSet, method: Method) -> HartreeFock {
    diatomic([Element::Hydrogen; 2], distance, basis, method)
}

/// Returns the result for the molecule of two atoms of `elements`
/// `distance` ångströms apart, as a singlet with the singlet method
/// `method`, in `basis`.
fn diatomic(
    elements: [Element; 2],
    distance: f64,
    basis: &impl BasisSet,
    method: Method,
) -> HartreeFock {
    diatomic_within(elements, distance, basis, method, Limits::default())
}

/// Returns the result of [`diatomic`] with the limits `limits`.
fn diatomic_within(
    elements: [Element; 2],
    distance: f64,
    basis: &impl BasisSet,
    method: Method,
    limits: Limits,
) -> HartreeFock {
    let mut builder = MoleculeBuilder::new();
    for element in elements {
        builder.add_atom(Atom {
            hydrogens: Some(0),
            ..Atom::new(element)
        });
    }
    let molecule = builder.build(Hydrogens::AsStated).unwrap();
    let points = [Point3::ORIGIN, Point3::new(distance, 0.0, 0.0)];
    let positions = Positions::from_points(points).unwrap();
    let conformer = Conformer::new(&molecule, &positions).unwrap();
    let system = System::new(AllAtom::new(conformer).unwrap())
        .unwrap()
        .with_singlet_method(method);
    let integrals = GaussianIntegrals::new(&system, basis).unwrap();
    hartree_fock_with(system, integrals, limits).unwrap()
}

/// The distance between the atoms of H₂ in ångströms, and the energy and
/// ⟨S²⟩ of the unrestricted singlet in PySCF 2.15.0. PySCF started from
/// the HOMO and the LUMO of the restricted result mixed in equal parts, and
/// its stability analysis found no lower solution.
const STRETCHED_HYDROGEN_STO_3G: [(f64, f64, f64); 5] = [
    (0.74, -1.116759307396, 0.0),
    (1.2, -1.006372511865, 0.146999),
    (1.5, -0.957706793406, 0.694894),
    (2.0, -0.937212833097, 0.945862),
    (5.0, -0.933163722005, 1.0),
];

#[test]
fn the_unrestricted_singlet_of_stretched_hydrogen_matches_pyscf() {
    for (distance, energy, spin_squared) in STRETCHED_HYDROGEN_STO_3G {
        let found = hydrogen_molecule(distance, &Sto3g, Method::Unrestricted);
        assert!(found.converged, "{distance}");
        assert_eq!(found.method(), Method::Unrestricted);
        assert!(
            (found.energy - energy).abs() < 1e-7,
            "{distance}: {} and not {energy}",
            found.energy
        );
        assert!(
            (found.spin_squared() - spin_squared).abs() < 1e-4,
            "{distance}: {} and not {spin_squared}",
            found.spin_squared()
        );
    }
}

#[test]
fn the_unrestricted_singlet_of_hydrogen_separates_into_two_atoms() {
    // At 5 Å, the energy is that of two hydrogen atoms, and each atom has
    // one unpaired electron of opposite spin.
    let found = hydrogen_molecule(5.0, &Sto3g, Method::Unrestricted);
    let atom = atom(Element::Hydrogen, 0);
    assert!((found.energy - 2.0 * atom.energy).abs() < 1e-6);
    let spins = found.mulliken_spins();
    let [first, second] = spins.values() else {
        panic!()
    };
    assert!((first.abs() - 1.0).abs() < 1e-3 && (first + second).abs() < 1e-9);
    // The restricted energy at the same distance is far too high.
    let restricted = hydrogen_molecule(5.0, &Sto3g, Method::Restricted);
    assert!(restricted.energy > found.energy + 0.3);
}

#[test]
fn the_unrestricted_singlet_near_equilibrium_is_the_restricted_result() {
    let basis = BasisTable::cc_pvdz();
    let unrestricted = hydrogen_molecule(0.74, &basis, Method::Unrestricted);
    let restricted = hydrogen_molecule(0.74, &basis, Method::Restricted);
    assert_eq!(restricted.method(), Method::Restricted);
    assert!((unrestricted.energy - restricted.energy).abs() < 1e-9);
    assert!(unrestricted.spin_squared().abs() < 1e-6);
}

#[test]
fn the_stability_analysis_finds_the_lowest_state_of_stretched_hydrogen_fluoride() {
    // The HOMO of the restricted result is a lone pair of the fluorine, so
    // the start with the HOMO and the LUMO mixed does not separate the
    // electrons of the bond. PySCF 2.15.0 found the energy with its
    // stability analysis, which found no lower solution.
    let found = diatomic(
        [Element::Fluorine, Element::Hydrogen],
        2.5,
        &Sto3g,
        Method::Unrestricted,
    );
    assert!(found.converged);
    assert!(
        (found.energy - -98.453487510066).abs() < 1e-7,
        "{}",
        found.energy
    );
    assert!((found.spin_squared() - 0.995576).abs() < 1e-4);
}

#[test]
fn no_instabilities_turns_off_the_stability_analysis() {
    let limits = Limits {
        instabilities: 0,
        ..Limits::default()
    };
    let elements = [Element::Fluorine, Element::Hydrogen];
    let without = diatomic_within(elements, 2.5, &Sto3g, Method::Unrestricted, limits);
    let with = diatomic(elements, 2.5, &Sto3g, Method::Unrestricted);
    assert!(without.converged);
    assert!(without.energy > with.energy + 0.1);
}
