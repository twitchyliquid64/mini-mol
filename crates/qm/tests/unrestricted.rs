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
            .with_multiplicity(self.multiplicity);
        let integrals = GaussianIntegrals::new(&system, basis).unwrap();
        // The orbital energies of the unrestricted method need a smaller
        // residual than the default to agree with PySCF within 10⁻⁵. The
        // energy agrees with the default limits.
        let limits = Limits {
            residual: 1e-9,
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
                element: Element::from_symbol(symbol).unwrap(),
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
/// agree with the results of PySCF.
fn assert_matches_pyscf(references: &[Reference], basis: &impl BasisSet) {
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
    assert_matches_pyscf(&references, &Sto3g);
}

#[test]
fn every_open_shell_reference_matches_pyscf_in_6_31g_star() {
    let references = references_in(include_str!("data/uhf_reference_6-31g_star.txt"));
    assert_eq!(references.len(), 11);
    assert_matches_pyscf(&references, &BasisTable::pople_6_31g_star());
}

#[test]
fn every_open_shell_reference_matches_pyscf_in_cc_pvdz() {
    // Spherical functions and the unrestricted method together. SiH₃ and
    // PH₂ take half of the time, and the other basis sets test silicon and
    // phosphorus.
    let mut references = references_in(include_str!("data/uhf_reference_cc-pvdz.txt"));
    assert_eq!(references.len(), 11);
    references.retain(|reference| !["[SiH3]", "[PH2]"].contains(&reference.smiles.as_str()));
    assert_matches_pyscf(&references, &BasisTable::cc_pvdz());
}

/// Returns the result for one atom of `element` with `charge` at the origin,
/// in STO-3G, with the lowest multiplicity.
fn atom(element: Element, charge: i8) -> HartreeFock {
    let mut builder = MoleculeBuilder::new();
    builder.add_atom(Atom {
        element,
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
