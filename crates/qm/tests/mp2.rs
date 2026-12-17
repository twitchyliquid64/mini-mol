//! Tests that compare the MP2 correlation energies with those of PySCF.

use std::time::Instant;

use mm_core::{Atom, Element, Hydrogens, Molecule, MoleculeBuilder};
use mm_qm::{
    BasisSet, BasisTable, Core, GaussianIntegrals, Limits, Multiplicity, Sto3g, System,
    hartree_fock_with,
};
use mm_space::{AllAtom, Conformer, Point3, Positions};

/// The MP2 results of PySCF for one choice of the core: the number of
/// frozen orbitals of each spin, the correlation energy, and its
/// same-spin and opposite-spin parts.
struct Expected {
    frozen: usize,
    correlation: f64,
    same_spin: f64,
    opposite_spin: f64,
}

/// One molecule of `tests/data/mp2_reference.txt`.
struct Reference {
    smiles: String,
    multiplicity: Multiplicity,
    molecule: Molecule,
    positions: Positions,
    energy: f64,
    all: Expected,
    frozen: Expected,
}

fn references_in(text: &str) -> Vec<Reference> {
    let number = |text: &str| text.parse::<f64>().unwrap();
    let mut all = Vec::new();
    let mut lines = text.lines();
    let expected = |lines: &mut std::str::Lines| {
        let fields: Vec<&str> = lines.next().unwrap().split_whitespace().collect();
        let ["mp2", frozen, correlation, same, opposite] = fields[..] else {
            panic!("not an MP2 line: {fields:?}")
        };
        Expected {
            frozen: frozen.parse().unwrap(),
            correlation: number(correlation),
            same_spin: number(same),
            opposite_spin: number(opposite),
        }
    };
    while let Some(header) = lines.next() {
        let fields: Vec<&str> = header.split_whitespace().collect();
        let ["molecule", smiles, atoms, multiplicity, energy] = fields[..] else {
            panic!("not a molecule: {header}")
        };
        let mut builder = MoleculeBuilder::new();
        let mut points = Vec::new();
        for _ in 0..atoms.parse().unwrap() {
            let fields: Vec<&str> = lines.next().unwrap().split_whitespace().collect();
            let ["atom", symbol, charge, x, y, z] = fields[..] else {
                panic!("not an atom")
            };
            builder.add_atom(Atom {
                kind: Element::from_symbol(symbol).unwrap().into(),
                charge: charge.parse().unwrap(),
                isotope: None,
                hydrogens: Some(0),
            });
            points.push(Point3::new(number(x), number(y), number(z)));
        }
        all.push(Reference {
            smiles: smiles.to_owned(),
            multiplicity: Multiplicity::new(multiplicity.parse().unwrap()).unwrap(),
            molecule: builder.build(Hydrogens::AsStated).unwrap(),
            positions: Positions::from_points(points).unwrap(),
            energy: number(energy),
            all: expected(&mut lines),
            frozen: expected(&mut lines),
        });
    }
    all
}

/// Asserts that the MP2 energies of every molecule of `references` in
/// `basis` agree with the results of PySCF within 10⁻⁷ hartree.
fn assert_matches_pyscf(references: &[Reference], basis: &impl BasisSet) {
    for reference in references {
        let name = &reference.smiles;
        let conformer = Conformer::new(&reference.molecule, &reference.positions).unwrap();
        let system = System::new(AllAtom::new(conformer).unwrap())
            .unwrap()
            .with_multiplicity(reference.multiplicity)
            .unwrap();
        let integrals = GaussianIntegrals::new(&system, basis).unwrap();
        // MP2 uses the orbitals, which need a smaller residual than the
        // default to agree with PySCF. The result of O₂ in STO-3G after its
        // instability needs more than the default number of iterations to
        // reach this residual.
        let limits = Limits {
            residual: 1e-9,
            rounds: 300,
            ..Limits::default()
        };
        let found = hartree_fock_with(system, integrals, limits).unwrap();
        assert!(found.converged, "{name}");
        assert!(
            (found.energy - reference.energy).abs() < 1e-7,
            "{name}: Hartree–Fock {} and {}",
            found.energy,
            reference.energy
        );
        for (core, expected) in [
            (Core::All, &reference.all),
            (Core::Frozen, &reference.frozen),
        ] {
            let start = Instant::now();
            let mp2 = found.mp2(core);
            println!(
                "{name} {core:?}: {:?}, {} and {}",
                start.elapsed(),
                mp2.correlation,
                expected.correlation
            );
            assert_eq!(mp2.frozen, expected.frozen, "{name} {core:?}");
            for (what, value, expected) in [
                ("correlation", mp2.correlation, expected.correlation),
                ("same spin", mp2.same_spin, expected.same_spin),
                ("opposite spin", mp2.opposite_spin, expected.opposite_spin),
            ] {
                assert!(
                    (value - expected).abs() < 1e-7,
                    "{name} {core:?} {what}: {value} and {expected}"
                );
            }
        }
    }
}

#[test]
fn every_reference_matches_pyscf_in_sto_3g() {
    // 23 closed-shell molecules and 11 open-shell molecules.
    let references = references_in(include_str!("data/mp2_reference.txt"));
    assert_eq!(references.len(), 34);
    assert_matches_pyscf(&references, &Sto3g);
}

#[test]
fn every_reference_matches_pyscf_in_6_31g_star() {
    let references = references_in(include_str!("data/mp2_reference_6-31g_star.txt"));
    assert_eq!(references.len(), 34);
    assert_matches_pyscf(&references, &BasisTable::pople_6_31g_star());
}

#[test]
fn every_reference_matches_pyscf_in_cc_pvdz() {
    // Spherical functions.
    let references = references_in(include_str!("data/mp2_reference_cc-pvdz.txt"));
    assert_eq!(references.len(), 34);
    assert_matches_pyscf(&references, &BasisTable::cc_pvdz());
}
