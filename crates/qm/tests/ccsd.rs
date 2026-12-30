//! Tests that compare the CCSD and CCSD(T) correlation energies with those
//! of PySCF.

use std::time::Instant;

use mm_core::{Atom, Element, Hydrogens, Molecule, MoleculeBuilder};
use mm_qm::{
    BasisSet, BasisTable, Calculation, CalculationError, CcLimits, CcOptions, Core, Correlation,
    GaussianIntegrals, HfOptions, Integrals, MethodChoice, Multiplicity, ScfLimits, Sto3g, System,
    Triples, calculate,
};
use mm_space::{AllAtom, Conformer, Point3, Positions};

/// The coupled-cluster results of PySCF for one choice of the core: the
/// number of frozen orbitals of each spin, the MP2 and CCSD correlation
/// energies, and the energy of the triples correction.
struct Expected {
    frozen: usize,
    mp2: f64,
    ccsd: f64,
    triples: f64,
}

/// One molecule of `tests/data/ccsd_reference.txt`.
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
        let ["ccsd", frozen, mp2, ccsd, triples] = fields[..] else {
            panic!("not a CCSD line: {fields:?}")
        };
        Expected {
            frozen: frozen.parse().unwrap(),
            mp2: number(mp2),
            ccsd: number(ccsd),
            triples: number(triples),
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

/// Asserts that the coupled-cluster energies of each molecule of
/// `references` in `basis` agree with the results of PySCF within 10⁻⁷
/// hartree. Skips a singlet with more than `largest.0` basis functions, and
/// a molecule of another multiplicity with more than `largest.1`: the
/// spin-orbital form of the equations for the unrestricted method takes
/// much more time. Returns the number of molecules that it compared.
fn assert_matches_pyscf(
    references: &[Reference],
    basis: &impl BasisSet,
    largest: (usize, usize),
) -> usize {
    let mut compared = 0;
    for reference in references {
        let name = &reference.smiles;
        let conformer = Conformer::new(&reference.molecule, &reference.positions).unwrap();
        let system = System::new(AllAtom::new(conformer).unwrap())
            .unwrap()
            .with_multiplicity(reference.multiplicity)
            .unwrap();
        // The amplitudes use the orbitals, which need a smaller residual
        // than the default to agree with PySCF.
        let limits = ScfLimits {
            residual: 1e-9,
            ..ScfLimits::default()
        };
        let calculation =
            Calculation::with(system, |system| GaussianIntegrals::new(system, basis)).unwrap();
        let largest = match reference.multiplicity.get() {
            1 => largest.0,
            _ => largest.1,
        };
        if calculation.integrals().size() > largest {
            continue;
        }
        compared += 1;
        let found = calculation.with_limits(limits).run().unwrap().hartree_fock;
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
            let options = CcOptions {
                core,
                triples: Triples::Perturbative,
                limits: CcLimits {
                    energy: 1e-10,
                    residual: 1e-8,
                    ..CcLimits::default()
                },
            };
            let start = Instant::now();
            let cluster = found.coupled_cluster(&options).unwrap();
            println!(
                "{name} {core:?}: {:?}, {} rounds, {} and {}, T1 {}",
                start.elapsed(),
                cluster.rounds,
                cluster.correlation(),
                expected.ccsd + expected.triples,
                cluster.t1_diagnostic
            );
            assert_eq!(cluster.frozen, expected.frozen, "{name} {core:?}");
            for (what, value, expected) in [
                ("MP2", cluster.mp2, expected.mp2),
                ("CCSD", cluster.ccsd, expected.ccsd),
                ("triples", cluster.triples.unwrap(), expected.triples),
            ] {
                assert!(
                    (value - expected).abs() < 1e-7,
                    "{name} {core:?} {what}: {value} and {expected}"
                );
            }
        }
    }
    compared
}

#[test]
fn every_reference_matches_pyscf_in_sto_3g() {
    // 23 closed-shell molecules and 11 open-shell molecules.
    let references = references_in(include_str!("data/ccsd_reference.txt"));
    assert_eq!(references.len(), 34);
    assert_eq!(
        assert_matches_pyscf(&references, &Sto3g, (usize::MAX, usize::MAX)),
        34
    );
}

#[test]
fn the_small_references_match_pyscf_in_6_31g_star() {
    let references = references_in(include_str!("data/ccsd_reference_6-31g_star.txt"));
    assert_eq!(references.len(), 34);
    let compared = assert_matches_pyscf(&references, &BasisTable::pople_6_31g_star(), (70, 24));
    println!("{compared} molecules");
}

#[test]
fn the_small_references_match_pyscf_in_cc_pvdz() {
    // Spherical functions.
    let references = references_in(include_str!("data/ccsd_reference_cc-pvdz.txt"));
    assert_eq!(references.len(), 34);
    let compared = assert_matches_pyscf(&references, &BasisTable::cc_pvdz(), (70, 24));
    println!("{compared} molecules");
}

/// Returns the system of the molecule `smiles` of `references`.
fn system_of(references: &[Reference], smiles: &str) -> System {
    let reference = references.iter().find(|r| r.smiles == smiles).unwrap();
    let conformer = Conformer::new(&reference.molecule, &reference.positions).unwrap();
    System::new(AllAtom::new(conformer).unwrap())
        .unwrap()
        .with_multiplicity(reference.multiplicity)
        .unwrap()
}

#[test]
fn a_calculation_with_the_coupled_cluster_option_adds_its_energy() {
    let references = references_in(include_str!("data/ccsd_reference.txt"));
    let options = |triples| HfOptions {
        correlation: Correlation::CoupledCluster(CcOptions {
            triples,
            ..CcOptions::default()
        }),
        ..HfOptions::default()
    };
    let water = || system_of(&references, "O");
    let with = calculate(water(), &options(Triples::Perturbative)).unwrap();
    let cluster = with.correlation.coupled_cluster().unwrap();
    let triples = cluster.triples.unwrap();
    assert!(triples < 0.0);
    assert_eq!(cluster.correlation(), cluster.ccsd + triples);
    assert_eq!(
        with.energy(),
        with.hartree_fock.energy + cluster.correlation()
    );

    let without = calculate(water(), &options(Triples::None)).unwrap();
    let cluster = without.correlation.coupled_cluster().unwrap();
    assert_eq!(cluster.triples, None);
    assert_eq!(without.energy(), without.hartree_fock.energy + cluster.ccsd);
}

#[test]
fn amplitudes_that_do_not_converge_are_an_error_with_the_last_result() {
    let references = references_in(include_str!("data/ccsd_reference.txt"));
    let options = HfOptions {
        correlation: Correlation::CoupledCluster(CcOptions {
            limits: CcLimits {
                rounds: 2,
                ..CcLimits::default()
            },
            ..CcOptions::default()
        }),
        ..HfOptions::default()
    };
    let error = calculate(system_of(&references, "O"), &options).unwrap_err();
    let CalculationError::ClusterNotConverged {
        hartree_fock,
        source,
    } = error
    else {
        panic!("{error}")
    };
    assert!((hartree_fock.energy - -74.96).abs() < 0.01);
    assert_eq!(source.last.rounds, 2);
    assert_eq!(source.last.triples, None);
    assert!(source.last.ccsd < source.last.mp2);
}

#[test]
fn a_molecule_with_no_empty_orbital_has_no_correlation_energy() {
    // Helium in STO-3G has one orbital, which is occupied.
    let references = references_in(include_str!("data/ccsd_reference.txt"));
    let found = calculate(system_of(&references, "[He]"), &HfOptions::default()).unwrap();
    let cluster = found
        .hartree_fock
        .coupled_cluster(&CcOptions::default())
        .unwrap();
    assert_eq!((cluster.ccsd, cluster.triples), (0.0, Some(0.0)));
    assert_eq!(cluster.rounds, 0);
}

#[test]
fn the_two_forms_of_the_equations_agree_for_a_singlet() {
    // The restricted result uses the closed-shell form. The unrestricted
    // result of water has the same orbitals, because the restricted result
    // is stable, and it uses the spin-orbital form.
    let references = references_in(include_str!("data/ccsd_reference.txt"));
    let cluster = |method| {
        let options = HfOptions {
            method,
            correlation: Correlation::CoupledCluster(CcOptions::default()),
            ..HfOptions::default()
        };
        let found = calculate(system_of(&references, "O"), &options).unwrap();
        assert_eq!(
            found.hartree_fock.method(),
            method.method(Multiplicity::SINGLET)
        );
        let cluster = *found.correlation.coupled_cluster().unwrap();
        (found.hartree_fock.energy, cluster)
    };
    let (restricted, closed) = cluster(MethodChoice::Automatic);
    let (unrestricted, spin) = cluster(MethodChoice::Unrestricted);
    for (what, one, other) in [
        ("Hartree–Fock", restricted, unrestricted),
        ("MP2", closed.mp2, spin.mp2),
        ("CCSD", closed.ccsd, spin.ccsd),
        ("triples", closed.triples.unwrap(), spin.triples.unwrap()),
        ("T1", closed.t1_diagnostic, spin.t1_diagnostic),
    ] {
        assert!((one - other).abs() < 1e-7, "{what}: {one} and {other}");
    }
}
