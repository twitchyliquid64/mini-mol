//! Measures the time of MP2, CCSD and CCSD(T) for water, ethanol and
//! benzene, with the frozen core.
//!
//! ```sh
//! cargo run --release -p mm-qm --example coupled_cluster_time
//! ```
//!
//! The output is one line for each molecule and basis set: the number of
//! basis functions, the time of the Hartree–Fock calculation, the time of
//! the two-electron integrals over the basis functions, and the times of
//! MP2, of CCSD and of CCSD(T). Each time of a correlation method includes
//! the time of the two-electron integrals, because each method calculates
//! them again. The last three values are the correlation energies of the
//! three methods in hartree.

use std::time::Instant;

use mm_core::{Atom, Element, Hydrogens, MoleculeBuilder};
use mm_qm::{Calculation, CcOptions, Core, HfOptions, IncludedBasis, Integrals, System, Triples};
use mm_space::{AllAtom, Conformer, Point3, Positions};

/// An element and a position in ångströms.
type Placed = (Element, [f64; 3]);

const WATER: [Placed; 3] = [
    (Element::Oxygen, [0.0, 0.0, 0.0]),
    (Element::Hydrogen, [0.97, 0.05, -0.02]),
    (Element::Hydrogen, [-0.27, 0.91, 0.04]),
];

/// Ethanol with standard bond lengths and angles.
const ETHANOL: [Placed; 9] = [
    (Element::Carbon, [1.1879, -0.3829, 0.0]),
    (Element::Carbon, [0.0, 0.5526, 0.0]),
    (Element::Oxygen, [-1.1867, -0.2472, 0.0]),
    (Element::Hydrogen, [-1.9237, 0.385, 0.0]),
    (Element::Hydrogen, [2.0985, 0.2306, 0.0]),
    (Element::Hydrogen, [1.1184, -1.0093, 0.8869]),
    (Element::Hydrogen, [1.1184, -1.0093, -0.8869]),
    (Element::Hydrogen, [0.0, 1.1812, 0.884]),
    (Element::Hydrogen, [0.0, 1.1812, -0.884]),
];

/// Returns benzene: a regular hexagon with C–C bonds of 1.39 Å and C–H
/// bonds of 1.09 Å.
fn benzene() -> Vec<Placed> {
    [(Element::Carbon, 1.39), (Element::Hydrogen, 2.48)]
        .into_iter()
        .flat_map(|(element, radius)| {
            (0..6).map(move |k| {
                let angle = f64::from(k) * std::f64::consts::FRAC_PI_3;
                (element, [radius * angle.cos(), radius * angle.sin(), 0.0])
            })
        })
        .collect()
}

/// Returns the system of `atoms`, with no bonds.
fn system_of(atoms: &[Placed]) -> System {
    let mut builder = MoleculeBuilder::new();
    for &(element, _) in atoms {
        builder.add_atom(Atom {
            hydrogens: Some(0),
            ..Atom::new(element)
        });
    }
    let molecule = builder
        .build(Hydrogens::AsStated)
        .expect("the atoms have no bonds");
    let points = atoms.iter().map(|&(_, [x, y, z])| Point3::new(x, y, z));
    let positions = Positions::from_points(points).expect("the positions are finite");
    let conformer = Conformer::new(&molecule, &positions).expect("one position for each atom");
    System::new(AllAtom::new(conformer).expect("every hydrogen is an atom"))
        .expect("the atoms are apart")
}

/// Returns the result of `run` and its time in seconds.
fn timed<T>(run: impl FnOnce() -> T) -> (T, f64) {
    let start = Instant::now();
    let result = run();
    (result, start.elapsed().as_secs_f64())
}

fn main() {
    let molecules = [
        ("water", WATER.to_vec()),
        ("ethanol", ETHANOL.to_vec()),
        ("benzene", benzene()),
    ];
    println!("molecule basis functions hf integrals mp2 ccsd ccsd(t) e(mp2) e(ccsd) e(ccsd(t))");
    for (name, atoms) in &molecules {
        for basis in [IncludedBasis::Pople631gStar, IncludedBasis::CcPvdz] {
            let options = HfOptions {
                basis: basis.into(),
                ..HfOptions::default()
            };
            let calculation = Calculation::new(system_of(atoms), &options)
                .expect("the basis set covers the elements");
            let functions = calculation.integrals().size();
            let (found, scf) = timed(|| calculation.run().expect("the SCF converges"));
            let found = found.hartree_fock;
            let (_, integrals) = timed(|| found.integrals().repulsion());
            let (mp2, mp2_time) = timed(|| found.mp2(Core::Frozen));
            let cluster = |triples| {
                let options = CcOptions {
                    triples,
                    ..CcOptions::default()
                };
                timed(|| {
                    found
                        .coupled_cluster(&options)
                        .expect("the amplitudes converge")
                })
            };
            let (ccsd, ccsd_time) = cluster(Triples::None);
            let (with_triples, triples_time) = cluster(Triples::Perturbative);
            println!(
                "{name} {basis:?} {functions} {scf:.2} s {integrals:.2} s {mp2_time:.2} s \
                 {ccsd_time:.2} s {triples_time:.2} s {:.6} {:.6} {:.6}",
                mp2.correlation,
                ccsd.correlation(),
                with_triples.correlation()
            );
        }
    }
}
