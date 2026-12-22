//! Measures the time of the analytic gradient against the time of the
//! calculation of the energy, for water, ethanol and benzene in STO-3G and
//! 6-31G*.
//!
//! ```sh
//! cargo run --release -p mm-qm --example gradient_time
//! ```
//!
//! The output is one line for each molecule and basis set: the number of
//! basis functions, the time of the energy, the time of the gradient, and
//! the gradient time divided by the energy time. Each time is the shortest
//! of three runs. The energy is one complete calculation: the integrals
//! and the SCF iteration. The two-electron integrals and the gradient run
//! on all available processors. The SCF iteration runs on one processor.

use std::time::{Duration, Instant};

use mm_core::{Atom, Element, Hydrogens, MoleculeBuilder};
use mm_qm::{Calculation, HfOptions, IncludedBasis, Integrals, System};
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

/// Returns the result of `run` and the shortest time of three calls.
fn timed<T>(mut run: impl FnMut() -> T) -> (T, Duration) {
    let mut once = || {
        let start = Instant::now();
        let result = run();
        (result, start.elapsed())
    };
    let first = once();
    [once(), once()].into_iter().fold(
        first,
        |best, next| if next.1 < best.1 { next } else { best },
    )
}

fn main() {
    let molecules = [
        ("water", WATER.to_vec()),
        ("ethanol", ETHANOL.to_vec()),
        ("benzene", benzene()),
    ];
    println!("molecule basis functions energy gradient ratio");
    for (name, atoms) in &molecules {
        for basis in [IncludedBasis::Sto3g, IncludedBasis::Pople631gStar] {
            let options = HfOptions {
                basis: basis.into(),
                ..HfOptions::default()
            };
            let calculation = Calculation::new(system_of(atoms), &options)
                .expect("the basis set covers the elements");
            let functions = calculation.integrals().size();
            let (found, energy) = timed(|| calculation.clone().run().expect("the SCF converges"));
            let (gradient, slope) = timed(|| found.hartree_fock.gradient());
            assert_eq!(gradient.len(), atoms.len());
            println!(
                "{name} {basis:?} {functions} {:.3} s {:.3} s {:.2}",
                energy.as_secs_f64(),
                slope.as_secs_f64(),
                slope.as_secs_f64() / energy.as_secs_f64()
            );
        }
    }
}
