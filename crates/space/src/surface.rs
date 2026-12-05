//! The outside of a molecule.

use std::f64::consts::PI;

use mm_core::{AtomId, AtomMap};

use crate::conformer::Conformer;
use crate::grid::Grid;
use crate::{Point3, Vec3};

/// The radius of a water molecule taken as a ball, in ångströms: the
/// usual probe for the surface a solvent can reach.
pub const WATER: f64 = 1.4;

/// One dot of a molecule's [`surface`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceDot {
    /// The atom whose sphere the dot is on.
    pub atom: AtomId,
    pub at: Point3,
    /// How much of the surface the dot stands for, in Å²: its atom's
    /// sphere shared among the dots the sphere was given.
    pub area: f64,
}

/// The surface of `conformer` as dots: `dots` of them spread evenly over
/// a sphere about each atom, less those inside another atom's sphere.
///
/// Each sphere is the atom's van der Waals radius
/// ([`Element::van_der_waals_radius`](mm_core::Element::van_der_waals_radius))
/// and `probe` more. With no probe the dots are on the van der Waals
/// surface. With a probe of 1.4 Å, a water molecule taken as a ball,
/// they are where the centre of a water can be as it touches the
/// molecule, and their areas sum to the solvent-accessible surface area:
/// the method of Shrake and Rupley (J. Mol. Biol. 79, 351, 1973).
///
/// The dots come in order of atom. More of them is a finer surface and
/// a truer area; 100 or so an atom gives the area to a part in a
/// hundred. Only atoms with positions have a sphere, so a hydrogen held
/// as a count hides nothing and shows nothing.
///
/// ```
/// use mm_space::{Conformer, Point3, Positions, surface};
///
/// // Two argon atoms touching: neither hides any of the other.
/// let argons = mm_parse::smiles::parse("[Ar].[Ar]").unwrap().into_molecule();
/// let positions = Positions::from_points([Point3::ORIGIN, Point3::new(3.76, 0.0, 0.0)]).unwrap();
/// let dots = surface(Conformer::new(&argons, &positions).unwrap(), 0.0, 200);
/// assert_eq!(dots.len(), 400);
/// let area: f64 = dots.iter().map(|dot| dot.area).sum();
/// assert!((area - 2.0 * 4.0 * std::f64::consts::PI * 1.88 * 1.88).abs() < 1e-9);
/// ```
pub fn surface(conformer: Conformer<'_>, probe: f64, dots: usize) -> Vec<SurfaceDot> {
    let molecule = conformer.molecule();
    let radius: AtomMap<f64> = molecule
        .atoms()
        .map(|atom| atom.element.van_der_waals_radius() + probe)
        .collect();
    let widest = radius.values().iter().copied().fold(0.0, f64::max);
    let grid = Grid::new(conformer.positions());
    let sphere = sphere(dots);

    let mut found = Vec::new();
    for (atom, centre) in conformer.iter() {
        let reach = radius[atom];
        // Whatever could cover part of this sphere.
        let around: Vec<(Point3, f64)> = grid
            .within(centre, reach + widest)
            .filter(|near| near.atom != atom)
            .map(|near| (near.position, radius[near.atom]))
            .collect();
        let area = 4.0 * PI * reach * reach / dots as f64;
        for &direction in &sphere {
            let at = centre + direction * reach;
            let hidden = around
                .iter()
                .any(|&(other, radius)| at.distance(other) < radius - 1e-9);
            if !hidden {
                found.push(SurfaceDot { atom, at, area });
            }
        }
    }
    found
}

/// `count` points spread evenly over a sphere of radius one, each as the
/// step to it from the centre: a spiral from one pole to the other, each
/// point the golden angle round from the last.
fn sphere(count: usize) -> Vec<Vec3> {
    let golden = PI * (3.0 - 5.0_f64.sqrt());
    (0..count)
        .map(|k| {
            let z = 1.0 - (2 * k + 1) as f64 / count as f64;
            let across = (1.0 - z * z).sqrt();
            let turn = golden * k as f64;
            Vec3::new(across * turn.cos(), across * turn.sin(), z)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use mm_core::{Atom, Element, Hydrogens, Molecule, MoleculeBuilder};

    use super::*;
    use crate::Positions;

    fn atoms(elements: &[Element]) -> Molecule {
        let mut builder = MoleculeBuilder::new();
        for &element in elements {
            builder.add_atom(Atom {
                element,
                charge: 0,
                isotope: None,
                hydrogens: Some(0),
            });
        }
        builder.build(Hydrogens::AsStated).unwrap()
    }

    fn area(dots: &[SurfaceDot]) -> f64 {
        dots.iter().map(|dot| dot.area).sum()
    }

    #[test]
    fn one_atom_is_a_whole_sphere() {
        let argon = atoms(&[Element::Argon]);
        let positions = Positions::from_points([Point3::new(1.0, 2.0, 3.0)]).unwrap();
        let conformer = Conformer::new(&argon, &positions).unwrap();
        for (probe, reach) in [(0.0, 1.88), (WATER, 3.28)] {
            let dots = surface(conformer, probe, 50);
            assert_eq!(dots.len(), 50);
            assert!((area(&dots) - 4.0 * PI * reach * reach).abs() < 1e-9);
            for dot in &dots {
                assert!((dot.at.distance(Point3::new(1.0, 2.0, 3.0)) - reach).abs() < 1e-12);
            }
        }
        assert!(surface(conformer, 0.0, 0).is_empty());
    }

    #[test]
    fn two_atoms_hide_a_cap_of_each_other() {
        // Two spheres of radius r, d apart, each lose a cap of height
        // r - d/2, and keep an area of 2πr(r + d/2).
        let argons = atoms(&[Element::Argon, Element::Argon]);
        let (r, d) = (1.88, 2.0);
        let positions = Positions::from_points([Point3::ORIGIN, Point3::new(0.0, d, 0.0)]).unwrap();
        let dots = surface(Conformer::new(&argons, &positions).unwrap(), 0.0, 2000);
        let expected = 2.0 * 2.0 * PI * r * (r + d / 2.0);
        assert!((area(&dots) - expected).abs() < 0.005 * expected);
        // No dot is inside either atom.
        for dot in &dots {
            for (_, centre) in positions.iter() {
                assert!(dot.at.distance(centre) > r - 1e-6);
            }
        }
    }

    #[test]
    fn an_atom_shut_in_shows_nothing() {
        // A hydrogen with a xenon close on each of six sides.
        let mut elements = vec![Element::Hydrogen];
        elements.extend([Element::Xenon; 6]);
        let cage = atoms(&elements);
        let mut points = vec![Point3::ORIGIN];
        for axis in 0..3 {
            for sign in [-1.0, 1.0] {
                let mut step = [0.0; 3];
                step[axis] = sign * 1.5;
                points.push(Point3::from(step));
            }
        }
        let positions = Positions::from_points(points).unwrap();
        let dots = surface(Conformer::new(&cage, &positions).unwrap(), 0.0, 300);
        let shut_in = cage.atoms().next().unwrap().id();
        assert!(!dots.is_empty());
        assert!(dots.iter().all(|dot| dot.atom != shut_in));
        // In order of atom.
        assert!(dots.windows(2).all(|pair| pair[0].atom <= pair[1].atom));
    }
}
