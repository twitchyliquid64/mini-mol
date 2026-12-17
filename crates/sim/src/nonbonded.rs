//! Non-bonded potentials: a sum of a pair term over the pairs of a
//! neighbour list.

use mm_space::{Point3, Vec3};
use std::convert::Infallible;

use crate::Potential;
use crate::neighbours::Neighbours;

/// An energy between two atoms that depends only on the distance between
/// them, such as a van der Waals term or an electrostatic term.
///
/// A pair term has the parameters of each atom but does not select the
/// pairs. A [`Neighbours`] selects them. [`over`](Self::over) joins the
/// two into a [`NonBonded`] potential.
///
/// A tuple of two pair terms is a pair term: the sum of the two. A
/// [`NonBonded`] potential of a tuple calculates each distance once for
/// both terms. An `Option` of a pair term is a pair term that is zero
/// for `None`.
///
/// # Examples
///
/// This pair term is a soft repulsion between spheres of diameter 3 Å:
///
/// ```
/// use mm_sim::{Exclusions, FixedPairs, PairTerm, Potential};
/// use mm_space::Point3;
///
/// struct Spheres;
///
/// impl PairTerm for Spheres {
///     fn atoms(&self) -> Option<usize> {
///         None
///     }
///
///     fn pair(&self, _: usize, _: usize, squared: f64) -> (f64, f64) {
///         let distance = squared.sqrt();
///         let overlap = (3.0 - distance).max(0.0);
///         // The energy is overlap², so its derivative is -2 overlap.
///         (overlap * overlap, -2.0 * overlap / distance)
///     }
/// }
///
/// let pairs = FixedPairs::all(&Exclusions::none(2));
/// let mut spheres = Spheres.over(pairs);
/// let at = [Point3::ORIGIN, Point3::new(2.0, 0.0, 0.0)];
/// assert_eq!(spheres.energy(&at).unwrap(), 1.0);
/// ```
pub trait PairTerm {
    /// Returns the number of atoms that this term has parameters for,
    /// or `None` if the term applies to any number of atoms.
    fn atoms(&self) -> Option<usize>;

    /// Returns the energy of atoms `a` and `b` at the squared distance
    /// `squared`, and the slope: the derivative of the energy with
    /// respect to the distance, divided by the distance.
    ///
    /// The method takes the squared distance and returns the slope in
    /// this form because many terms then need no square root. The
    /// force on atom `a` is the slope multiplied by the vector from `a`
    /// to `b`.
    ///
    /// If the force is undefined, for example at a distance of zero,
    /// the slope is NaN.
    fn pair(&self, a: usize, b: usize, squared: f64) -> (f64, f64);

    /// Returns the potential that is the sum of this term over the pairs
    /// of `neighbours`.
    ///
    /// # Panics
    ///
    /// Panics if the term and `neighbours` are for different numbers of
    /// atoms.
    fn over<N: Neighbours>(self, neighbours: N) -> NonBonded<Self, N>
    where
        Self: Sized,
    {
        NonBonded::new(self, neighbours)
    }
}

impl<T: PairTerm + ?Sized> PairTerm for &T {
    fn atoms(&self) -> Option<usize> {
        (**self).atoms()
    }

    fn pair(&self, a: usize, b: usize, squared: f64) -> (f64, f64) {
        (**self).pair(a, b, squared)
    }
}

/// A pair term that is zero for `None`.
impl<T: PairTerm> PairTerm for Option<T> {
    fn atoms(&self) -> Option<usize> {
        self.as_ref().and_then(PairTerm::atoms)
    }

    fn pair(&self, a: usize, b: usize, squared: f64) -> (f64, f64) {
        self.as_ref()
            .map_or((0.0, 0.0), |term| term.pair(a, b, squared))
    }
}

/// The sum of two pair terms.
///
/// # Panics
///
/// [`atoms`](PairTerm::atoms) panics if the two terms are for different
/// numbers of atoms.
impl<A: PairTerm, B: PairTerm> PairTerm for (A, B) {
    fn atoms(&self) -> Option<usize> {
        let (first, second) = (self.0.atoms(), self.1.atoms());
        if let (Some(first), Some(second)) = (first, second) {
            assert_eq!(first, second, "pair terms for other atoms");
        }
        first.or(second)
    }

    fn pair(&self, a: usize, b: usize, squared: f64) -> (f64, f64) {
        let (first, first_slope) = self.0.pair(a, b, squared);
        let (second, second_slope) = self.1.pair(a, b, squared);
        (first + second, first_slope + second_slope)
    }
}

/// A [`Potential`] that is the sum of a [`PairTerm`] over the pairs of a
/// [`Neighbours`].
///
/// [`PairTerm::over`] makes one. Before each energy calculation, the
/// potential updates the neighbour list for the new positions. If the
/// neighbour list has a [cutoff](Neighbours::cutoff), the potential
/// multiplies each pair energy by the switching function of the cutoff.
///
/// ```
/// use mm_sim::{Coulomb, Exclusions, FixedPairs, PairTerm, PointCharges, Potential};
/// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
///
/// let water = mm_parse::smiles::molecule("O.O").unwrap();
/// let points = [[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]];
/// let positions = Positions::from_points(points.map(Point3::from)).unwrap();
/// let waters = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
///
/// // The electrostatic energy between the two molecules.
/// let charges = PointCharges::gasteiger(waters.all_atom());
/// let pairs = FixedPairs::all(&Exclusions::of(waters.molecule()));
/// let mut coulomb = Coulomb::new(&charges).over(pairs);
/// assert_eq!(coulomb.atoms(), 6);
/// assert!(coulomb.energy(waters.positions().as_slice()).unwrap().is_finite());
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct NonBonded<T, N> {
    term: T,
    neighbours: N,
}

impl<T: PairTerm, N: Neighbours> NonBonded<T, N> {
    /// Makes the potential that is the sum of `term` over the pairs of
    /// `neighbours`.
    ///
    /// # Panics
    ///
    /// Panics if `term` and `neighbours` are for different numbers of
    /// atoms.
    pub fn new(term: T, neighbours: N) -> NonBonded<T, N> {
        if let Some(atoms) = term.atoms() {
            assert_eq!(atoms, neighbours.atoms(), "pair term for other atoms");
        }
        NonBonded { term, neighbours }
    }

    /// Returns the pair term.
    pub fn term(&self) -> &T {
        &self.term
    }

    /// Returns the neighbour list.
    pub fn neighbours(&self) -> &N {
        &self.neighbours
    }

    /// Returns the pair term and the neighbour list.
    pub fn into_parts(self) -> (T, N) {
        (self.term, self.neighbours)
    }

    /// Returns the energy with the atoms at `at`. If `forces` is not
    /// `None`, adds the force on each atom to it.
    fn evaluate(&mut self, at: &[Point3], mut forces: Option<&mut [Vec3]>) -> f64 {
        assert_eq!(
            at.len(),
            self.neighbours.atoms(),
            "positions for other atoms"
        );
        if let Some(forces) = &forces {
            assert_eq!(forces.len(), at.len(), "forces for other atoms");
        }
        self.neighbours.update(at);
        let cutoff = self.neighbours.cutoff();
        let mut total = 0.0;
        for &(a, b) in self.neighbours.pairs() {
            let step = at[b] - at[a];
            let squared = step.length_squared();
            let (energy, slope) = match cutoff {
                None => self.term.pair(a, b, squared),
                Some(cutoff) => {
                    let Some((scale, change)) = cutoff.switch(squared) else {
                        continue;
                    };
                    let (energy, slope) = self.term.pair(a, b, squared);
                    // The derivative of energy × scale with respect to
                    // the distance, divided by the distance.
                    (energy * scale, slope * scale + 2.0 * energy * change)
                }
            };
            total += energy;
            if let Some(forces) = &mut forces {
                let push = step * slope;
                forces[a] += push;
                forces[b] -= push;
            }
        }
        total
    }
}

impl<T: PairTerm, N: Neighbours> Potential for NonBonded<T, N> {
    type Error = Infallible;

    fn atoms(&self) -> usize {
        self.neighbours.atoms()
    }

    fn add_forces(&mut self, positions: &[Point3], forces: &mut [Vec3]) -> Result<f64, Infallible> {
        Ok(self.evaluate(positions, Some(forces)))
    }

    fn energy(&mut self, positions: &[Point3]) -> Result<f64, Infallible> {
        Ok(self.evaluate(positions, None))
    }
}

/// The Lennard-Jones 12-6 energy: the van der Waals attraction between
/// two atoms and the repulsion between them when they overlap.
///
/// Each atom has a distance and a well depth. For a pair of atoms, the
/// distance of minimum energy is the geometric mean of the two
/// distances, and the energy at that distance is the negative of the
/// geometric mean of the two depths. These are the combination rules of
/// UFF.
///
/// Two atoms at the same position have an infinite energy and an
/// undefined (NaN) force.
#[derive(Debug, Clone, PartialEq)]
pub struct LennardJones {
    /// For each atom, its distance in ångströms and the square root of
    /// its well depth in kcal/mol.
    atoms: Vec<(f64, f64)>,
}

impl LennardJones {
    /// Makes the term from the distance in ångströms and the well depth
    /// in kcal/mol of each atom, in the order of the atoms.
    pub fn new(atoms: impl IntoIterator<Item = (f64, f64)>) -> LennardJones {
        let atoms = atoms.into_iter();
        LennardJones {
            atoms: atoms
                .map(|(distance, depth)| (distance, depth.sqrt()))
                .collect(),
        }
    }
}

impl PairTerm for LennardJones {
    fn atoms(&self) -> Option<usize> {
        Some(self.atoms.len())
    }

    fn pair(&self, a: usize, b: usize, squared: f64) -> (f64, f64) {
        if squared == 0.0 {
            // The repulsion is infinite and the force has no direction.
            return (f64::INFINITY, f64::NAN);
        }
        let ((distance_a, root_a), (distance_b, root_b)) = (self.atoms[a], self.atoms[b]);
        let depth = root_a * root_b;
        let sixth = (distance_a * distance_b / squared).powi(3);
        (
            depth * (sixth * sixth - 2.0 * sixth),
            -12.0 * depth * (sixth * sixth - sixth) / squared,
        )
    }
}
