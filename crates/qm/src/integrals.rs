//! The interface between the SCF procedure and the basis functions.
//!
//! The SCF procedure does not use the basis functions directly. It uses
//! only integrals over them, which an implementation of [`Integrals`]
//! calculates. [`GaussianIntegrals`](crate::GaussianIntegrals) is the
//! implementation for Gaussian basis functions.
//!
//! All quantities are in atomic units: lengths in bohr, energies in
//! hartree.

use mm_space::Vec3;

use crate::matrix::Matrix;

/// The integrals over a set of real basis functions on the atoms of one
/// molecule.
///
/// The functions have indices from 0 to [`size`](Self::size) minus one.
/// Each matrix is symmetric and has one row and one column for each
/// function. Each point is in bohr.
pub trait Integrals {
    /// The electron repulsion integrals.
    type Repulsion: Repulsion;

    /// Returns the number of basis functions.
    fn size(&self) -> usize;

    /// Returns the index of the nucleus that basis function `function` is
    /// centred on. The Mulliken charges use it.
    fn atom_of(&self, function: usize) -> usize;

    /// Returns the overlap matrix: the integral of the product of each two
    /// functions over all space.
    fn overlap(&self) -> Matrix;

    /// Returns the kinetic energy matrix: the integral of one function
    /// times −½∇² of the other function.
    fn kinetic(&self) -> Matrix;

    /// Returns, for each two functions, the integral of their product
    /// divided by the distance from `point`. This is the repulsion energy
    /// between a unit charge at `point` and a unit charge of the same sign
    /// with the distribution of the product.
    fn potential_at(&self, point: [f64; 3]) -> Matrix;

    /// Returns, for each two functions, the integral of their product
    /// times x, times y and times z, each measured from the origin.
    fn moments(&self) -> [Matrix; 3];

    /// Calculates the electron repulsion integrals.
    fn repulsion(&self) -> Self::Repulsion;

    /// Writes the value of each basis function at `point` to `values`.
    /// The length of `values` is [`size`](Self::size).
    fn values_at(&self, point: [f64; 3], values: &mut [f64]);
}

/// The derivatives of the integrals with respect to the positions of the
/// nuclei, for basis functions that move with the nuclei.
///
/// [`HartreeFock::gradient`](crate::HartreeFock::gradient) needs these
/// derivatives. An implementation of [`Integrals`] without this trait has
/// no analytic gradient.
///
/// No method returns the derivative of a matrix. Each method takes a
/// symmetric matrix over the basis functions and returns the sum of the
/// products of its elements and the derivatives of the integrals. The
/// result has one vector for each nucleus, in the order of the nuclei of
/// the system, in atomic units for each bohr.
pub trait GradientIntegrals: Integrals {
    /// Returns, for each nucleus, the sum over the functions `a` and `b` of
    /// `weights[a][b]` times the derivative of the overlap integral of `a`
    /// and `b` with respect to the position of the nucleus.
    fn overlap_gradient(&self, weights: &Matrix) -> Vec<Vec3>;

    /// Returns, for each nucleus, the sum over the functions `a` and `b` of
    /// `density[a][b]` times the derivative of the core Hamiltonian
    /// integral of `a` and `b` with respect to the position of the nucleus.
    ///
    /// The core Hamiltonian is the kinetic energy of one electron and its
    /// attraction to the nuclei. The derivative includes the movement of
    /// the functions on the nucleus and the movement of the charge of the
    /// nucleus.
    fn core_gradient(&self, density: &Matrix) -> Vec<Vec3>;

    /// Returns, for each nucleus, the derivative of the repulsion energy of
    /// the electrons with respect to the position of the nucleus, for the
    /// fixed density matrices `alpha` and `beta` of the electrons of each
    /// spin.
    ///
    /// With `D` the sum of the two matrices, the repulsion energy is half
    /// of the sum over the functions `a`, `b`, `c` and `d` of
    /// `(ab|cd)` times `D[a][b] D[c][d]`, minus the same sum with
    /// `alpha[a][c] alpha[b][d] + beta[a][c] beta[b][d]`. The second sum is
    /// the exchange energy, which acts only between electrons of the same
    /// spin. The method does not store the derivatives of the two-electron
    /// integrals.
    fn repulsion_gradient(&self, alpha: &Matrix, beta: &Matrix) -> Vec<Vec3>;
}

/// The repulsion between electrons, for one set of basis functions.
///
/// The two-electron integral `(ab|cd)` is the repulsion energy between a
/// unit charge with the distribution of the product of functions `a` and
/// `b` and a unit charge with the distribution of the product of `c` and
/// `d`. An implementation can store the integrals, or calculate them for
/// each call.
pub trait Repulsion {
    /// Returns the Coulomb matrix `J` and the exchange matrix `K` of a
    /// symmetric density matrix `D`:
    ///
    /// - `J[a][b]` is the sum over `c` and `d` of `D[c][d] (ab|cd)`;
    /// - `K[a][c]` is the sum over `b` and `d` of `D[b][d] (ab|cd)`.
    fn coulomb_exchange(&self, density: &Matrix) -> (Matrix, Matrix);

    /// Returns the two-electron integrals `(pq|rs)` over orbitals, where
    /// `p` is an orbital of `sets[0]`, `q` of `sets[1]`, `r` of `sets[2]`
    /// and `s` of `sets[3]`. Each orbital is its coefficient of each basis
    /// function.
    fn in_orbitals(&self, sets: [&[Vec<f64>]; 4]) -> OrbitalIntegrals;
}

/// The two-electron integrals `(pq|rs)` over four sets of orbitals, from
/// [`Repulsion::in_orbitals`].
#[derive(Debug, Clone, PartialEq)]
pub struct OrbitalIntegrals {
    /// The number of orbitals in each of the four sets.
    sizes: [usize; 4],
    /// The integrals, with `s` the fastest index and `p` the slowest.
    values: Vec<f64>,
}

impl OrbitalIntegrals {
    /// Returns the integrals over sets of `sizes` orbitals. `values` has
    /// the integrals with the index of the fourth orbital the fastest and
    /// the index of the first orbital the slowest.
    ///
    /// Returns `None` if the length of `values` is not the product of
    /// `sizes`.
    pub fn new(sizes: [usize; 4], values: Vec<f64>) -> Option<OrbitalIntegrals> {
        (sizes.iter().product::<usize>() == values.len())
            .then_some(OrbitalIntegrals { sizes, values })
    }

    /// Returns the number of orbitals in each of the four sets.
    pub fn sizes(&self) -> [usize; 4] {
        self.sizes
    }

    /// Returns the integrals, with the index of the fourth orbital the
    /// fastest and the index of the first orbital the slowest.
    pub fn into_values(self) -> Vec<f64> {
        self.values
    }

    /// Returns the integral `(pq|rs)`.
    ///
    /// # Panics
    ///
    /// Panics if an index is not less than the size of its set.
    pub fn get(&self, p: usize, q: usize, r: usize, s: usize) -> f64 {
        let [first, second, third, fourth] = self.sizes;
        assert!(
            p < first && q < second && r < third && s < fourth,
            "the orbitals ({p}, {q}, {r}, {s}) are not in sets of {:?}",
            self.sizes
        );
        self.values[((p * second + q) * third + r) * fourth + s]
    }
}
