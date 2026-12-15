//! The interface between the SCF procedure and the basis functions.
//!
//! The SCF procedure does not use the basis functions directly. It uses
//! only integrals over them, which an implementation of [`Integrals`]
//! calculates. [`GaussianIntegrals`](crate::GaussianIntegrals) is the
//! implementation for Gaussian basis functions.
//!
//! All quantities are in atomic units: lengths in bohr, energies in
//! hartree.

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
}
