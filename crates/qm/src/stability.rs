//! The stability analysis of an unrestricted Hartree–Fock result.
//!
//! The SCF iteration finds a stationary point of the energy. A stationary
//! point can be a saddle point: a rotation of the occupied orbitals into
//! the empty orbitals lowers the energy. The stability analysis finds the
//! rotation with the most negative second derivative of the energy. If
//! that second derivative is negative, the result is unstable, and the
//! rotated orbitals are a start for a new iteration with a lower energy.
//!
//! For example, the restricted solution of a stretched bond is a
//! stationary point of the unrestricted method. It is unstable, because
//! the two electrons of the bond lower the energy if they separate onto
//! the two atoms.

use crate::integrals::Repulsion;
use crate::matrix::Matrix;

/// The most negative second derivative of the energy, in hartree, that
/// the analysis accepts as stable. A smaller threshold gives rotations
/// that lower the energy by a negligible amount.
const THRESHOLD: f64 = -1e-4;

/// The orbitals of one spin.
pub(crate) struct SpinOrbitals<'a> {
    /// The orbital energies, in ascending order.
    pub(crate) energies: &'a [f64],
    /// The orbital coefficients. Column `k` is orbital `k`.
    pub(crate) coefficients: &'a Matrix,
    /// The number of occupied orbitals. These are the lowest orbitals.
    pub(crate) occupied: usize,
}

impl SpinOrbitals<'_> {
    /// Returns the number of empty orbitals.
    fn empty(&self) -> usize {
        self.energies.len() - self.occupied
    }

    /// Returns the number of rotations of an occupied orbital into an
    /// empty orbital.
    fn rotations(&self) -> usize {
        self.occupied * self.empty()
    }

    /// Returns the coefficients of the orbitals with indices from `from`
    /// to `to`, one vector for each orbital.
    fn columns(&self, from: usize, to: usize) -> Vec<Vec<f64>> {
        let side = self.coefficients.side();
        (from..to)
            .map(|k| (0..side).map(|i| self.coefficients[(i, k)]).collect())
            .collect()
    }

    /// Returns the coefficients of the occupied orbitals.
    fn occupied_columns(&self) -> Vec<Vec<f64>> {
        self.columns(0, self.occupied)
    }

    /// Returns the coefficients of the empty orbitals.
    fn empty_columns(&self) -> Vec<Vec<f64>> {
        self.columns(self.occupied, self.energies.len())
    }
}

/// Returns the density matrices of the alpha and the beta electrons after
/// the rotation of the orbitals that lowers the energy the most, or `None`
/// if the result is stable.
///
/// The variables are the rotation `x(i, a)` of each occupied orbital `i`
/// into each empty orbital `a` of the same spin. For real orbitals, the
/// second derivative of the energy with respect to `x(i, a)` of spin `σ`
/// and `x(j, b)` of spin `τ` is proportional to
///
/// `δστ δij δab (εa − εi) + 2 (ia|jb) − δστ [(ij|ab) + (ib|ja)]`.
///
/// The eigenvector of the lowest eigenvalue of this matrix is the
/// direction of the rotation. The rotation has a length of one radian.
pub(crate) fn unstable_densities(
    spins: [SpinOrbitals<'_>; 2],
    repulsion: &impl Repulsion,
) -> Option<[Matrix; 2]> {
    let [alpha, beta] = &spins;
    let size = alpha.rotations() + beta.rotations();
    if size == 0 {
        return None;
    }
    let offsets = [0, alpha.rotations()];
    let occupied = spins.each_ref().map(SpinOrbitals::occupied_columns);
    let empty = spins.each_ref().map(SpinOrbitals::empty_columns);
    // The integrals (ia|jb) for each two spins, and (ij|ab) for each spin.
    let mixed = |s: usize, t: usize| {
        repulsion.in_orbitals([&occupied[s], &empty[s], &occupied[t], &empty[t]])
    };
    let between = [[mixed(0, 0), mixed(0, 1)], [mixed(1, 0), mixed(1, 1)]];
    let exchange =
        [0, 1].map(|s| repulsion.in_orbitals([&occupied[s], &occupied[s], &empty[s], &empty[s]]));

    // The spin, the occupied orbital and the empty orbital of each
    // variable.
    let variables: Vec<(usize, usize, usize)> = (0..2)
        .flat_map(|s| {
            let (count, empty) = (spins[s].occupied, spins[s].empty());
            (0..count).flat_map(move |i| (0..empty).map(move |a| (s, i, a)))
        })
        .collect();
    let hessian = Matrix::from_fn(size, |row, column| {
        let (s, i, a) = variables[row];
        let (t, j, b) = variables[column];
        let coulomb = 2.0 * between[s][t].get(i, a, j, b);
        if s != t {
            return coulomb;
        }
        let orbitals = &spins[s];
        let diagonal = if i == j && a == b {
            orbitals.energies[orbitals.occupied + a] - orbitals.energies[i]
        } else {
            0.0
        };
        diagonal + coulomb - exchange[s].get(i, j, a, b) - between[s][s].get(i, b, j, a)
    });
    let (values, vectors) = hessian.eigen();
    if values
        .first()
        .is_none_or(|&lowest| lowest.is_nan() || lowest >= THRESHOLD)
    {
        return None;
    }
    Some([0, 1].map(|s| {
        let orbitals = &spins[s];
        let rotation = |i: usize, a: usize| vectors[(offsets[s] + i * orbitals.empty() + a, 0)];
        let rotated = orbitals
            .coefficients
            .times(&exponential(&generator(orbitals, rotation)));
        let side = rotated.side();
        Matrix::from_fn(side, |p, q| {
            (0..orbitals.occupied)
                .map(|k| rotated[(p, k)] * rotated[(q, k)])
                .sum()
        })
    }))
}

/// Returns the antisymmetric matrix of the rotation `rotation(i, a)` of
/// each occupied orbital `i` into each empty orbital `a` of `orbitals`. The
/// rows and columns are the orbitals.
fn generator(orbitals: &SpinOrbitals<'_>, rotation: impl Fn(usize, usize) -> f64) -> Matrix {
    let occupied = orbitals.occupied;
    Matrix::from_fn(orbitals.energies.len(), |p, q| {
        match (p < occupied, q < occupied) {
            (false, true) => rotation(q, p - occupied),
            (true, false) => -rotation(p, q - occupied),
            _ => 0.0,
        }
    })
}

/// Returns the exponential of the antisymmetric matrix `k`: an orthogonal
/// matrix.
///
/// `−k²` is symmetric and has eigenvalues `θ²` that are not negative. With
/// its eigenvectors `V`, the exponential is
/// `V cos(θ) Vᵀ + k V (sin(θ)/θ) Vᵀ`.
fn exponential(k: &Matrix) -> Matrix {
    let side = k.side();
    let square = k.times(k);
    let (values, vectors) = Matrix::from_fn(side, |i, j| -square[(i, j)]).eigen();
    let angles: Vec<f64> = values.iter().map(|value| value.max(0.0).sqrt()).collect();
    let weighted = |weight: &dyn Fn(f64) -> f64| {
        Matrix::from_fn(side, |i, j| {
            angles
                .iter()
                .enumerate()
                .map(|(m, &angle)| vectors[(i, m)] * weight(angle) * vectors[(j, m)])
                .sum()
        })
    };
    let cosine = weighted(&f64::cos);
    // sin(θ)/θ is 1 in the limit θ = 0.
    let sine = weighted(&|angle| {
        if angle < 1e-12 {
            1.0
        } else {
            angle.sin() / angle
        }
    });
    let sine = k.times(&sine);
    Matrix::from_fn(side, |i, j| cosine[(i, j)] + sine[(i, j)])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_exponential_of_a_rotation_generator_is_the_rotation() {
        let angle: f64 = 0.7;
        let k = Matrix::from_fn(3, |i, j| match (i, j) {
            (1, 0) => angle,
            (0, 1) => -angle,
            _ => 0.0,
        });
        let rotation = exponential(&k);
        let expected = Matrix::from_fn(3, |i, j| match (i, j) {
            (0, 0) | (1, 1) => angle.cos(),
            (1, 0) => angle.sin(),
            (0, 1) => -angle.sin(),
            (2, 2) => 1.0,
            _ => 0.0,
        });
        for (ours, theirs) in rotation.values().iter().zip(expected.values()) {
            assert!((ours - theirs).abs() < 1e-12, "{ours} and not {theirs}");
        }
    }
}
