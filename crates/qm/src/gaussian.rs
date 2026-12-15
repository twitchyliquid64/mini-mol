//! Gaussian basis functions.

use std::f64::consts::PI;

use crate::basis::Shell;

/// One Gaussian of a basis function: `weight * exp(-exponent * r²)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Gaussian {
    /// The exponent, in bohr⁻².
    pub exponent: f64,
    /// The contraction coefficient, multiplied by the normalisation
    /// constant of the function.
    pub weight: f64,
}

/// One basis function: a contraction of Gaussians on one atom, times the
/// Cartesian factor `x^i y^j z^k`, measured from the atom.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Function {
    /// The index of the nucleus that the function is centred on.
    pub atom: usize,
    /// The position of that nucleus, in bohr.
    pub centre: [f64; 3],
    /// The powers of x, y and z. Their sum is the angular momentum.
    pub powers: [usize; 3],
    pub gaussians: Vec<Gaussian>,
}

/// Returns the product of the odd numbers up to `2n - 1`. The result is 1
/// for `n = 0`.
fn odd_factorial(n: usize) -> f64 {
    (1..=n).map(|k| (2 * k - 1) as f64).product()
}

/// Returns the Cartesian powers `[i, j, k]` with `i + j + k = l`, in
/// descending order of `i` and then of `j`. For `l = 1` the order is x, y,
/// z. For `l = 2` the order is xx, xy, xz, yy, yz, zz.
fn powers(l: usize) -> impl Iterator<Item = [usize; 3]> {
    (0..=l)
        .rev()
        .flat_map(move |i| (0..=l - i).rev().map(move |j| [i, j, l - i - j]))
}

/// Returns the basis functions of `shell` on the nucleus of index `atom`
/// at `centre`, in bohr. Each function is normalised.
pub(crate) fn functions(
    shell: &Shell,
    atom: usize,
    centre: [f64; 3],
) -> impl Iterator<Item = Function> + '_ {
    let l = usize::from(shell.angular_momentum());
    powers(l).map(move |powers| {
        let exponent_of_two = l as i32;
        // The factor that normalises one primitive, without the part that
        // depends on the powers only. The last step includes that part.
        let unscaled: Vec<Gaussian> = shell
            .primitives()
            .iter()
            .map(|primitive| {
                let a = primitive.exponent;
                let norm = (2.0 * a / PI).powf(0.75) * (4.0 * a).sqrt().powi(exponent_of_two);
                Gaussian {
                    exponent: a,
                    weight: primitive.coefficient * norm,
                }
            })
            .collect();
        // The integral of the square of the contraction. Published
        // coefficients have about seven significant figures. Division by
        // the square root makes the norm exactly one.
        let angular: f64 = powers.iter().map(|&n| odd_factorial(n)).product();
        let square: f64 = unscaled
            .iter()
            .flat_map(|a| unscaled.iter().map(move |b| (a, b)))
            .map(|(a, b)| {
                let p = a.exponent + b.exponent;
                a.weight * b.weight * (PI / p).powf(1.5) / (2.0 * p).powi(exponent_of_two)
            })
            .sum::<f64>()
            * angular;
        let gaussians = unscaled
            .into_iter()
            .map(|gaussian| Gaussian {
                weight: gaussian.weight / square.sqrt(),
                ..gaussian
            })
            .collect();
        Function {
            atom,
            centre,
            powers,
            gaussians,
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_functions_of_a_shell_are_in_the_documented_order() {
        let p: Vec<_> = powers(1).collect();
        assert_eq!(p, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]);
        let d: Vec<_> = powers(2).collect();
        assert_eq!(
            d,
            [
                [2, 0, 0],
                [1, 1, 0],
                [1, 0, 1],
                [0, 2, 0],
                [0, 1, 1],
                [0, 0, 2]
            ]
        );
        assert_eq!(powers(3).count(), 10);
    }
}
