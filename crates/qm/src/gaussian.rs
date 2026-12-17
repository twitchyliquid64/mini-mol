//! Gaussian basis functions and the integrals over them.

use std::f64::consts::PI;

use mm_core::AtomId;

use crate::NotComputed;
use crate::basis::{BasisSet, Form, Shell};
use crate::integrals::{Integrals, OrbitalIntegrals, Repulsion};
use crate::matrix::Matrix;
use crate::mcmurchie_davidson::{Coulomb, Pair, kinetic};
use crate::quartets::{Block, BlockPair, Workspace, blocks, quartet, scatter};
use crate::spherical::{Transform, coefficients};
use crate::system::System;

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
pub(crate) fn odd_factorial(n: usize) -> f64 {
    (1..=n).map(|k| (2 * k - 1) as f64).product()
}

/// Returns the Cartesian powers `[i, j, k]` with `i + j + k = l`, in
/// descending order of `i` and then of `j`. For `l = 1` the order is x, y,
/// z. For `l = 2` the order is xx, xy, xz, yy, yz, zz.
pub(crate) fn powers(l: usize) -> impl Iterator<Item = [usize; 3]> {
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

/// Returns the transform from the Cartesian functions of `shells` to the
/// basis functions in `form`. `cartesian` is the number of Cartesian
/// functions of the shells.
fn transform<'a>(
    shells: impl Iterator<Item = &'a Shell>,
    form: Form,
    cartesian: usize,
) -> Transform {
    let momenta: Vec<usize> = shells
        .map(|shell| usize::from(shell.angular_momentum()))
        .collect();
    if form == Form::Cartesian || momenta.iter().all(|&l| l <= 1) {
        return Transform::Identity;
    }
    // The coefficients for each angular momentum, calculated once.
    let highest = momenta.iter().copied().max().unwrap_or(0);
    let tables: Vec<Vec<Vec<(usize, f64)>>> = (0..=highest).map(coefficients).collect();
    let columns = momenta
        .iter()
        .scan(0, |start, &l| {
            let first = *start;
            *start += (l + 1) * (l + 2) / 2;
            Some((first, l))
        })
        .flat_map(|(first, l)| {
            let table: Vec<Vec<(usize, f64)>> = if l <= 1 {
                (0..2 * l + 1).map(|i| vec![(i, 1.0)]).collect()
            } else {
                tables[l].clone()
            };
            table.into_iter().map(move |column| {
                column
                    .into_iter()
                    .map(|(i, a)| (first + i, a))
                    .collect::<Vec<_>>()
            })
        })
        .collect();
    Transform::Combinations { cartesian, columns }
}

/// Returns the index of the pair `(i, j)`, with `j <= i`, in a list of all
/// such pairs.
fn triangle(i: usize, j: usize) -> usize {
    let (i, j) = if i >= j { (i, j) } else { (j, i) };
    i * (i + 1) / 2 + j
}

/// The integrals over the Gaussian basis functions of a molecule in one
/// basis set, by the McMurchie–Davidson scheme.
///
/// The basis functions are in atom order. The functions of one atom are in
/// the order of the shells of its element. Each function is normalised.
///
/// The [`Form`] of the basis set gives the functions of a shell:
///
/// - Cartesian: Cartesian Gaussians, in descending order of the power of x
///   and then of the power of y. The order is x, y, z for a p shell, and
///   xx, xy, xz, yy, yz, zz for a d shell.
/// - Spherical: one function for each real solid harmonic `S_lm`, in the
///   order `m = -l, ..., l`. A p shell has the order x, y, z, as in the
///   Cartesian form.
///
/// Each integral is calculated over the Cartesian functions. For a
/// spherical basis set, a linear transform then gives the integral over
/// the spherical functions. The two-electron integrals stay over the
/// Cartesian functions, so their number depends on
/// [`cartesian_size`](Self::cartesian_size), not on
/// [`size`](Integrals::size).
#[derive(Debug, Clone, PartialEq)]
pub struct GaussianIntegrals {
    /// The Cartesian functions.
    pub(crate) functions: Vec<Function>,
    /// The product of each pair of Cartesian functions `(i, j)` with
    /// `j <= i`, indexed by [`triangle`].
    pairs: Vec<Pair>,
    /// The transform from the Cartesian functions to the basis functions.
    transform: Transform,
    /// The Cartesian functions in blocks of shells that share their
    /// primitives, for the two-electron integrals.
    blocks: Vec<Block>,
}

impl GaussianIntegrals {
    /// Creates the basis functions of `system` in `basis`.
    ///
    /// # Errors
    ///
    /// Returns [`NotComputed::NoBasis`] if `basis` does not cover the
    /// element of an atom.
    pub fn new(
        system: &System,
        basis: &(impl BasisSet + ?Sized),
    ) -> Result<GaussianIntegrals, NotComputed> {
        // The shells of each atom, or the identifier of an atom without
        // shells.
        let shells: Vec<Result<Vec<Shell>, AtomId>> = system
            .elements()
            .iter()
            .zip(system.atom_ids())
            .map(|(&element, &id)| basis.shells(element).ok_or(id))
            .collect();
        let no_basis: Vec<AtomId> = shells
            .iter()
            .filter_map(|shells| shells.as_ref().err().copied())
            .collect();
        if !no_basis.is_empty() {
            return Err(NotComputed::NoBasis { atoms: no_basis });
        }
        let shells: Vec<Vec<Shell>> = shells.into_iter().flatten().collect();
        let functions: Vec<Function> = shells
            .iter()
            .zip(system.nuclei())
            .enumerate()
            .flat_map(|(index, (shells, nucleus))| {
                shells
                    .iter()
                    .flat_map(move |shell| functions(shell, index, nucleus.at_bohr))
            })
            .collect();
        let pairs = functions
            .iter()
            .enumerate()
            .flat_map(|(i, a)| functions[..=i].iter().map(move |b| Pair::new(a, b)))
            .collect();
        let transform = transform(shells.iter().flatten(), basis.form(), functions.len());
        let blocks = blocks(&functions);
        Ok(GaussianIntegrals {
            functions,
            pairs,
            transform,
            blocks,
        })
    }

    /// Returns the number of Cartesian functions. It is equal to
    /// [`size`](Integrals::size) for a Cartesian basis set, and larger for a
    /// spherical basis set with d shells or higher. The two-electron
    /// integrals are over the Cartesian functions, so this number sets the
    /// time and the memory of [`repulsion`](Integrals::repulsion).
    pub fn cartesian_size(&self) -> usize {
        self.functions.len()
    }

    /// Returns a symmetric matrix with `value` of each pair of functions.
    fn symmetric(&self, mut value: impl FnMut(&Pair) -> f64) -> Matrix {
        let mut matrix = Matrix::zeros(self.functions.len());
        for i in 0..self.functions.len() {
            for j in 0..=i {
                let value = value(&self.pairs[triangle(i, j)]);
                matrix[(i, j)] = value;
                matrix[(j, i)] = value;
            }
        }
        matrix
    }
}

impl Integrals for GaussianIntegrals {
    type Repulsion = StoredRepulsion;

    fn size(&self) -> usize {
        self.transform.size(self.functions.len())
    }

    fn atom_of(&self, function: usize) -> usize {
        self.functions[self.transform.first_cartesian(function)].atom
    }

    fn overlap(&self) -> Matrix {
        self.transform.to_basis(self.symmetric(Pair::overlap))
    }

    fn kinetic(&self) -> Matrix {
        self.transform
            .to_basis(Matrix::from_fn(self.functions.len(), |i, j| {
                kinetic(&self.functions[i.max(j)], &self.functions[i.min(j)])
            }))
    }

    fn potential_at(&self, point: [f64; 3]) -> Matrix {
        let mut coulomb = Coulomb::new();
        self.transform
            .to_basis(self.symmetric(|pair| pair.potential_at(point, &mut coulomb)))
    }

    fn moments(&self) -> [Matrix; 3] {
        let moments: Vec<[f64; 3]> = self.pairs.iter().map(Pair::moment).collect();
        [0, 1, 2].map(|axis| {
            self.transform
                .to_basis(Matrix::from_fn(self.functions.len(), |i, j| {
                    moments[triangle(i, j)][axis]
                }))
        })
    }

    /// Calculates and stores every two-electron integral over the Cartesian
    /// functions. The number of integrals is about one eighth of the fourth
    /// power of [`cartesian_size`](GaussianIntegrals::cartesian_size).
    fn repulsion(&self) -> StoredRepulsion {
        let blocks = &self.blocks;
        let pairs: Vec<BlockPair> = (0..blocks.len())
            .flat_map(|a| (0..=a).map(move |b| (a, b)))
            .map(|(a, b)| BlockPair::new(blocks, a, b))
            .collect();
        let mut work = Workspace::default();
        let mut out = Vec::new();
        // The Schwarz inequality: |(ij|kl)| is at most the square root of
        // (ij|ij)(kl|kl). The bound of a block pair is the largest of its
        // function pairs. Most integrals between distant pairs can be
        // skipped.
        let bounds: Vec<f64> = pairs
            .iter()
            .map(|pair| {
                quartet(pair, pair, &mut work, &mut out);
                let mut largest = 0.0_f64;
                scatter(blocks, pair, pair, &out, |i, j, k, l, value| {
                    if (i, j) == (k, l) {
                        largest = largest.max(value.abs());
                    }
                });
                largest.sqrt()
            })
            .collect();
        let side = self.functions.len();
        let count = side * (side + 1) / 2;
        let mut values = vec![0.0; count * (count + 1) / 2];
        for (p, one) in pairs.iter().enumerate() {
            for (q, two) in pairs[..=p].iter().enumerate() {
                if bounds[p] * bounds[q] <= 1e-12 {
                    continue;
                }
                quartet(one, two, &mut work, &mut out);
                scatter(blocks, one, two, &out, |i, j, k, l, value| {
                    values[triangle(triangle(i, j), triangle(k, l))] = value;
                });
            }
        }
        StoredRepulsion {
            side,
            pairs: (0..side)
                .flat_map(|i| (0..=i).map(move |j| (i, j)))
                .collect(),
            values,
            transform: self.transform.clone(),
        }
    }

    fn values_at(&self, point: [f64; 3], values: &mut [f64]) {
        match self.transform {
            Transform::Identity => self.cartesian_values_at(point, values),
            Transform::Combinations { .. } => {
                let mut cartesian = vec![0.0; self.functions.len()];
                self.cartesian_values_at(point, &mut cartesian);
                self.transform.combine(&cartesian, values);
            }
        }
    }
}

impl GaussianIntegrals {
    /// Writes the value of each Cartesian function at `point` to `values`.
    fn cartesian_values_at(&self, point: [f64; 3], values: &mut [f64]) {
        for (value, function) in values.iter_mut().zip(&self.functions) {
            let from = [0, 1, 2].map(|k| point[k] - function.centre[k]);
            let squared: f64 = from.iter().map(|x| x * x).sum();
            let radial: f64 = function
                .gaussians
                .iter()
                .map(|gaussian| gaussian.weight * (-gaussian.exponent * squared).exp())
                .sum();
            let angular: f64 = from
                .iter()
                .zip(function.powers)
                .map(|(x, power)| x.powi(power as i32))
                .product();
            *value = radial * angular;
        }
    }
}

/// Every two-electron integral of a [`GaussianIntegrals`], in memory.
///
/// The integrals are over the Cartesian functions. For a spherical basis
/// set, [`coulomb_exchange`](Repulsion::coulomb_exchange) transforms the
/// density matrix to the Cartesian functions, and the Coulomb and exchange
/// matrices back to the spherical functions. The result is exact.
#[derive(Debug, Clone, PartialEq)]
pub struct StoredRepulsion {
    /// The number of Cartesian functions.
    side: usize,
    /// The two functions `(i, j)` of each pair, with `j <= i`, in the order
    /// of [`triangle`].
    pairs: Vec<(usize, usize)>,
    /// The integral `(ij|kl)` for every two pairs, where pair `kl` is not
    /// after pair `ij`. The index is [`triangle`] of the indices of the two
    /// pairs.
    values: Vec<f64>,
    /// The transform from the Cartesian functions to the basis functions.
    transform: Transform,
}

#[cfg(test)]
impl StoredRepulsion {
    /// Returns the four functions of each stored integral, in the order of
    /// the values.
    pub(crate) fn quartets(&self) -> impl Iterator<Item = (&(usize, usize), &(usize, usize))> {
        self.pairs
            .iter()
            .enumerate()
            .flat_map(|(p, first)| self.pairs[..=p].iter().map(move |second| (first, second)))
    }

    /// Returns the stored integral of index `index`.
    pub(crate) fn value(&self, index: usize) -> f64 {
        self.values[index]
    }
}

impl Repulsion for StoredRepulsion {
    fn coulomb_exchange(&self, density: &Matrix) -> (Matrix, Matrix) {
        let density = self.transform.to_cartesian(density);
        let side = self.side;
        let d = density.values();
        // Half of each matrix: the loop adds each term to one of the two
        // symmetric elements, and the sum with the transpose at the end
        // adds it to the other.
        let mut coulomb = vec![0.0; side * side];
        let mut exchange = vec![0.0; side * side];
        let mut weighted = vec![0.0; side];
        let mut rows = self.values.iter().as_slice();
        let dot = |x: &[f64], y: &[f64]| -> f64 { x.iter().zip(y).map(|(x, y)| x * y).sum() };
        let add = |to: &mut [f64], scale: f64, x: &[f64]| {
            for (to, x) in to.iter_mut().zip(x) {
                *to += scale * x;
            }
        };
        for (p, &(a, b)) in self.pairs.iter().enumerate() {
            // The integrals (ab|ce) for each pair (c, e) up to (a, b): every
            // e up to c for each c before a, then every e up to b for c = a.
            let (row, rest) = rows.split_at(p + 1);
            rows = rest;
            let density_ab = d[a * side + b];
            let mut coulomb_ab = 0.0;
            let mut start = 0;
            for c in 0..=a {
                let count = if c < a { c + 1 } else { b + 1 };
                let integrals = &row[start..start + count];
                start += count;
                if integrals.iter().all(|&value| value == 0.0) {
                    continue;
                }
                // The integral has the same value for eight orders of its
                // four functions: (ab|ce) = (ba|ce) = (ab|ec) = (ce|ab), and
                // their combinations. The terms below are those of all eight
                // orders. If two of the orders are the same integral, the
                // terms count it twice, so halve the value for each such
                // case: a = b, c = e, and (a, b) = (c, e).
                let w = &mut weighted[..count];
                let half = if a == b { 0.5 } else { 1.0 };
                for (w, &value) in w.iter_mut().zip(integrals) {
                    *w = half * value;
                }
                if count == c + 1 {
                    w[c] *= 0.5;
                }
                if c == a {
                    w[b] *= 0.5;
                }
                let w = &weighted[..count];
                let row_of = |i: usize| i * side..i * side + count;
                coulomb_ab += dot(&d[row_of(c)], w);
                add(&mut coulomb[row_of(c)], density_ab, w);
                exchange[a * side + c] += dot(&d[row_of(b)], w);
                exchange[b * side + c] += dot(&d[row_of(a)], w);
                add(&mut exchange[row_of(a)], d[b * side + c], w);
                add(&mut exchange[row_of(b)], d[a * side + c], w);
            }
            coulomb[a * side + b] += coulomb_ab;
        }
        // Each order of the Coulomb term appears twice in the eight orders.
        let coulomb = Matrix::from_fn(side, |i, j| {
            2.0 * (coulomb[i * side + j] + coulomb[j * side + i])
        });
        let exchange =
            Matrix::from_fn(side, |i, j| exchange[i * side + j] + exchange[j * side + i]);
        (
            self.transform.to_basis(coulomb),
            self.transform.to_basis(exchange),
        )
    }

    /// Transforms the stored integrals one orbital of the first set at a
    /// time. For each orbital `p`, the first step gives `(pν|λσ)` for each
    /// Cartesian function `ν` and each pair `λσ`. The second step gives
    /// `(pq|λσ)`. The last steps give `(pq|rs)`. The extra memory is about
    /// N³/2 numbers for N Cartesian functions.
    fn in_orbitals(&self, sets: [&[Vec<f64>]; 4]) -> OrbitalIntegrals {
        let [first, second, third, fourth] = sets.map(|set| {
            set.iter()
                .map(|orbital| self.transform.expand(orbital))
                .collect::<Vec<_>>()
        });
        let sizes = [first.len(), second.len(), third.len(), fourth.len()];
        let count = self.pairs.len();
        let side = self.side;
        let mut values = Vec::with_capacity(sizes.iter().product());
        // Row ν of `quarter` is (pν|λσ) for each pair λσ.
        let mut quarter = vec![0.0; side * count];
        let mut pair = vec![0.0; count];
        let mut full = Matrix::zeros(side);
        for p in &first {
            quarter.fill(0.0);
            let quartets = self.pairs.iter().enumerate().flat_map(|(one, ab)| {
                self.pairs[..=one]
                    .iter()
                    .enumerate()
                    .map(move |(two, cd)| (one, ab, two, cd))
            });
            for ((one, &(a, b), two, &(c, d)), &value) in quartets.zip(&self.values) {
                if value == 0.0 {
                    continue;
                }
                // (ab|cd) is also (ba|cd), and (cd|ab) and (dc|ab) if the
                // two pairs differ.
                quarter[b * count + two] += p[a] * value;
                if a != b {
                    quarter[a * count + two] += p[b] * value;
                }
                if one != two {
                    quarter[d * count + one] += p[c] * value;
                    if c != d {
                        quarter[c * count + one] += p[d] * value;
                    }
                }
            }
            for q in &second {
                pair.fill(0.0);
                for (&weight, row) in q.iter().zip(quarter.chunks_exact(count)) {
                    if weight == 0.0 {
                        continue;
                    }
                    for (sum, &value) in pair.iter_mut().zip(row) {
                        *sum += weight * value;
                    }
                }
                for (&(l, s), &value) in self.pairs.iter().zip(&pair) {
                    full[(l, s)] = value;
                    full[(s, l)] = value;
                }
                for r in &third {
                    // `full` is symmetric, so row λ times r is (pq|rσ) for
                    // each σ.
                    let half: Vec<f64> = full
                        .values()
                        .chunks_exact(side)
                        .map(|row| row.iter().zip(r).map(|(x, y)| x * y).sum())
                        .collect();
                    values.extend(
                        fourth
                            .iter()
                            .map(|s| half.iter().zip(s).map(|(x, y)| x * y).sum::<f64>()),
                    );
                }
            }
        }
        OrbitalIntegrals::new(sizes, values).expect("there is one value for each four orbitals")
    }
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

    #[test]
    fn the_spherical_functions_of_a_shell_are_orthonormal() {
        use crate::basis::BasisTable;
        use mm_core::Element;

        // One contracted shell and one primitive shell of each angular
        // momentum from 2 to 4.
        let text = "BASIS \"ao basis\" SPHERICAL\nNe D\n 3.0 0.4\n 0.9 0.7\nNe F\n 1.2 1.0\n\
                    Ne G\n 2.0 0.3\n 0.5 0.8\nNe D\n 0.3 1.0\n";
        let table = BasisTable::parse("test", text).unwrap();
        assert_eq!(table.form(), Form::Spherical);
        let shells = table.shells(Element::Neon).unwrap();
        let cartesian: Vec<Function> = shells
            .iter()
            .flat_map(|shell| functions(shell, 0, [0.2, -0.4, 1.1]))
            .collect();
        let transform = transform(shells.iter(), Form::Spherical, cartesian.len());
        let overlap = transform.to_basis(Matrix::from_fn(cartesian.len(), |i, j| {
            Pair::new(&cartesian[i], &cartesian[j]).overlap()
        }));
        // 5 + 7 + 9 + 5 functions.
        assert_eq!(overlap.side(), 26);
        // The shell of each function, and its index in the shell.
        let place = |k: usize| {
            let starts = [0, 5, 12, 21];
            let shell = starts.iter().rposition(|&start| k >= start).unwrap();
            (shell, k - starts[shell])
        };
        for k in 0..26 {
            for l in 0..26 {
                let value = overlap[(k, l)];
                let ((first, m), (second, n)) = (place(k), place(l));
                // Only functions with the same angular part overlap: a
                // function with itself, and the functions of one m in the
                // two d shells, 0 and 3.
                let d_shells = [first, second] == [0, 3] || [first, second] == [3, 0];
                let same_angular_part = m == n && (first == second || d_shells);
                if k == l {
                    assert!((value - 1.0).abs() < 1e-12, "{k}: {value}");
                } else if !same_angular_part {
                    assert!(value.abs() < 1e-12, "{k} {l}: {value}");
                }
            }
        }
    }
}
