//! Gaussian basis functions and the integrals over them.

use std::f64::consts::PI;
use std::num::NonZeroUsize;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Mutex, mpsc};
use std::thread;

use mm_core::AtomId;
use mm_space::Vec3;

use crate::NotComputed;
use crate::basis::{BasisSet, Form, Shell};
use crate::integrals::{GradientIntegrals, Integrals, OrbitalIntegrals, Repulsion};
use crate::matrix::Matrix;
use crate::mcmurchie_davidson::{Centre, Coulomb, Derivative, Pair, kinetic};
use crate::quartets::{
    Block, BlockPair, Derivatives, Workspace, blocks, each_quartet, quartet, quartet_gradient,
    scatter,
};
use crate::spherical::{Transform, coefficients};
use crate::system::{Nucleus, System};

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

impl Function {
    /// Returns the two parts of the derivative of the function with respect
    /// to its centre along `axis` (0 for x, 1 for y, 2 for z). The
    /// derivative is the first part minus the second part.
    ///
    /// The first part has a power one higher along the axis, and each
    /// weight multiplied by two times its exponent. The second part has a
    /// power one lower, and each weight multiplied by the power of the
    /// function. It is `None` if the power of the function is zero.
    fn derivative(&self, axis: usize) -> (Function, Option<Function>) {
        let power = self.powers[axis];
        let with = |power: usize, scale: &dyn Fn(f64) -> f64| {
            let mut powers = self.powers;
            powers[axis] = power;
            Function {
                powers,
                gaussians: self
                    .gaussians
                    .iter()
                    .map(|gaussian| Gaussian {
                        weight: gaussian.weight * scale(gaussian.exponent),
                        ..*gaussian
                    })
                    .collect(),
                ..*self
            }
        };
        let higher = with(power + 1, &|exponent| 2.0 * exponent);
        let lower = power
            .checked_sub(1)
            .map(|lower| with(lower, &|_| power as f64));
        (higher, lower)
    }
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
    /// The nuclei of the system, in atom order.
    nuclei: Vec<Nucleus>,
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
            nuclei: system.nuclei().to_vec(),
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
    ///
    /// The available processors calculate the integrals. Each integral is
    /// calculated one time and has one place in the result, so the result
    /// does not depend on the number of processors.
    fn repulsion(&self) -> StoredRepulsion {
        let blocks = &self.blocks;
        let pairs: Vec<BlockPair> = self
            .block_pairs()
            .map(|(a, b)| BlockPair::new(blocks, a, b))
            .collect();
        let bounds: Vec<f64> = {
            let (mut work, mut out) = (Workspace::default(), Vec::new());
            pairs
                .iter()
                .map(|pair| self.schwarz_bound(pair, &mut work, &mut out))
                .collect()
        };
        // Returns the results of `quartet` for pair `p` with each pair of
        // `kept_pairs`, in sequence.
        let row = |p: usize, work: &mut Workspace, out: &mut Vec<f64>| -> Vec<f64> {
            kept_pairs(&pairs, &bounds, p).fold(Vec::new(), |mut row, two| {
                quartet(&pairs[p], two, work, out);
                row.extend_from_slice(out);
                row
            })
        };
        let side = self.functions.len();
        let count = side * (side + 1) / 2;
        let mut values = vec![0.0; count * (count + 1) / 2];
        // Writes the integrals of `row(p)` to their places in `values`.
        let mut store = |p: usize, row: &[f64]| {
            let mut row = row.iter();
            for two in kept_pairs(&pairs, &bounds, p) {
                scatter(blocks, &pairs[p], two, &mut row, |i, j, k, l, value| {
                    values[triangle(triangle(i, j), triangle(k, l))] = value;
                });
            }
        };

        let threads = thread::available_parallelism()
            .map_or(1, NonZeroUsize::get)
            .min(pairs.len());
        if threads <= 1 {
            // Some targets, such as WebAssembly, cannot start a thread.
            let (mut work, mut out) = (Workspace::default(), Vec::new());
            for p in 0..pairs.len() {
                store(p, &row(p, &mut work, &mut out));
            }
        } else {
            // Each thread takes the next block pair that no thread has
            // taken, and sends its row to this thread, which stores it. The
            // time of a block pair increases with its index, so equal parts
            // of the list do not take equal times. The channel holds a
            // limited number of rows, so the rows that wait for this thread
            // use little memory.
            let next = AtomicUsize::new(0);
            let (sender, receiver) = mpsc::sync_channel::<(usize, Vec<f64>)>(2 * threads);
            thread::scope(|scope| {
                for _ in 0..threads {
                    let sender = sender.clone();
                    let (next, row, count) = (&next, &row, pairs.len());
                    scope.spawn(move || {
                        let (mut work, mut out) = (Workspace::default(), Vec::new());
                        loop {
                            let p = next.fetch_add(1, Ordering::Relaxed);
                            if p >= count {
                                break;
                            }
                            sender
                                .send((p, row(p, &mut work, &mut out)))
                                .expect("the receiver takes every row");
                        }
                    });
                }
                // The threads have the other senders. Without this one, the
                // channel closes when the last thread ends.
                drop(sender);
                for (p, row) in receiver {
                    store(p, &row);
                }
            });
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

/// Returns the block pairs up to pair `p` whose quartet with pair `p` has
/// a Schwarz bound that is not [`NEGLIGIBLE`]. `bounds` is the Schwarz
/// bound of each pair of `pairs`.
fn kept_pairs<'a>(
    pairs: &'a [BlockPair],
    bounds: &'a [f64],
    p: usize,
) -> impl Iterator<Item = &'a BlockPair> {
    pairs[..=p]
        .iter()
        .zip(&bounds[..=p])
        .filter(move |&(_, bound)| bounds[p] * bound > NEGLIGIBLE)
        .map(|(two, _)| two)
}

/// The largest Schwarz bound of a quartet of blocks whose integrals are
/// skipped ([`GaussianIntegrals::schwarz_bound`]).
const NEGLIGIBLE: f64 = 1e-12;

/// A pair of blocks and the derivatives of their product, for the gradient
/// of the two-electron integrals.
struct DerivedPair {
    pair: BlockPair,
    /// The Schwarz bound of the pair.
    bound: f64,
    /// The derivative of the product with respect to the centre of the
    /// first block, along x, y and z.
    first: Derivatives,
    /// The derivative of the product with respect to the centre of the
    /// second block, along x, y and z.
    second: Derivatives,
}

/// The density matrices over the Cartesian functions for the gradient of
/// the two-electron integrals.
struct Densities<'a> {
    /// The density matrix of all electrons.
    total: Matrix,
    /// The density matrices of the alpha and of the beta electrons.
    spins: [&'a Matrix; 2],
}

impl Densities<'_> {
    /// Returns the factor of the integral `(ij|kl)` in the repulsion energy
    /// of the electrons, as the mean of the eight orders of the four
    /// functions that give the same integral.
    ///
    /// The Coulomb part is the same for the eight orders. The exchange part
    /// has two different values: one that pairs `i` with `k`, and one that
    /// pairs `i` with `l`.
    fn factor(&self, i: usize, j: usize, k: usize, l: usize) -> f64 {
        let exchange: f64 = self
            .spins
            .iter()
            .map(|spin| spin[(i, k)] * spin[(j, l)] + spin[(i, l)] * spin[(j, k)])
            .sum();
        0.5 * self.total[(i, j)] * self.total[(k, l)] - 0.25 * exchange
    }
}

impl GaussianIntegrals {
    /// Returns the indices of each two blocks `(a, b)` with `b <= a`.
    fn block_pairs(&self) -> impl Iterator<Item = (usize, usize)> {
        (0..self.blocks.len()).flat_map(|a| (0..=a).map(move |b| (a, b)))
    }

    /// Returns the Schwarz bound of `pair`: the square root of the largest
    /// integral `(ij|ij)` of its function pairs.
    ///
    /// The Schwarz inequality is that `|(ij|kl)|` is at most the square
    /// root of `(ij|ij)(kl|kl)`. The product of the bounds of two block
    /// pairs is therefore a bound of their integrals. Most integrals
    /// between distant pairs can be skipped.
    fn schwarz_bound(&self, pair: &BlockPair, work: &mut Workspace, out: &mut Vec<f64>) -> f64 {
        quartet(pair, pair, work, out);
        let mut largest = 0.0_f64;
        scatter(
            &self.blocks,
            pair,
            pair,
            &mut out.iter(),
            |i, j, k, l, value| {
                if (i, j) == (k, l) {
                    largest = largest.max(value.abs());
                }
            },
        );
        largest.sqrt()
    }

    /// Returns each pair of blocks with its derivatives, in the order of
    /// [`block_pairs`](Self::block_pairs).
    fn derived_pairs(&self) -> Vec<DerivedPair> {
        let blocks = &self.blocks;
        let mut work = Workspace::default();
        let mut out = Vec::new();
        self.block_pairs()
            .map(|(a, b)| {
                let pair = BlockPair::new(blocks, a, b);
                let about = |centre: Centre| {
                    [0, 1, 2]
                        .map(|axis| BlockPair::derived(blocks, a, b, Derivative { centre, axis }))
                };
                DerivedPair {
                    bound: self.schwarz_bound(&pair, &mut work, &mut out),
                    pair,
                    first: about(Centre::First),
                    second: about(Centre::Second),
                }
            })
            .collect()
    }

    /// Returns, for each nucleus, the part of the gradient of the repulsion
    /// energy from the integrals of the block pair `one` with itself and
    /// with each block pair before it in `pairs`.
    fn repulsion_gradient_of_pair(
        &self,
        pairs: &[DerivedPair],
        one: usize,
        densities: &Densities<'_>,
        buffers: &mut Buffers,
    ) -> Vec<[f64; 3]> {
        let blocks = &self.blocks;
        let mut gradient = vec![[0.0; 3]; self.nuclei.len()];
        let first = &pairs[one];
        for (two, second) in pairs[..=one].iter().enumerate() {
            let [a, b] = first.pair.atoms(blocks);
            let [c, d] = second.pair.atoms(blocks);
            // The integrals do not change if the four blocks move together,
            // so four blocks on one nucleus give no gradient.
            if first.bound * second.bound <= NEGLIGIBLE || (a == b && a == c && a == d) {
                continue;
            }
            // The number of orders of the four blocks that give the same
            // integrals: the two blocks of each pair, and the two pairs.
            let same = |equal: bool| if equal { 1.0 } else { 2.0 };
            let orders =
                same(first.pair.is_diagonal()) * same(second.pair.is_diagonal()) * same(one == two);
            buffers.factors.clear();
            each_quartet(blocks, &first.pair, &second.pair, |i, j, k, l, angular| {
                buffers
                    .factors
                    .push(orders * angular * densities.factor(i, j, k, l));
            });
            // The derivatives with respect to the centres of three of the
            // four blocks. The derivative with respect to the fourth centre
            // is the negative of their sum. If the blocks of the second
            // pair are on one nucleus, that nucleus needs only the sum of
            // the derivatives with respect to the third and the fourth
            // centre, so the third is not calculated.
            let third = (c != d).then_some(&second.first);
            quartet_gradient(
                &first.pair,
                [&first.first, &first.second],
                &second.pair,
                third,
                &mut buffers.work,
                &mut buffers.out,
            );
            let moved = [a, b, c].into_iter().zip(buffers.out.as_chunks::<3>().0);
            for (atom, derivatives) in moved.take(if third.is_some() { 3 } else { 2 }) {
                let slope = [0, 1, 2].map(|axis: usize| {
                    buffers
                        .factors
                        .iter()
                        .zip(&derivatives[axis])
                        .map(|(factor, value)| factor * value)
                        .sum::<f64>()
                });
                add_scaled(&mut gradient[atom], 1.0, slope);
                add_scaled(&mut gradient[d], -1.0, slope);
            }
        }
        gradient
    }
}

/// The reusable buffers of one thread of
/// [`GaussianIntegrals::repulsion_gradient`].
#[derive(Default)]
struct Buffers {
    work: Workspace,
    /// The result of [`quartet_gradient`].
    out: [Vec<f64>; 9],
    /// The factor of each value of an element of `out` in the gradient.
    factors: Vec<f64>,
}

/// Adds `scale` times `vector` to `sum`.
fn add_scaled(sum: &mut [f64; 3], scale: f64, vector: [f64; 3]) {
    for (sum, value) in sum.iter_mut().zip(vector) {
        *sum += scale * value;
    }
}

impl GaussianIntegrals {
    /// Returns, for each nucleus, the sum over the Cartesian functions `i`
    /// and `j` of the derivative of a two-centre integral with respect to
    /// the position of the nucleus, times a weight. `term(i, j)` is the
    /// weight times the derivative with respect to the centre of function
    /// `i`, for `j < i`. The integral and the weight are symmetric in the
    /// two functions.
    ///
    /// A two-centre integral depends only on the vector between its two
    /// centres. Its derivative with respect to the second centre is
    /// therefore the negative of the derivative with respect to the first
    /// centre. The integral of two functions on the same nucleus does not
    /// change when the nucleus moves.
    fn two_centre_gradient(&self, mut term: impl FnMut(usize, usize) -> [f64; 3]) -> Vec<[f64; 3]> {
        let mut gradient = vec![[0.0; 3]; self.nuclei.len()];
        for (i, a) in self.functions.iter().enumerate() {
            for (j, b) in self.functions[..i].iter().enumerate() {
                if a.atom == b.atom {
                    continue;
                }
                // The pairs (i, j) and (j, i) give the same term.
                let value = term(i, j);
                add_scaled(&mut gradient[a.atom], 2.0, value);
                add_scaled(&mut gradient[b.atom], -2.0, value);
            }
        }
        gradient
    }

    /// Returns, for each nucleus, the sum over the Cartesian functions `i`
    /// and `j` of `density[i][j]` times the derivative of their nuclear
    /// attraction integral with respect to the position of the nucleus.
    fn attraction_gradient(&self, density: &Matrix) -> Vec<[f64; 3]> {
        let mut gradient = vec![[0.0; 3]; self.nuclei.len()];
        let mut coulomb = Coulomb::new();
        for (i, a) in self.functions.iter().enumerate() {
            for (j, b) in self.functions[..=i].iter().enumerate() {
                // The pairs (i, j) and (j, i) give the same term.
                let weight = if i == j { 1.0 } else { 2.0 } * density[(i, j)];
                if weight == 0.0 {
                    continue;
                }
                // For each axis, the derivatives with respect to the centres
                // of the two functions.
                let derived = [0, 1, 2].map(|axis| {
                    [Centre::First, Centre::Second]
                        .map(|centre| Pair::derived(a, b, Derivative { centre, axis }))
                });
                for (index, nucleus) in self.nuclei.iter().enumerate() {
                    // The attraction energy is the negative of the repulsion
                    // energy of `potential_at`.
                    let scale = -nucleus.charge * weight;
                    let [first, second] = [0, 1].map(|centre| {
                        [0, 1, 2].map(|axis: usize| {
                            derived[axis][centre].potential_at(nucleus.at_bohr, &mut coulomb)
                        })
                    });
                    add_scaled(&mut gradient[a.atom], scale, first);
                    add_scaled(&mut gradient[b.atom], scale, second);
                    // The integral does not change if the two functions and
                    // the nucleus move together. The derivative with respect
                    // to the position of the nucleus is therefore the
                    // negative of the sum of the other two derivatives.
                    add_scaled(&mut gradient[index], -scale, first);
                    add_scaled(&mut gradient[index], -scale, second);
                }
            }
        }
        gradient
    }
}

/// Returns the vectors of `values` as [`Vec3`].
fn vectors(values: Vec<[f64; 3]>) -> Vec<Vec3> {
    values.into_iter().map(Vec3::from).collect()
}

impl GradientIntegrals for GaussianIntegrals {
    fn overlap_gradient(&self, weights: &Matrix) -> Vec<Vec3> {
        let weights = self.transform.to_cartesian(weights);
        vectors(self.two_centre_gradient(|i, j| {
            let (a, b) = (&self.functions[i], &self.functions[j]);
            [0, 1, 2].map(|axis| {
                let centre = Centre::First;
                weights[(i, j)] * Pair::derived(a, b, Derivative { centre, axis }).overlap()
            })
        }))
    }

    fn core_gradient(&self, density: &Matrix) -> Vec<Vec3> {
        let density = self.transform.to_cartesian(density);
        let motion = self.two_centre_gradient(|i, j| {
            let (a, b) = (&self.functions[i], &self.functions[j]);
            [0, 1, 2].map(|axis| {
                let (higher, lower) = a.derivative(axis);
                let lower = lower.map_or(0.0, |lower| kinetic(&lower, b));
                density[(i, j)] * (kinetic(&higher, b) - lower)
            })
        });
        let attraction = self.attraction_gradient(&density);
        vectors(
            motion
                .into_iter()
                .zip(attraction)
                .map(|(motion, attraction)| [0, 1, 2].map(|k| motion[k] + attraction[k]))
                .collect(),
        )
    }

    /// Calculates the derivatives of the two-electron integrals of each
    /// quartet of blocks and multiplies them by the density matrices at
    /// once, so the memory does not depend on the number of integrals. The
    /// block pairs are divided between the available processors.
    fn repulsion_gradient(&self, alpha: &Matrix, beta: &Matrix) -> Vec<Vec3> {
        let (alpha, beta) = (
            self.transform.to_cartesian(alpha),
            self.transform.to_cartesian(beta),
        );
        let densities = Densities {
            total: Matrix::from_fn(self.functions.len(), |i, j| alpha[(i, j)] + beta[(i, j)]),
            spins: [&alpha, &beta],
        };
        let pairs = self.derived_pairs();
        // Each thread takes the next block pair that no thread has taken.
        // The time of a block pair increases with its index, so equal
        // parts of the list do not take equal times.
        let next = AtomicUsize::new(0);
        let work = || {
            let mut buffers = Buffers::default();
            std::iter::from_fn(|| {
                let one = next.fetch_add(1, Ordering::Relaxed);
                (one < pairs.len()).then(|| {
                    let part =
                        self.repulsion_gradient_of_pair(&pairs, one, &densities, &mut buffers);
                    (one, part)
                })
            })
            .collect::<Vec<_>>()
        };
        let threads = thread::available_parallelism()
            .map_or(1, NonZeroUsize::get)
            .min(pairs.len());
        let mut parts: Vec<(usize, Vec<[f64; 3]>)> = if threads <= 1 {
            // Some targets, such as WebAssembly, cannot start a thread.
            work()
        } else {
            thread::scope(|scope| {
                let handles: Vec<_> = (0..threads).map(|_| scope.spawn(work)).collect();
                handles
                    .into_iter()
                    .flat_map(|handle| handle.join().expect("the gradient does not panic"))
                    .collect()
            })
        };
        // Add the parts in the order of the block pairs, so that the result
        // does not depend on the threads.
        parts.sort_unstable_by_key(|&(one, _)| one);
        let total = parts
            .iter()
            .fold(vec![[0.0; 3]; self.nuclei.len()], |mut total, (_, part)| {
                for (sum, &vector) in total.iter_mut().zip(part) {
                    add_scaled(sum, 1.0, vector);
                }
                total
            });
        vectors(total)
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
    /// `(pq|λσ)`. The last steps give `(pq|rs)`. The orbitals of the first
    /// set run in parallel on the available processors. The extra memory
    /// of each thread is about N³/2 numbers for N Cartesian functions.
    fn in_orbitals(&self, sets: [&[Vec<f64>]; 4]) -> OrbitalIntegrals {
        let [first, second, third, fourth] = sets.map(|set| {
            set.iter()
                .map(|orbital| self.transform.expand(orbital))
                .collect::<Vec<_>>()
        });
        let sizes = [first.len(), second.len(), third.len(), fourth.len()];
        let count = self.pairs.len();
        let side = self.side;
        // The number of integrals of one orbital of the first set.
        let block = sizes[1] * sizes[2] * sizes[3];
        let mut values = vec![0.0; sizes[0] * block];
        if values.is_empty() {
            return OrbitalIntegrals::new(sizes, values).expect("no orbitals have no integrals");
        }
        let work = || OrbitalWork {
            quarter: vec![0.0; side * count],
            pair: vec![0.0; count],
            full: Matrix::zeros(side),
        };
        // Writes the integrals `(pq|rs)` of the orbital `p` to `out`.
        let transform = |p: &[f64], out: &mut [f64], work: &mut OrbitalWork| {
            let OrbitalWork {
                quarter,
                pair,
                full,
            } = work;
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
            for (q, out) in second.iter().zip(out.chunks_exact_mut(sizes[2] * sizes[3])) {
                pair.fill(0.0);
                for (&weight, row) in q.iter().zip(quarter.chunks_exact(count)) {
                    if weight == 0.0 {
                        continue;
                    }
                    for (sum, &value) in pair.iter_mut().zip(row) {
                        *sum += weight * value;
                    }
                }
                for (&(l, s), &value) in self.pairs.iter().zip(pair.iter()) {
                    full[(l, s)] = value;
                    full[(s, l)] = value;
                }
                for (r, out) in third.iter().zip(out.chunks_exact_mut(sizes[3])) {
                    // `full` is symmetric, so row λ times r is (pq|rσ) for
                    // each σ.
                    let half: Vec<f64> = full
                        .values()
                        .chunks_exact(side)
                        .map(|row| row.iter().zip(r).map(|(x, y)| x * y).sum())
                        .collect();
                    for (s, value) in fourth.iter().zip(out) {
                        *value = half.iter().zip(s).map(|(x, y)| x * y).sum();
                    }
                }
            }
        };

        let threads = thread::available_parallelism()
            .map_or(1, NonZeroUsize::get)
            .min(first.len());
        // Each orbital of the first set, and the part of `values` for its
        // integrals.
        let mut parts = first.iter().zip(values.chunks_exact_mut(block));
        if threads <= 1 {
            // Some targets, such as WebAssembly, cannot start a thread.
            let mut work = work();
            for (p, out) in parts {
                transform(p, out, &mut work);
            }
        } else {
            // Each thread takes the next orbital that no thread has taken.
            let parts = Mutex::new(&mut parts);
            thread::scope(|scope| {
                for _ in 0..threads {
                    scope.spawn(|| {
                        let mut work = work();
                        loop {
                            let next = parts.lock().expect("no thread panics with the lock").next();
                            let Some((p, out)) = next else {
                                break;
                            };
                            transform(p, out, &mut work);
                        }
                    });
                }
            });
        }
        OrbitalIntegrals::new(sizes, values).expect("there is one value for each four orbitals")
    }
}

/// The memory of one thread of [`StoredRepulsion::in_orbitals`].
struct OrbitalWork {
    /// Row ν is `(pν|λσ)` for each pair λσ.
    quarter: Vec<f64>,
    /// `(pq|λσ)` for each pair λσ.
    pair: Vec<f64>,
    /// `(pq|λσ)` for each λ and σ.
    full: Matrix,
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

    /// Returns a symmetric matrix of side `side` with elements between −1
    /// and 1 that have no pattern.
    fn any_symmetric(side: usize) -> Matrix {
        Matrix::from_fn(side, |i, j| {
            ((7 * i.min(j) + 3 * i.max(j) + 1) as f64).sin()
        })
    }

    /// Three atoms with no symmetry, in ångströms.
    const ATOMS: [(mm_core::Element, [f64; 3]); 3] = [
        (mm_core::Element::Oxygen, [0.0, 0.1, -0.05]),
        (mm_core::Element::Carbon, [1.1, -0.2, 0.3]),
        (mm_core::Element::Hydrogen, [-0.4, 0.85, 0.5]),
    ];

    /// Returns the basis sets of the gradient tests: a Cartesian basis set
    /// with d shells, a spherical basis set, and a spherical basis set with
    /// shells of each angular momentum up to g, the highest that the crate
    /// accepts.
    fn bases() -> [crate::basis::BasisTable; 3] {
        use crate::basis::BasisTable;

        let text = "BASIS \"ao basis\" SPHERICAL\nO S\n 1.3 1.0\nO G\n 1.9 0.3\n 0.8 0.8\n\
                    C P\n 0.9 1.0\nC F\n 1.1 1.0\nH D\n 0.7 1.0\nH G\n 0.6 1.0\n";
        [
            BasisTable::pople_6_31g_star(),
            BasisTable::cc_pvdz(),
            BasisTable::parse("high momentum", text).unwrap(),
        ]
    }

    /// Returns the largest difference between `gradient` and the central
    /// finite differences of `value`. `value` takes the integrals of
    /// [`ATOMS`] in `basis` with one nucleus moved.
    fn largest_error(
        basis: &crate::basis::BasisTable,
        gradient: &[Vec3],
        value: impl Fn(&GaussianIntegrals) -> f64,
    ) -> f64 {
        // The movement of a nucleus, in bohr.
        let step = 1e-4;
        let moved = |atom: usize, axis: usize, sign: f64| {
            let mut atoms = ATOMS;
            atoms[atom].1[axis] += sign * step * crate::BOHR_IN_ANGSTROM;
            let system = crate::system::system_of(&atoms);
            value(&GaussianIntegrals::new(&system, basis).unwrap())
        };
        (0..ATOMS.len())
            .flat_map(|atom| (0..3).map(move |axis| (atom, axis)))
            .map(|(atom, axis)| {
                let expected = (moved(atom, axis, 1.0) - moved(atom, axis, -1.0)) / (2.0 * step);
                let found: [f64; 3] = gradient[atom].into();
                (found[axis] - expected).abs()
            })
            .fold(0.0, f64::max)
    }

    #[test]
    fn the_overlap_gradient_is_the_slope_of_the_weighted_overlap() {
        for basis in bases() {
            let system = crate::system::system_of(&ATOMS);
            let integrals = GaussianIntegrals::new(&system, &basis).unwrap();
            let weights = any_symmetric(integrals.size());
            let gradient = integrals.overlap_gradient(&weights);
            let error = largest_error(&basis, &gradient, |moved| weights.dot(&moved.overlap()));
            assert!(error < 1e-7, "{error}");
            assert!(gradient.iter().any(|vector| vector.length() > 0.1));
        }
    }

    #[test]
    fn the_core_gradient_is_the_slope_of_the_one_electron_energy() {
        for basis in bases() {
            let system = crate::system::system_of(&ATOMS);
            let integrals = GaussianIntegrals::new(&system, &basis).unwrap();
            let density = any_symmetric(integrals.size());
            let gradient = integrals.core_gradient(&density);
            // The trace of the density matrix times the core Hamiltonian.
            let energy = |moved: &GaussianIntegrals| {
                let attraction: f64 = moved
                    .nuclei
                    .iter()
                    .map(|nucleus| {
                        nucleus.charge * density.dot(&moved.potential_at(nucleus.at_bohr))
                    })
                    .sum();
                density.dot(&moved.kinetic()) - attraction
            };
            let error = largest_error(&basis, &gradient, energy);
            assert!(error < 1e-6, "{error}");
            assert!(gradient.iter().any(|vector| vector.length() > 0.1));
        }
    }

    #[test]
    fn the_repulsion_gradient_is_the_slope_of_the_repulsion_energy() {
        for basis in bases() {
            let system = crate::system::system_of(&ATOMS);
            let integrals = GaussianIntegrals::new(&system, &basis).unwrap();
            let side = integrals.size();
            let alpha = any_symmetric(side);
            let beta = Matrix::from_fn(side, |i, j| ((5 * i.min(j) + 2 * i.max(j)) as f64).cos());
            let total = Matrix::from_fn(side, |i, j| alpha[(i, j)] + beta[(i, j)]);
            let gradient = integrals.repulsion_gradient(&alpha, &beta);
            // The Coulomb energy of all electrons, minus the exchange
            // energy of the electrons of each spin.
            let energy = |moved: &GaussianIntegrals| {
                let repulsion = moved.repulsion();
                let (coulomb, _) = repulsion.coulomb_exchange(&total);
                let exchange: f64 = [&alpha, &beta]
                    .iter()
                    .map(|spin| spin.dot(&repulsion.coulomb_exchange(spin).1))
                    .sum();
                0.5 * (total.dot(&coulomb) - exchange)
            };
            let error = largest_error(&basis, &gradient, energy);
            let largest = gradient.iter().map(|v| v.length()).fold(0.0, f64::max);
            assert!(error < 1e-7 * largest, "{error} of {largest}");
            assert!(largest > 1.0);
        }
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
