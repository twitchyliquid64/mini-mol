//! Electron repulsion integrals over whole shells.
//!
//! The integral of one quartet of primitives needs the table of Hermite
//! Coulomb integrals ([`Coulomb`]). The table depends only on the
//! exponents and the centres of the primitives, not on the powers of x, y
//! and z. This module calculates the table once for each quartet of
//! primitives, and uses it for all the functions of the four shells.
//!
//! In basis sets with general contractions, such as cc-pVTZ, several
//! shells of one atom use the same primitives. A [`Block`] holds all such
//! shells, so that their primitive integrals are also calculated once.

use std::f64::consts::PI;

use crate::gaussian::{Function, powers};
use crate::mcmurchie_davidson::{Coulomb, Derivative, derived, hermite};

/// The Cartesian functions of one or more shells of one atom with the same
/// angular momentum and the same exponents. Each shell is one contraction
/// of the primitives.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Block {
    /// The index of the nucleus that the functions are centred on.
    atom: usize,
    centre: [f64; 3],
    momentum: usize,
    exponents: Vec<f64>,
    /// The powers of x, y and z of each function of a shell.
    components: Vec<[usize; 3]>,
    /// For each component, the part of the normalisation that depends on
    /// its powers.
    angular: Vec<f64>,
    /// For each contraction: the index of its first Cartesian function, and
    /// the weight of each primitive without the angular part.
    contractions: Vec<(usize, Vec<f64>)>,
}

/// Returns the part of the normalisation of a Cartesian Gaussian that
/// depends only on its powers.
fn angular(powers: [usize; 3]) -> f64 {
    let product: f64 = powers
        .iter()
        .map(|&n| crate::gaussian::odd_factorial(n))
        .product();
    1.0 / product.sqrt()
}

/// Returns the blocks of `functions`, the Cartesian functions of a
/// molecule. The functions of one shell are consecutive, in the order of
/// [`powers`].
pub(crate) fn blocks(functions: &[Function]) -> Vec<Block> {
    let mut blocks: Vec<Block> = Vec::new();
    let mut first = 0;
    while first < functions.len() {
        let function = &functions[first];
        let momentum: usize = function.powers.iter().sum();
        let components: Vec<[usize; 3]> = powers(momentum).collect();
        let exponents: Vec<f64> = function.gaussians.iter().map(|g| g.exponent).collect();
        // The weight of each primitive of the first component, divided by
        // the angular part of the first component.
        let first_angular = angular(components[0]);
        let weights: Vec<f64> = function
            .gaussians
            .iter()
            .map(|g| g.weight / first_angular)
            .collect();
        let same = blocks.iter_mut().find(|block| {
            block.centre == function.centre
                && block.momentum == momentum
                && block.exponents == exponents
        });
        match same {
            Some(block) => block.contractions.push((first, weights)),
            None => blocks.push(Block {
                atom: function.atom,
                centre: function.centre,
                momentum,
                angular: components.iter().map(|&c| angular(c)).collect(),
                components,
                exponents,
                contractions: vec![(first, weights)],
            }),
        }
        first += (momentum + 1) * (momentum + 2) / 2;
    }
    blocks
}

/// The product of two blocks, or a first derivative of the product,
/// expanded in Hermite Gaussians.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct BlockPair {
    first: usize,
    second: usize,
    /// The highest sum of the Hermite orders of a term: the sum of the two
    /// angular momenta, plus one for a derivative.
    momentum: usize,
    /// For each pair of components (the component of the first block
    /// times the number of components of the second, plus the component
    /// of the second), the range of its terms in `orders` and in each
    /// [`Primitives::coefficients`].
    ranges: Vec<std::ops::Range<usize>>,
    /// The Hermite order along x, y and z of each term.
    orders: Vec<[usize; 3]>,
    /// Every Hermite order with a sum of at most `momentum`.
    all_orders: Vec<[usize; 3]>,
    /// The index in `all_orders` of the order of each term.
    order_index: Vec<usize>,
    primitives: Vec<Primitives>,
}

/// The product of one primitive of each block of a [`BlockPair`].
#[derive(Debug, Clone, PartialEq)]
struct Primitives {
    exponent: f64,
    centre: [f64; 3],
    /// The Hermite coefficient of each term of the pair.
    coefficients: Vec<f64>,
    /// The coefficient of each term when the pair is the second pair of an
    /// integral: the negative of the coefficient for an odd sum of the
    /// orders.
    signed: Vec<f64>,
    /// The product of the weights of the two primitives, for each pair of
    /// contractions (the contraction of the first block times the number of
    /// contractions of the second, plus the contraction of the second).
    weights: Vec<f64>,
}

impl BlockPair {
    pub(crate) fn new(blocks: &[Block], first: usize, second: usize) -> BlockPair {
        BlockPair::build(blocks, first, second, None)
    }

    /// Returns the derivative `derivative` of the product of the blocks
    /// `first` and `second`. Each integral over the result is the
    /// derivative of the integral over the product.
    pub(crate) fn derived(
        blocks: &[Block],
        first: usize,
        second: usize,
        derivative: Derivative,
    ) -> BlockPair {
        BlockPair::build(blocks, first, second, Some(derivative))
    }

    /// Returns the index of the nucleus of the first and of the second
    /// block.
    pub(crate) fn atoms(&self, blocks: &[Block]) -> [usize; 2] {
        [blocks[self.first].atom, blocks[self.second].atom]
    }

    /// Returns `true` if the two blocks are the same block.
    pub(crate) fn is_diagonal(&self) -> bool {
        self.first == self.second
    }

    /// Returns the product of the blocks `first` and `second`, or its
    /// derivative `derivative`.
    fn build(
        blocks: &[Block],
        first: usize,
        second: usize,
        derivative: Option<Derivative>,
    ) -> BlockPair {
        let (a, b) = (&blocks[first], &blocks[second]);
        // The derivative has one more Hermite order along its axis, and
        // needs the Hermite coefficients for a power one higher.
        let extra = [0, 1, 2].map(|k| usize::from(derivative.is_some_and(|d| d.axis == k)));
        let raised = usize::from(derivative.is_some());
        let mut ranges = Vec::new();
        let mut orders = Vec::new();
        for ca in &a.components {
            for cb in &b.components {
                let start = orders.len();
                for t in 0..=ca[0] + cb[0] + extra[0] {
                    for u in 0..=ca[1] + cb[1] + extra[1] {
                        for v in 0..=ca[2] + cb[2] + extra[2] {
                            orders.push([t, u, v]);
                        }
                    }
                }
                ranges.push(start..orders.len());
            }
        }
        let momentum = a.momentum + b.momentum + raised;
        let all_orders: Vec<[usize; 3]> = (0..=momentum)
            .flat_map(|t| {
                (0..=momentum - t).flat_map(move |u| (0..=momentum - t - u).map(move |v| [t, u, v]))
            })
            .collect();
        let order_index = orders
            .iter()
            .map(|order| {
                all_orders
                    .iter()
                    .position(|known| known == order)
                    .expect("the sum of the orders of a term is at most the momentum")
            })
            .collect();
        let signs: Vec<f64> = orders
            .iter()
            .map(|o| {
                if o.iter().sum::<usize>() % 2 == 0 {
                    1.0
                } else {
                    -1.0
                }
            })
            .collect();
        let primitives = a
            .exponents
            .iter()
            .enumerate()
            .flat_map(|(i, &ea)| {
                b.exponents
                    .iter()
                    .enumerate()
                    .map(move |(j, &eb)| (i, ea, j, eb))
            })
            .map(|(i, ea, j, eb)| {
                let exponent = ea + eb;
                let centre = [0, 1, 2].map(|k| (ea * a.centre[k] + eb * b.centre[k]) / exponent);
                let along = [0, 1, 2].map(|k| {
                    let q = a.centre[k] - b.centre[k];
                    hermite(a.momentum + raised, b.momentum + raised, ea, eb, q)
                });
                let mut coefficients = Vec::with_capacity(orders.len());
                for ca in &a.components {
                    for cb in &b.components {
                        let [ex, ey, ez] = [0, 1, 2].map(|k| match derivative {
                            Some(Derivative { centre, axis }) if axis == k => {
                                derived(&along[k], ca[k], cb[k], centre, (ea, eb))
                            }
                            _ => along[k][ca[k]][cb[k]],
                        });
                        for x in &ex[..=ca[0] + cb[0] + extra[0]] {
                            for y in &ey[..=ca[1] + cb[1] + extra[1]] {
                                for z in &ez[..=ca[2] + cb[2] + extra[2]] {
                                    coefficients.push(x * y * z);
                                }
                            }
                        }
                    }
                }
                let weights = a
                    .contractions
                    .iter()
                    .flat_map(|(_, wa)| b.contractions.iter().map(move |(_, wb)| wa[i] * wb[j]))
                    .collect();
                let signed = coefficients
                    .iter()
                    .zip(&signs)
                    .map(|(e, sign)| e * sign)
                    .collect();
                Primitives {
                    exponent,
                    centre,
                    coefficients,
                    signed,
                    weights,
                }
            })
            .collect();
        BlockPair {
            first,
            second,
            momentum,
            ranges,
            orders,
            all_orders,
            order_index,
            primitives,
        }
    }
}

/// A reusable workspace for [`quartet`].
#[derive(Debug, Default)]
pub(crate) struct Workspace {
    coulomb: Coulomb,
    /// The integral over one quartet of primitives, for each two pairs of
    /// components.
    primitive: Vec<f64>,
    /// For each pair of components of the second pair, and each Hermite
    /// order of the first pair: the sum over the terms of the second pair
    /// of the coefficient times the Coulomb integral of the sum of the
    /// orders.
    intermediate: Vec<f64>,
    /// The index in the Coulomb table of each Hermite order of the first
    /// pair.
    first_offsets: Vec<usize>,
    /// The index in the Coulomb table of the order of each term of the
    /// second pair.
    second_offsets: Vec<usize>,
}

/// Writes to `out` the integrals `(ab|cd)` of all functions of the two
/// block pairs, before the angular normalisation. If a block pair is a
/// derivative, the values are the derivatives of the integrals.
///
/// The order of the values has four levels. From the slowest to the
/// fastest, they are the pair of contractions of `one`, the pair of
/// contractions of `two`, the pair of components of `one` and the pair of
/// components of `two`. [`scatter`] reads the values in this order.
pub(crate) fn quartet(one: &BlockPair, two: &BlockPair, work: &mut Workspace, out: &mut Vec<f64>) {
    let (pairs_one, pairs_two) = (one.ranges.len(), two.ranges.len());
    let components = pairs_one * pairs_two;
    let contractions_one = one.primitives[0].weights.len();
    let contractions_two = two.primitives[0].weights.len();
    out.clear();
    out.resize(contractions_one * contractions_two * components, 0.0);
    work.primitive.resize(components, 0.0);
    let highest = one.momentum + two.momentum;
    // The index of the order [t, u, v] in the Coulomb table is linear in
    // the orders, so the index of a sum of two orders is the sum of their
    // indices.
    let side = highest + 1;
    let offset = |order: &[usize; 3]| (order[0] * side + order[1]) * side + order[2];
    work.first_offsets.clear();
    work.first_offsets.extend(one.all_orders.iter().map(offset));
    work.second_offsets.clear();
    work.second_offsets.extend(two.orders.iter().map(offset));
    let orders_one = one.all_orders.len();
    work.intermediate.resize(pairs_two * orders_one, 0.0);
    for p in &one.primitives {
        for q in &two.primitives {
            let total = p.exponent + q.exponent;
            let from = [0, 1, 2].map(|k| p.centre[k] - q.centre[k]);
            work.coulomb
                .fill(highest, p.exponent * q.exponent / total, from);
            let scale = 2.0 * PI.powf(2.5) / (p.exponent * q.exponent * total.sqrt());
            let table = work.coulomb.values();
            // The McMurchie–Davidson scheme in two steps: first the sum
            // over the terms of the second pair, then over the first pair.
            for (row, range) in work
                .intermediate
                .chunks_exact_mut(orders_one)
                .zip(&two.ranges)
            {
                let coefficients = &q.signed[range.clone()];
                let offsets = &work.second_offsets[range.clone()];
                for (value, &base) in row.iter_mut().zip(&work.first_offsets) {
                    *value = coefficients
                        .iter()
                        .zip(offsets)
                        .map(|(e, &offset)| e * table[base + offset])
                        .sum();
                }
            }
            for (values, range) in work.primitive.chunks_exact_mut(pairs_two).zip(&one.ranges) {
                let coefficients = &p.coefficients[range.clone()];
                let indices = &one.order_index[range.clone()];
                for (value, row) in values
                    .iter_mut()
                    .zip(work.intermediate.chunks_exact(orders_one))
                {
                    *value = scale
                        * coefficients
                            .iter()
                            .zip(indices)
                            .map(|(e, &index)| e * row[index])
                            .sum::<f64>();
                }
            }
            for (chunk, (wp, wq)) in out.chunks_exact_mut(components).zip(
                p.weights
                    .iter()
                    .flat_map(|wp| q.weights.iter().map(move |wq| (wp, wq))),
            ) {
                let weight = wp * wq;
                for (sum, value) in chunk.iter_mut().zip(&work.primitive) {
                    *sum += weight * value;
                }
            }
        }
    }
}

/// Returns the first function of each contraction of `first` and of
/// `second`, for each pair of contractions in the order of [`quartet`].
fn contraction_pairs(first: &Block, second: &Block) -> Vec<(usize, usize)> {
    first
        .contractions
        .iter()
        .flat_map(|(fa, _)| second.contractions.iter().map(move |(fb, _)| (*fa, *fb)))
        .collect()
}

/// Returns the index of each component of `first` and of `second`, and the
/// product of their angular parts, for each pair of components in the order
/// of [`quartet`].
fn component_pairs(first: &Block, second: &Block) -> Vec<(usize, usize, f64)> {
    first
        .angular
        .iter()
        .enumerate()
        .flat_map(|(ia, na)| {
            second
                .angular
                .iter()
                .enumerate()
                .map(move |(ib, nb)| (ia, ib, na * nb))
        })
        .collect()
}

/// Calls `visit(i, j, k, l, angular)` for each quartet of Cartesian
/// functions in the blocks of `one` and `two`, in the order of the values
/// of [`quartet`]. `angular` is the angular normalisation of the four
/// functions: the factor of the value of [`quartet`] in the integral
/// `(ij|kl)`.
pub(crate) fn each_quartet(
    blocks: &[Block],
    one: &BlockPair,
    two: &BlockPair,
    mut visit: impl FnMut(usize, usize, usize, usize, f64),
) {
    let [a, b, c, d] = [one.first, one.second, two.first, two.second].map(|i| &blocks[i]);
    let (contractions_one, components_one) = (contraction_pairs(a, b), component_pairs(a, b));
    let (contractions_two, components_two) = (contraction_pairs(c, d), component_pairs(c, d));
    for &(fa, fb) in &contractions_one {
        for &(fc, fd) in &contractions_two {
            for &(ia, ib, na) in &components_one {
                for &(ic, id, nc) in &components_two {
                    visit(fa + ia, fb + ib, fc + ic, fd + id, na * nc);
                }
            }
        }
    }
}

/// Calls `write(i, j, k, l, value)` for the integral `(ij|kl)` of each
/// quartet of Cartesian functions in the blocks of `one` and `two`.
/// `out` is the result of [`quartet`].
pub(crate) fn scatter(
    blocks: &[Block],
    one: &BlockPair,
    two: &BlockPair,
    out: &[f64],
    mut write: impl FnMut(usize, usize, usize, usize, f64),
) {
    let mut values = out.iter();
    each_quartet(blocks, one, two, |i, j, k, l, angular| {
        let value = values.next().expect("there is one value for each quartet");
        write(i, j, k, l, angular * value);
    });
}

#[cfg(test)]
mod tests {
    use mm_core::Element;

    use crate::basis::{BasisSet, BasisTable};
    use crate::gaussian::GaussianIntegrals;
    use crate::integrals::Integrals;
    use crate::system::system_of;

    #[test]
    fn the_integrals_of_whole_shells_equal_the_integrals_of_each_function() {
        // Both basis sets have d and f shells. cc-pVTZ has general
        // contractions.
        let atoms = [
            (Element::Carbon, [0.0, 0.1, -0.05]),
            (Element::Hydrogen, [0.3, 0.95, 0.6]),
        ];
        for basis in [BasisTable::cc_pvtz(), BasisTable::def2_tzvp()] {
            let integrals = GaussianIntegrals::new(&system_of(&atoms), &basis).unwrap();
            let blocks = super::blocks(&integrals.functions);
            if basis.name() == "cc-pVTZ" {
                // Some shells share a block.
                assert!(blocks.iter().any(|block| block.contractions.len() > 1));
            }
            let stored = integrals.repulsion();
            let mut coulomb = crate::mcmurchie_davidson::Coulomb::new();
            // Every 97th integral, so that the test takes little time.
            let mut checked = 0;
            for (index, (&(a, b), &(c, d))) in stored
                .quartets()
                .enumerate()
                .filter(|(index, _)| index % 97 == 0)
            {
                let pair = |i, j| {
                    crate::mcmurchie_davidson::Pair::new(
                        &integrals.functions[i],
                        &integrals.functions[j],
                    )
                };
                let expected = pair(a, b).repulsion(&pair(c, d), &mut coulomb);
                let found = stored.value(index);
                assert!(
                    (found - expected).abs() < 1e-11,
                    "({a}{b}|{c}{d}): {found} and {expected}"
                );
                checked += 1;
            }
            assert!(checked > 1000, "{checked}");
        }
    }
}
