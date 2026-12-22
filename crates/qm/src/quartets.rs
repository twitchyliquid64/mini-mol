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

/// A reusable workspace for [`quartet`] and [`quartet_gradient`].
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
    /// The index in the Coulomb table of each Hermite order of a
    /// derivative of the first pair.
    raised_offsets: Vec<usize>,
    /// The index in the Coulomb table of the order of each term of the
    /// derivative of the second pair along x, y and z.
    derived_offsets: [Vec<usize>; 3],
}

/// Returns the index in a Coulomb table with `side` orders along each axis
/// of the Hermite order `order`. The index is linear in the orders, so the
/// index of a sum of two orders is the sum of their indices.
fn offset(side: usize, order: &[usize; 3]) -> usize {
    (order[0] * side + order[1]) * side + order[2]
}

/// The first step of the McMurchie–Davidson scheme for one quartet of
/// primitives. Writes to `intermediate`, for each pair of components of
/// `two` and each offset of `first_offsets`, the sum over the terms of
/// the pair of the coefficient times the value of `table` at the sum of
/// the two offsets.
///
/// `table` is the Coulomb table. `first_offsets` are the offsets of the
/// Hermite orders of the first pair. `signed` and `second_offsets` are the
/// signed coefficient and the offset of each term of `two`.
fn sum_second_pair(
    table: &[f64],
    first_offsets: &[usize],
    two: &BlockPair,
    signed: &[f64],
    second_offsets: &[usize],
    intermediate: &mut [f64],
) {
    for (row, range) in intermediate
        .chunks_exact_mut(first_offsets.len())
        .zip(&two.ranges)
    {
        let coefficients = &signed[range.clone()];
        let offsets = &second_offsets[range.clone()];
        for (value, &base) in row.iter_mut().zip(first_offsets) {
            *value = coefficients
                .iter()
                .zip(offsets)
                .map(|(e, &offset)| e * table[base + offset])
                .sum();
        }
    }
}

/// The second step of the McMurchie–Davidson scheme for one quartet of
/// primitives. Writes to `primitive`, for each pair of components of `one`
/// and each row of `intermediate`, `scale` times the sum over the terms of
/// the pair of the coefficient times the element of the row for the order
/// of the term.
///
/// `intermediate` is the result of [`sum_second_pair`], with rows of
/// `orders` elements. `coefficients` has the coefficient of each term of
/// `one`.
fn sum_first_pair(
    one: &BlockPair,
    coefficients: &[f64],
    intermediate: &[f64],
    orders: usize,
    scale: f64,
    primitive: &mut [f64],
) {
    let rows = intermediate.len() / orders;
    for (values, range) in primitive.chunks_exact_mut(rows).zip(&one.ranges) {
        let coefficients = &coefficients[range.clone()];
        let indices = &one.order_index[range.clone()];
        for (value, row) in values.iter_mut().zip(intermediate.chunks_exact(orders)) {
            *value = scale
                * coefficients
                    .iter()
                    .zip(indices)
                    .map(|(e, &index)| e * row[index])
                    .sum::<f64>();
        }
    }
}

/// Adds the integrals `primitive` of one quartet of primitives to `out`,
/// for each two pairs of contractions. `p` and `q` are the primitives of
/// the first and of the second pair.
fn add_contractions(out: &mut [f64], primitive: &[f64], p: &Primitives, q: &Primitives) {
    for (chunk, (wp, wq)) in out.chunks_exact_mut(primitive.len()).zip(
        p.weights
            .iter()
            .flat_map(|wp| q.weights.iter().map(move |wq| (wp, wq))),
    ) {
        let weight = wp * wq;
        for (sum, value) in chunk.iter_mut().zip(primitive) {
            *sum += weight * value;
        }
    }
}

/// Returns the factor of the integral over the Hermite Gaussians of the
/// primitives `p` and `q` that the Coulomb table does not include.
fn primitive_scale(p: &Primitives, q: &Primitives) -> f64 {
    let total = p.exponent + q.exponent;
    2.0 * PI.powf(2.5) / (p.exponent * q.exponent * total.sqrt())
}

/// Calculates the Coulomb table of `coulomb` for the primitives `p` and
/// `q`, for every order whose sum is at most `highest`.
fn fill(coulomb: &mut Coulomb, highest: usize, p: &Primitives, q: &Primitives) {
    let total = p.exponent + q.exponent;
    let from = [0, 1, 2].map(|k| p.centre[k] - q.centre[k]);
    coulomb.fill(highest, p.exponent * q.exponent / total, from);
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
    let side = highest + 1;
    work.first_offsets.clear();
    work.first_offsets
        .extend(one.all_orders.iter().map(|order| offset(side, order)));
    work.second_offsets.clear();
    work.second_offsets
        .extend(two.orders.iter().map(|order| offset(side, order)));
    let orders_one = one.all_orders.len();
    work.intermediate.resize(pairs_two * orders_one, 0.0);
    for p in &one.primitives {
        for q in &two.primitives {
            fill(&mut work.coulomb, highest, p, q);
            // The McMurchie–Davidson scheme in two steps: first the sum
            // over the terms of the second pair, then over the first pair.
            sum_second_pair(
                work.coulomb.values(),
                &work.first_offsets,
                two,
                &q.signed,
                &work.second_offsets,
                &mut work.intermediate,
            );
            sum_first_pair(
                one,
                &p.coefficients,
                &work.intermediate,
                orders_one,
                primitive_scale(p, q),
                &mut work.primitive,
            );
            add_contractions(out, &work.primitive, p, q);
        }
    }
}

/// The derivatives of the product of two blocks with respect to the
/// centre of one block, along x, y and z ([`BlockPair::derived`]).
pub(crate) type Derivatives = [BlockPair; 3];

/// Writes to `out` the derivatives of the integrals `(ab|cd)` of all
/// functions of the block pairs `one` and `two` with respect to the
/// centres of their blocks, before the angular normalisation.
///
/// `about_one` has the derivatives of `one` with respect to the centre of
/// its first and of its second block. `about_two` has the derivatives of
/// `two` with respect to the centre of its first block, or `None` if the
/// caller does not need them.
///
/// Elements 0 to 2 of `out` are the derivatives with respect to the first
/// centre of `one` along x, y and z. Elements 3 to 5 are those of the
/// second centre of `one`. Elements 6 to 8 are those of the first centre
/// of `two`, and are empty if `about_two` is `None`. Each element has the
/// order of the values of [`quartet`].
///
/// The result is the same as [`quartet`] with each derivative in turn.
/// This function calculates the Coulomb table of each quartet of
/// primitives once for all derivatives, and the sum over the terms of
/// `two` once for the six derivatives of `one`.
pub(crate) fn quartet_gradient(
    one: &BlockPair,
    about_one: [&Derivatives; 2],
    two: &BlockPair,
    about_two: Option<&Derivatives>,
    work: &mut Workspace,
    out: &mut [Vec<f64>; 9],
) {
    let (pairs_one, pairs_two) = (one.ranges.len(), two.ranges.len());
    let components = pairs_one * pairs_two;
    let contractions_one = one.primitives[0].weights.len();
    let contractions_two = two.primitives[0].weights.len();
    let needed = if about_two.is_some() { 9 } else { 6 };
    for (index, out) in out.iter_mut().enumerate() {
        out.clear();
        if index < needed {
            out.resize(contractions_one * contractions_two * components, 0.0);
        }
    }
    work.primitive.resize(components, 0.0);
    // A derivative has one more Hermite order than the product.
    let highest = one.momentum + two.momentum + 1;
    let side = highest + 1;
    let offsets = |to: &mut Vec<usize>, orders: &[[usize; 3]]| {
        to.clear();
        to.extend(orders.iter().map(|order| offset(side, order)));
    };
    // The six derivatives of `one` have the same list of all orders.
    let raised_orders = &about_one[0][0].all_orders;
    offsets(&mut work.raised_offsets, raised_orders);
    offsets(&mut work.first_offsets, &one.all_orders);
    offsets(&mut work.second_offsets, &two.orders);
    for (to, derived) in work
        .derived_offsets
        .iter_mut()
        .zip(about_two.into_iter().flatten())
    {
        offsets(to, &derived.orders);
    }
    let (raised, plain) = (raised_orders.len(), one.all_orders.len());
    for (index_p, p) in one.primitives.iter().enumerate() {
        for (index_q, q) in two.primitives.iter().enumerate() {
            fill(&mut work.coulomb, highest, p, q);
            let scale = primitive_scale(p, q);
            let table = work.coulomb.values();

            // The derivatives of `one`, with the product `two`.
            work.intermediate.resize(pairs_two * raised, 0.0);
            sum_second_pair(
                table,
                &work.raised_offsets,
                two,
                &q.signed,
                &work.second_offsets,
                &mut work.intermediate,
            );
            let derived_one = about_one.into_iter().flatten();
            for (derived, out) in derived_one.zip(out.iter_mut()) {
                let coefficients = &derived.primitives[index_p].coefficients;
                sum_first_pair(
                    derived,
                    coefficients,
                    &work.intermediate,
                    raised,
                    scale,
                    &mut work.primitive,
                );
                add_contractions(out, &work.primitive, p, q);
            }

            // The product `one`, with the derivatives of `two`.
            work.intermediate.resize(pairs_two * plain, 0.0);
            let derived_two = about_two.into_iter().flatten().zip(&work.derived_offsets);
            for ((derived, second_offsets), out) in derived_two.zip(&mut out[6..]) {
                sum_second_pair(
                    table,
                    &work.first_offsets,
                    derived,
                    &derived.primitives[index_q].signed,
                    second_offsets,
                    &mut work.intermediate,
                );
                sum_first_pair(
                    one,
                    &p.coefficients,
                    &work.intermediate,
                    plain,
                    scale,
                    &mut work.primitive,
                );
                add_contractions(out, &work.primitive, p, q);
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
/// `values` gives the result of [`quartet`]. The function takes one value
/// for each quartet of functions and leaves the others, so one iterator
/// can give the results of several quartets of blocks in sequence.
///
/// # Panics
///
/// Panics if `values` ends before the last quartet of functions.
pub(crate) fn scatter<'a>(
    blocks: &[Block],
    one: &BlockPair,
    two: &BlockPair,
    values: &mut impl Iterator<Item = &'a f64>,
    mut write: impl FnMut(usize, usize, usize, usize, f64),
) {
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
