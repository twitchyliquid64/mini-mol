//! One- and two-electron integrals over Gaussian basis functions, by the
//! McMurchie–Davidson scheme (J. Comput. Phys. 26, 218, 1978).
//!
//! The product of two Gaussians on different centres is a Gaussian centred
//! on a point between them. If the Gaussians have factors of x, y and z,
//! the product is a sum of derivatives of that Gaussian, called Hermite
//! Gaussians. A [`Pair`] holds the product of two basis functions in this
//! form. Each integral is then a sum over the Hermite Gaussians of one or
//! two pairs:
//!
//! - The overlap integral uses only the Hermite Gaussian of order zero.
//! - The nuclear attraction and electron repulsion integrals weight each
//!   Hermite Gaussian by a derivative of the Boys function. [`Coulomb`]
//!   calculates these derivatives.
//!
//! All quantities are in atomic units: bohr and hartree.

use std::f64::consts::PI;

use crate::basis::HIGHEST_ANGULAR_MOMENTUM;
use crate::gaussian::Function;

/// The highest power of one coordinate in a basis function.
const POWERS: usize = HIGHEST_ANGULAR_MOMENTUM as usize;
/// The highest power of one coordinate in the first derivative of a basis
/// function with respect to its centre. The gradient integrals need this
/// power.
const RAISED: usize = POWERS + 1;
/// The highest power of one coordinate in the second derivative of a basis
/// function. The kinetic energy integral needs this power.
const DERIVED: usize = POWERS + 2;
/// The number of Hermite orders along one axis in the product of the first
/// derivative of a basis function and the second derivative of a basis
/// function.
const ORDERS: usize = RAISED + DERIVED + 1;

/// The Hermite expansion coefficients along one axis, indexed by the power
/// of the first function, the power of the second function and the Hermite
/// order.
type Hermite = [[[f64; ORDERS]; DERIVED + 1]; RAISED + 1];

/// One of the two functions of a product.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Centre {
    First,
    Second,
}

/// A first derivative of the product of two functions: the derivative with
/// respect to the centre of one function, along one axis.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Derivative {
    /// The function whose centre moves.
    pub centre: Centre,
    /// The axis of the movement: 0 for x, 1 for y, 2 for z.
    pub axis: usize,
}

/// Returns the Hermite coefficients, along one axis, of the derivative of
/// the product of `x^i exp(-a x²)` and `x^j exp(-b x²)` with respect to the
/// centre of the function `centre`. `exponents` are `a` and `b`. `table` is
/// the result of [`hermite`] for powers up to `i + 1` and `j + 1`.
///
/// The derivative of `x^i exp(-a x²)` with respect to its centre is
/// `2a x^(i+1) exp(-a x²)` minus `i x^(i-1) exp(-a x²)`. The result is
/// therefore a sum of the coefficients for a power one higher and for a
/// power one lower.
pub(crate) fn derived(
    table: &Hermite,
    i: usize,
    j: usize,
    centre: Centre,
    exponents: (f64, f64),
) -> [f64; ORDERS] {
    let (higher, lower, exponent, power) = match centre {
        Centre::First => (
            &table[i + 1][j],
            i.checked_sub(1).map(|i| &table[i][j]),
            exponents.0,
            i,
        ),
        Centre::Second => (
            &table[i][j + 1],
            j.checked_sub(1).map(|j| &table[i][j]),
            exponents.1,
            j,
        ),
    };
    std::array::from_fn(|t| {
        2.0 * exponent * higher[t] - lower.map_or(0.0, |lower| power as f64 * lower[t])
    })
}

/// The product of one Gaussian primitive from each of two basis functions,
/// expanded in Hermite Gaussians about a point between the two centres.
#[derive(Debug, Clone, PartialEq)]
struct Product {
    /// The sum of the two exponents.
    exponent: f64,
    centre: [f64; 3],
    /// The coefficient of the Hermite Gaussian of each order along x, y and
    /// z, multiplied by the coefficients of the two primitives.
    hermite: Vec<([usize; 3], f64)>,
}

/// The product of two basis functions. Every integral is over one or two of
/// these charge distributions.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Pair {
    /// The sum of the powers of x, y and z of the two functions.
    order: usize,
    products: Vec<Product>,
}

impl Pair {
    pub(crate) fn new(a: &Function, b: &Function) -> Pair {
        Pair::build(a, b, None)
    }

    /// Returns the derivative `derivative` of the product of `a` and `b`.
    /// The result is not the product of two functions, but each integral
    /// over it is the derivative of the integral over the product.
    pub(crate) fn derived(a: &Function, b: &Function, derivative: Derivative) -> Pair {
        Pair::build(a, b, Some(derivative))
    }

    /// Returns the product of `a` and `b`, or its derivative `derivative`.
    fn build(a: &Function, b: &Function, derivative: Option<Derivative>) -> Pair {
        // The derivative has one more Hermite order along its axis.
        let highest = [0, 1, 2].map(|k| {
            a.powers[k] + b.powers[k] + usize::from(derivative.is_some_and(|d| d.axis == k))
        });
        let mut products = Vec::with_capacity(9);
        for pa in &a.gaussians {
            for pb in &b.gaussians {
                let exponent = pa.exponent + pb.exponent;
                let centre = [0, 1, 2]
                    .map(|k| (pa.exponent * a.centre[k] + pb.exponent * b.centre[k]) / exponent);
                let along = [0, 1, 2].map(|k| {
                    let (i, j) = (a.powers[k], b.powers[k]);
                    let q = a.centre[k] - b.centre[k];
                    match derivative {
                        Some(Derivative { centre, axis }) if axis == k => {
                            let table = hermite(i + 1, j + 1, pa.exponent, pb.exponent, q);
                            derived(&table, i, j, centre, (pa.exponent, pb.exponent))
                        }
                        _ => hermite(i, j, pa.exponent, pb.exponent, q)[i][j],
                    }
                });
                let weight = pa.weight * pb.weight;
                let mut hermite = Vec::new();
                for t in 0..=highest[0] {
                    for u in 0..=highest[1] {
                        for v in 0..=highest[2] {
                            let e = weight * along[0][t] * along[1][u] * along[2][v];
                            hermite.push(([t, u, v], e));
                        }
                    }
                }
                products.push(Product {
                    exponent,
                    centre,
                    hermite,
                });
            }
        }
        Pair {
            order: highest.iter().sum(),
            products,
        }
    }

    /// Returns the overlap integral: the integral of the product over all
    /// space.
    pub(crate) fn overlap(&self) -> f64 {
        self.products
            .iter()
            .map(|p| p.hermite[0].1 * (PI / p.exponent).powf(1.5))
            .sum()
    }

    /// Returns the integrals of the product times x, y and z, each measured
    /// from the origin.
    pub(crate) fn moment(&self) -> [f64; 3] {
        let mut moment = [0.0; 3];
        for p in &self.products {
            let volume = (PI / p.exponent).powf(1.5);
            for &(order, e) in &p.hermite {
                match order {
                    [0, 0, 0] => {
                        for (moment, centre) in moment.iter_mut().zip(p.centre) {
                            *moment += e * centre * volume;
                        }
                    }
                    [1, 0, 0] => moment[0] += e * volume,
                    [0, 1, 0] => moment[1] += e * volume,
                    [0, 0, 1] => moment[2] += e * volume,
                    _ => {}
                }
            }
        }
        moment
    }

    /// Returns the integral of the product divided by the distance from
    /// `point`. This is the repulsion energy between a unit charge at
    /// `point` and a unit charge of the same sign with the distribution of
    /// the product.
    pub(crate) fn potential_at(&self, point: [f64; 3], coulomb: &mut Coulomb) -> f64 {
        let mut sum = 0.0;
        for p in &self.products {
            let from = [0, 1, 2].map(|k| p.centre[k] - point[k]);
            coulomb.fill(self.order, p.exponent, from);
            let inner: f64 = p
                .hermite
                .iter()
                .map(|&(order, e)| e * coulomb.at(order))
                .sum();
            sum += 2.0 * PI / p.exponent * inner;
        }
        sum
    }

    /// Returns the two-electron integral `(ab|cd)`: the repulsion energy
    /// between a unit charge with the distribution of this product and a
    /// unit charge with the distribution of `other`. The tests compare the
    /// integrals over whole shells (`quartets.rs`) with this integral.
    #[cfg(test)]
    pub(crate) fn repulsion(&self, other: &Pair, coulomb: &mut Coulomb) -> f64 {
        let order = self.order + other.order;
        let mut sum = 0.0;
        for p in &self.products {
            for q in &other.products {
                let total = p.exponent + q.exponent;
                let from = [0, 1, 2].map(|k| p.centre[k] - q.centre[k]);
                coulomb.fill(order, p.exponent * q.exponent / total, from);
                let mut inner = 0.0;
                for &(a, ea) in &p.hermite {
                    for &(b, eb) in &q.hermite {
                        let sign = if (b[0] + b[1] + b[2]) % 2 == 0 {
                            1.0
                        } else {
                            -1.0
                        };
                        let at = [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
                        inner += sign * ea * eb * coulomb.at(at);
                    }
                }
                sum += 2.0 * PI.powf(2.5) / (p.exponent * q.exponent * total.sqrt()) * inner;
            }
        }
        sum
    }
}

/// Returns the kinetic energy integral between functions `a` and `b`: the
/// integral of `a` times −½∇² of `b`.
pub(crate) fn kinetic(a: &Function, b: &Function) -> f64 {
    let mut sum = 0.0;
    for pa in &a.gaussians {
        for pb in &b.gaussians {
            let (ea, eb) = (pa.exponent, pb.exponent);
            let width = (PI / (ea + eb)).sqrt();
            // For each axis, the overlap and the kinetic integral of the
            // two one-dimensional factors.
            let mut overlap = [0.0; 3];
            let mut motion = [0.0; 3];
            for k in 0..3 {
                let (i, j) = (a.powers[k], b.powers[k]);
                let q = a.centre[k] - b.centre[k];
                let table = hermite(i, j + 2, ea, eb, q);
                let s = |j: usize| table[i][j][0] * width;
                overlap[k] = s(j);
                // The second derivative of x^j exp(-b x²) is a sum of three
                // terms of the same form, with powers j-2, j and j+2.
                let lower = if j >= 2 {
                    (j * (j - 1)) as f64 * s(j - 2)
                } else {
                    0.0
                };
                motion[k] = -0.5
                    * (lower - 2.0 * eb * (2 * j + 1) as f64 * s(j) + 4.0 * eb * eb * s(j + 2));
            }
            sum += pa.weight
                * pb.weight
                * (motion[0] * overlap[1] * overlap[2]
                    + overlap[0] * motion[1] * overlap[2]
                    + overlap[0] * overlap[1] * motion[2]);
        }
    }
    sum
}

/// Returns the Hermite expansion coefficients, along one axis, of the
/// product of a Gaussian of exponent `a` times `x^i` and a Gaussian of
/// exponent `b` times `x^j`. `q` is the first centre minus the second.
///
/// The result contains the coefficients for each `i` up to `highest_i` and
/// each `j` up to `highest_j`. Element `[i][j][t]` is the coefficient of
/// the Hermite Gaussian of order `t`. It is zero for `t` above `i + j`.
pub(crate) fn hermite(highest_i: usize, highest_j: usize, a: f64, b: f64, q: f64) -> Hermite {
    assert!(
        highest_i <= RAISED && highest_j <= DERIVED,
        "a shell has an angular momentum of at most {POWERS}"
    );
    let p = a + b;
    let half = 0.5 / p;
    // The vectors from each of the two centres to the centre of the
    // product.
    let (from_a, from_b) = (-b * q / p, a * q / p);
    // One step of the recurrence: the coefficients for a power one higher
    // on the centre at the distance `from`.
    let raised = |lower: &[f64; ORDERS], from: f64, highest: usize| {
        let mut higher = [0.0; ORDERS];
        for t in 0..=highest {
            let below = if t > 0 { lower[t - 1] } else { 0.0 };
            let above = lower.get(t + 1).map_or(0.0, |e| (t + 1) as f64 * e);
            higher[t] = half * below + from * lower[t] + above;
        }
        higher
    };
    let mut e: Hermite = [[[0.0; ORDERS]; DERIVED + 1]; RAISED + 1];
    e[0][0][0] = (-a * b / p * q * q).exp();
    for j in 1..=highest_j {
        e[0][j] = raised(&e[0][j - 1], from_b, j);
    }
    for i in 1..=highest_i {
        let (lower, higher) = e.split_at_mut(i);
        let pairs = higher[0].iter_mut().zip(&lower[i - 1]);
        for (j, (higher, lower)) in pairs.enumerate().take(highest_j + 1) {
            *higher = raised(lower, from_a, i + j);
        }
    }
    e
}

/// A table of the integrals of Hermite Gaussians divided by the distance
/// from a point. These are derivatives of the Boys function, and every
/// Coulomb integral is a sum of them.
///
/// The table is a reusable workspace. Create one table and
/// [fill](Self::fill) it for each integral, so that the millions of
/// integrals do not each allocate a table.
#[derive(Debug, Clone, Default)]
pub(crate) struct Coulomb {
    /// The number of orders along one axis in the last call to
    /// [`fill`](Self::fill): the highest order plus one.
    side: usize,
    /// The integrals, indexed by the order of the Boys function and then
    /// by the orders along x, y and z.
    table: Vec<f64>,
    /// The Boys function of each order.
    boys: Vec<f64>,
}

impl Coulomb {
    pub(crate) fn new() -> Coulomb {
        Coulomb::default()
    }

    fn index(&self, order: [usize; 3]) -> usize {
        (order[0] * self.side + order[1]) * self.side + order[2]
    }

    /// Returns the integrals from the last call to [`fill`](Self::fill),
    /// indexed by `(t × side + u) × side + v` for the orders `t`, `u` and
    /// `v` along x, y and z, where `side` is the highest order plus one.
    pub(crate) fn values(&self) -> &[f64] {
        &self.table[..self.side * self.side * self.side]
    }

    /// Returns the integral for the Hermite Gaussian of `order` along x, y
    /// and z, from the last call to [`fill`](Self::fill).
    pub(crate) fn at(&self, order: [usize; 3]) -> f64 {
        self.table[self.index(order)]
    }

    /// Calculates the integrals for every order whose sum is at most
    /// `highest`, for a Gaussian of `exponent`. `from` is the vector from
    /// the point to the centre of the Gaussian.
    pub(crate) fn fill(&mut self, highest: usize, exponent: f64, from: [f64; 3]) {
        let side = highest + 1;
        // The number of elements for one order of the Boys function.
        let block = side * side * side;
        self.side = side;
        if self.table.len() < side * block {
            self.table.resize(side * block, 0.0);
            self.boys.resize(side, 0.0);
        }
        let squared: f64 = from.iter().map(|x| x * x).sum();
        boys(exponent * squared, &mut self.boys[..side]);
        let mut scale = 1.0;
        for n in 0..side {
            self.table[n * block] = scale * self.boys[n];
            scale *= -2.0 * exponent;
        }
        for sum in 1..=highest {
            for t in 0..=sum {
                for u in 0..=sum - t {
                    let v = sum - t - u;
                    // Use the recurrence along the first axis whose order
                    // is not zero.
                    let (axis, order) = match (t, u) {
                        (1.., _) => (0, t),
                        (0, 1..) => (1, u),
                        _ => (2, v),
                    };
                    let mut one = [t, u, v];
                    one[axis] -= 1;
                    let mut two = one;
                    let twice = order >= 2;
                    if twice {
                        two[axis] -= 1;
                    }
                    let (here, one, two) =
                        (self.index([t, u, v]), self.index(one), self.index(two));
                    for n in 0..=highest - sum {
                        let mut value = from[axis] * self.table[(n + 1) * block + one];
                        if twice {
                            value += (order - 1) as f64 * self.table[(n + 1) * block + two];
                        }
                        self.table[n * block + here] = value;
                    }
                }
            }
        }
    }
}

/// Calculates the Boys function at `x` for each order from 0 to the last
/// index of `f`: the integral from 0 to 1 of `t^(2n) exp(-x t²)`.
fn boys(x: f64, f: &mut [f64]) {
    let highest = f.len() - 1;
    let decay = (-x).exp();
    if x < 35.0 {
        // Calculate the highest order from a series of positive terms.
        // Then use downward recurrence, which is numerically stable.
        let mut term = 1.0 / (2 * highest + 1) as f64;
        let mut sum = term;
        let mut k = 1;
        while term > 1e-17 * sum {
            term *= 2.0 * x / (2 * (highest + k) + 1) as f64;
            sum += term;
            k += 1;
        }
        f[highest] = decay * sum;
        for n in (0..highest).rev() {
            f[n] = (2.0 * x * f[n + 1] + decay) / (2 * n + 1) as f64;
        }
    } else {
        // For large x, the integral to 1 equals the integral to infinity.
        // Upward recurrence is stable here.
        f[0] = 0.5 * (PI / x).sqrt();
        for n in 0..highest {
            f[n + 1] = ((2 * n + 1) as f64 * f[n] - decay) / (2.0 * x);
        }
    }
}

#[cfg(test)]
mod tests {
    use mm_core::Element;

    use super::*;
    use crate::basis::{BasisSet, Sto3g};

    /// Returns the Boys function, calculated by Simpson's rule.
    fn boys_by_sum(n: usize, x: f64) -> f64 {
        let steps = 20_000;
        let h = 1.0 / steps as f64;
        let f = |t: f64| t.powi(2 * n as i32) * (-x * t * t).exp();
        let mut sum = f(0.0) + f(1.0);
        for i in 1..steps {
            sum += f(i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
        }
        sum * h / 3.0
    }

    #[test]
    fn the_boys_function_is_its_integral() {
        for x in [0.0, 1e-9, 0.3, 2.0, 11.0, 34.9, 35.0, 60.0, 400.0] {
            // Four g functions need the Boys function up to order 16.
            let mut f = [0.0; 17];
            boys(x, &mut f);
            for (n, &value) in f.iter().enumerate() {
                let expected = boys_by_sum(n, x);
                assert!(
                    (value - expected).abs() < 1e-12 + 1e-9 * expected,
                    "F{n}({x}) = {value}, not {expected}"
                );
            }
        }
    }

    fn functions(element: Element, centre: [f64; 3]) -> Vec<Function> {
        let shells = Sto3g.shells(element).unwrap();
        shells
            .iter()
            .flat_map(|shell| crate::gaussian::functions(shell, 0, centre))
            .collect()
    }

    #[test]
    fn a_function_is_normalised_and_orthogonal_to_other_kinds_on_its_atom() {
        let sulfur = functions(Element::Sulfur, [0.3, -1.0, 2.0]);
        for (i, a) in sulfur.iter().enumerate() {
            for (j, b) in sulfur.iter().enumerate() {
                let overlap = Pair::new(a, b).overlap();
                let same_kind = a.powers == b.powers;
                if i == j {
                    assert!((overlap - 1.0).abs() < 1e-12, "{i}: {overlap}");
                } else if !same_kind {
                    // The two functions are an s and a p, or two p functions
                    // along different axes.
                    assert!(overlap.abs() < 1e-12, "{i} {j}: {overlap}");
                }
            }
        }
    }

    #[test]
    fn h2_integrals_match_szabo_and_ostlund() {
        // The reference values are for H2 at 1.4 bohr, from Szabo and
        // Ostlund, Modern Quantum Chemistry, section 3.5.2.
        let a = &functions(Element::Hydrogen, [0.0; 3])[0];
        let b = &functions(Element::Hydrogen, [0.0, 0.0, 1.4])[0];
        let close = |value: f64, expected: f64| (value - expected).abs() < 2e-4;
        let (aa, ab, bb) = (Pair::new(a, a), Pair::new(a, b), Pair::new(b, b));
        assert!(close(ab.overlap(), 0.6593));
        assert!(close(kinetic(a, a), 0.7600));
        assert!(close(kinetic(a, b), 0.2365));
        let mut coulomb = Coulomb::new();
        assert!(close(aa.potential_at([0.0; 3], &mut coulomb), 1.2266));
        assert!(close(
            aa.potential_at([0.0, 0.0, 1.4], &mut coulomb),
            0.6538
        ));
        assert!(close(ab.potential_at([0.0; 3], &mut coulomb), 0.5974));
        assert!(close(aa.repulsion(&aa, &mut coulomb), 0.7746));
        assert!(close(aa.repulsion(&bb, &mut coulomb), 0.5697));
        assert!(close(ab.repulsion(&aa, &mut coulomb), 0.4441));
        assert!(close(ab.repulsion(&ab, &mut coulomb), 0.2970));
    }

    #[test]
    fn kinetic_energy_is_symmetric_in_its_two_functions() {
        let carbon = functions(Element::Carbon, [0.0, 0.1, -0.2]);
        let oxygen = functions(Element::Oxygen, [1.1, -0.4, 1.7]);
        for a in &carbon {
            for b in &oxygen {
                let (ab, ba) = (kinetic(a, b), kinetic(b, a));
                assert!((ab - ba).abs() < 1e-12, "{ab} {ba}");
            }
        }
    }

    #[test]
    fn a_distant_charge_distribution_repels_as_a_point_charge() {
        // The square of a carbon 2p function is one unit of charge with no
        // dipole. At 50 bohr it acts as a point charge, apart from its
        // quadrupole.
        let carbon = functions(Element::Carbon, [0.0; 3]);
        let far = functions(Element::Hydrogen, [0.0, 50.0, 0.0]);
        let (near, far) = (
            Pair::new(&carbon[2], &carbon[2]),
            Pair::new(&far[0], &far[0]),
        );
        let mut coulomb = Coulomb::new();
        let repulsion = near.repulsion(&far, &mut coulomb);
        assert!((repulsion - 1.0 / 50.0).abs() < 1e-4, "{repulsion}");
        let moment = Pair::new(&carbon[0], &carbon[3]).moment();
        assert!(moment[0].abs() < 1e-12 && moment[1].abs() > 1e-3);
    }
}
