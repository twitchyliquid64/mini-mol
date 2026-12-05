//! The integrals Hartree–Fock is made of, over Gaussian basis functions,
//! by the scheme of McMurchie and Davidson (J. Comput. Phys. 26, 218,
//! 1978).
//!
//! The product of two Gaussians on different centres is a Gaussian on a
//! point between them, and with powers of x, y and z in front it is a
//! sum of that Gaussian's derivatives, the Hermite Gaussians. A [`Pair`]
//! is two basis functions written out that way. Every integral is then
//! a sum over the Hermite Gaussians of one pair or two: for overlap,
//! only the plain one counts; for the attraction to a point charge and
//! the repulsion of two pairs, each counts by a derivative of the Boys
//! function, which [`Coulomb`] works out.
//!
//! Everything is in atomic units: bohr and hartree.

use std::f64::consts::PI;

use crate::basis::Function;

/// The highest power of x, y and z together that two pairs of s and p
/// functions bring: one from each of four functions.
const HIGHEST: usize = 4;
const SIDE: usize = HIGHEST + 1;

/// One Gaussian of each of two basis functions, multiplied together: a
/// Gaussian at a point between the two centres, as a sum of its Hermite
/// Gaussians.
#[derive(Debug, Clone, PartialEq)]
struct Product {
    /// The sum of the two exponents.
    exponent: f64,
    centre: [f64; 3],
    /// How much of the Hermite Gaussian of each order along x, y and z,
    /// with the two functions' weights multiplied in.
    hermite: Vec<([usize; 3], f64)>,
}

/// Two basis functions multiplied together: the electron density one
/// electron has from them, and what every integral is over.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Pair {
    /// The powers of x, y and z of the two functions, added.
    order: usize,
    products: Vec<Product>,
}

impl Pair {
    pub(crate) fn new(a: &Function, b: &Function) -> Pair {
        let mut products = Vec::with_capacity(9);
        for pa in &a.primitives {
            for pb in &b.primitives {
                let exponent = pa.exponent + pb.exponent;
                let centre = [0, 1, 2]
                    .map(|k| (pa.exponent * a.centre[k] + pb.exponent * b.centre[k]) / exponent);
                let along = [0, 1, 2].map(|k| {
                    hermite(
                        a.powers[k],
                        b.powers[k],
                        pa.exponent,
                        pb.exponent,
                        a.centre[k] - b.centre[k],
                    )
                });
                let weight = pa.weight * pb.weight;
                let mut hermite = Vec::new();
                for t in 0..=a.powers[0] + b.powers[0] {
                    for u in 0..=a.powers[1] + b.powers[1] {
                        for v in 0..=a.powers[2] + b.powers[2] {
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
            order: a.powers.iter().chain(&b.powers).sum(),
            products,
        }
    }

    /// The integral of the two functions' product over all space: how
    /// much they overlap.
    pub(crate) fn overlap(&self) -> f64 {
        self.products
            .iter()
            .map(|p| p.hermite[0].1 * (PI / p.exponent).powf(1.5))
            .sum()
    }

    /// The integral of the product times x, y and z, each measured from
    /// the origin.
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

    /// The energy of one unit of charge at `point` with a unit of charge
    /// of the same sign spread as the product is: the integral of the
    /// product over the distance from `point`.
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

    /// The energy of repulsion between a unit of charge spread as this
    /// product is and one spread as `other` is: the two-electron
    /// integral, `(ab|cd)`.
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

/// The energy of motion of an electron between functions `a` and `b`:
/// the integral of `a` times minus half the Laplacian of `b`.
pub(crate) fn kinetic(a: &Function, b: &Function) -> f64 {
    let mut sum = 0.0;
    for pa in &a.primitives {
        for pb in &b.primitives {
            let (ea, eb) = (pa.exponent, pb.exponent);
            let width = (PI / (ea + eb)).sqrt();
            // Along each axis, the overlap and the kinetic integral of
            // the two one-dimensional halves.
            let mut overlap = [0.0; 3];
            let mut motion = [0.0; 3];
            for k in 0..3 {
                let (i, j) = (a.powers[k], b.powers[k]);
                let q = a.centre[k] - b.centre[k];
                let s = |j: usize| hermite(i, j, ea, eb, q)[0] * width;
                overlap[k] = s(j);
                // The second derivative of x^j exp(-b x²) is three terms
                // of the same kind, with powers j-2, j and j+2.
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

/// How much of each Hermite Gaussian makes up, along one axis, the
/// product of a Gaussian of exponent `a` times `x^i` and one of exponent
/// `b` times `x^j`, their centres `q` apart (the first less the second):
/// the Hermite Gaussian of order `t` at index `t`, up to `i + j`.
///
/// For `i` up to 1 and `j` up to 3, which is what s and p functions and
/// their second derivatives ask.
fn hermite(i: usize, j: usize, a: f64, b: f64, q: f64) -> [f64; 6] {
    assert!(i <= 1 && j <= 3, "no more than p functions");
    let p = a + b;
    let half = 0.5 / p;
    // From the product's centre to each of the two.
    let (to_a, to_b) = (-b * q / p, a * q / p);
    let mut e = [[[0.0; 6]; 4]; 2];
    e[0][0][0] = (-a * b / p * q * q).exp();
    for jj in 1..=j {
        for t in 0..=jj {
            let below = if t > 0 { e[0][jj - 1][t - 1] } else { 0.0 };
            e[0][jj][t] =
                half * below + to_b * e[0][jj - 1][t] + (t + 1) as f64 * e[0][jj - 1][t + 1];
        }
    }
    if i == 1 {
        for t in 0..=j + 1 {
            let below = if t > 0 { e[0][j][t - 1] } else { 0.0 };
            e[1][j][t] = half * below + to_a * e[0][j][t] + (t + 1) as f64 * e[0][j][t + 1];
        }
    }
    e[i][j]
}

/// The integrals of a Hermite Gaussian of each order over the distance
/// from a point: the derivatives of the Boys function that every
/// Coulomb integral is a sum of.
///
/// It is its own working room, kept between integrals so that none is
/// asked for anew for each of the millions there are.
#[derive(Debug, Clone)]
pub(crate) struct Coulomb {
    /// By order of the Boys function, then the orders along x, y and z.
    table: [[f64; SIDE * SIDE * SIDE]; SIDE],
}

impl Coulomb {
    pub(crate) fn new() -> Coulomb {
        Coulomb {
            table: [[0.0; SIDE * SIDE * SIDE]; SIDE],
        }
    }

    fn index(order: [usize; 3]) -> usize {
        (order[0] * SIDE + order[1]) * SIDE + order[2]
    }

    /// The integral for the Hermite Gaussian of `order` along x, y and
    /// z, as last [filled](Self::fill).
    fn at(&self, order: [usize; 3]) -> f64 {
        self.table[0][Coulomb::index(order)]
    }

    /// Works out the integrals for every order adding up to no more than
    /// `highest`, for a Gaussian of `exponent` whose centre is `from`
    /// the point.
    fn fill(&mut self, highest: usize, exponent: f64, from: [f64; 3]) {
        assert!(highest <= HIGHEST, "no more than p functions");
        let squared: f64 = from.iter().map(|x| x * x).sum();
        let boys = boys(highest, exponent * squared);
        let mut scale = 1.0;
        for (row, boys) in self.table.iter_mut().zip(boys).take(highest + 1) {
            row[0] = scale * boys;
            scale *= -2.0 * exponent;
        }
        for sum in 1..=highest {
            for t in 0..=sum {
                for u in 0..=sum - t {
                    let v = sum - t - u;
                    // Step down along the first axis that has an order
                    // to give.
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
                    let (here, one, two) = (
                        Coulomb::index([t, u, v]),
                        Coulomb::index(one),
                        Coulomb::index(two),
                    );
                    for n in 0..=highest - sum {
                        let mut value = from[axis] * self.table[n + 1][one];
                        if twice {
                            value += (order - 1) as f64 * self.table[n + 1][two];
                        }
                        self.table[n][here] = value;
                    }
                }
            }
        }
    }
}

/// The Boys function of each order up to `highest`, at `x`: the integral
/// from 0 to 1 of `t^(2n) exp(-x t²)`.
fn boys(highest: usize, x: f64) -> [f64; SIDE] {
    let mut f = [0.0; SIDE];
    let decay = (-x).exp();
    if x < 35.0 {
        // The highest order as a series, every term positive, and the
        // rest downwards from it, which loses nothing.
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
        // So far out the integral to 1 is the integral to infinity, and
        // going upwards loses nothing.
        f[0] = 0.5 * (PI / x).sqrt();
        for n in 0..highest {
            f[n + 1] = ((2 * n + 1) as f64 * f[n] - decay) / (2.0 * x);
        }
    }
    f
}

#[cfg(test)]
mod tests {
    use mm_core::Element;

    use super::*;
    use crate::basis::add_functions;

    /// The Boys function by Simpson's rule.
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
            let f = boys(HIGHEST, x);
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
        let mut functions = Vec::new();
        add_functions(element, 0, centre, &mut functions);
        functions
    }

    #[test]
    fn a_function_overlaps_itself_wholly_and_its_shell_mates_not_at_all() {
        let sulfur = functions(Element::Sulfur, [0.3, -1.0, 2.0]);
        for (i, a) in sulfur.iter().enumerate() {
            for (j, b) in sulfur.iter().enumerate() {
                let overlap = Pair::new(a, b).overlap();
                let same_kind = a.powers == b.powers;
                if i == j {
                    assert!((overlap - 1.0).abs() < 1e-12, "{i}: {overlap}");
                } else if !same_kind {
                    // An s and a p, or two p along different axes.
                    assert!(overlap.abs() < 1e-12, "{i} {j}: {overlap}");
                }
            }
        }
    }

    #[test]
    fn two_hydrogens_as_szabo_and_ostlund_have_them() {
        // Modern Quantum Chemistry, section 3.5.2: H2 at 1.4 bohr.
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
    fn kinetic_energy_does_not_care_which_function_is_differentiated() {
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
    fn a_pair_far_away_repels_as_a_point_would() {
        // A carbon's 2p squared is one unit of charge with no dipole, so
        // from 50 bohr off it is a point but for its quadrupole.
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
