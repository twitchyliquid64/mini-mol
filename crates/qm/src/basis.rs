//! The STO-3G basis set.
//!
//! STO-3G (Hehre, Stewart and Pople, J. Chem. Phys. 51, 2657, 1969) is a
//! minimal basis set. Each atom has one basis function for each orbital of
//! its occupied shells: one for hydrogen, five for carbon, nine for sulfur.
//! Each function is a sum of three Gaussians fitted to a Slater orbital.
//! The parameters are from the Basis Set Exchange.

use mm_core::Element;

/// One Gaussian primitive of a basis function, centred on the function's
/// atom.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Primitive {
    /// The exponent, in bohr⁻².
    pub exponent: f64,
    /// The contraction coefficient, multiplied by the normalisation
    /// constant of the function.
    pub weight: f64,
}

/// One basis function: a contraction of Gaussians on one atom. A p function
/// also has a factor of `x`, `y` or `z`, measured from the atom.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Function {
    /// The index of the nucleus that the function is centred on.
    pub atom: usize,
    /// The position of that nucleus, in bohr.
    pub centre: [f64; 3],
    /// The powers of x, y and z. All are 0 for an s function. One of them
    /// is 1 for a p function.
    pub powers: [usize; 3],
    pub primitives: [Primitive; 3],
}

/// The contraction coefficients of the three Gaussians of a 1s, 2s, 2p, 3s
/// and 3p function. They are the same for every element.
const S1: [f64; 3] = [0.1543289673, 0.5353281423, 0.4446345422];
const S2: [f64; 3] = [-0.09996722919, 0.3995128261, 0.7001154689];
const P2: [f64; 3] = [0.155916275, 0.6076837186, 0.3919573931];
const S3: [f64; 3] = [-0.219620369, 0.2255954336, 0.900398426];
const P3: [f64; 3] = [0.01058760429, 0.5951670053, 0.462001012];

/// The exponents for each shell of each element, starting with the first
/// shell. The s and p functions of a shell share their exponents.
#[rustfmt::skip]
const EXPONENTS: &[(Element, &[[f64; 3]])] = &[
    (Element::Hydrogen, &[[3.42525091, 0.62391373, 0.1688554]]),
    (Element::Helium, &[[6.36242139, 1.158923, 0.31364979]]),
    (Element::Lithium, &[[16.119575, 2.9362007, 0.7946505], [0.6362897, 0.1478601, 0.0480887]]),
    (Element::Beryllium, &[[30.167871, 5.4951153, 1.4871927], [1.3148331, 0.3055389, 0.0993707]]),
    (Element::Boron, &[[48.791113, 8.8873622, 2.405267], [2.2369561, 0.5198205, 0.1690618]]),
    (Element::Carbon, &[[71.616837, 13.045096, 3.5305122], [2.9412494, 0.6834831, 0.2222899]]),
    (Element::Nitrogen, &[[99.106169, 18.052312, 4.8856602], [3.7804559, 0.8784966, 0.2857144]]),
    (Element::Oxygen, &[[130.70932, 23.808861, 6.4436083], [5.0331513, 1.1695961, 0.380389]]),
    (Element::Fluorine, &[[166.67913, 30.360812, 8.2168207], [6.4648032, 1.5022812, 0.4885885]]),
    (Element::Neon, &[[207.01561, 37.708151, 10.205297], [8.2463151, 1.9162662, 0.6232293]]),
    (Element::Sodium, &[[250.77243, 45.678511, 12.362388], [12.040193, 2.7978819, 0.909958], [1.4787406, 0.4125649, 0.1614751]]),
    (Element::Magnesium, &[[299.2374, 54.50647, 14.75158], [15.12182, 3.513987, 1.142857], [1.395448, 0.389326, 0.15238]]),
    (Element::Aluminium, &[[351.4214767, 64.01186067, 17.32410761], [18.89939621, 4.391813233, 1.42835397], [1.395448293, 0.3893265318, 0.1523797659]]),
    (Element::Silicon, &[[407.7975514, 74.28083305, 20.10329229], [23.19365606, 5.389706871, 1.752899952], [1.478740622, 0.4125648801, 0.1614750979]]),
    (Element::Phosphorus, &[[468.3656378, 85.31338559, 23.08913156], [28.03263958, 6.514182577, 2.118614352], [1.743103231, 0.4863213771, 0.1903428909]]),
    (Element::Sulfur, &[[533.1257359, 97.1095183, 26.28162542], [33.32975173, 7.745117521, 2.518952599], [2.029194274, 0.5661400518, 0.2215833792]]),
    (Element::Chlorine, &[[601.3456136, 109.5358542, 29.64467686], [38.96041889, 9.053563477, 2.944499834], [2.129386495, 0.5940934274, 0.232524141]]),
    (Element::Argon, &[[674.4465184, 122.8512753, 33.24834945], [45.16424392, 10.495199, 3.413364448], [2.621366518, 0.731354605, 0.2862472356]]),
];

/// Returns whether the basis set covers `element`: hydrogen to argon.
pub(crate) fn covers(element: Element) -> bool {
    EXPONENTS.iter().any(|&(known, _)| known == element)
}

/// Appends the basis functions of `element` to `functions`. `atom` is the
/// index of the nucleus and `centre` is its position in bohr. The order is
/// 1s, 2s, the three 2p, 3s, the three 3p. Appends nothing if the basis set
/// does not [cover](covers) the element.
pub(crate) fn add_functions(
    element: Element,
    atom: usize,
    centre: [f64; 3],
    functions: &mut Vec<Function>,
) {
    let Some(&(_, shells)) = EXPONENTS.iter().find(|&&(known, _)| known == element) else {
        return;
    };
    const S: [usize; 3] = [0, 0, 0];
    const P: [[usize; 3]; 3] = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    let contractions = [(S1, None), (S2, Some(P2)), (S3, Some(P3))];
    for (exponents, (s, p)) in shells.iter().zip(contractions) {
        functions.push(function(atom, centre, S, *exponents, s));
        for powers in p.iter().flat_map(|_| P) {
            let weights = p.expect("only a shell with p functions gets here");
            functions.push(function(atom, centre, powers, *exponents, weights));
        }
    }
}

fn function(
    atom: usize,
    centre: [f64; 3],
    powers: [usize; 3],
    exponents: [f64; 3],
    weights: [f64; 3],
) -> Function {
    let l = powers.iter().sum::<usize>() as i32;
    let mut primitives = [0, 1, 2].map(|i| {
        let a = exponents[i];
        // The factor that normalises one Gaussian. It is correct for s and
        // p functions, which are the only functions here.
        let norm = (2.0 * a / std::f64::consts::PI).powf(0.75) * (4.0 * a).sqrt().powi(l);
        Primitive {
            exponent: a,
            weight: weights[i] * norm,
        }
    });
    // Then normalise the sum of the three. The published weights have
    // about seven significant figures. This makes the norm exactly one.
    let mut square = 0.0;
    for a in &primitives {
        for b in &primitives {
            let p = a.exponent + b.exponent;
            let overlap = (std::f64::consts::PI / p).powf(1.5) / (2.0 * p).powi(l);
            square += a.weight * b.weight * overlap;
        }
    }
    for primitive in &mut primitives {
        primitive.weight /= square.sqrt();
    }
    Function {
        atom,
        centre,
        powers,
        primitives,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_element_has_a_function_for_each_orbital_of_its_shells() {
        let count = |element| {
            let mut functions = Vec::new();
            add_functions(element, 0, [0.0; 3], &mut functions);
            functions.len()
        };
        assert_eq!(count(Element::Hydrogen), 1);
        assert_eq!(count(Element::Carbon), 5);
        assert_eq!(count(Element::Sulfur), 9);
        assert_eq!(count(Element::Potassium), 0);
        assert!(covers(Element::Argon) && !covers(Element::Potassium));
    }
}
