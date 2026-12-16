//! Basis sets.
//!
//! A basis set gives each element a list of [shells](Shell). A shell is a
//! contraction of Gaussian primitives with one angular momentum. The
//! orbitals of a molecule are linear combinations of the basis functions of
//! the shells of its atoms.
//!
//! [`BasisSet`] is the interface of a basis set. [`Sto3g`] is the STO-3G
//! minimal basis set. [`BasisTable`] is a basis set that is read from text.

use mm_core::Element;
use thiserror::Error;

mod included;
mod table;

pub use included::IncludedBasis;
pub use table::{BasisTable, InvalidTable};

/// The highest angular momentum of a [`Shell`]: 4, a g shell.
pub const HIGHEST_ANGULAR_MOMENTUM: u8 = 4;

/// One Gaussian primitive of a shell: the radial function
/// `exp(-exponent * r²)`, where `r` is the distance from the atom.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Primitive {
    /// The exponent, in bohr⁻².
    pub exponent: f64,
    /// The contraction coefficient of the normalised primitive, as basis
    /// set tables give it.
    pub coefficient: f64,
}

/// The reason that a [`Shell`] is not valid.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum InvalidShell {
    /// The angular momentum is above [`HIGHEST_ANGULAR_MOMENTUM`].
    #[error("angular momentum {angular_momentum} is above {HIGHEST_ANGULAR_MOMENTUM}")]
    AngularMomentum { angular_momentum: u8 },
    /// The shell has no primitives.
    #[error("a shell needs at least one primitive")]
    NoPrimitives,
    /// An exponent is not a positive finite number.
    #[error("the exponent {exponent} is not a positive finite number")]
    Exponent { exponent: f64 },
    /// A contraction coefficient is not a finite number.
    #[error("the contraction coefficient {coefficient} is not a finite number")]
    Coefficient { coefficient: f64 },
}

/// A shell of a basis set: a contraction of Gaussian primitives with one
/// angular momentum.
///
/// A shell of angular momentum `l` gives an atom one basis function for
/// each Cartesian factor `x^i y^j z^k` with `i + j + k = l`, or `2l + 1`
/// spherical functions. The [`Form`] of the basis set selects one of the
/// two. An s shell has one function and a p shell has three in both forms.
#[derive(Debug, Clone, PartialEq)]
pub struct Shell {
    angular_momentum: u8,
    primitives: Vec<Primitive>,
}

impl Shell {
    /// Creates a shell from its angular momentum (0 for s, 1 for p, 2 for
    /// d) and its primitives.
    ///
    /// # Errors
    ///
    /// Returns [`InvalidShell`] if:
    ///
    /// - the angular momentum is above [`HIGHEST_ANGULAR_MOMENTUM`];
    /// - there are no primitives;
    /// - an exponent is not a positive finite number;
    /// - a contraction coefficient is not a finite number.
    pub fn new(
        angular_momentum: u8,
        primitives: impl IntoIterator<Item = Primitive>,
    ) -> Result<Shell, InvalidShell> {
        if angular_momentum > HIGHEST_ANGULAR_MOMENTUM {
            return Err(InvalidShell::AngularMomentum { angular_momentum });
        }
        let primitives: Vec<Primitive> = primitives.into_iter().collect();
        if primitives.is_empty() {
            return Err(InvalidShell::NoPrimitives);
        }
        primitives.iter().try_for_each(
            |&Primitive {
                 exponent,
                 coefficient,
             }| {
                if !(exponent.is_finite() && exponent > 0.0) {
                    Err(InvalidShell::Exponent { exponent })
                } else if !coefficient.is_finite() {
                    Err(InvalidShell::Coefficient { coefficient })
                } else {
                    Ok(())
                }
            },
        )?;
        Ok(Shell {
            angular_momentum,
            primitives,
        })
    }

    /// Returns the angular momentum: 0 for an s shell, 1 for a p shell, 2
    /// for a d shell.
    pub fn angular_momentum(&self) -> u8 {
        self.angular_momentum
    }

    /// Returns the primitives. There is at least one.
    pub fn primitives(&self) -> &[Primitive] {
        &self.primitives
    }
}

/// The form of the basis functions of a shell with an angular momentum of 2
/// or more.
///
/// The two forms are the same for s and p shells.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Form {
    /// One function for each Cartesian factor `x^i y^j z^k` with
    /// `i + j + k = l`: six functions for a d shell, ten for an f shell.
    /// The six d functions include the s function `x² + y² + z²`.
    Cartesian,
    /// One function for each real solid harmonic of degree `l`: `2l + 1`
    /// functions, five for a d shell and seven for an f shell. These are
    /// also called pure functions.
    Spherical,
}

/// A basis set: the shells of each element that the set covers.
pub trait BasisSet {
    /// Returns the name of the basis set, for example `STO-3G`.
    fn name(&self) -> &str;

    /// Returns the form of the functions of the d shells and higher. A
    /// basis set is defined with one form. The other form gives slightly
    /// different results.
    fn form(&self) -> Form;

    /// Returns the shells of an atom of `element`, or `None` if the basis
    /// set does not cover the element. The basis functions of the atom are
    /// in the order of the shells.
    fn shells(&self, element: Element) -> Option<Vec<Shell>>;
}

/// The STO-3G basis set, for hydrogen to argon.
///
/// STO-3G (Hehre, Stewart and Pople, J. Chem. Phys. 51, 2657, 1969) is a
/// minimal basis set. Each atom has one basis function for each orbital of
/// its occupied shells: one for hydrogen, five for carbon, nine for sulfur.
/// Each function is a sum of three Gaussians fitted to a Slater orbital.
/// The parameters are from the Basis Set Exchange.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Sto3g;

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

impl BasisSet for Sto3g {
    fn name(&self) -> &str {
        "STO-3G"
    }

    /// Returns [`Form::Cartesian`]. STO-3G has no d shells for hydrogen to
    /// argon, so the form has no effect.
    fn form(&self) -> Form {
        Form::Cartesian
    }

    /// Returns the shells in the order 1s, 2s, 2p, 3s, 3p.
    fn shells(&self, element: Element) -> Option<Vec<Shell>> {
        let &(_, rows) = EXPONENTS.iter().find(|&&(known, _)| known == element)?;
        let contractions = [(S1, None), (S2, Some(P2)), (S3, Some(P3))];
        let shell = |angular_momentum, exponents: &[f64; 3], coefficients: [f64; 3]| {
            let primitives = exponents
                .iter()
                .zip(coefficients)
                .map(|(&exponent, coefficient)| Primitive {
                    exponent,
                    coefficient,
                });
            Shell::new(angular_momentum, primitives).expect("the table has valid shells")
        };
        Some(
            rows.iter()
                .zip(contractions)
                .flat_map(|(exponents, (s, p))| {
                    std::iter::once(shell(0, exponents, s)).chain(p.map(|p| shell(1, exponents, p)))
                })
                .collect(),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sto_3g_has_a_shell_for_each_subshell_of_hydrogen_to_argon() {
        let momenta = |element| -> Option<Vec<u8>> {
            let shells = Sto3g.shells(element)?;
            Some(shells.iter().map(Shell::angular_momentum).collect())
        };
        assert_eq!(momenta(Element::Hydrogen), Some(vec![0]));
        assert_eq!(momenta(Element::Carbon), Some(vec![0, 0, 1]));
        assert_eq!(momenta(Element::Sulfur), Some(vec![0, 0, 1, 0, 1]));
        assert_eq!(momenta(Element::Potassium), None);
    }

    #[test]
    fn a_shell_rejects_values_that_are_not_valid() {
        let one = |exponent, coefficient| {
            [Primitive {
                exponent,
                coefficient,
            }]
        };
        assert!(Shell::new(2, one(0.8, 1.0)).is_ok());
        assert_eq!(
            Shell::new(5, one(0.8, 1.0)),
            Err(InvalidShell::AngularMomentum {
                angular_momentum: 5
            })
        );
        assert_eq!(Shell::new(0, []), Err(InvalidShell::NoPrimitives));
        assert_eq!(
            Shell::new(0, one(-1.0, 1.0)),
            Err(InvalidShell::Exponent { exponent: -1.0 })
        );
        assert!(matches!(
            Shell::new(0, one(1.0, f64::NAN)),
            Err(InvalidShell::Coefficient { .. })
        ));
    }
}
