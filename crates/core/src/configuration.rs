//! Electron configurations: the distribution of the electrons of an atom
//! over its subshells.
//!
//! [`Element::electron_configuration`] returns the ground state of the
//! free, neutral atom. [`Atom::electron_configuration`] returns the ground
//! state of the ion with the charge of the atom. Both are calculated, not
//! read from a table. The subshells fill in the
//! [Madelung order](Configuration::FILLING_ORDER) (the aufbau principle),
//! with the exceptions listed on [`Element::electron_configuration`].

use std::fmt;

use crate::{Atom, Element};

/// A type of orbital, identified by its angular momentum quantum number l.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Orbital {
    S,
    P,
    D,
    F,
}

impl Orbital {
    /// Returns the angular momentum quantum number: 0 for s, 1 for p, 2
    /// for d and 3 for f.
    pub const fn l(self) -> u8 {
        self as u8
    }

    /// Returns the number of orbitals of this type in a subshell, 2l + 1:
    /// one s, three p, five d, seven f.
    pub const fn count(self) -> u8 {
        2 * self.l() + 1
    }

    /// Returns the maximum number of electrons in a subshell of this type:
    /// two for each orbital.
    pub const fn capacity(self) -> u8 {
        2 * self.count()
    }
}

impl fmt::Display for Orbital {
    /// Writes the letter of the orbital type: `s`, `p`, `d` or `f`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Orbital::S => "s",
            Orbital::P => "p",
            Orbital::D => "d",
            Orbital::F => "f",
        })
    }
}

/// A subshell: the orbitals of one type in one shell, such as 1s, 2p or
/// 3d.
///
/// The ordering is by shell, then by orbital type, which is the order in
/// which configurations are written. 3d is before 4s, although 4s fills
/// first.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Subshell {
    /// The principal quantum number: the shell.
    pub n: u8,
    pub orbital: Orbital,
}

impl Subshell {
    /// Returns the subshell of type `orbital` in shell `n`, or `None` if
    /// shell `n` has no such subshell. l must be less than n, so there is
    /// no 1p or 2d.
    pub const fn new(n: u8, orbital: Orbital) -> Option<Subshell> {
        if orbital.l() < n {
            Some(Subshell { n, orbital })
        } else {
            None
        }
    }

    pub const fn capacity(self) -> u8 {
        self.orbital.capacity()
    }
}

impl fmt::Display for Subshell {
    /// Writes the subshell in the usual notation: `3d`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}{}", self.n, self.orbital)
    }
}

const fn subshell(n: u8, orbital: Orbital) -> Subshell {
    Subshell { n, orbital }
}

/// Every subshell that an element fills, up to 7p and the 118 electrons of
/// oganesson, in filling order.
const FILLING: [Subshell; 19] = {
    use Orbital::{D, F, P, S};
    [
        subshell(1, S),
        subshell(2, S),
        subshell(2, P),
        subshell(3, S),
        subshell(3, P),
        subshell(4, S),
        subshell(3, D),
        subshell(4, P),
        subshell(5, S),
        subshell(4, D),
        subshell(5, P),
        subshell(6, S),
        subshell(4, F),
        subshell(5, D),
        subshell(6, P),
        subshell(7, S),
        subshell(5, F),
        subshell(6, D),
        subshell(7, P),
    ]
};

/// The noble gases that can be the core of a written configuration, as in
/// `[Ar] 3d6 4s2`.
const NOBLE_GASES: [Element; 5] = [
    Element::Helium,
    Element::Neon,
    Element::Argon,
    Element::Krypton,
    Element::Xenon,
];

/// An electron configuration: the number of electrons in each subshell.
///
/// [`Display`](fmt::Display) writes the configuration with its noble-gas
/// core, ordered by shell and then by orbital type: `[Ar] 3d6 4s2` for
/// iron. The alternate form, `{:#}`, writes every subshell:
/// `1s2 2s2 2p6 3s2 3p6 3d6 4s2`. A configuration with no electrons, such
/// as that of a bare proton, writes an empty string.
///
/// # Examples
///
/// ```
/// use mm_core::{Configuration, Orbital, Subshell};
///
/// // The 15 electrons of phosphorus, in filling order.
/// let phosphorus = Configuration::aufbau(15).unwrap();
/// let p3 = Subshell::new(3, Orbital::P).unwrap();
/// assert_eq!(phosphorus.occupancy(p3), 3);
/// assert_eq!(phosphorus.shell_electrons(3), 5);
/// assert_eq!(phosphorus.outer_shell(), Some(3));
/// assert_eq!(phosphorus.to_string(), "[Ne] 3s2 3p3");
/// // P³⁻ has the same number of electrons as argon.
/// assert_eq!(phosphorus.ionised(-3).unwrap().electrons(), 18);
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Configuration {
    /// Electrons per subshell, in the order of [`FILLING`].
    electrons: [u8; FILLING.len()],
}

impl Configuration {
    /// The order in which subshells fill, by the Madelung rule: lowest
    /// n + l first, and lowest n first for equal n + l. The order starts
    /// 1s, 2s, 2p, 3s, 3p, 4s, 3d.
    pub const FILLING_ORDER: &[Subshell] = &FILLING;

    /// Returns the configuration with `electrons` electrons put into the
    /// subshells in the [filling order](Self::FILLING_ORDER). Each subshell
    /// is filled completely before the next one starts.
    ///
    /// Returns `None` for more than 118 electrons, the number that fills
    /// 7p.
    pub fn aufbau(electrons: u8) -> Option<Configuration> {
        let mut configuration = Configuration {
            electrons: [0; FILLING.len()],
        };
        configuration.add(electrons)?;
        Some(configuration)
    }

    /// Returns the total number of electrons.
    pub fn electrons(&self) -> u8 {
        self.electrons.iter().sum()
    }

    /// Returns the number of electrons in `subshell`.
    pub fn occupancy(&self, subshell: Subshell) -> u8 {
        FILLING
            .iter()
            .position(|&s| s == subshell)
            .map_or(0, |i| self.electrons[i])
    }

    /// Iterates over the occupied subshells, each with its number of
    /// electrons, ordered by shell and then by orbital type: 1s, 2s, 2p,
    /// 3s, 3p, 3d, 4s.
    pub fn subshells(&self) -> impl Iterator<Item = (Subshell, u8)> {
        let mut occupied: Vec<_> = FILLING
            .iter()
            .zip(self.electrons)
            .filter(|&(_, electrons)| electrons > 0)
            .map(|(&subshell, electrons)| (subshell, electrons))
            .collect();
        occupied.sort_unstable();
        occupied.into_iter()
    }

    /// Returns the highest occupied shell, or `None` if the configuration
    /// has no electrons.
    ///
    /// For a neutral atom, this is the period of the element. The exception
    /// is palladium, whose 5s subshell is empty: its outer shell is 4,
    /// although it is in period 5.
    pub fn outer_shell(&self) -> Option<u8> {
        self.subshells().map(|(subshell, _)| subshell.n).max()
    }

    /// Returns the number of electrons in shell `n`, in all its subshells.
    pub fn shell_electrons(&self, n: u8) -> u8 {
        self.subshells()
            .filter(|(subshell, _)| subshell.n == n)
            .map(|(_, electrons)| electrons)
            .sum()
    }

    /// Returns the number of unpaired electrons, by Hund's rule: in a
    /// subshell, each orbital gets one electron before any orbital gets
    /// two.
    ///
    /// For example, the 2p² of carbon has 2, the 2p³ of nitrogen has 3, the
    /// 2p⁴ of oxygen has 2, and the 3d⁵ 4s¹ of chromium has 6.
    pub fn unpaired_electrons(&self) -> u8 {
        FILLING
            .iter()
            .zip(self.electrons)
            .map(|(subshell, electrons)| {
                let orbitals = subshell.orbital.count();
                if electrons <= orbitals {
                    electrons
                } else {
                    2 * orbitals - electrons
                }
            })
            .sum()
    }

    /// Returns the noble-gas core: the largest noble gas that has fewer
    /// electrons than this configuration and whose occupied subshells are
    /// all full in this configuration. Examples are argon for iron and
    /// helium for neon.
    ///
    /// Returns `None` if there is no such noble gas, as for hydrogen and
    /// helium.
    pub fn noble_gas_core(&self) -> Option<Element> {
        let electrons = self.electrons();
        NOBLE_GASES
            .iter()
            .rev()
            .copied()
            .filter(|gas| gas.atomic_number() < electrons)
            .find(|gas| {
                let core = gas.electron_configuration();
                FILLING
                    .iter()
                    .zip(core.electrons.iter().zip(self.electrons))
                    .all(|(subshell, (&core, own))| core == 0 || own == subshell.capacity())
            })
    }

    /// Returns the configuration of the ion with charge `charge`.
    ///
    /// A cation loses electrons from the outermost shell first and, within
    /// a shell, from the subshell with the highest l first (p before s).
    /// For example, the \[Ar] 3d⁶ 4s² of iron gives \[Ar] 3d⁶ for Fe²⁺, not
    /// \[Ar] 3d⁴ 4s², and Pb²⁺ keeps its 6s². An anion gains electrons in
    /// the [filling order](Self::FILLING_ORDER).
    ///
    /// Returns `None` if the configuration has fewer than `charge`
    /// electrons to lose, or if the electrons of the anion do not fit in
    /// the subshells up to 7p.
    pub fn ionised(&self, charge: i8) -> Option<Configuration> {
        let mut ion = *self;
        if charge < 0 {
            ion.add(charge.unsigned_abs())?;
        } else {
            for _ in 0..charge {
                let outermost = (0..FILLING.len())
                    .filter(|&i| ion.electrons[i] > 0)
                    .max_by_key(|&i| FILLING[i])?;
                ion.electrons[outermost] -= 1;
            }
        }
        Some(ion)
    }

    /// Adds `electrons` electrons in the filling order. Returns `None` if
    /// they do not fit.
    fn add(&mut self, mut electrons: u8) -> Option<()> {
        for (subshell, held) in FILLING.iter().zip(&mut self.electrons) {
            let room = (subshell.capacity() - *held).min(electrons);
            *held += room;
            electrons -= room;
        }
        (electrons == 0).then_some(())
    }
}

impl fmt::Display for Configuration {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let core = if f.alternate() {
            None
        } else {
            self.noble_gas_core()
        };
        let mut parts = Vec::new();
        if let Some(gas) = core {
            parts.push(format!("[{}]", gas.symbol()));
        }
        let core = core.map(Element::electron_configuration);
        for (subshell, electrons) in self.subshells() {
            if core.is_none_or(|core| core.occupancy(subshell) == 0) {
                parts.push(format!("{subshell}{electrons}"));
            }
        }
        f.write_str(&parts.join(" "))
    }
}

impl Element {
    /// Returns the ground-state electron configuration of the free, neutral
    /// atom.
    ///
    /// The subshells fill in the Madelung order, with exceptions for some
    /// transition metals. These move one s electron to the d subshell of
    /// the shell below: chromium is \[Ar] 3d⁵ 4s¹ and copper is
    /// \[Ar] 3d¹⁰ 4s¹, and niobium, molybdenum, ruthenium, rhodium, silver,
    /// platinum and gold do the same. Palladium moves both s electrons, to
    /// \[Kr] 4d¹⁰. These are the measured ground states, as listed by NIST.
    ///
    /// # Examples
    ///
    /// ```
    /// use mm_core::Element;
    ///
    /// let iron = Element::Iron.electron_configuration();
    /// assert_eq!(iron.to_string(), "[Ar] 3d6 4s2");
    /// assert_eq!(format!("{iron:#}"), "1s2 2s2 2p6 3s2 3p6 3d6 4s2");
    /// assert_eq!(iron.unpaired_electrons(), 4);
    /// assert_eq!(Element::Copper.electron_configuration().to_string(), "[Ar] 3d10 4s1");
    /// ```
    pub fn electron_configuration(self) -> Configuration {
        let mut configuration =
            Configuration::aufbau(self.atomic_number()).expect("every element fits through 7p");
        let moved = match self {
            Element::Palladium => 2,
            Element::Chromium
            | Element::Copper
            | Element::Niobium
            | Element::Molybdenum
            | Element::Ruthenium
            | Element::Rhodium
            | Element::Silver
            | Element::Platinum
            | Element::Gold => 1,
            _ => 0,
        };
        if moved > 0 {
            let n = self.period().number();
            let index = |subshell| FILLING.iter().position(|&s| s == subshell).unwrap();
            let s = index(subshell(n, Orbital::S));
            let d = index(subshell(n - 1, Orbital::D));
            configuration.electrons[s] -= moved;
            configuration.electrons[d] += moved;
        }
        configuration
    }
}

impl Atom {
    /// Returns the ground-state electron configuration of the free ion
    /// with the element and formal charge of this atom.
    ///
    /// This is the configuration of the element,
    /// [ionised](Configuration::ionised) by the charge. For example, Fe²⁺
    /// is \[Ar] 3d⁶ and Cl⁻ is \[Ar].
    ///
    /// The result describes the free ion. In a molecule, an atom shares
    /// electrons with its neighbours, and a formal charge does not describe
    /// that sharing. For the orbitals of an atom in a molecule, see
    /// [`AtomRef::valence_orbitals`](crate::AtomRef::valence_orbitals).
    ///
    /// Returns `None` if the charge removes more electrons than the atom
    /// has.
    ///
    /// # Examples
    ///
    /// ```
    /// use mm_core::{Atom, Element};
    ///
    /// let ferrous = Atom { charge: 2, ..Atom::new(Element::Iron) };
    /// let ion = ferrous.electron_configuration().unwrap();
    /// assert_eq!(ion.to_string(), "[Ar] 3d6");
    /// assert_eq!(ion.unpaired_electrons(), 4);
    /// ```
    pub fn electron_configuration(&self) -> Option<Configuration> {
        self.element()?
            .electron_configuration()
            .ionised(self.charge)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn orbitals_by_l() {
        let orbitals = [Orbital::S, Orbital::P, Orbital::D, Orbital::F];
        assert_eq!(orbitals.map(Orbital::l), [0, 1, 2, 3]);
        assert_eq!(orbitals.map(Orbital::count), [1, 3, 5, 7]);
        assert_eq!(orbitals.map(Orbital::capacity), [2, 6, 10, 14]);
        assert_eq!(orbitals.map(|o| o.to_string()), ["s", "p", "d", "f"]);
    }

    #[test]
    fn subshells_need_l_below_n() {
        assert_eq!(Subshell::new(1, Orbital::P), None);
        assert_eq!(Subshell::new(2, Orbital::D), None);
        assert_eq!(Subshell::new(3, Orbital::F), None);
        assert_eq!(
            Subshell::new(3, Orbital::D).map(|s| s.to_string()),
            Some("3d".to_owned())
        );
    }

    #[test]
    fn subshells_order_by_shell_then_kind() {
        let s4 = subshell(4, Orbital::S);
        let d3 = subshell(3, Orbital::D);
        let p3 = subshell(3, Orbital::P);
        assert!(p3 < d3 && d3 < s4);
    }

    #[test]
    fn the_filling_order_is_madelungs() {
        let order: Vec<_> = FILLING.iter().map(Subshell::to_string).collect();
        assert_eq!(
            order.join(" "),
            "1s 2s 2p 3s 3p 4s 3d 4p 5s 4d 5p 6s 4f 5d 6p 7s 5f 6d 7p"
        );
        // The order is by lowest n + l, then by lowest n.
        assert!(FILLING.is_sorted_by_key(|s| (s.n + s.orbital.l(), s.n)));
        // Each entry is a valid subshell.
        assert!(
            FILLING
                .iter()
                .all(|s| Subshell::new(s.n, s.orbital) == Some(*s))
        );
    }

    #[test]
    fn the_subshells_hold_118() {
        let capacity: u32 = FILLING.iter().map(|s| u32::from(s.capacity())).sum();
        assert_eq!(capacity, 118);
        assert_eq!(Configuration::aufbau(118).unwrap().electrons(), 118);
        assert_eq!(Configuration::aufbau(119), None);
    }

    #[test]
    fn aufbau_fills_each_subshell_before_the_next() {
        for electrons in 0..=118 {
            let configuration = Configuration::aufbau(electrons).unwrap();
            assert_eq!(configuration.electrons(), electrons);
            let partial = FILLING
                .iter()
                .zip(configuration.electrons)
                .filter(|&(s, e)| e > 0 && e < s.capacity())
                .count();
            assert!(partial <= 1, "{electrons}: {configuration:#}");
            // No subshell after the first unfilled one has electrons.
            let first_unfilled = FILLING
                .iter()
                .zip(configuration.electrons)
                .position(|(s, e)| e < s.capacity())
                .unwrap_or(FILLING.len());
            assert!(
                configuration.electrons[first_unfilled..]
                    .iter()
                    .skip(1)
                    .all(|&e| e == 0),
                "{electrons}"
            );
        }
    }

    #[test]
    fn an_empty_configuration() {
        let empty = Configuration::aufbau(0).unwrap();
        assert_eq!(empty.electrons(), 0);
        assert_eq!(empty.subshells().count(), 0);
        assert_eq!(empty.outer_shell(), None);
        assert_eq!(empty.unpaired_electrons(), 0);
        assert_eq!(empty.noble_gas_core(), None);
        assert_eq!(empty.to_string(), "");
    }

    #[test]
    fn occupancy_of_subshells_never_filled_is_zero() {
        let iron = Element::Iron.electron_configuration();
        assert_eq!(iron.occupancy(subshell(3, Orbital::D)), 6);
        assert_eq!(iron.occupancy(subshell(4, Orbital::F)), 0);
        // 5f is not in the filling order.
        assert_eq!(iron.occupancy(subshell(5, Orbital::F)), 0);
    }

    #[test]
    fn written_short_and_long() {
        let iron = Element::Iron.electron_configuration();
        assert_eq!(iron.to_string(), "[Ar] 3d6 4s2");
        assert_eq!(format!("{iron:#}"), "1s2 2s2 2p6 3s2 3p6 3d6 4s2");
        let hydrogen = Element::Hydrogen.electron_configuration();
        assert_eq!(hydrogen.to_string(), "1s1");
        assert_eq!(format!("{hydrogen:#}"), "1s1");
    }

    #[test]
    fn ionising_past_empty_or_full_fails() {
        let hydrogen = Element::Hydrogen.electron_configuration();
        assert_eq!(hydrogen.ionised(1).map(|c| c.electrons()), Some(0));
        assert_eq!(hydrogen.ionised(2), None);
        let full = Configuration::aufbau(118).unwrap();
        assert_eq!(full.ionised(-1), None);
        assert_eq!(full.ionised(0), Some(full));
    }
}
