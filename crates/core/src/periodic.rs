//! The position of an element in the periodic table: its [`Period`] (row),
//! [`Group`] (column) and [`Block`].

use std::fmt;

use thiserror::Error;

/// A periodic table row, 1 through 7.
///
/// The period is also the principal quantum number of the valence shell.
/// For example, carbon is in period 2 and has its valence electrons in the
/// n = 2 shell.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Period(pub(crate) u8);

impl Period {
    /// Returns the period with number `n`, or `None` if `n` is not in the
    /// range 1 through 7.
    pub const fn new(n: u8) -> Option<Period> {
        match n {
            1..=7 => Some(Period(n)),
            _ => None,
        }
    }

    pub const fn number(self) -> u8 {
        self.0
    }
}

/// The error for a number that is not a period number.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
#[error("{0} is not a period number (1 to 7)")]
pub struct InvalidPeriod(pub u8);

impl TryFrom<u8> for Period {
    type Error = InvalidPeriod;

    fn try_from(n: u8) -> Result<Period, InvalidPeriod> {
        Period::new(n).ok_or(InvalidPeriod(n))
    }
}

/// Compares the period number with an integer, so that
/// `element.period() == 2` compiles.
impl PartialEq<u8> for Period {
    fn eq(&self, n: &u8) -> bool {
        self.0 == *n
    }
}

impl fmt::Display for Period {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt(f)
    }
}

/// A periodic table column, stored in the current IUPAC numbering, 1
/// through 18. [`Group::from_cas`] and [`Group::cas`] convert from and to
/// the older CAS numbering (`IVA`, `IB`, ...).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Group(pub(crate) u8);

/// The CAS label of each group, indexed by the IUPAC number minus one.
/// Groups 8, 9 and 10 share `VIIIB`.
const CAS: [&str; 18] = [
    "IA", "IIA", "IIIB", "IVB", "VB", "VIB", "VIIB", "VIIIB", "VIIIB", "VIIIB", "IB", "IIB",
    "IIIA", "IVA", "VA", "VIA", "VIIA", "VIIIA",
];

impl Group {
    /// Returns the group with IUPAC number `n`, or `None` if `n` is not in
    /// the range 1 through 18.
    pub const fn new(n: u8) -> Option<Group> {
        match n {
            1..=18 => Some(Group(n)),
            _ => None,
        }
    }

    /// Returns the IUPAC group number, 1 through 18.
    pub const fn number(self) -> u8 {
        self.0
    }

    /// Parses a CAS group label such as `"IVA"` or `"ib"`, ignoring ASCII
    /// case.
    ///
    /// Returns `None` if `label` is not a CAS label. Also returns `None` for
    /// `"VIIIB"`, which is ambiguous: CAS uses that label for groups 8, 9
    /// and 10.
    pub fn from_cas(label: &str) -> Option<Group> {
        let label = label.to_ascii_uppercase();
        let mut matches = CAS.iter().enumerate().filter(|(_, l)| **l == label);
        match (matches.next(), matches.next()) {
            (Some((i, _)), None) => Some(Group(i as u8 + 1)),
            _ => None,
        }
    }

    /// Returns the CAS label: `"IVA"` for group 14 (carbon), `"IB"` for
    /// group 11 (copper). Groups 8, 9 and 10 all return `"VIIIB"`.
    pub const fn cas(self) -> &'static str {
        CAS[self.0 as usize - 1]
    }

    /// Returns whether this is a main-group column: 1, 2 and 13 through 18,
    /// the columns of the s- and p-blocks.
    pub const fn is_main_group(self) -> bool {
        matches!(self.0, 1 | 2 | 13..=18)
    }

    /// Returns the traditional name for the elements of this group, or
    /// `None` if the group has no such name.
    ///
    /// Group 1 returns `"alkali metals"`, although hydrogen, the first
    /// element of the group, is not an alkali metal. Groups 3 through 14
    /// have no name in common use.
    pub const fn family_name(self) -> Option<&'static str> {
        match self.0 {
            1 => Some("alkali metals"),
            2 => Some("alkaline earth metals"),
            15 => Some("pnictogens"),
            16 => Some("chalcogens"),
            17 => Some("halogens"),
            18 => Some("noble gases"),
            _ => None,
        }
    }
}

/// The error for a number that is not a group number.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
#[error("{0} is not a group number (1 to 18)")]
pub struct InvalidGroup(pub u8);

impl TryFrom<u8> for Group {
    type Error = InvalidGroup;

    fn try_from(n: u8) -> Result<Group, InvalidGroup> {
        Group::new(n).ok_or(InvalidGroup(n))
    }
}

/// Compares the group number with an integer, so that
/// `element.group() == 14` compiles.
impl PartialEq<u8> for Group {
    fn eq(&self, n: &u8) -> bool {
        self.0 == *n
    }
}

impl fmt::Display for Group {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt(f)
    }
}

/// A block of the periodic table. The block of an element is the subshell
/// that its highest-energy electrons fill.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Block {
    /// Groups 1 and 2, and helium.
    S,
    /// Groups 13 through 18, except helium.
    P,
    /// Groups 3 through 12: the transition metals.
    D,
    /// The lanthanides and actinides.
    F,
}

impl fmt::Display for Block {
    /// Writes the letter of the block in lowercase, the usual notation in
    /// chemistry: `s`, `p`, `d`, `f`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Block::S => "s",
            Block::P => "p",
            Block::D => "d",
            Block::F => "f",
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_out_of_range_are_refused() {
        assert_eq!(Period::new(0), None);
        assert_eq!(Period::new(8), None);
        assert_eq!(Period::try_from(8), Err(InvalidPeriod(8)));
        assert_eq!(Group::new(0), None);
        assert_eq!(Group::new(19), None);
        assert_eq!(Group::try_from(19), Err(InvalidGroup(19)));
        assert_eq!(Group::try_from(14).map(Group::number), Ok(14));
    }

    #[test]
    fn cas_labels_round_trip() {
        for n in 1..=18 {
            let group = Group::new(n).unwrap();
            let read_back = Group::from_cas(group.cas());
            if (8..=10).contains(&n) {
                assert_eq!(read_back, None, "VIIIB is ambiguous");
            } else {
                assert_eq!(read_back, Some(group));
            }
        }
    }

    #[test]
    fn cas_labels() {
        assert_eq!(Group::new(14).unwrap().cas(), "IVA");
        assert_eq!(Group::new(11).unwrap().cas(), "IB");
        assert_eq!(Group::from_cas("viia"), Group::new(17));
        assert_eq!(Group::from_cas("IVC"), None);
    }

    #[test]
    fn main_groups() {
        let main: Vec<u8> = (1..=18)
            .filter(|&n| Group::new(n).unwrap().is_main_group())
            .collect();
        assert_eq!(main, [1, 2, 13, 14, 15, 16, 17, 18]);
    }

    #[test]
    fn compare_and_display_as_numbers() {
        assert_eq!(Group::new(14).unwrap(), 14);
        assert_eq!(Period::new(2).unwrap(), 2);
        assert_eq!(Group::new(14).unwrap().to_string(), "14");
        assert_eq!(Block::D.to_string(), "d");
    }
}
