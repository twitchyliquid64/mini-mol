//! Chains: units of one kind joined end to end, as residues make a
//! peptide and nucleotides a strand of DNA.
//!
//! A [`Chain`] is the same whatever its units are, so what can be asked of
//! a peptide can be asked of a nucleic acid: the unit at a position, an
//! atom of it by name, its ends. What a kind of unit must say for that is
//! [`Unit`].
//!
//! [`chains`] puts units in order along their chains, given which follows
//! which. It knows nothing of what a unit is.

use std::fmt::Display;

use mm_core::{AtomId, Label, Locants};

/// One unit of a [`Chain`]: an amino acid residue, a nucleotide.
///
/// A unit says what its letter is and which of its atoms have names; the
/// rest follows.
pub trait Unit {
    /// The names its atoms go by: [`AminoAtom`](crate::AminoAtom) for a
    /// residue.
    type Atom: Copy + Display + for<'a> Label<View<'a> = Self::Atom> + 'static;

    /// The unit's letter in a sequence, with the letter for any unit if
    /// which it is is not known: `X` for a residue, `N` for a nucleotide.
    fn letter(&self) -> char;

    /// The unit's atoms that have names, by name.
    fn names(&self) -> &Locants<Self::Atom>;

    /// The atom called `name`, if the unit has one.
    fn atom(&self, name: Self::Atom) -> Option<AtomId> {
        self.names().atom(name)
    }

    /// The name of atom `id`, if it is in this unit and has one.
    fn atom_name(&self, id: AtomId) -> Option<Self::Atom> {
        self.names().label(id)
    }

    /// The unit's atom names as a numbering in text: `CA`, `OG`.
    fn locants(&self) -> Locants {
        self.names()
            .map_labels(|name| name.to_string())
            .expect("names that differ are written differently")
    }
}

/// A run of units joined end to end, in the order chemists read them: a
/// peptide from its N terminus to its C terminus, a nucleic acid from its
/// 5′ end to its 3′ end.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Chain<U> {
    pub units: Vec<U>,
    /// Whether the last unit is joined back to the first, in which case
    /// the units start from the one found first.
    pub cyclic: bool,
}

impl<U> Chain<U> {
    /// A chain of one unit, joined to nothing.
    pub fn lone(unit: U) -> Chain<U> {
        Chain {
            units: vec![unit],
            cyclic: false,
        }
    }

    /// The number of units.
    pub fn len(&self) -> usize {
        self.units.len()
    }

    pub fn is_empty(&self) -> bool {
        self.units.is_empty()
    }

    /// The unit at `position`, counted from 1 as sequences are numbered.
    pub fn unit(&self, position: usize) -> Option<&U> {
        self.units.get(position.checked_sub(1)?)
    }

    /// The unit `back` from the far end, counted from 1: the last unit is
    /// `unit_from_end(1)`.
    pub fn unit_from_end(&self, back: usize) -> Option<&U> {
        self.unit((self.units.len() + 1).checked_sub(back)?)
    }

    /// The unit the chain starts with. `None` for a cyclic chain, which
    /// has no ends, and for one of no units.
    pub fn start(&self) -> Option<&U> {
        self.units.first().filter(|_| !self.cyclic)
    }

    /// The unit the chain ends with. `None` for a cyclic chain and for
    /// one of no units.
    pub fn end(&self) -> Option<&U> {
        self.units.last().filter(|_| !self.cyclic)
    }
}

impl<U: Unit> Chain<U> {
    /// The letter of each unit, in order: `GAVX`.
    pub fn letters(&self) -> String {
        self.units.iter().map(Unit::letter).collect()
    }

    /// The atom called `name` in the unit at `position`, counted from 1:
    /// `atom(12, AminoAtom::OG)` for Ser12's side chain oxygen.
    pub fn atom(&self, position: usize, name: U::Atom) -> Option<AtomId> {
        self.unit(position)?.atom(name)
    }

    /// Every named atom of the chain as one numbering, each name after
    /// its unit's position, counted from 1: `2.OG`, `12.CA`. An atom two
    /// units name keeps the first's name.
    pub fn locants(&self) -> Locants {
        let mut chain = Locants::new();
        for (i, unit) in self.units.iter().enumerate() {
            for (name, atom) in unit.names().iter() {
                // The position makes the label new; only the atom can be taken.
                let _ = chain.insert(format!("{}.{name}", i + 1), atom);
            }
        }
        chain
    }
}

/// A numbering of `pairs`, in order. A name or an atom met a second time
/// is left out.
pub(crate) fn names<L: Label>(pairs: impl IntoIterator<Item = (L, AtomId)>) -> Locants<L> {
    let mut names = Locants::new();
    for (name, atom) in pairs {
        let _ = names.insert(name, atom);
    }
    names
}

/// One chain of units, as indices, in order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Run {
    pub units: Vec<usize>,
    /// Whether the last unit is followed by the first.
    pub cyclic: bool,
}

/// The chains that `follows` makes of units `0..follows.len()`, where
/// `follows[i]` is the unit after unit `i`.
///
/// Every unit is in exactly one chain, a unit joined to nothing in a chain
/// of its own. Chains come in order of their first unit; a ring starts at
/// its lowest unit. Where two units claim the same one to follow them, the
/// lower keeps it and the other's chain ends there.
pub(crate) fn chains(follows: &[Option<usize>]) -> Vec<Run> {
    let n = follows.len();
    let mut follows = follows.to_vec();
    let mut led = vec![false; n];
    for next in &mut follows {
        match *next {
            Some(to) if to < n && !led[to] => led[to] = true,
            _ => *next = None,
        }
    }

    let mut placed = vec![false; n];
    let walk = |placed: &mut [bool], start: usize| {
        let mut units = vec![start];
        placed[start] = true;
        let mut at = start;
        while let Some(next) = follows[at] {
            if placed[next] {
                return Run {
                    units,
                    cyclic: next == start,
                };
            }
            placed[next] = true;
            units.push(next);
            at = next;
        }
        Run {
            units,
            cyclic: false,
        }
    };
    // Chains with a first unit, then what is left, which is rings.
    let mut found: Vec<Run> = (0..n)
        .filter(|&i| !led[i])
        .map(|i| walk(&mut placed, i))
        .collect();
    for i in 0..n {
        if !placed[i] {
            found.push(walk(&mut placed, i));
        }
    }
    found.sort_by_key(|chain| chain.units[0]);
    found
}

#[cfg(test)]
mod tests {
    use super::*;

    fn units(follows: &[Option<usize>]) -> Vec<(Vec<usize>, bool)> {
        chains(follows)
            .into_iter()
            .map(|chain| (chain.units, chain.cyclic))
            .collect()
    }

    #[test]
    fn chains_rings_and_lone_units() {
        assert_eq!(units(&[]), []);
        assert_eq!(units(&[None]), [(vec![0], false)]);
        // 2 -> 0 -> 3, 1 alone.
        assert_eq!(
            units(&[Some(3), None, Some(0), None]),
            [(vec![1], false), (vec![2, 0, 3], false)]
        );
        // A ring of three and a chain of two.
        assert_eq!(
            units(&[Some(2), Some(0), Some(1), Some(4), None]),
            [(vec![0, 2, 1], true), (vec![3, 4], false)]
        );
        assert_eq!(units(&[Some(0)]), [(vec![0], true)]);
    }

    #[test]
    fn a_unit_follows_only_one() {
        // 0 and 1 both claim 2.
        assert_eq!(
            units(&[Some(2), Some(2), None]),
            [(vec![0, 2], false), (vec![1], false)]
        );
    }
}
