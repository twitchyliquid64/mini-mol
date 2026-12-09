//! Chains of units of one kind joined end to end. Residues form a
//! peptide, and nucleotides form a strand of DNA or RNA.
//!
//! [`Chain`] is generic over its unit, so a peptide and a nucleic acid
//! have the same methods: the unit at a position, an atom of a unit by
//! name, the ends of the chain. A unit type implements [`Unit`] to
//! provide what these methods need.
//!
//! [`chains`] orders units along their chains from a table of which unit
//! follows which. It does not depend on the kind of unit.

use std::fmt::Display;

use mm_core::{AtomId, Label, Locants};

/// One unit of a [`Chain`], such as an amino acid residue or a nucleotide.
///
/// An implementation provides the letter of the unit and its named atoms.
/// The other methods have default implementations.
pub trait Unit {
    /// The type of the atom names: [`AminoAtom`](crate::AminoAtom) for a
    /// residue.
    type Atom: Copy + Display + for<'a> Label<View<'a> = Self::Atom> + 'static;

    /// Returns the letter of the unit in a sequence. If the unit is not
    /// recognised, returns the letter for an unknown unit: `X` for a
    /// residue, `N` for a nucleotide.
    fn letter(&self) -> char;

    /// Returns the named atoms of the unit.
    fn names(&self) -> &Locants<Self::Atom>;

    /// Returns the atom with the name `name`, or `None` if the unit has no
    /// such atom.
    fn atom(&self, name: Self::Atom) -> Option<AtomId> {
        self.names().atom(name)
    }

    /// Returns the name of atom `id`, or `None` if the atom is not in this
    /// unit or has no name.
    fn atom_name(&self, id: AtomId) -> Option<Self::Atom> {
        self.names().label(id)
    }

    /// Returns the atom names of the unit as locants with text labels:
    /// `CA`, `OG`.
    fn locants(&self) -> Locants {
        self.names()
            .map_labels(|name| name.to_string())
            .expect("names that differ are written differently")
    }
}

/// A sequence of units joined end to end, in the conventional order: a
/// peptide from its N terminus to its C terminus, a nucleic acid from its
/// 5′ end to its 3′ end.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Chain<U> {
    pub units: Vec<U>,
    /// Whether the last unit is joined back to the first. The units of a
    /// cyclic chain start from the unit that was found first.
    pub cyclic: bool,
}

impl<U> Chain<U> {
    /// Creates a non-cyclic chain of one unit.
    pub fn lone(unit: U) -> Chain<U> {
        Chain {
            units: vec![unit],
            cyclic: false,
        }
    }

    /// Returns the number of units.
    pub fn len(&self) -> usize {
        self.units.len()
    }

    pub fn is_empty(&self) -> bool {
        self.units.is_empty()
    }

    /// Returns the unit at `position`, counted from 1 as in sequence
    /// numbering. If there is no unit at `position`, returns `None`.
    pub fn unit(&self, position: usize) -> Option<&U> {
        self.units.get(position.checked_sub(1)?)
    }

    /// Returns the unit `back` positions from the end, counted from 1. The
    /// last unit is `unit_from_end(1)`.
    pub fn unit_from_end(&self, back: usize) -> Option<&U> {
        self.unit((self.units.len() + 1).checked_sub(back)?)
    }

    /// Returns the first unit. If the chain is cyclic or empty, returns
    /// `None`. A cyclic chain has no ends.
    pub fn start(&self) -> Option<&U> {
        self.units.first().filter(|_| !self.cyclic)
    }

    /// Returns the last unit. If the chain is cyclic or empty, returns
    /// `None`.
    pub fn end(&self) -> Option<&U> {
        self.units.last().filter(|_| !self.cyclic)
    }
}

impl<U: Unit> Chain<U> {
    /// Returns the letter of each unit, in order, for example `GAVX`.
    pub fn letters(&self) -> String {
        self.units.iter().map(Unit::letter).collect()
    }

    /// Returns the atom with the name `name` in the unit at `position`,
    /// counted from 1. For example, `atom(12, AminoAtom::OG)` is the side
    /// chain oxygen of Ser12.
    pub fn atom(&self, position: usize, name: U::Atom) -> Option<AtomId> {
        self.unit(position)?.atom(name)
    }

    /// Returns every named atom of the chain as one set of locants. Each
    /// label is the position of the unit, counted from 1, then the atom
    /// name: `2.OG`, `12.CA`. If two units name the same atom, the atom
    /// keeps the label from the first unit.
    pub fn locants(&self) -> Locants {
        let mut chain = Locants::new();
        for (i, unit) in self.units.iter().enumerate() {
            for (name, atom) in unit.names().iter() {
                // The position makes each label unique. The insert fails only
                // if the atom already has a label.
                let _ = chain.insert(format!("{}.{name}", i + 1), atom);
            }
        }
        chain
    }
}

/// Builds locants from `pairs`, in order. A pair is skipped if its name or
/// its atom is already present.
pub(crate) fn names<L: Label>(pairs: impl IntoIterator<Item = (L, AtomId)>) -> Locants<L> {
    let mut names = Locants::new();
    for (name, atom) in pairs {
        let _ = names.insert(name, atom);
    }
    names
}

/// One chain of units, as unit indices in chain order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Run {
    pub units: Vec<usize>,
    /// Whether the last unit is followed by the first.
    pub cyclic: bool,
}

/// Returns the chains that `follows` defines over the units
/// `0..follows.len()`. `follows[i]` is the unit after unit `i`.
///
/// Every unit is in exactly one chain. A unit joined to no other unit is a
/// chain of one. The chains are ordered by their first unit. A cyclic
/// chain starts at its lowest unit. If two units have the same unit after
/// them, the lower unit keeps it and the chain of the other unit ends
/// there.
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
    // Walk a chain from each unit that no other unit leads to. The units
    // that remain are in rings.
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
        // 2 -> 0 -> 3, and 1 is alone.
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
    fn a_unit_with_two_predecessors_joins_only_the_first_chain() {
        // 0 and 1 both have 2 as their next unit.
        assert_eq!(
            units(&[Some(2), Some(2), None]),
            [(vec![0, 2], false), (vec![1], false)]
        );
    }
}
