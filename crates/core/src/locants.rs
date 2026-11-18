//! Locants: the labels atoms go by under some numbering.
//!
//! A molecule's atoms have no names of their own, only an [`AtomId`] that
//! says where each sits in the molecule. The names chemists use come from
//! a numbering laid over it: purine's ring atoms are 1 to 9, a serine's
//! side chain oxygen is `OG`, and a steroid's carbons are 1 to 17. There
//! are many numberings, one molecule can have several at once, and most
//! cover only some of its atoms, so none of them is part of the
//! [`Molecule`](crate::Molecule): each is a [`Locants`], a table from
//! labels to atoms, made by whatever knows the numbering.

use thiserror::Error;

use crate::AtomId;

/// Why a label could not be added to a [`Locants`].
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum LocantError {
    #[error("the label {0} is already given to an atom")]
    LabelTaken(String),
    #[error("atom {0} already has a label")]
    AtomLabelled(AtomId),
}

/// A numbering of atoms: labels, each for one atom, and no atom with two.
///
/// Like the ids it holds, it is meaningful only for the molecule it was
/// made for. It need not cover every atom.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Locants {
    /// In the order they were added.
    entries: Vec<(String, AtomId)>,
}

impl Locants {
    pub fn new() -> Locants {
        Locants::default()
    }

    /// A numbering from labels and their atoms.
    pub fn from_pairs<L: Into<String>>(
        pairs: impl IntoIterator<Item = (L, AtomId)>,
    ) -> Result<Locants, LocantError> {
        let mut locants = Locants::new();
        for (label, atom) in pairs {
            locants.insert(label, atom)?;
        }
        Ok(locants)
    }

    /// Gives `atom` the label `label`.
    pub fn insert(&mut self, label: impl Into<String>, atom: AtomId) -> Result<(), LocantError> {
        let label = label.into();
        if self.atom(&label).is_some() {
            return Err(LocantError::LabelTaken(label));
        }
        if self.label(atom).is_some() {
            return Err(LocantError::AtomLabelled(atom));
        }
        self.entries.push((label, atom));
        Ok(())
    }

    /// The atom labelled `label`, exactly as written.
    pub fn atom(&self, label: &str) -> Option<AtomId> {
        self.entries
            .iter()
            .find(|(l, _)| l == label)
            .map(|&(_, atom)| atom)
    }

    /// The atom labelled `label`, in whichever case it is written: `ca`
    /// finds `CA`. `None` if no label is `label`, or if two are that
    /// differ only in case and neither is written just so.
    pub fn atom_ignoring_case(&self, label: &str) -> Option<AtomId> {
        self.atom(label).or_else(|| {
            let mut alike = self
                .entries
                .iter()
                .filter(|(l, _)| l.eq_ignore_ascii_case(label));
            match (alike.next(), alike.next()) {
                (Some(&(_, atom)), None) => Some(atom),
                _ => None,
            }
        })
    }

    /// The label of `atom`, if it has one.
    pub fn label(&self, atom: AtomId) -> Option<&str> {
        self.entries
            .iter()
            .find(|&&(_, a)| a == atom)
            .map(|(label, _)| label.as_str())
    }

    /// Every label with its atom, in the order they were added.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (&str, AtomId)> + '_ {
        self.entries
            .iter()
            .map(|(label, atom)| (label.as_str(), *atom))
    }

    /// How many atoms are labelled.
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// The same numbering with `prefix` written before each label, as the
    /// atoms of the second residue of a chain go from `OG` to `2.OG`.
    pub fn prefixed(&self, prefix: &str) -> Locants {
        Locants {
            entries: self
                .entries
                .iter()
                .map(|(label, atom)| (format!("{prefix}{label}"), *atom))
                .collect(),
        }
    }

    /// Adds every label of `other`.
    pub fn extend(&mut self, other: Locants) -> Result<(), LocantError> {
        for (label, atom) in other.entries {
            self.insert(label, atom)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Element, MoleculeBuilder};

    fn atoms<const N: usize>() -> [AtomId; N] {
        let mut builder = MoleculeBuilder::new();
        std::array::from_fn(|_| builder.add_atom(Element::Carbon))
    }

    #[test]
    fn labels_and_atoms_are_looked_up_both_ways() {
        let [a, b, c] = atoms();
        let locants = Locants::from_pairs([("CA", a), ("CB", b)]).unwrap();
        assert_eq!(locants.atom("CA"), Some(a));
        assert_eq!(locants.atom("ca"), None);
        assert_eq!(locants.atom_ignoring_case("cb"), Some(b));
        assert_eq!(locants.label(b), Some("CB"));
        assert_eq!(locants.label(c), None);
        assert_eq!(locants.len(), 2);
        let labels: Vec<&str> = locants.iter().map(|(label, _)| label).collect();
        assert_eq!(labels, ["CA", "CB"]);
    }

    #[test]
    fn a_label_names_one_atom_and_an_atom_has_one_label() {
        let [a, b] = atoms();
        let mut locants = Locants::new();
        locants.insert("1", a).unwrap();
        assert_eq!(
            locants.insert("1", b),
            Err(LocantError::LabelTaken("1".to_owned()))
        );
        assert_eq!(locants.insert("2", a), Err(LocantError::AtomLabelled(a)));
        assert_eq!(locants.len(), 1);
    }

    #[test]
    fn labels_alike_but_for_case_are_found_only_as_written() {
        let [a, b] = atoms();
        let locants = Locants::from_pairs([("4a", a), ("4A", b)]).unwrap();
        assert_eq!(locants.atom_ignoring_case("4a"), Some(a));
        assert_eq!(locants.atom_ignoring_case("4A"), Some(b));
    }

    #[test]
    fn numberings_are_prefixed_and_joined() {
        let [a, b] = atoms();
        let mut chain = Locants::from_pairs([("CA", a)]).unwrap().prefixed("1.");
        chain
            .extend(Locants::from_pairs([("CA", b)]).unwrap().prefixed("2."))
            .unwrap();
        assert_eq!(chain.atom("2.CA"), Some(b));
        assert_eq!(chain.label(a), Some("1.CA"));
    }
}
