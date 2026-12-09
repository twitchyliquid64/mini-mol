//! Locants: the labels that a numbering scheme gives to atoms.
//!
//! The atoms of a molecule have no names. Each has only an [`AtomId`],
//! which is its index in the molecule. The names that chemists use come
//! from a numbering scheme applied to the molecule. For example, the ring
//! atoms of purine are 1 to 9, the side-chain oxygen of serine is `OG`, and
//! the carbons of a steroid are 1 to 17. There are many numbering schemes,
//! one molecule can have several, and most label only some of the atoms.
//! For these reasons, a numbering is not part of the
//! [`Molecule`](crate::Molecule). Each numbering is a [`Locants`], a table
//! from labels to atoms, created by the code that knows the scheme.
//!
//! The default label type is text: `Locants` is `Locants<String>`. A scheme
//! with a fixed set of labels, such as the atom names of an amino acid, can
//! use its own label type that implements [`Label`].

use thiserror::Error;

use crate::AtomId;

/// A type that a [`Locants`] can use for its labels.
///
/// A label has a stored type and a borrowed type, its
/// [`View`](Label::View), which lookups take and return. Text is stored as
/// a `String` and its view is a `&str`. A label that is `Copy`, such as an
/// enum of names, can be its own view:
///
/// ```
/// use mm_core::{Label, Locants, MoleculeBuilder, Element};
///
/// #[derive(Debug, Clone, Copy, PartialEq)]
/// enum Water { O }
///
/// impl Label for Water {
///     type View<'a> = Water;
///     fn view(&self) -> Water { *self }
/// }
///
/// let oxygen = MoleculeBuilder::new().add_atom(Element::Oxygen);
/// let names = Locants::<Water>::from_pairs([(Water::O, oxygen)]).unwrap();
/// assert_eq!(names.atom(Water::O), Some(oxygen));
/// assert_eq!(names.label(oxygen), Some(Water::O));
/// ```
pub trait Label {
    /// The form of the label that lookups take and return.
    type View<'a>: Copy + PartialEq
    where
        Self: 'a;

    fn view(&self) -> Self::View<'_>;
}

impl Label for String {
    type View<'a> = &'a str;

    fn view(&self) -> &str {
        self
    }
}

/// The reason a label could not be added to a [`Locants`].
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum LocantError<L = String> {
    #[error("the label {0} is already given to an atom")]
    LabelTaken(L),
    #[error("atom {0} already has a label")]
    AtomLabelled(AtomId),
}

/// A numbering of atoms: a one-to-one table between labels and atoms. Each
/// label identifies one atom, and each atom has at most one label.
///
/// Like the ids it contains, a numbering is valid only for the molecule it
/// was created for. It does not have to label every atom.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Locants<L = String> {
    /// The labels and their atoms, in the order in which they were added.
    entries: Vec<(L, AtomId)>,
}

impl<L> Default for Locants<L> {
    fn default() -> Locants<L> {
        Locants {
            entries: Vec::new(),
        }
    }
}

impl<L: Label> Locants<L> {
    pub fn new() -> Locants<L> {
        Locants::default()
    }

    /// Creates a numbering from pairs of a label and its atom.
    ///
    /// # Errors
    ///
    /// Returns a [`LocantError`] if a label or an atom occurs twice.
    pub fn from_pairs<T: Into<L>>(
        pairs: impl IntoIterator<Item = (T, AtomId)>,
    ) -> Result<Locants<L>, LocantError<L>> {
        let mut locants = Locants::new();
        for (label, atom) in pairs {
            locants.insert(label, atom)?;
        }
        Ok(locants)
    }

    /// Assigns the label `label` to `atom`.
    ///
    /// # Errors
    ///
    /// Returns [`LocantError::LabelTaken`] if `label` is already assigned
    /// to an atom. Returns [`LocantError::AtomLabelled`] if `atom` already
    /// has a label.
    pub fn insert(&mut self, label: impl Into<L>, atom: AtomId) -> Result<(), LocantError<L>> {
        let label = label.into();
        if self.atom(label.view()).is_some() {
            return Err(LocantError::LabelTaken(label));
        }
        if self.label(atom).is_some() {
            return Err(LocantError::AtomLabelled(atom));
        }
        self.entries.push((label, atom));
        Ok(())
    }

    /// Returns the atom with the label `label`, or `None` if there is
    /// none. The comparison is exact.
    pub fn atom<'a>(&'a self, label: L::View<'a>) -> Option<AtomId> {
        self.entries
            .iter()
            .find(|(l, _)| l.view() == label)
            .map(|&(_, atom)| atom)
    }

    /// Returns the label of `atom`, or `None` if it has no label.
    pub fn label(&self, atom: AtomId) -> Option<L::View<'_>> {
        self.entries
            .iter()
            .find(|&&(_, a)| a == atom)
            .map(|(label, _)| label.view())
    }

    /// Iterates over every label with its atom, in the order in which they
    /// were added.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (L::View<'_>, AtomId)> + '_ {
        self.entries
            .iter()
            .map(|(label, atom)| (label.view(), *atom))
    }

    /// Returns the number of labelled atoms.
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Adds every label of `other`.
    ///
    /// # Errors
    ///
    /// Returns a [`LocantError`] at the first label or atom of `other` that
    /// is already in this numbering. The labels before it stay added.
    pub fn extend(&mut self, other: Locants<L>) -> Result<(), LocantError<L>> {
        for (label, atom) in other.entries {
            self.insert(label, atom)?;
        }
        Ok(())
    }

    /// Returns the same numbering with each label converted by the closure
    /// `label`. For example, this converts labels stored as an enum to
    /// text.
    ///
    /// # Errors
    ///
    /// Returns [`LocantError::LabelTaken`] if two labels convert to the
    /// same label.
    pub fn map_labels<'a, M: Label>(
        &'a self,
        mut label: impl FnMut(L::View<'a>) -> M,
    ) -> Result<Locants<M>, LocantError<M>> {
        Locants::from_pairs(
            self.entries
                .iter()
                .map(|(l, atom)| (label(l.view()), *atom)),
        )
    }
}

impl Locants {
    /// Returns the atom with the label `label`, ignoring ASCII case. For
    /// example, `ca` finds `CA`.
    ///
    /// An exact match has priority. Returns `None` if no label matches, or
    /// if more than one label matches without regard to case and none
    /// matches exactly.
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

    /// Returns the same numbering with `prefix` added before each label.
    /// For example, the prefix `2.` changes the `OG` of the second residue
    /// of a chain to `2.OG`.
    pub fn prefixed(&self, prefix: &str) -> Locants {
        Locants {
            entries: self
                .entries
                .iter()
                .map(|(label, atom)| (format!("{prefix}{label}"), *atom))
                .collect(),
        }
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
    fn labels_that_differ_only_in_case_are_found_as_written() {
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

    #[derive(Debug, Clone, Copy, PartialEq)]
    enum Name {
        First,
        Second,
    }

    impl Label for Name {
        type View<'a> = Name;

        fn view(&self) -> Name {
            *self
        }
    }

    #[test]
    fn labels_can_be_a_type_of_their_own() {
        let [a, b] = atoms();
        let mut names = Locants::<Name>::new();
        names.insert(Name::First, a).unwrap();
        assert_eq!(
            names.insert(Name::First, b),
            Err(LocantError::LabelTaken(Name::First))
        );
        names.insert(Name::Second, b).unwrap();
        assert_eq!(names.atom(Name::Second), Some(b));
        assert_eq!(names.label(a), Some(Name::First));
        let written = names.map_labels(|name| format!("{name:?}")).unwrap();
        assert_eq!(written.atom("Second"), Some(b));
        // Two labels that map to the same string give an error.
        assert!(names.map_labels(|_| "same".to_owned()).is_err());
    }
}
