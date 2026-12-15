//! A collection of reactions: [`ReactionLibrary`].

use std::collections::HashMap;

use mm_core::{Molecule, UnknownHydrogens};
use mm_parse::smiles;

use crate::{Reaction, ReactionQuery, ReactionTarget};

/// A collection of reactions, with an index from each product to the
/// reactions that make it.
///
/// The position of a reaction is its position in the order in which the
/// reactions were added.
#[derive(Debug, Clone, Default)]
pub struct ReactionLibrary {
    reactions: Vec<Reaction>,
    /// For the canonical SMILES of each product: the positions of the
    /// reactions that have it as a product, in ascending order.
    by_product: HashMap<String, Vec<usize>>,
}

impl ReactionLibrary {
    /// Makes an empty library.
    pub fn new() -> ReactionLibrary {
        ReactionLibrary::default()
    }

    /// Adds `reaction` and returns its position.
    pub fn add(&mut self, reaction: Reaction) -> usize {
        let position = self.reactions.len();
        for product in reaction.products() {
            let list = self
                .by_product
                .entry(product.canonical_smiles())
                .or_default();
            // A reaction with two equal products is listed one time.
            if list.last() != Some(&position) {
                list.push(position);
            }
        }
        self.reactions.push(reaction);
        position
    }

    /// Returns the reactions, in the order in which they were added.
    pub fn reactions(&self) -> &[Reaction] {
        &self.reactions
    }

    /// Returns the number of reactions.
    pub fn len(&self) -> usize {
        self.reactions.len()
    }

    /// Returns `true` if the library has no reactions.
    pub fn is_empty(&self) -> bool {
        self.reactions.is_empty()
    }

    /// Returns the reactions that have `molecule` as a product, with their
    /// positions, in the order in which they were added.
    ///
    /// # Errors
    ///
    /// Returns [`UnknownHydrogens`] if the hydrogen count of an atom of
    /// `molecule` is not known.
    pub fn making(
        &self,
        molecule: &Molecule,
    ) -> Result<impl Iterator<Item = (usize, &Reaction)>, UnknownHydrogens> {
        let key = smiles::write_canonical(molecule)?;
        let positions = self.by_product.get(&key).map_or(&[][..], Vec::as_slice);
        Ok(positions
            .iter()
            .map(|&position| (position, &self.reactions[position])))
    }

    /// Returns the reactions in which `query` occurs, with their
    /// positions, in the order in which they were added.
    ///
    /// The search tests every reaction. It has no index.
    pub fn search<'a>(
        &'a self,
        query: &'a ReactionQuery,
    ) -> impl Iterator<Item = (usize, &'a Reaction)> {
        self.reactions
            .iter()
            .enumerate()
            .filter(|(_, reaction)| query.has_match(&ReactionTarget::new(reaction)))
    }

    /// Returns the reactions that have the same molecules in each role as
    /// `reaction`, with their positions. The atom maps are not compared.
    pub fn same_as<'a>(
        &'a self,
        reaction: &Reaction,
    ) -> impl Iterator<Item = (usize, &'a Reaction)> + use<'a> {
        let key = reaction.key();
        // Two equal reactions have the same products, so the index of the
        // first product finds them. A reaction with no product needs a
        // test of every reaction.
        let positions: Vec<usize> = match reaction.products().first() {
            Some(product) => self
                .by_product
                .get(&product.canonical_smiles())
                .cloned()
                .unwrap_or_default(),
            None => (0..self.reactions.len()).collect(),
        };
        positions
            .into_iter()
            .map(|position| (position, &self.reactions[position]))
            .filter(move |(_, found)| found.key() == key)
    }
}

impl FromIterator<Reaction> for ReactionLibrary {
    fn from_iter<I: IntoIterator<Item = Reaction>>(reactions: I) -> ReactionLibrary {
        let mut library = ReactionLibrary::new();
        for reaction in reactions {
            library.add(reaction);
        }
        library
    }
}
