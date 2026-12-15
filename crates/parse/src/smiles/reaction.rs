//! Reaction SMILES: `reactants>agents>products`, as in
//! `[CH3:1][OH:2].Br>>[CH3:1]Br.[OH2:2]`.

use super::{Error, ErrorKind, Smiles, parse};

/// A reaction SMILES: the reactants, the agents and the products, each a
/// [`Smiles`].
///
/// Each part is one [`Smiles`], and its molecule has one connected
/// component for each molecule of that part. The atom classes
/// ([`Smiles::atom_class`]) are the atom maps between the reactants and
/// the products.
///
/// The parser does not interpret the reaction. It does not check the atom
/// maps. The `mm-rxn` crate makes a reaction from this value.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ReactionSmiles {
    reactants: Smiles,
    agents: Smiles,
    products: Smiles,
    name: Option<String>,
}

impl ReactionSmiles {
    /// Returns the part before the first `>`.
    pub fn reactants(&self) -> &Smiles {
        &self.reactants
    }

    /// Returns the part between the two `>`.
    pub fn agents(&self) -> &Smiles {
        &self.agents
    }

    /// Returns the part after the second `>`.
    pub fn products(&self) -> &Smiles {
        &self.products
    }

    /// Returns the title written after the reaction SMILES, separated from
    /// it by whitespace.
    pub fn name(&self) -> Option<&str> {
        self.name.as_deref()
    }
}

/// Parses one reaction SMILES. The text after the first whitespace is its
/// title ([`ReactionSmiles::name`]).
///
/// Each part of the reaction can be empty, as in `CCO>>`.
///
/// ```
/// let reaction = mm_parse::smiles::parse_reaction("[CH3:1]O.Br>>[CH3:1]Br.O")?;
/// let products = reaction.products();
/// assert_eq!(products.molecule().len(), 3);
/// let methyl = products.molecule().atoms().next().unwrap().id();
/// assert_eq!(products.atom_class(methyl), Some(1));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// Returns an [`struct@Error`] with the byte offset of the problem if the
/// input does not have exactly two `>`, or if a part is not valid SMILES.
pub fn parse_reaction(input: &str) -> Result<ReactionSmiles, Error> {
    let end = input.find(char::is_whitespace).unwrap_or(input.len());
    let (text, title) = input.split_at(end);
    let name = Some(title.trim())
        .filter(|title| !title.is_empty())
        .map(str::to_owned);

    let wrong_parts = |offset| Error {
        offset,
        kind: ErrorKind::ReactionParts,
    };
    let mut parts = text.split('>').scan(0, |start, part| {
        let offset = *start;
        *start += part.len() + 1;
        Some((offset, part))
    });
    let mut next = || {
        let (offset, part) = parts.next().ok_or_else(|| wrong_parts(text.len()))?;
        parse(part).map_err(|error| Error {
            offset: error.offset + offset,
            kind: error.kind,
        })
    };
    let reactants = next()?;
    let agents = next()?;
    let products = next()?;
    match parts.next() {
        // The offset of the third `>`.
        Some((offset, _)) => Err(wrong_parts(offset - 1)),
        None => Ok(ReactionSmiles {
            reactants,
            agents,
            products,
            name,
        }),
    }
}
