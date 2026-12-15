//! Small edits of a molecule at the matches of a pattern:
//! [`delete_substructure`] and [`replace_substructure`].

use std::collections::HashSet;

use mm_core::{
    Atom, AtomId, AtomMap, AtomRef, BondError, BuildError, Hydrogens, Molecule, MoleculeBuilder,
    UnknownHydrogens,
};
use mm_parse::smiles;
use mm_query::{MatchOptions, Query, Target};
use thiserror::Error;

/// The reason that an edit could not be made.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum EditError {
    #[error(transparent)]
    UnknownHydrogens(#[from] UnknownHydrogens),
    #[error("atom {0} is not an atom of the replacement")]
    UnknownConnection(AtomId),
}

/// Returns `molecule` without the atoms of every match of `query`.
///
/// An atom that loses a bond gets its hydrogen count inferred again, so
/// the cut is closed with hydrogens. The result can have more than one
/// connected component. A tetrahedral centre or a double bond that loses a
/// neighbour loses its configuration. If the query has no match, the
/// result is a copy of `molecule`.
///
/// ```
/// use mm_parse::{smarts, smiles};
/// use mm_rxn::delete_substructure;
///
/// let molecule = smiles::parse("CC(=O)Oc1ccccc1C(=O)O")?.into_molecule();
/// let acid = smarts::parse("C(=O)[OH]")?;
/// let result = delete_substructure(&molecule, &acid)?;
/// assert_eq!(smiles::write_canonical(&result)?, "CC(=O)Oc1ccccc1");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the hydrogen count of an atom of
/// `molecule` is not known.
pub fn delete_substructure(
    molecule: &Molecule,
    query: &Query,
) -> Result<Molecule, UnknownHydrogens> {
    let target = Target::new(molecule)?;
    let mut removed = AtomMap::new(molecule, false);
    for found in query.matches(&target, MatchOptions::default()) {
        for &atom in found.atoms() {
            removed[atom] = true;
        }
    }
    let mut builder = MoleculeBuilder::new();
    builder.append(molecule, |atom| without(&removed, atom));
    Ok(build(builder))
}

/// Returns the copy of `atom` for a molecule without the `removed` atoms:
/// `None` for a removed atom, and an atom with an unknown hydrogen count
/// for a neighbour of a removed atom.
fn without(removed: &AtomMap<bool>, atom: AtomRef<'_>) -> Option<Atom> {
    if removed[atom.id()] {
        return None;
    }
    let cut = atom.neighbours().any(|n| removed[n.id()]);
    Some(Atom {
        hydrogens: atom.hydrogens.filter(|_| !cut),
        ..*atom
    })
}

/// Builds the molecule and infers the hydrogen counts that are not known.
fn build(builder: MoleculeBuilder) -> Molecule {
    match builder.build(Hydrogens::Infer) {
        Ok(molecule) => molecule,
        Err(BuildError::Kekule(_) | BuildError::Stereo(_)) => {
            unreachable!("the edit adds no open aromatic bond and sets no stereo")
        }
    }
}

/// Returns `molecule` with one match of `query` replaced by `replacement`,
/// for each match.
///
/// The atoms of the match are removed. Each bond from a removed atom to an
/// atom outside the match is made again, with the same order, to the atom
/// `connection` of `replacement`. The hydrogen count of `connection` is
/// inferred again. A match with no bond to the outside gives the two parts
/// as one molecule with two connected components.
///
/// Each result is returned one time: a result with the same canonical
/// SMILES as an earlier result is omitted. A match is omitted if an
/// outside atom has bonds to two atoms of the match, because the
/// replacement cannot have two bonds to it. A tetrahedral centre or a
/// double bond beside the match loses its configuration.
///
/// ```
/// use mm_parse::{smarts, smiles};
/// use mm_rxn::replace_substructure;
///
/// let molecule = smiles::parse("CCOC(=O)c1ccccc1")?.into_molecule();
/// let ethoxy = smarts::parse("[OX2][CH2][CH3]")?;
/// let amine = smiles::parse("NC")?;
/// let nitrogen = amine.molecule().atoms().next().unwrap().id();
/// let results = replace_substructure(&molecule, &ethoxy, amine.molecule(), nitrogen)?;
/// assert_eq!(results.len(), 1);
/// assert_eq!(smiles::write_canonical(&results[0])?, "CNC(=O)c1ccccc1");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// Returns an [`EditError`] if the hydrogen count of an atom of `molecule`
/// or of `replacement` is not known, or if `connection` is not an atom of
/// `replacement`.
pub fn replace_substructure(
    molecule: &Molecule,
    query: &Query,
    replacement: &Molecule,
    connection: AtomId,
) -> Result<Vec<Molecule>, EditError> {
    let target = Target::new(molecule)?;
    replacement.check_hydrogens()?;
    if connection.index() >= replacement.len() {
        return Err(EditError::UnknownConnection(connection));
    }
    // The connection atom gets new bonds, so a configuration that it has
    // in the replacement is not valid in the result.
    let replacement = replacement.without_stereo(
        |atom| atom == connection,
        |bond| {
            let (a, b) = replacement.bond(bond).atoms();
            a == connection || b == connection
        },
    );
    let mut seen = HashSet::new();
    Ok(query
        .matches(&target, MatchOptions::default())
        .filter_map(|found| {
            let mut removed = AtomMap::new(molecule, false);
            for &atom in found.atoms() {
                removed[atom] = true;
            }
            let mut builder = MoleculeBuilder::new();
            let kept = builder.append(molecule, |atom| {
                // The atom keeps its bonds, so it keeps its hydrogen count.
                (!removed[atom.id()]).then_some(*atom)
            });
            let added = builder.append(&replacement, |atom| {
                Some(Atom {
                    hydrogens: atom.hydrogens.filter(|_| atom.id() != connection),
                    ..*atom
                })
            });
            let to = added[connection].expect("every atom of the replacement is copied");
            let joined = molecule
                .bonds()
                .filter_map(|bond| {
                    let (a, b) = bond.atoms();
                    let outside = match (removed[a], removed[b]) {
                        (true, false) => b,
                        (false, true) => a,
                        _ => return None,
                    };
                    Some((kept[outside]?, bond.order()))
                })
                .try_for_each(|(from, order)| builder.add_bond(from, to, order));
            match joined {
                Ok(()) => Some(build(builder)),
                Err(
                    BondError::AlreadyBonded(..)
                    | BondError::SelfBond(_)
                    | BondError::UnknownAtom(_),
                ) => None,
            }
        })
        .filter(|result| {
            let key = smiles::write_canonical(result);
            // A result with an unknown hydrogen count has an atom with no
            // normal valences. It is kept and is not compared.
            key.map_or(true, |key| seen.insert(key))
        })
        .collect())
}
