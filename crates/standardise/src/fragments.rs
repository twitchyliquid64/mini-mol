//! The operations on the connected components of a molecule:
//! [`remove_fragments`] and [`largest_fragment`].

use std::ops::ControlFlow;
use std::sync::LazyLock;

use mm_algo::{components, fragment};
use mm_core::{AtomId, Element, Molecule, UnknownHydrogens};
use mm_parse::{smarts, smiles};
use mm_query::{Query, Target};

use crate::StandardiseOptions;
use crate::data::fragments::FRAGMENTS;

/// The patterns of [`FRAGMENTS`], in the same order.
static PATTERNS: LazyLock<Vec<Query>> = LazyLock::new(|| {
    FRAGMENTS
        .iter()
        .map(|(name, pattern)| {
            smarts::parse(pattern)
                .unwrap_or_else(|error| panic!("the pattern of {name} is not valid: {error}"))
        })
        .collect()
});

/// Returns `molecule` without the components that are common salts and
/// solvents. This is the `FragmentRemover` of RDKit, with its default
/// options.
///
/// A component is removed if it is one of the fragments in RDKit's list:
/// a counter-ion such as sodium or chloride, water, or a solvent such as
/// ethanol or toluene. The component must have the same number of atoms
/// and bonds as the pattern of the fragment, so ethanol does not remove a
/// larger alcohol.
///
/// The fragments are tested in the order of the list. If every component
/// that is left is the same fragment, those components are kept and the
/// operation stops. The result therefore always has at least one
/// component: sodium chloride gives the sodium ion, because chloride is
/// before sodium in the list.
///
/// The kept atoms stay in the same order. Plain hydrogen atoms become
/// hydrogen counts.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an atom
/// is not known.
pub fn remove_fragments(molecule: &Molecule) -> Result<Molecule, UnknownHydrogens> {
    let folded = molecule.fold_hydrogens()?.into_molecule();
    let parts: Vec<(Vec<AtomId>, Molecule)> = components(&folded)
        .into_iter()
        .map(|atoms| {
            let part = fragment(&folded, &atoms);
            (atoms, part)
        })
        .collect();
    let (ControlFlow::Break(kept) | ControlFlow::Continue(kept)) =
        PATTERNS.iter().try_fold(parts, |parts, pattern| {
            let (same, other): (Vec<_>, Vec<_>) = parts
                .into_iter()
                .partition(|(_, part)| is_fragment(part, pattern));
            if other.is_empty() {
                ControlFlow::Break(same)
            } else {
                ControlFlow::Continue(other)
            }
        });
    let atoms: Vec<AtomId> = kept.into_iter().flat_map(|(atoms, _)| atoms).collect();
    Ok(fragment(&folded, &atoms))
}

/// Returns whether the molecule `part` is the fragment of `pattern`: it has
/// the same number of atoms and bonds, and the pattern matches it.
fn is_fragment(part: &Molecule, pattern: &Query) -> bool {
    part.len() == pattern.len()
        && part.bonds().len() == pattern.bonds().len()
        && pattern.has_match(&Target::new(
            part.as_checked().expect("the hydrogen counts are known"),
        ))
}

/// Which atoms [`largest_fragment`] counts for the size of a component.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum FragmentSize {
    /// Every atom, hydrogens included. This is the default, as in RDKit.
    #[default]
    AllAtoms,
    /// The atoms that are not hydrogen.
    HeavyAtoms,
}

/// Which components [`largest_fragment`] selects from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum FragmentChoice {
    /// Every component. This is the default, as in RDKit.
    #[default]
    Any,
    /// The components with a carbon atom, if there is one. Otherwise
    /// every component.
    PreferOrganic,
}

/// Returns the largest connected component of `molecule`. This is the
/// `LargestFragmentChooser` of RDKit.
///
/// The largest component has the most atoms
/// ([`StandardiseOptions::fragment_size`] selects the atoms that count).
/// Among components with the same number of atoms, it has the largest
/// weight. The weight is the approximate one that RDKit uses: 100 for each
/// unit of atomic number, plus the mass numbers of stated isotopes, plus 1
/// for each hydrogen, minus 0.1 for each unit of charge. With
/// [`FragmentSize::HeavyAtoms`], the hydrogens do not add to the weight.
/// Among components
/// that are still equal, it is the one whose canonical SMILES
/// ([`mm_parse::smiles::write_canonical`]) sorts first.
///
/// The kept atoms stay in the same order. Plain hydrogen atoms become
/// hydrogen counts. An empty molecule gives an empty molecule.
///
/// The canonical SMILES of mini-mol is not that of RDKit. For two
/// components with the same atoms and different bonds, such as two
/// isomers, the two toolkits can select different components.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an atom
/// is not known.
pub fn largest_fragment(
    molecule: &Molecule,
    options: StandardiseOptions,
) -> Result<Molecule, UnknownHydrogens> {
    let folded = molecule.fold_hydrogens()?.into_molecule();
    let largest = components(&folded)
        .into_iter()
        .map(|atoms| {
            let size = Size::of(&folded, &atoms, options);
            let part = fragment(&folded, &atoms)
                .checked()
                .expect("a fragment keeps the hydrogen counts");
            let name = smiles::write_canonical(&part);
            (size, name, atoms)
        })
        // If two sizes are equal, the component whose canonical SMILES
        // sorts first is the maximum.
        .max_by(|(size, name, _), (other, other_name, _)| {
            size.cmp(other).then_with(|| other_name.cmp(name))
        });
    Ok(match largest {
        Some((_, _, atoms)) => fragment(&folded, &atoms),
        None => folded,
    })
}

/// The size of a component. The derived order compares the fields in the
/// order of their declaration.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Size {
    /// Whether the component has a carbon atom. Always `false` for
    /// [`FragmentChoice::Any`], so that it does not change the order.
    organic: bool,
    atoms: usize,
    /// Ten times the weight, which is then an integer.
    weight: i64,
}

impl Size {
    /// Returns the size of the component `atoms` of `molecule`.
    fn of(molecule: &Molecule, atoms: &[AtomId], options: StandardiseOptions) -> Size {
        let atoms = || atoms.iter().map(|&id| molecule.atom(id));
        // Returns the number of hydrogens that count. It is zero if only
        // heavy atoms count.
        let hydrogens = |atom: mm_core::AtomRef<'_>| match options.fragment_size {
            FragmentSize::AllAtoms => atom.hydrogens.unwrap_or(0),
            FragmentSize::HeavyAtoms => 0,
        };
        Size {
            organic: options.fragment_choice == FragmentChoice::PreferOrganic
                && atoms().any(|atom| atom.element == Element::Carbon),
            atoms: atoms().map(|atom| 1 + usize::from(hydrogens(atom))).sum(),
            weight: atoms()
                .map(|atom| {
                    1000 * i64::from(atom.element.atomic_number())
                        + 10 * i64::from(atom.isotope.unwrap_or(0))
                        - i64::from(atom.charge)
                        + 10 * i64::from(hydrogens(atom))
                })
                .sum(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_fragment_pattern_is_valid() {
        assert_eq!(PATTERNS.len(), FRAGMENTS.len());
    }
}
