//! BRICS fragments: see [`brics`].

use std::collections::{HashSet, VecDeque};
use std::sync::LazyLock;

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_rxn::Transform;

use crate::build::with_effective_stereo;
use crate::data::brics::{BOND_TYPES, ENVIRONMENTS};

/// Returns the reaction SMARTS that cuts a bond of the type `bond` between
/// an atom of the environment `first` and an atom of the environment
/// `second`, in the form that RDKit builds.
fn reaction(first: &str, second: &str, bond: &str) -> String {
    let environment = |name: &str| {
        ENVIRONMENTS
            .iter()
            .find(|(known, _)| *known == name)
            .map(|(_, smarts)| *smarts)
            .unwrap_or_else(|| panic!("the BRICS table has the environment {name}"))
    };
    // The label is the name without its letter: `7a` gives 7.
    let label = |name: &str| name.trim_end_matches(char::is_alphabetic).to_owned();
    format!(
        "[$({}):1]{bond};!@[$({}):2]>>[{}*]-[*:1].[{}*]-[*:2]",
        environment(first),
        environment(second),
        label(first),
        label(second),
    )
}

/// One transform for each bond type, in the groups of the table.
static TRANSFORMS: LazyLock<Vec<Vec<Transform>>> = LazyLock::new(|| {
    BOND_TYPES
        .iter()
        .map(|group| {
            group
                .iter()
                .map(|(first, second, bond)| {
                    let text = reaction(first, second, bond);
                    Transform::parse(&text).unwrap_or_else(|error| {
                        panic!("the BRICS rule {first}-{second} is valid: {error}")
                    })
                })
                .collect()
        })
        .collect()
});

/// The settings of [`brics`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BricsOptions {
    /// The smallest fragment that a cut can make, as a number of atoms.
    /// Wildcard atoms and implicit hydrogens do not count. The default
    /// is 1, as in RDKit (`minFragmentSize`).
    pub min_atoms: usize,
}

impl Default for BricsOptions {
    fn default() -> BricsOptions {
        BricsOptions { min_atoms: 1 }
    }
}

/// Cuts `molecule` into its BRICS fragments (Degen and others,
/// *ChemMedChem* 2008, **3**, 1503), as RDKit's `BRICSDecompose` does.
///
/// BRICS cuts a bond between two atoms if each atom is in one of sixteen
/// environments and the two environments can be joined. An environment is
/// a kind of atom, such as the carbon of an amide (1), an amine nitrogen
/// (5) or an aromatic carbon (16). No rule cuts a bond in a ring.
///
/// Each cut makes two fragments, with a wildcard atom at each end of the
/// cut bond. The label of a wildcard atom, as its isotope, is the number
/// of the environment of the atom that it is bonded to: `[16*]c1ccccc1`.
/// The fragments can be joined again at two wildcard atoms whose
/// environments can be joined.
///
/// Returns the fragments that no rule can cut, in the order in which the
/// cuts make them. Each fragment is given one time. If no rule can cut the
/// molecule, the result is the molecule.
///
/// The environments and the bond types are those of RDKit, which differ
/// from the publication in some places. The bond types are in groups, and
/// each group is applied one time, in order, as in RDKit. A fragment from
/// a later group is therefore not cut again by a rule of an earlier group.
/// A cut is not made if one of its two fragments is too small
/// ([`BricsOptions::min_atoms`]).
///
/// # Stereo
///
/// A fragment keeps the chirality of a centre and the geometry of a double
/// bond beside a cut, with the wildcard atom in the place of the removed
/// neighbour. A configuration that gives no stereoisomer in the fragment
/// is removed ([`CheckedMolecule::effective_stereo`]). RDKit removes the
/// geometry of a double bond beside a cut.
///
/// ```
/// use mm_fragment::{BricsOptions, brics};
/// use mm_parse::smiles;
///
/// let molecule = smiles::molecule("CCCOCc1cc(c2ncccc2)ccc1")?;
/// let mut fragments: Vec<String> = brics(&molecule, BricsOptions::default())
///     .iter()
///     .map(|fragment| smiles::write_canonical(fragment))
///     .collect();
/// fragments.sort();
/// assert_eq!(
///     fragments,
///     ["[14*]c1ccccn1", "[16*]c1cccc([16*])c1", "[3*]O[3*]", "[4*]CCC", "[4*]C[8*]"]
/// );
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn brics(molecule: &CheckedMolecule, options: BricsOptions) -> Vec<CheckedMolecule> {
    let is_large_enough = |fragment: &CheckedMolecule| {
        fragment.atoms().filter(|atom| !atom.is_wildcard()).count() >= options.min_atoms
    };
    let mut seen: HashSet<String> = HashSet::from([smiles::write_canonical(molecule)]);
    let start = VecDeque::from([molecule.clone()]);
    TRANSFORMS
        .iter()
        .fold(start, |mut waiting, group| {
            // The molecules that no rule of this group cuts.
            let mut uncut = VecDeque::new();
            while let Some(current) = waiting.pop_front() {
                let made: Vec<CheckedMolecule> = group
                    .iter()
                    .flat_map(|rule| {
                        rule.run(&[&current])
                            .expect("each BRICS rule has one reactant template")
                    })
                    .map(|outcome| {
                        outcome
                            .into_reaction()
                            .into_products()
                            .into_iter()
                            // Two wildcard atoms with the same label are
                            // equal, so a centre with two of them can
                            // have two equal groups.
                            .map(|product| with_effective_stereo(product.molecule()))
                            .collect::<Vec<_>>()
                    })
                    .filter(|fragments| fragments.iter().all(is_large_enough))
                    .collect::<Vec<_>>()
                    .into_iter()
                    .flatten()
                    .collect();
                if made.is_empty() {
                    uncut.push_back(current);
                }
                waiting.extend(
                    made.into_iter()
                        .filter(|fragment| seen.insert(smiles::write_canonical(fragment))),
                );
            }
            uncut
        })
        .into()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_bond_type_is_a_valid_transform() {
        let count: usize = TRANSFORMS.iter().map(Vec::len).sum();
        assert_eq!(count, 46);
    }

    #[test]
    fn the_reaction_has_the_form_of_rdkit() {
        assert_eq!(
            reaction("7a", "7b", "="),
            "[$([C;D2,D3]-[#6]):1]=;!@[$([C;D2,D3]-[#6]):2]>>[7*]-[*:1].[7*]-[*:2]"
        );
    }
}
