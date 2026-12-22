//! RECAP fragments: see [`recap`].

use std::collections::{HashMap, VecDeque};
use std::num::NonZeroUsize;
use std::sync::LazyLock;

use mm_core::{AtomRef, BondOrder, CheckedMolecule, Element};
use mm_parse::smiles;
use mm_rxn::Transform;

use crate::build::with_effective_stereo;
use crate::data::recap::RECAP_RULES;

/// One rule of [`recap`]: a name and a reaction SMARTS with one reactant
/// template and two product templates.
#[derive(Debug)]
pub(crate) struct Rule {
    pub(crate) name: &'static str,
    pub(crate) reaction: &'static str,
}

static TRANSFORMS: LazyLock<Vec<Transform>> = LazyLock::new(|| {
    RECAP_RULES
        .iter()
        .map(|rule| {
            Transform::parse(rule.reaction)
                .unwrap_or_else(|error| panic!("the RECAP rule {} is valid: {error}", rule.name))
        })
        .collect()
});

/// The settings of [`recap`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct RecapOptions {
    /// The smallest fragment that a cut can make, as a number of atoms.
    /// Wildcard atoms and implicit hydrogens do not count.
    ///
    /// With `None`, which is the default, the rule of the RECAP
    /// publication applies: no cut makes a fragment that is only a methyl,
    /// ethyl or propyl group. With a number, that rule does not apply, as
    /// in RDKit (`minFragmentSize`).
    pub min_atoms: Option<NonZeroUsize>,
}

/// The RECAP fragments of a molecule, from [`recap`].
///
/// The fragments are in a hierarchy. The molecule is at the top. The
/// children of a molecule or of a fragment are the fragments that one cut
/// makes from it.
#[derive(Debug, Clone)]
pub struct Recap {
    /// The molecule is the first node.
    nodes: Vec<Node>,
}

#[derive(Debug, Clone)]
struct Node {
    molecule: CheckedMolecule,
    /// The positions in `nodes` of the fragments that one cut makes.
    children: Vec<usize>,
}

impl Recap {
    /// Returns the molecule that was cut.
    pub fn molecule(&self) -> &CheckedMolecule {
        &self.nodes[0].molecule
    }

    /// Returns the fragments that one cut of the molecule makes.
    pub fn children(&self) -> impl Iterator<Item = &CheckedMolecule> {
        self.nodes[0]
            .children
            .iter()
            .map(|&child| &self.nodes[child].molecule)
    }

    /// Returns each fragment in the hierarchy, in the order in which the
    /// cuts found them. Each fragment is given one time.
    pub fn fragments(&self) -> impl Iterator<Item = &CheckedMolecule> {
        self.nodes.iter().skip(1).map(|node| &node.molecule)
    }

    /// Returns the fragments that no rule can cut. These are the RECAP
    /// fragments of the publication.
    ///
    /// The result is empty if no rule can cut the molecule.
    pub fn leaves(&self) -> impl Iterator<Item = &CheckedMolecule> {
        self.nodes
            .iter()
            .skip(1)
            .filter(|node| node.children.is_empty())
            .map(|node| &node.molecule)
    }
}

/// Cuts `molecule` into its RECAP fragments (Lewell and others, *J. Chem.
/// Inf. Comput. Sci.* 1998, **38**, 511), as RDKit's `RecapDecompose`
/// does.
///
/// RECAP cuts the bonds that common reactions make. There are twelve
/// rules: urea, amide, ester, amine, cyclic amine, ether, olefin, aromatic
/// nitrogen to aliphatic carbon, lactam nitrogen to aliphatic carbon,
/// aromatic carbon to aromatic carbon, aromatic nitrogen to aromatic
/// carbon, and sulfonamide. The rules are the reaction SMARTS of RDKit.
/// No rule cuts a bond in a ring.
///
/// Each cut makes two fragments, with a wildcard atom `*` at each end of
/// the cut bond. The wildcard atoms have no labels. The rules urea, amine
/// and ether remove the atom between the two fragments.
///
/// Each rule is applied to the molecule and then to each fragment, until
/// no rule applies. Two fragments with the same canonical SMILES are one
/// fragment. A cut is not made if one of its two fragments is too small
/// ([`RecapOptions::min_atoms`]).
///
/// # Stereo
///
/// A fragment keeps the chirality of a centre and the geometry of a double
/// bond beside a cut, with the wildcard atom in the place of the removed
/// neighbour. A configuration that gives no stereoisomer in the fragment
/// is removed ([`CheckedMolecule::effective_stereo`]): a centre with two
/// equal groups that each end in `*` is an example. RDKit removes the
/// geometry of a double bond beside a cut.
///
/// ```
/// use mm_fragment::{RecapOptions, recap};
/// use mm_parse::smiles;
///
/// let molecule = smiles::molecule("C1CC1Oc1ccccc1-c1ncc(OC)cc1")?;
/// let found = recap(&molecule, RecapOptions::default());
/// let mut leaves: Vec<String> = found.leaves().map(|m| smiles::write_canonical(m)).collect();
/// leaves.sort();
/// assert_eq!(leaves, ["*C1CC1", "*c1ccc(cn1)OC", "*c1ccccc1*"]);
/// assert_eq!(found.children().count(), 4);
/// assert_eq!(found.fragments().count(), 5);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn recap(molecule: &CheckedMolecule, options: RecapOptions) -> Recap {
    let mut nodes = vec![Node {
        molecule: molecule.clone(),
        children: Vec::new(),
    }];
    let mut position: HashMap<String, usize> =
        HashMap::from([(smiles::write_canonical(molecule), 0)]);
    let mut waiting = VecDeque::from([0]);
    while let Some(parent) = waiting.pop_front() {
        let made: Vec<CheckedMolecule> = TRANSFORMS
            .iter()
            .flat_map(|rule| {
                rule.run(&[&nodes[parent].molecule])
                    .expect("each RECAP rule has one reactant template")
            })
            .map(|outcome| {
                outcome
                    .into_reaction()
                    .into_products()
                    .into_iter()
                    // Two wildcard atoms with no label are equal, so a
                    // centre with two of them is no longer a centre.
                    .map(|product| with_effective_stereo(product.molecule()))
                    .collect::<Vec<_>>()
            })
            .filter(|fragments| {
                fragments
                    .iter()
                    .all(|fragment| is_large_enough(fragment, options))
            })
            .flatten()
            .collect();
        for fragment in made {
            let child = *position
                .entry(smiles::write_canonical(&fragment))
                .or_insert_with(|| {
                    nodes.push(Node {
                        molecule: fragment,
                        children: Vec::new(),
                    });
                    waiting.push_back(nodes.len() - 1);
                    nodes.len() - 1
                });
            if !nodes[parent].children.contains(&child) {
                nodes[parent].children.push(child);
            }
        }
    }
    Recap { nodes }
}

/// Returns `true` if a cut can make `fragment`.
fn is_large_enough(fragment: &CheckedMolecule, options: RecapOptions) -> bool {
    match options.min_atoms {
        Some(min_atoms) => {
            fragment.atoms().filter(|atom| !atom.is_wildcard()).count() >= min_atoms.get()
        }
        None => !is_small_alkyl(fragment),
    }
}

/// Returns `true` if `fragment` is one that RDKit refuses: its canonical
/// SMILES without each `*` and each `()` is empty, `C`, `CC` or `CCC`.
///
/// This function states that test on the atoms. The fragment has only
/// wildcard atoms, or its other atoms are one, two or three carbon atoms
/// of an alkane chain. RDKit writes isopropyl as `*C(C)C`, which is not
/// `CCC`, so RDKit keeps an isopropyl fragment. For three carbon atoms,
/// RDKit starts the SMILES at a wildcard atom on the carbon atom with the
/// fewest neighbours, and at an end of the chain if two carbon atoms have
/// the same number. The SMILES is `CCC` if it starts at an end.
fn is_small_alkyl(fragment: &CheckedMolecule) -> bool {
    // RDKit writes a wildcard atom with a label or a charge in brackets.
    let plain_wildcard = |atom: &AtomRef<'_>| {
        atom.is_wildcard() && atom.isotope.is_none() && atom.charge == 0 && atom.degree() == 1
    };
    // An alkane carbon is written as `C` with no brackets.
    let alkane_carbon = |atom: &AtomRef<'_>| {
        atom.is(Element::Carbon)
            && atom.isotope.is_none()
            && atom.charge == 0
            && atom.stereo().is_none()
            && usize::from(atom.hydrogens.unwrap_or(0)) + atom.degree() == 4
    };
    let single_bonds = fragment
        .bonds()
        .all(|bond| bond.order() == BondOrder::Single);
    let (wildcards, carbons): (Vec<_>, Vec<_>) =
        fragment.atoms().partition(|atom| atom.is_wildcard());
    if !(single_bonds && wildcards.iter().all(plain_wildcard) && carbons.iter().all(alkane_carbon))
    {
        return false;
    }
    let wildcards_on = |atom: &AtomRef<'_>| {
        atom.neighbours()
            .filter(|other| other.is_wildcard())
            .count()
    };
    let carbons_on = |atom: &AtomRef<'_>| {
        atom.neighbours()
            .filter(|other| !other.is_wildcard())
            .count()
    };
    match carbons.len() {
        0..=2 => true,
        3 => {
            // A ring of three carbon atoms is written with ring closure
            // digits.
            let Some(middle) = carbons.iter().find(|atom| carbons_on(atom) == 2) else {
                return false;
            };
            let ends = carbons.iter().filter(|atom| carbons_on(atom) == 1);
            if ends.clone().count() != 2 {
                return false;
            }
            // The SMILES starts at the middle carbon atom only if each end
            // with a wildcard atom has more neighbours than the middle.
            let starts_at_middle = wildcards_on(middle) >= 1
                && ends
                    .map(&wildcards_on)
                    .all(|count| count == 0 || count > wildcards_on(middle) + 1);
            !starts_at_middle
        }
        _ => false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_rule_is_a_valid_transform() {
        assert_eq!(TRANSFORMS.len(), 12);
    }
}
