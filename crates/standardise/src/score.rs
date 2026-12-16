//! The score that selects the canonical tautomer: [`tautomer_score`].

use std::sync::LazyLock;

use mm_core::{AtomId, BondOrder, CheckedMolecule, Element, Molecule, UnknownHydrogens};
use mm_parse::smarts;
use mm_query::{MatchOptions, Query, Target};

use crate::data::tautomer_scores::{AROMATIC_RING, CARBON_RING, HETERO_HYDROGEN, TERMS};

/// The pattern and the score of each term of [`TERMS`], in the same order.
static COMPILED: LazyLock<Vec<(Query, i32)>> = LazyLock::new(|| {
    TERMS
        .iter()
        .map(|term| {
            let name = term.name;
            let query = smarts::parse(term.pattern)
                .unwrap_or_else(|error| panic!("the pattern of {name} is not valid: {error}"));
            (query, term.score)
        })
        .collect()
});

/// Returns the score of `molecule` as a tautomer. Of the tautomers of one
/// molecule, the tautomer with the highest score is the canonical
/// tautomer. This is `TautomerScoringFunctions::scoreTautomer` of RDKit.
///
/// The score is a sum of three parts:
///
/// - **Rings.** Each ring in which every bond is aromatic adds 100. If
///   every atom of the ring is carbon, the ring adds 150 more.
/// - **Substructures.** Each match of a pattern of RDKit's list adds the
///   score of the pattern. Examples: a C=O bond adds 2, an oxime adds 4, a
///   methyl group adds 1, and the aci form of a nitro group subtracts 4.
/// - **Hydrogens.** Each hydrogen on phosphorus, sulfur, selenium or
///   tellurium subtracts 1.
///
/// The score has a meaning only in a comparison between tautomers of the
/// same molecule.
///
/// This function uses Hückel's rule for aromaticity, and RDKit uses a
/// different model. The two toolkits can give different scores to a ring that only one of them
/// treats as aromatic. An example is a tautomer of adenine with the
/// hydrogen on a nitrogen of the six-membered ring: its two rings have 10
/// π electrons together and are aromatic in mini-mol. RDKit gives them no
/// score. There is one exception to Hückel's rule in this function: a ring
/// with a double bond from a ring atom to a carbon atom outside the rings
/// gets no score, as in RDKit. The rings are the relevant cycles
/// ([`Molecule::rings`]), and RDKit uses its smallest set of smallest
/// rings. The two sets differ only in cages.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an atom
/// is not known.
pub fn tautomer_score(molecule: &Molecule) -> Result<i32, UnknownHydrogens> {
    Ok(checked_tautomer_score(molecule.as_checked()?))
}

/// Returns the [`tautomer_score`] of a molecule whose hydrogen counts are
/// known.
pub(crate) fn checked_tautomer_score(molecule: &CheckedMolecule) -> i32 {
    let folded = molecule.fold_hydrogens().into_checked();
    let target = Target::new(&folded);
    rings(&target) + substructures(&target) + hetero_hydrogens(&folded)
}

/// Returns the score of the aromatic rings.
fn rings(target: &Target<'_>) -> i32 {
    let molecule = target.molecule();
    molecule
        .rings()
        .iter()
        .filter(|ring| {
            ring.bonds().iter().all(|&bond| {
                let (a, b) = molecule.bond(bond).atoms();
                target.is_aromatic_bond(a, b)
            })
        })
        .filter(|ring| {
            !ring
                .atoms()
                .iter()
                .any(|&atom| has_double_bond_to_outside_carbon(molecule, atom))
        })
        .map(|ring| {
            let all_carbon = ring
                .atoms()
                .iter()
                .all(|&atom| molecule.atom(atom).is(Element::Carbon));
            AROMATIC_RING + if all_carbon { CARBON_RING } else { 0 }
        })
        .sum()
}

/// Returns whether `atom` has a double bond that is not in a ring to a
/// carbon atom. An example is the ring carbon of `C=C1C=CC=C1`.
fn has_double_bond_to_outside_carbon(molecule: &Molecule, atom: AtomId) -> bool {
    molecule.atom(atom).bonds().any(|(bond, other)| {
        bond.order() == BondOrder::Double && !bond.is_in_ring() && other.is(Element::Carbon)
    })
}

/// Returns the score of the substructures: for each term, its score for
/// each set of atoms that its pattern matches.
fn substructures(target: &Target<'_>) -> i32 {
    COMPILED
        .iter()
        .map(|(query, score)| {
            let matches = query.matches(target, MatchOptions::default()).count();
            score.saturating_mul(i32::try_from(matches).unwrap_or(i32::MAX))
        })
        .sum()
}

/// Returns the score of the hydrogens on phosphorus, sulfur, selenium and
/// tellurium.
fn hetero_hydrogens(molecule: &Molecule) -> i32 {
    use Element::{Phosphorus, Selenium, Sulfur, Tellurium};
    molecule
        .atoms()
        .filter(|atom| {
            matches!(
                atom.element(),
                Some(Phosphorus | Sulfur | Selenium | Tellurium)
            )
        })
        .map(|atom| HETERO_HYDROGEN * i32::from(atom.hydrogens.unwrap_or(0)))
        .sum()
}

#[cfg(test)]
mod tests {
    use mm_parse::smiles;

    use super::*;

    fn score(input: &str) -> i32 {
        tautomer_score(&smiles::parse(input).unwrap().into_molecule()).unwrap()
    }

    #[test]
    fn every_term_is_valid() {
        assert_eq!(COMPILED.len(), TERMS.len());
    }

    #[test]
    fn a_carbon_ring_scores_more_than_a_ring_with_another_element() {
        assert_eq!(score("c1ccccc1"), 250);
        assert_eq!(score("c1ccncc1"), 100);
        // Naphthalene has two rings.
        assert_eq!(score("c1ccc2ccccc2c1"), 500);
        assert_eq!(score("C1CCCCC1"), 0);
    }

    #[test]
    fn a_ring_with_a_double_bond_to_an_outside_carbon_has_no_ring_score() {
        // The ring has 6 π electrons by Hückel's rule: two nitrogens with a
        // lone pair and one double bond. The score has only the two methyl
        // groups.
        assert_eq!(score("CC=C1NC=CN1C"), 2);
        // An outside oxygen does not remove the ring score.
        assert_eq!(score("O=c1cccc[nH]1"), 102);
    }

    #[test]
    fn a_ketone_scores_more_than_its_enol() {
        // The score is 2 for two methyl groups, 2 for the C=O bond and 1
        // for the C=hetero bond.
        assert_eq!(score("CC(C)=O"), 5);
        // The score is 1 for one methyl group.
        assert_eq!(score("CC(O)=C"), 1);
    }

    #[test]
    fn a_hydrogen_on_sulfur_lowers_the_score() {
        // Methanethiol has one hydrogen on sulfur (-1) and one methyl group
        // (+1).
        assert_eq!(score("CS"), 0);
        // An amide scores more than its imidic acid.
        assert!(score("CC(N)=O") > score("CC(O)=N"));
    }
}
