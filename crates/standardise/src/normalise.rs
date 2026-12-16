//! Converts functional groups to one preferred form: [`normalise`].

use std::collections::HashSet;
use std::sync::LazyLock;

use mm_algo::{components, fragment};
use mm_core::{CheckedMolecule, Hydrogens, Molecule, MoleculeBuilder, UnknownHydrogens};
use mm_parse::smiles;
use mm_rxn::{Species, Transform};

use crate::StandardiseOptions;
use crate::data::normalisations::NORMALISATIONS;

/// One rule of [`normalise`]: a name and a reaction SMARTS with one
/// reactant template and one product template.
#[derive(Debug)]
pub(crate) struct Rule {
    pub(crate) name: &'static str,
    pub(crate) reaction: &'static str,
}

/// A neutral nitrogen with the valence 5 and a double bond to a neutral
/// oxygen gets the form with separate charges: `CN(C)(C)=O` gives
/// `C[N+](C)(C)[O-]`.
///
/// This rule is not in RDKit's list. The reader of RDKit makes this change
/// (`nitrogensCleanup` in `Code/GraphMol/MolOps.cpp`), so the `Normalizer`
/// of RDKit never gets such a nitrogen. The reader of mini-mol does not
/// change the molecule.
const PENTAVALENT_NITROGEN: Rule = Rule {
    name: "Pentavalent nitrogen oxide",
    reaction: "[#7;v5;+0:1]=[O;+0:2]>>[#7+:1]-[O-:2]",
};

/// [`PENTAVALENT_NITROGEN`], then the rules of [`NORMALISATIONS`] in the
/// same order.
///
/// A rule that is not a valid transform is a broken invariant: the rules
/// are constant, and a test reads each one.
static RULES: LazyLock<Vec<Transform>> = LazyLock::new(|| {
    std::iter::once(&PENTAVALENT_NITROGEN)
        .chain(NORMALISATIONS)
        .map(|rule| {
            Transform::parse(rule.reaction)
                .unwrap_or_else(|error| panic!("the rule {} is not valid: {error}", rule.name))
        })
        .collect()
});

/// The number of times that one rule is applied before the next rule is
/// tried. This is the limit of RDKit.
const MAX_APPLICATIONS: usize = 20;

/// Returns `molecule` with each functional group in its preferred form.
/// This is the `Normalizer` of RDKit, with its rules. One rule is added
/// before them: a change that the reader of RDKit makes to a nitrogen with
/// the valence 5.
///
/// A rule changes charges and bond orders, and does not add or remove
/// atoms. Examples:
///
/// - A nitro group or an N-oxide with a pentavalent nitrogen gets the form
///   with separate charges: `CN(=O)=O` gives `C[N+](=O)[O-]`.
/// - A sulfoxide gets the form with separate charges, `C[S+]([O-])C`. A
///   sulfone written with charges gets the form with double bonds,
///   `CS(=O)(=O)C`.
/// - An azide or a diazo group gets the form `N=[N+]=[N-]`.
/// - A negative and a positive atom at the two ends of a conjugated path
///   become neutral: `C[N-]C=[N+](C)C` gives `CN=CN(C)C`.
///
/// Each connected component is normalised separately, as RDKit does. The
/// rules are tested in the order of RDKit's list. The first rule that
/// matches is applied at every match. Then the search starts again from
/// the first rule, until no rule changes the component or the search has
/// started [`StandardiseOptions::max_restarts`] times.
///
/// If a rule matches in more than one way and the results are different
/// molecules, the result whose canonical SMILES sorts first is used. An
/// example is `CP(=O)=S`, where the oxygen or the sulfur can get the
/// negative charge. RDKit does the same with its own canonical SMILES,
/// which is a different string, so the two toolkits can select different
/// results.
///
/// The patterns of some rules have aromatic atoms. This function uses
/// Hückel's rule for aromaticity, and RDKit uses a different model. A rule
/// can therefore apply to a ring in one toolkit and not in the other.
///
/// The atoms of each component stay in the same order, and the components
/// are in the order of their first atoms. Plain hydrogen atoms become
/// hydrogen counts. A centre or a double bond keeps its configuration
/// unless a rule changes its bonds, as [`Transform::run`] describes.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an atom
/// is not known.
pub fn normalise(
    molecule: &Molecule,
    options: StandardiseOptions,
) -> Result<Molecule, UnknownHydrogens> {
    let folded = molecule.fold_hydrogens()?.into_checked();
    let mut builder = MoleculeBuilder::new();
    for atoms in components(&folded) {
        let component = fragment(&folded, &atoms)
            .checked()
            .expect("a fragment keeps the known hydrogen counts of its atoms");
        builder.append(&normalise_component(component, options), |atom| Some(*atom));
    }
    Ok(builder
        .build(Hydrogens::AsStated)
        .expect("each component is a valid molecule"))
}

/// Applies the rules to one connected component, as [`normalise`]
/// describes.
fn normalise_component(component: CheckedMolecule, options: StandardiseOptions) -> CheckedMolecule {
    let mut current = component;
    // The results of earlier rules. A result that occurs again is not
    // used, so two rules that reverse each other cannot repeat without end.
    let mut seen: HashSet<String> = HashSet::new();
    for _ in 0..options.max_restarts {
        let next = RULES.iter().find_map(|rule| {
            let (name, product) = apply_at_every_match(&current, rule)?;
            seen.insert(name).then_some(product)
        });
        match next {
            Some(product) => current = product,
            None => break,
        }
    }
    current
}

/// Applies `rule` to `molecule` at one match at a time, until the rule no
/// longer matches or it has been applied [`MAX_APPLICATIONS`] times.
///
/// Returns the result and its canonical SMILES, or `None` if the rule does
/// not apply to `molecule`.
fn apply_at_every_match(
    molecule: &CheckedMolecule,
    rule: &Transform,
) -> Option<(String, CheckedMolecule)> {
    std::iter::successors(apply_once(molecule, rule), |(_, product)| {
        apply_once(product, rule)
    })
    .take(MAX_APPLICATIONS)
    .last()
}

/// Applies `rule` to `molecule` at each match separately. Returns the
/// result whose canonical SMILES sorts first, with that SMILES. Returns
/// `None` if the rule applies at no match.
///
/// [`Transform::run`] tries every map of the pattern, because two maps to
/// the same atoms can give different results. The product keeps the atom
/// order of `molecule`.
fn apply_once(molecule: &CheckedMolecule, rule: &Transform) -> Option<(String, CheckedMolecule)> {
    rule.run(&[molecule])
        .expect("the rule has one reactant template")
        .map(|outcome| {
            let product = outcome
                .into_reaction()
                .into_products()
                .into_iter()
                .next()
                .map(Species::into_checked)
                .expect("the rule has one product template");
            (smiles::write_canonical(&product), product)
        })
        .min_by(|(name, _), (other, _)| name.cmp(other))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_rule_is_valid() {
        assert_eq!(RULES.len(), NORMALISATIONS.len() + 1);
        assert!(
            RULES
                .iter()
                .all(|rule| rule.reactants().len() == 1 && rule.products().len() == 1)
        );
    }
}
