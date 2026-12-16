//! Standardisation and tautomers for JavaScript: [`standardise`].

use mm_core::{Molecule, UnknownHydrogens};
use mm_draw::SvgStyle;
use mm_parse::smiles;
use mm_standardise::{
    StandardiseOptions, TautomerSearch, cleanup, disconnect_metals, largest_fragment, normalise,
    reionise, super_parent, tautomers, uncharge,
};

use crate::Json;
use crate::report::smiles_error;

/// The largest number of tautomers that [`standardise`] returns. Each
/// tautomer has a drawing, so a long list makes a large report.
pub const MAX_TAUTOMERS: usize = 50;

/// The reason that no operation fails: the SMILES parser gives every atom
/// a hydrogen count.
const KNOWN: &str = "the SMILES parser sets every hydrogen count";

/// One operation of a sequence: its name and its function.
type Step = (
    &'static str,
    fn(&Molecule) -> Result<Molecule, UnknownHydrogens>,
);

/// The operations before the last operation of the super parent, in
/// order. Each operation takes the result of the operation before it.
const STEPS: [Step; 6] = [
    ("disconnect_metals", disconnect_metals),
    ("normalise", |m| normalise(m, StandardiseOptions::default())),
    ("reionise", reionise),
    ("largest_fragment", |m| {
        largest_fragment(m, StandardiseOptions::default())
    }),
    ("uncharge", uncharge),
    ("cleanup", |m| cleanup(m, StandardiseOptions::default())),
];

/// Parses `input` as SMILES, with an optional title, and returns the
/// standard forms and the tautomers of the molecule.
///
/// The return value is a JSON object. If `ok` is `true`:
///
/// - `standardised` is the canonical SMILES of the super parent of the
///   molecule.
/// - `steps` lists the molecule after each operation that gives the super
///   parent, as a `name` and a canonical `smiles`. The first step is
///   `input`. The last step is `super_parent`: it removes the isotopes
///   and the stereo and selects the canonical tautomer.
/// - `tautomers` has the tautomers of the input molecule. `count` is the
///   number of tautomers found. `complete` is `false` if the search
///   stopped at a limit. `list` has at most [`MAX_TAUTOMERS`] tautomers,
///   each with its canonical `smiles`, its `score` and a drawing as `svg`.
///   The canonical tautomer is first. The other tautomers follow, highest
///   score first.
///
/// If `ok` is `false`, `error` gives the reason that the SMILES could not
/// be parsed and the position of the error.
///
/// ```
/// let report = mm_wasm::standardise("[Na+].[O-]c1ccccn1").to_string();
/// assert!(report.contains(r#""standardised":"O=c1cccc[nH]1""#));
/// ```
pub fn standardise(input: &str) -> Json {
    let input = input.trim();
    let molecule = match smiles::parse(input) {
        Ok(parsed) => parsed.into_molecule(),
        Err(e) => return smiles_error(input, &e),
    };
    let options = StandardiseOptions::default();
    let name = |m: &Molecule| smiles::write_canonical(m.as_checked().expect(KNOWN));
    let step = |step: &str, smiles: String| {
        Json::object([("name", step.into()), ("smiles", smiles.into())])
    };

    let parent = name(&super_parent(&molecule, options).expect(KNOWN));
    let after = STEPS
        .into_iter()
        .scan(molecule.clone(), |current, (label, operation)| {
            *current = operation(current).expect(KNOWN);
            Some(step(label, name(current)))
        });
    let steps: Vec<Json> = std::iter::once(step("input", name(&molecule)))
        .chain(after)
        .chain([step("super_parent", parent.clone())])
        .collect();

    Json::object([
        ("ok", true.into()),
        ("input", input.into()),
        ("standardised", parent.into()),
        ("steps", Json::Array(steps)),
        ("tautomers", tautomer_list(&molecule, options)),
    ])
}

/// Returns the `tautomers` member of the report for `molecule`.
fn tautomer_list(molecule: &Molecule, options: StandardiseOptions) -> Json {
    let found = tautomers(molecule, options).expect(KNOWN);
    let canonical = found.canonical();
    let mut rows: Vec<(bool, i32, String, &Molecule)> = found
        .molecules()
        .iter()
        .zip(found.scores())
        .map(|(tautomer, &score)| {
            let smiles = smiles::write_canonical(tautomer.as_checked().expect(KNOWN));
            (std::ptr::eq(tautomer, canonical), score, smiles, tautomer)
        })
        .collect();
    rows.sort_by(|a, b| (b.0, b.1, &a.2).cmp(&(a.0, a.1, &b.2)));
    // The drawing has no background, so the page background is visible
    // behind it.
    let style = SvgStyle {
        background: None,
        ..SvgStyle::default()
    };
    let list = rows
        .iter()
        .take(MAX_TAUTOMERS)
        .map(|(_, score, smiles, m)| {
            Json::object([
                ("smiles", smiles.as_str().into()),
                ("score", (*score).into()),
                (
                    "svg",
                    mm_draw::svg_with(&mm_layout::layout(m), &style).into(),
                ),
            ])
        });
    Json::object([
        ("count", rows.len().into()),
        (
            "complete",
            (found.search() == TautomerSearch::Complete).into(),
        ),
        ("list", Json::Array(list.collect())),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_steps_start_at_the_input_and_end_at_the_super_parent() {
        let report = standardise("[Na+].[O-]c1ccccn1 salt").to_string();
        assert!(
            report.contains(r#""steps":[{"name":"input","smiles":"[Na+].[O-]c1ccccn1"}"#),
            "{report}"
        );
        assert!(
            report.contains(r#"{"name":"super_parent","smiles":"O=c1cccc[nH]1"}]"#),
            "{report}"
        );
        assert_eq!(report.matches(r#"{"name":"#).count(), STEPS.len() + 2);
    }

    #[test]
    fn the_canonical_tautomer_is_first_in_the_list() {
        let report = standardise("Oc1ccccn1").to_string();
        assert!(
            report.contains(r#""tautomers":{"count":3,"complete":true,"list":[{"smiles":"O=c1cccc[nH]1","score":102,"#),
            "{report}"
        );
        assert_eq!(report.matches(r#""svg":"<svg "#).count(), 3);
    }

    #[test]
    fn a_long_list_of_tautomers_is_cut() {
        // Each of the six ketones of this chain can be an enol.
        let report = standardise("CC(=O)CC(=O)CC(=O)CC(=O)CC(=O)CC(=O)C").to_string();
        assert_eq!(report.matches(r#""svg":"#).count(), MAX_TAUTOMERS);
        assert!(!report.contains(r#""count":50,"#), "{report}");
    }

    #[test]
    fn a_string_that_is_not_smiles_is_an_error_in_the_report() {
        let report = standardise("C(").to_string();
        assert!(
            report.starts_with(r#"{"ok":false,"input":"C(""#),
            "{report}"
        );
    }
}
