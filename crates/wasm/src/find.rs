//! Substructure search for JavaScript: [`find`].

use std::num::NonZeroUsize;

use mm_parse::{smarts, smiles};
use mm_query::{MatchOptions, Stereo, Target, Uniqueness};

use crate::Json;
use crate::report::smiles_error;

/// The largest number of matches that [`find`] returns. A small pattern
/// such as `*~*~*~*` can have very many matches in a large molecule.
pub const MAX_MATCHES: usize = 1000;

/// Parses `pattern` as SMARTS and `input` as SMILES, with an optional
/// title, and returns the matches of the pattern in the molecule.
///
/// The return value is a JSON object. If `ok` is `true`, `matches` lists
/// each match, with the atoms of the molecule in the order of the atoms of
/// the pattern and the bonds in the order of the bonds of the pattern.
/// `truncated` is `true` if there are more than [`MAX_MATCHES`] matches
/// and only the first are listed. If `ok` is `false`, `in` is `"smarts"`
/// or `"smiles"`, and `error` gives the reason that the string could not
/// be parsed and the position of the error.
///
/// With `all`, the matches are every map from the pattern atoms to the
/// molecule atoms, not one for each set of atoms. With `stereo`, the
/// chirality and double bond geometry of the pattern are tested.
///
/// ```
/// let found = mm_wasm::find("[OX2H][CX4]", "OCC(O)CO glycerol", false, false).to_string();
/// assert!(found.starts_with(r#"{"ok":true,"matches":[{"atoms":[0,1],"bonds":[0]},"#));
///
/// let found = mm_wasm::find("C(", "CCO", false, false).to_string();
/// assert!(found.contains(r#""in":"smarts""#));
/// ```
pub fn find(pattern: &str, input: &str, all: bool, stereo: bool) -> Json {
    let pattern = pattern.trim();
    let input = input.trim();
    let query = match smarts::parse(pattern) {
        Ok(query) => query,
        Err(e) => return smarts_error(pattern, &e),
    };
    let molecule = match smiles::parse(input) {
        Ok(parsed) => parsed.into_molecule(),
        Err(e) => {
            let mut report = smiles_error(input, &e);
            report.push("in", "smiles");
            return report;
        }
    };
    let target = Target::new(&molecule).expect("SMILES states or infers every hydrogen count");
    let options = MatchOptions {
        uniqueness: if all {
            Uniqueness::Mapping
        } else {
            Uniqueness::AtomSet
        },
        stereo: if stereo {
            Stereo::Checked
        } else {
            Stereo::Ignored
        },
        limit: NonZeroUsize::new(MAX_MATCHES + 1),
    };
    let found: Vec<Json> = query
        .matches(&target, options)
        .map(|m| {
            Json::object([
                ("atoms", Json::array(m.atoms().iter().map(|a| a.index()))),
                ("bonds", Json::array(m.bonds().iter().map(|b| b.index()))),
            ])
        })
        .collect();
    let truncated = found.len() > MAX_MATCHES;
    Json::object([
        ("ok", true.into()),
        ("matches", Json::Array(found.into_iter().take(MAX_MATCHES).collect())),
        ("truncated", truncated.into()),
    ])
}

/// Returns the report for a pattern that could not be parsed as SMARTS.
fn smarts_error(pattern: &str, e: &smarts::Error) -> Json {
    let before = pattern.get(..e.offset).unwrap_or(pattern);
    Json::object([
        ("ok", false.into()),
        ("in", "smarts".into()),
        ("input", pattern.into()),
        (
            "error",
            Json::object([
                ("message", e.kind.to_string().into()),
                ("offset", e.offset.into()),
                ("column", before.chars().count().into()),
                ("pointed", e.pointed(pattern).into()),
            ]),
        ),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn errors_say_which_string_is_wrong() {
        let found = find("C", "C(", false, false).to_string();
        assert!(found.contains(r#""in":"smiles""#), "{found}");
        let found = find("[C", "CC", false, false).to_string();
        assert!(found.contains(r#""in":"smarts""#), "{found}");
        assert!(found.contains(r#""offset":2"#), "{found}");
    }

    #[test]
    fn many_matches_are_truncated() {
        let chain = "C".repeat(MAX_MATCHES + 1);
        let found = find("*", &chain, false, false).to_string();
        assert!(found.ends_with(r#""truncated":true}"#));
        assert_eq!(found.matches(r#"{"atoms""#).count(), MAX_MATCHES);
        let found = find("*", &chain[..MAX_MATCHES], false, false).to_string();
        assert!(found.ends_with(r#""truncated":false}"#));
    }

    #[test]
    fn options_select_maps_and_stereo() {
        let count = |json: String| json.matches(r#"{"atoms""#).count();
        assert_eq!(count(find("CC", "CCC", false, false).to_string()), 2);
        assert_eq!(count(find("CC", "CCC", true, false).to_string()), 4);
        let l_alanine = "N[C@@H](C)C(=O)O";
        assert_eq!(count(find(l_alanine, "N[C@H](C)C(=O)O", false, true).to_string()), 0);
    }
}
