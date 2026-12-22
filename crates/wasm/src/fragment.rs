//! Fragments for JavaScript: [`fragments`] and [`r_groups`].

use mm_core::CheckedMolecule;
use mm_draw::SvgStyle;
use mm_fragment::{
    BricsOptions, RGroupOptions, RecapOptions, brics, decompose_r_groups, generic_framework,
    murcko_scaffold, recap,
};
use mm_parse::smiles;

use crate::Json;
use crate::report::{plain_error, smiles_error, smiles_lines};

/// Returns the canonical `smiles` of `molecule` and a drawing of it as
/// `svg`.
fn drawn(molecule: &CheckedMolecule) -> Json {
    // The drawing has no background, so the page background is visible
    // behind it.
    let style = SvgStyle {
        background: None,
        ..SvgStyle::default()
    };
    Json::object([
        ("smiles", smiles::write_canonical(molecule).into()),
        (
            "svg",
            mm_draw::svg_with(&mm_layout::layout(molecule), &style).into(),
        ),
    ])
}

/// Returns the molecules as a list of [`drawn`] members, in the order of
/// their canonical SMILES.
fn drawn_list<'a>(molecules: impl Iterator<Item = &'a CheckedMolecule>) -> Json {
    let mut sorted: Vec<(String, &CheckedMolecule)> = molecules
        .map(|molecule| (smiles::write_canonical(molecule), molecule))
        .collect();
    sorted.sort_by(|a, b| a.0.cmp(&b.0));
    Json::Array(sorted.iter().map(|(_, molecule)| drawn(molecule)).collect())
}

/// Parses `input` as SMILES, with an optional title, and returns the
/// scaffold and the fragments of the molecule.
///
/// The return value is a JSON object. If `ok` is `true`:
///
/// - `scaffold` is the Murcko scaffold, and `framework` is its generic
///   framework. Each is `null` if the molecule has no ring. `framework`
///   is also `null` if an atom of the scaffold has more than four
///   neighbours.
/// - `recap` lists the RECAP fragments that no rule can cut. The list is
///   empty if no rule cuts the molecule.
/// - `brics` lists the BRICS fragments. A molecule with no BRICS bond is
///   the only member of its list.
///
/// Each molecule is an object with its canonical `smiles` and a drawing
/// as `svg`. A wildcard atom is an attachment point: the place where a
/// bond was cut.
///
/// If `ok` is `false`, `error` gives the reason that the SMILES could not
/// be parsed and the position of the error.
///
/// ```
/// let report = mm_wasm::fragments("CC(=O)Nc1ccc(O)cc1 paracetamol").to_string();
/// assert!(report.contains(r#""scaffold":{"smiles":"c1ccccc1","#));
/// ```
pub fn fragments(input: &str) -> Json {
    let input = input.trim();
    let molecule = match smiles::parse(input) {
        Ok(parsed) => parsed.into_checked(),
        Err(e) => return smiles_error(input, &e),
    };
    let scaffold = Some(murcko_scaffold(&molecule).into_molecule()).filter(|s| !s.is_empty());
    // A scaffold atom with more than four neighbours has no carbon form.
    // The report then has no framework.
    let framework = scaffold
        .as_ref()
        .and_then(|scaffold| generic_framework(scaffold).ok());
    let optional = |molecule: Option<&CheckedMolecule>| molecule.map_or(Json::Null, drawn);
    Json::object([
        ("ok", true.into()),
        ("input", input.into()),
        ("scaffold", optional(scaffold.as_ref())),
        ("framework", optional(framework.as_ref())),
        (
            "recap",
            drawn_list(recap(&molecule, RecapOptions::default()).leaves()),
        ),
        (
            "brics",
            drawn_list(brics(&molecule, BricsOptions::default()).iter()),
        ),
    ])
}

/// Parses `core` as SMILES and each line of `molecules` as SMILES, and
/// returns the R groups of each molecule. In the core, a wildcard atom
/// with a label is an attachment point: `[1*]c1ccccc1`. Text after the
/// SMILES on a line, such as a name, is ignored.
///
/// With `only_at_labels`, a molecule with a substituent on a core atom
/// that has no attachment point has no R groups.
///
/// The return value is a JSON object. If `ok` is `true`:
///
/// - `core` is the core with a wildcard atom for each label, as its
///   canonical `smiles` and a drawing as `svg`.
/// - `labels` lists the labels: those of the given core, then each new
///   label.
/// - `rows` has one member for each molecule: its canonical `smiles`, and
///   `groups`. `groups` is `null` if the molecule does not have the core.
///   Otherwise it has one member for each label, in the order of
///   `labels`: the R group as its canonical `smiles` and a drawing as
///   `svg`, or `null` if the molecule has nothing at that label. The
///   group `[1*H]` is a hydrogen.
///
/// If `ok` is `false`, `part` is `"core"` or `"molecules"`, and `error`
/// gives the reason. The error of a SMILES has the position of the error.
///
/// ```
/// let report = mm_wasm::r_groups("[1*]c1ccncc1", "Cc1ccncc1\nCCO", false).to_string();
/// assert!(report.contains(r#""labels":[1]"#));
/// assert!(report.contains(r#"{"smiles":"CCO","groups":null}"#));
/// ```
pub fn r_groups(core: &str, molecules: &str, only_at_labels: bool) -> Json {
    let core = core.trim();
    let core_molecule = match smiles::molecule(core) {
        Ok(molecule) => molecule,
        Err(e) => {
            let mut report = smiles_error(core, &e);
            report.push("part", "core");
            return report;
        }
    };
    let molecules = match smiles_lines(molecules, "molecules") {
        Ok(molecules) => molecules,
        Err(report) => return report,
    };
    let options = RGroupOptions { only_at_labels };
    let table = match decompose_r_groups(&core_molecule, &molecules, options) {
        Ok(table) => table,
        Err(e) => return plain_error(core, e.to_string(), "core"),
    };
    let rows = molecules.iter().zip(table.rows()).map(|(molecule, row)| {
        let groups = row.as_ref().map_or(Json::Null, |row| {
            Json::Array(
                table
                    .labels()
                    .iter()
                    .map(|&label| row.group(label).map_or(Json::Null, drawn))
                    .collect(),
            )
        });
        Json::object([
            ("smiles", smiles::write_canonical(molecule).into()),
            ("groups", groups),
        ])
    });
    Json::object([
        ("ok", true.into()),
        ("core", drawn(table.core())),
        ("labels", Json::array(table.labels().iter().copied())),
        ("rows", Json::Array(rows.collect())),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_report_has_the_scaffold_and_the_fragments() {
        let report = fragments("CCCOCc1cc(c2ncccc2)ccc1").to_string();
        assert!(
            report.contains(r#""scaffold":{"smiles":"c1ccc(cc1)-c1ccccn1","#),
            "{report}"
        );
        assert!(
            report.contains(r#""framework":{"smiles":"C1CCC(CC1)C1CCCCC1","#),
            "{report}"
        );
        assert!(report.contains(r#"{"smiles":"[4*]CCC","#), "{report}");
        assert!(report.contains(r#""recap":[{"smiles":"#), "{report}");
    }

    #[test]
    fn a_molecule_with_no_ring_has_no_scaffold() {
        let report = fragments("CCO").to_string();
        assert!(
            report.contains(
                r#""scaffold":null,"framework":null,"recap":[],"brics":[{"smiles":"CCO","#
            ),
            "{report}"
        );
    }

    #[test]
    fn a_string_that_is_not_smiles_is_an_error_in_the_report() {
        let report = fragments("C(").to_string();
        assert!(
            report.starts_with(r#"{"ok":false,"input":"C(""#),
            "{report}"
        );
    }

    #[test]
    fn the_r_groups_have_one_member_for_each_label() {
        let report = r_groups(
            "[1*]c1ccnc([2*])c1",
            "Cc1ccnc(O)c1 first\nCCc1ccncc1",
            false,
        )
        .to_string();
        assert!(report.contains(r#""labels":[1,2]"#), "{report}");
        assert!(
            report.contains(r#""core":{"smiles":"[1*]c1ccnc([2*])c1","#),
            "{report}"
        );
        assert_eq!(report.matches(r#"{"smiles":"[1*]C","#).count(), 1);
        assert_eq!(report.matches(r#"{"smiles":"[2*H]","#).count(), 1);
    }

    #[test]
    fn only_at_labels_gives_no_groups_for_another_substituent() {
        let molecules = "Cc1ccncc1\nCc1c(F)cncc1";
        let all = r_groups("[1*]c1ccncc1", molecules, false).to_string();
        let only = r_groups("[1*]c1ccncc1", molecules, true).to_string();
        assert!(all.contains(r#""labels":[1,2]"#), "{all}");
        assert!(only.contains(r#""labels":[1]"#), "{only}");
        assert!(only.contains(r#""groups":null"#), "{only}");
    }

    #[test]
    fn an_error_names_the_input_that_is_wrong() {
        let core = r_groups("c1ccccc", "CC", false).to_string();
        assert!(core.contains(r#""part":"core""#), "{core}");
        let molecules = r_groups("c1ccccc1", "CC\nC(", false).to_string();
        assert!(molecules.contains(r#""part":"molecules""#), "{molecules}");
        let empty = r_groups("[1*][2*]", "CC", false).to_string();
        assert!(empty.starts_with(r#"{"ok":false"#), "{empty}");
        assert!(empty.contains(r#""part":"core""#), "{empty}");
    }
}
