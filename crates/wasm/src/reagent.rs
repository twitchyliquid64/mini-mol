//! The roles of a reagent for JavaScript: [`reagent`].

use mm_draw::SvgStyle;
use mm_parse::smiles;
use mm_react::ReagentRole;

use crate::Json;
use crate::report::smiles_error;

/// Parses `input` as SMILES, with an optional title, and returns the roles
/// of the molecule as a reagent ([`mm_react::reagent`]).
///
/// The return value is a JSON object. If `ok` is `true`:
///
/// - `known` is the name of the reagent if it is in the table of named
///   reagents, or `null`.
/// - `roles` lists the roles. Each role has a `name`, such as `base` or
///   `hydride donor`, and the details of its kind: a `strength` for a base,
///   a nucleophile, a Brønsted acid and a hydride donor, `bulky` for a
///   base, a `hardness` for a nucleophile, and a `kind` for an oxidant and
///   a reductant.
/// - `spectators` lists the atoms of the ions that take no part, each as
///   an `atom` index and a `label`.
/// - `svg` is a drawing of the molecule.
///
/// If `ok` is `false`, `error` gives the reason that the SMILES could not
/// be parsed and the position of the error.
///
/// ```
/// let report = mm_wasm::reagent("CC(C)(C)[O-].[K+]").to_string();
/// assert!(report.contains(r#""known":"potassium tert-butoxide""#));
/// assert!(report.contains(r#"{"name":"base","strength":"strong","bulky":true}"#));
/// ```
pub fn reagent(input: &str) -> Json {
    let input = input.trim();
    let parsed = match smiles::parse(input) {
        Ok(parsed) => parsed,
        Err(e) => return smiles_error(input, &e),
    };
    let mol = parsed.molecule();
    let found = mm_react::reagent(mol);
    let spectators = found.spectators().iter().map(|&id| {
        Json::object([
            ("atom", id.index().into()),
            (
                "label",
                format!("{}#{}", mol.atom(id).symbol(), id.index() + 1).into(),
            ),
        ])
    });
    // The drawing has no background, so the page background is visible
    // behind it.
    let style = SvgStyle {
        background: None,
        ..SvgStyle::default()
    };
    Json::object([
        ("ok", true.into()),
        ("input", input.into()),
        ("known", found.known().map(|known| known.name()).into()),
        (
            "roles",
            Json::array(found.roles().iter().map(|&role| role_json(role))),
        ),
        ("spectators", Json::array(spectators)),
        (
            "svg",
            mm_draw::svg_with(&mm_layout::layout(mol), &style).into(),
        ),
    ])
}

/// Returns a role as an object with its `name` and its details.
fn role_json(role: ReagentRole) -> Json {
    let mut json = Json::object([("name", role.name().into())]);
    match role {
        ReagentRole::Base { strength, bulky } => {
            json.push("strength", strength.name());
            json.push("bulky", bulky);
        }
        ReagentRole::Nucleophile { strength, hardness } => {
            json.push("strength", strength.name());
            json.push("hardness", hardness.name());
        }
        ReagentRole::BronstedAcid { strength } => json.push("strength", strength.name()),
        ReagentRole::HydrideDonor(strength) => json.push("strength", strength.name()),
        ReagentRole::Oxidant(kind) => json.push("kind", kind.name()),
        ReagentRole::Reductant(kind) => json.push("kind", kind.name()),
        ReagentRole::MetalCatalyst(metal) => json.push("metal", metal.name()),
        ReagentRole::LewisAcid
        | ReagentRole::HalogenSource
        | ReagentRole::RadicalInitiator
        | ReagentRole::Azodicarboxylate
        | ReagentRole::Hydrazine
        | ReagentRole::EtherCleavage
        | ReagentRole::Deoxyhalogenation
        | ReagentRole::Hydroxide
        | ReagentRole::CouplingAgent => {}
    }
    json
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_named_reagent_has_its_name_roles_and_spectators() {
        let report = reagent("[Li+].[AlH4-]").to_string();
        assert!(
            report.starts_with(
                r#"{"ok":true,"input":"[Li+].[AlH4-]","known":"lithium aluminium hydride","roles":[{"name":"hydride donor","strength":"strong"},{"name":"base","strength":"strong","bulky":false}],"spectators":[{"atom":0,"label":"Li#1"}],"svg":"<svg "#
            ),
            "{report}"
        );
    }

    #[test]
    fn a_reagent_that_is_not_in_the_table_gets_its_roles_from_perception() {
        let report = reagent("CCN(CC)CC").to_string();
        assert!(
            report.contains(
                r#""known":null,"roles":[{"name":"base","strength":"moderate","bulky":false},{"name":"nucleophile","strength":"strong","hardness":"hard"}],"spectators":[]"#
            ),
            "{report}"
        );
    }

    #[test]
    fn a_string_that_is_not_smiles_is_an_error_in_the_report() {
        let report = reagent("C(").to_string();
        assert!(
            report.starts_with(r#"{"ok":false,"input":"C(""#),
            "{report}"
        );
    }
}
