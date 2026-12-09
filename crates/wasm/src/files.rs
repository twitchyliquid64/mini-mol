//! Molfiles for the web page: [`molfile()`] writes one from SMILES, and
//! [`describe()`](crate::describe) reads one.

use mm_parse::molfile::{self, Header};
use mm_parse::smiles;

use crate::Json;
use crate::report::smiles_error;

/// Parses `input`, a SMILES string with an optional title after it, and
/// returns a report with a V2000 Molfile of the molecule in 2D, laid out
/// as the drawing of [`describe()`](crate::describe) lays it out.
///
/// The report is `{"ok":true,"input":...,"molfile":...}`. If `input` is
/// not SMILES, the report is the same as the error report of
/// [`describe()`](crate::describe). If the molecule has more than 999
/// atoms or bonds, `ok` is `false` and `error` has only a `message`.
pub fn molfile(input: &str) -> Json {
    let input = input.trim();
    let parsed = match smiles::parse(input) {
        Ok(parsed) => parsed,
        Err(e) => return smiles_error(input, &e),
    };
    let header = Header {
        title: parsed.name().unwrap_or(""),
        comment: "",
    };
    let layout = mm_layout::layout(parsed.molecule());
    match molfile::write_flat(&layout, &header) {
        Ok(text) => Json::object([
            ("ok", true.into()),
            ("input", input.into()),
            ("molfile", text.into()),
        ]),
        Err(e) => Json::object([
            ("ok", false.into()),
            ("input", input.into()),
            ("error", Json::object([("message", e.to_string().into())])),
        ]),
    }
}

/// Returns whether `input` is a Molfile and not SMILES: a line of it ends
/// with the version `V2000` or `V3000`, or starts with `M  END`.
pub(crate) fn is_molfile(input: &str) -> bool {
    input.lines().any(|line| {
        let line = line.trim_end();
        line.ends_with("V2000") || line.ends_with("V3000") || line.starts_with("M  END")
    })
}

/// Reads the Molfile `input` and returns the SMILES that mini-mol writes
/// for its molecule, with the title of the file after it.
///
/// # Errors
///
/// Returns a report with `ok` set to `false`. `error` has the `message`
/// and the `line` of the error.
pub(crate) fn molfile_smiles(input: &str) -> Result<String, Json> {
    let read = molfile::parse(input).map_err(|e| {
        Json::object([
            ("ok", false.into()),
            ("input", input.into()),
            (
                "error",
                Json::object([
                    ("message", e.kind.to_string().into()),
                    ("line", e.line.into()),
                ]),
            ),
        ])
    })?;
    let written = smiles::write(read.molecule());
    // A title can have more than one word. The whole title follows the
    // SMILES.
    Ok(match read.title().trim() {
        "" => written,
        title => format!("{written} {title}"),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn smiles_to_a_molfile() {
        let report = molfile("CCO ethanol").to_string();
        assert!(
            report.starts_with(r#"{"ok":true,"input":"CCO ethanol","molfile":"ethanol\n"#),
            "{report}"
        );
        assert!(report.contains("M  END"), "{report}");
        let error = molfile("C(").to_string();
        assert!(error.starts_with(r#"{"ok":false"#), "{error}");
    }

    #[test]
    fn a_molfile_is_read_as_its_smiles() {
        let text = mm_parse::molfile::write(
            &smiles::parse("C[C@H](N)C(=O)O").unwrap().into_molecule(),
            &Header {
                title: "alanine",
                comment: "",
            },
        )
        .unwrap();
        assert!(is_molfile(&text));
        assert!(!is_molfile("CCO"));
        let written = molfile_smiles(&text).unwrap();
        assert!(written.ends_with(" alanine"), "{written}");
        let broken = text.replace("  1  2  1  0", "  1  9  1  0");
        let error = molfile_smiles(&broken).unwrap_err().to_string();
        assert!(error.contains(r#""line":"#), "{error}");
    }
}
