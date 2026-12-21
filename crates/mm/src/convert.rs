//! `mm convert`: reads molecules from one file format and writes them in
//! another.

use std::path::PathBuf;
use std::process::ExitCode;

use clap::Args;
use mm_parse::molfile::{self, Coordinates, Header};
use mm_parse::{sdf, smiles, xyz};
use mm_space::Conformer;

use crate::structures::{self, Entry, Format};

#[derive(Args)]
pub struct ConvertArgs {
    /// The file to read: .smi, .mol, .sdf, .xyz or .cif. A SMILES string
    /// is also accepted in place of a file
    input: String,

    /// The file to write: .smi, .mol, .sdf or .xyz
    #[arg(short, long)]
    output: PathBuf,

    /// Write 3D coordinates: add every hydrogen as an atom and minimise
    /// the energy, for each molecule that has no 3D coordinates
    #[arg(long = "3d")]
    three_d: bool,

    /// The total charge of each molecule of an XYZ file, for the guess of
    /// its bonds
    #[arg(long, default_value_t = 0, allow_negative_numbers = true)]
    charge: i32,
}

pub fn run(args: ConvertArgs) -> ExitCode {
    match convert(&args) {
        Ok(problems) => {
            for problem in &problems {
                eprintln!("warning: {problem}");
            }
            match problems.is_empty() {
                true => ExitCode::SUCCESS,
                false => ExitCode::FAILURE,
            }
        }
        Err(message) => {
            eprintln!("error: {message}");
            ExitCode::FAILURE
        }
    }
}

/// Converts the input and writes the output. Returns a message for each
/// molecule that could not be read or written.
fn convert(args: &ConvertArgs) -> Result<Vec<String>, String> {
    let format = Format::of(&args.output)?;
    if format == Format::Cif {
        return Err("mm cannot write .cif files".to_owned());
    }
    let path = PathBuf::from(&args.input);
    let (entries, mut problems) = match std::fs::read_to_string(&path) {
        Ok(text) => structures::read(&text, Format::of(&path)?, args.charge)
            .map_err(|e| format!("{}: {e}", path.display()))?,
        // The input is not a readable file. Try to parse it as SMILES. If
        // that also fails, report both errors: the input can be a file
        // name with a typo or a SMILES string with a typo.
        Err(read_error) => match smiles::parse(&args.input) {
            Ok(_) => structures::read(&args.input, Format::Smiles, 0)?,
            Err(smiles_error) => {
                return Err(format!(
                    "cannot read {}: {read_error}; it is also not SMILES: {smiles_error}",
                    path.display()
                ));
            }
        },
    };
    if entries.is_empty() {
        return Err("no molecule to write".to_owned());
    }
    let mut written = Vec::new();
    for entry in &entries {
        match write_one(entry, format, args.three_d) {
            Ok(text) => written.push((text, entry)),
            Err(e) => problems.push(format!("{}: {e}", label(entry))),
        }
    }
    let text = match format {
        Format::Molfile if written.len() > 1 => {
            return Err(format!(
                "{} molecules, and a .mol file holds one; write .sdf",
                written.len()
            ));
        }
        Format::Sdf => sdf::write(
            written
                .iter()
                .map(|(text, entry)| (text.as_str(), entry.data.as_slice())),
        ),
        _ => written.iter().map(|(text, _)| text.as_str()).collect(),
    };
    std::fs::write(&args.output, text)
        .map_err(|e| format!("cannot write {}: {e}", args.output.display()))?;
    Ok(problems)
}

/// Returns a name for an entry in a message.
fn label(entry: &Entry) -> String {
    match entry.title.as_str() {
        "" => smiles::write(&entry.molecule),
        title => title.to_owned(),
    }
}

/// Returns the text of one molecule in `format`. For SDF, this is the
/// Molfile of the record.
fn write_one(entry: &Entry, format: Format, three_d: bool) -> Result<String, String> {
    let header = Header {
        title: &entry.title,
        comment: "",
    };
    let relaxed;
    let space = match (&entry.coordinates, three_d || format == Format::Xyz) {
        (Coordinates::Space(positions), _) => Some((&entry.molecule, positions)),
        (_, true) => {
            relaxed = structures::relaxed(&entry.molecule)?;
            Some((&relaxed.0, &relaxed.1))
        }
        (_, false) => None,
    };
    let conformer = space
        .map(|(molecule, positions)| Conformer::new(molecule, positions))
        .transpose()
        .map_err(|e| e.to_string())?;
    match format {
        Format::Smiles => Ok(match entry.title.as_str() {
            "" => format!("{}\n", smiles::write(&entry.molecule)),
            title => format!("{} {title}\n", smiles::write(&entry.molecule)),
        }),
        Format::Molfile | Format::Sdf => match (conformer, &entry.coordinates) {
            (Some(conformer), _) => molfile::write_space(conformer, header),
            (None, Coordinates::Flat(flat)) => {
                let layout = flat
                    .clone()
                    .for_molecule(&entry.molecule)
                    .map_err(|e| e.to_string())?;
                molfile::write_flat(&layout, header)
            }
            (None, _) => molfile::write_flat(&mm_layout::layout(&entry.molecule), header),
        }
        .map_err(|e| e.to_string()),
        Format::Xyz => Ok(xyz::write(
            conformer.expect("XYZ output always has 3D coordinates"),
            &entry.title,
        )),
        Format::Cif => unreachable!("checked before the input is read"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn entries(text: &str, format: Format) -> Vec<Entry> {
        let (entries, problems) = structures::read(text, format, 0).unwrap();
        assert!(problems.is_empty(), "{problems:?}");
        entries
    }

    #[test]
    fn smiles_to_a_flat_molfile_and_back() {
        let entry = &entries("N[C@@H](C)C(=O)O alanine", Format::Smiles)[0];
        let text = write_one(entry, Format::Molfile, false).unwrap();
        assert!(text.starts_with("alanine\n"));
        assert!(text.contains("  mini-mol          2D"));
        let back = &entries(&text, Format::Molfile)[0];
        assert!(back.molecule.is_same_molecule(&entry.molecule));
        assert!(matches!(back.coordinates, Coordinates::Flat(_)));
    }

    #[test]
    fn three_d_adds_hydrogens_and_keeps_the_stereo() {
        let entry = &entries("N[C@@H](C)C(=O)O alanine", Format::Smiles)[0];
        let text = write_one(entry, Format::Molfile, true).unwrap();
        let back = &entries(&text, Format::Molfile)[0];
        assert_eq!(back.molecule.len(), 13);
        assert!(back.molecule.is_same_molecule(&entry.molecule));
        assert!(matches!(back.coordinates, Coordinates::Space(_)));
    }

    #[test]
    fn xyz_written_and_guessed_again() {
        let entry = &entries("CC(=O)[O-] acetate", Format::Smiles)[0];
        let text = write_one(entry, Format::Xyz, false).unwrap();
        assert!(text.starts_with("7\nacetate\n"));
        let (read, problems) = structures::read(&text, Format::Xyz, -1).unwrap();
        assert!(problems.is_empty());
        assert!(read[0].molecule.is_same_molecule(&entry.molecule));
        let (_, problems) = structures::read(&text, Format::Xyz, 0).unwrap();
        assert_eq!(problems.len(), 1);
    }

    #[test]
    fn a_ccd_component_to_sdf() {
        let text = include_str!("../../parse/tests/data/ALA.cif");
        let entry = &entries(text, Format::Cif)[0];
        let molfile = write_one(entry, Format::Sdf, false).unwrap();
        let sdf = sdf::write([(molfile.as_str(), entry.data.as_slice())]);
        let back = &entries(&sdf, Format::Sdf)[0];
        assert_eq!(back.title, "ALA");
        assert!(back.molecule.is_same_molecule(&entry.molecule));
    }

    /// Returns the arguments that convert `input` to the file `output`.
    fn args(input: &str, output: PathBuf) -> ConvertArgs {
        ConvertArgs {
            input: input.to_owned(),
            output,
            three_d: false,
            charge: 0,
        }
    }

    #[test]
    fn a_smiles_file_converts_to_sdf_with_one_record_for_each_molecule() {
        let directory = std::env::temp_dir().join(format!("mm-convert-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let input = directory.join("in.smi");
        std::fs::write(&input, "CCO ethanol\nc1ccccc1 benzene\n").unwrap();
        let output = directory.join("out.sdf");
        let problems = convert(&args(input.to_str().unwrap(), output.clone())).unwrap();
        assert!(problems.is_empty(), "{problems:?}");
        let back = entries(&std::fs::read_to_string(&output).unwrap(), Format::Sdf);
        let titles: Vec<&str> = back.iter().map(|entry| entry.title.as_str()).collect();
        assert_eq!(titles, ["ethanol", "benzene"]);

        // A .mol file holds one molecule.
        let molfile = directory.join("out.mol");
        assert_eq!(
            convert(&args(input.to_str().unwrap(), molfile)),
            Err("2 molecules, and a .mol file holds one; write .sdf".to_owned())
        );
        std::fs::remove_dir_all(&directory).unwrap();
    }

    #[test]
    fn a_smiles_string_is_an_input_too() {
        let directory = std::env::temp_dir().join(format!("mm-convert-s-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let output = directory.join("out.smi");
        assert_eq!(convert(&args("OCC", output.clone())), Ok(Vec::new()));
        assert_eq!(std::fs::read_to_string(&output).unwrap(), "OCC\n");
        std::fs::remove_dir_all(&directory).unwrap();
    }

    #[test]
    fn an_input_that_is_not_a_file_or_smiles_reports_both_errors() {
        let output = std::env::temp_dir().join("mm-convert-unused.smi");
        let message = convert(&args("C(C", output.clone())).unwrap_err();
        assert!(message.starts_with("cannot read C(C: "), "{message}");
        assert!(message.contains("it is also not SMILES: "), "{message}");
        assert!(!output.exists());
    }

    #[test]
    fn mm_cannot_write_cif() {
        let output = std::env::temp_dir().join("mm-convert-unused.cif");
        assert_eq!(
            convert(&args("CCO", output)),
            Err("mm cannot write .cif files".to_owned())
        );
    }
}
