//! Molecules read from files of the formats that `mm convert` and
//! `mm shape` accept, and 3D coordinates made from a molecule.

use std::path::Path;

use mm_core::Molecule;
use mm_parse::molfile::{self, Coordinates};
use mm_parse::{ccd, sdf, smiles, xyz};
use mm_sim::{Limits, Uff, minimise};
use mm_space::{Conformer, Positions, add_hydrogens, guess_bonds};

/// A file format, from the extension of a file name.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    /// `.smi`: one SMILES on each line, with an optional title after it.
    Smiles,
    /// `.mol`: one Molfile.
    Molfile,
    /// `.sdf`: records of Molfiles with data fields.
    Sdf,
    /// `.xyz`: frames of elements and 3D positions.
    Xyz,
    /// `.cif`: components of the Chemical Component Dictionary.
    Cif,
}

impl Format {
    /// Returns the format for the extension of `path`, or an error that
    /// lists the extensions that are known.
    pub fn of(path: &Path) -> Result<Format, String> {
        let extension = path
            .extension()
            .and_then(|e| e.to_str())
            .map(str::to_ascii_lowercase);
        match extension.as_deref() {
            Some("smi") => Ok(Format::Smiles),
            Some("mol") => Ok(Format::Molfile),
            Some("sdf") => Ok(Format::Sdf),
            Some("xyz") => Ok(Format::Xyz),
            Some("cif") => Ok(Format::Cif),
            _ => Err(format!(
                "{}: the format comes from the extension, which must be .smi, .mol, .sdf, .xyz \
                 or .cif",
                path.display()
            )),
        }
    }
}

/// One molecule read from a file.
#[derive(Debug, Clone)]
pub struct Entry {
    /// The title or name of the molecule. It can be empty.
    pub title: String,
    pub molecule: Molecule,
    pub coordinates: Coordinates,
    /// The data fields of an SDF record.
    pub data: Vec<(String, String)>,
    /// The name of each atom, for a CCD component.
    pub names: Option<Vec<String>>,
}

impl Entry {
    fn new(title: &str, molecule: Molecule, coordinates: Coordinates) -> Entry {
        Entry {
            title: title.to_owned(),
            molecule,
            coordinates,
            data: Vec::new(),
            names: None,
        }
    }

    /// Returns the name of atom `index`: its name in a CCD component, or
    /// its element and its number from 1, as `C3`.
    pub fn atom_name(&self, atom: mm_core::AtomId) -> String {
        match &self.names {
            Some(names) => names[atom.index()].clone(),
            None => format!("{}{}", self.molecule.atom(atom).symbol(), atom.index() + 1),
        }
    }
}

/// Reads every molecule of the file `text` of the format `format`.
/// `charge` is the total charge of each molecule of an XYZ file.
///
/// Returns the molecules, and a message for each record that could not be
/// read. A file that cannot be read at all gives an error.
pub fn read(text: &str, format: Format, charge: i32) -> Result<(Vec<Entry>, Vec<String>), String> {
    let mut entries = Vec::new();
    let mut problems = Vec::new();
    match format {
        Format::Smiles => {
            for (number, line) in text.lines().enumerate() {
                if line.trim().is_empty() {
                    continue;
                }
                match smiles::parse(line) {
                    Ok(parsed) => {
                        let title = parsed.name().unwrap_or("").to_owned();
                        entries.push(Entry::new(
                            &title,
                            parsed.into_molecule(),
                            Coordinates::None,
                        ));
                    }
                    Err(e) => problems.push(format!("line {}: {e}", number + 1)),
                }
            }
        }
        Format::Molfile => {
            let read = molfile::parse(text).map_err(|e| e.to_string())?;
            let (title, coordinates) = (read.title().to_owned(), read.coordinates().clone());
            entries.push(Entry::new(&title, read.into_molecule(), coordinates));
        }
        Format::Sdf => {
            for record in sdf::records(text) {
                match record {
                    Ok(record) => {
                        let (title, coordinates) = (
                            record.molfile.title().to_owned(),
                            record.molfile.coordinates().clone(),
                        );
                        let mut entry =
                            Entry::new(&title, record.molfile.into_molecule(), coordinates);
                        entry.data = record.data;
                        entries.push(entry);
                    }
                    Err(e) => problems.push(e.to_string()),
                }
            }
        }
        Format::Xyz => {
            let frames = xyz::parse(text).map_err(|e| e.to_string())?;
            for (number, frame) in frames.iter().enumerate() {
                match guess_bonds(frame.elements(), frame.points(), charge) {
                    Ok(guessed) => {
                        let (molecule, positions) = guessed.into_parts();
                        entries.push(Entry::new(
                            frame.comment(),
                            molecule,
                            Coordinates::Space(positions),
                        ));
                    }
                    Err(e) => problems.push(format!("frame {}: {e}", number + 1)),
                }
            }
        }
        Format::Cif => {
            for component in ccd::parse(text).map_err(|e| e.to_string())? {
                let coordinates = component
                    .stereo_from()
                    .and_then(|set| component.positions(set))
                    .map_or(Coordinates::None, |positions| {
                        Coordinates::Space(positions.clone())
                    });
                let names = component
                    .molecule()
                    .atoms()
                    .map(|atom| component.atom_name(atom.id()).to_owned())
                    .collect();
                let mut entry = Entry::new(
                    component.id(),
                    component.molecule().as_molecule().clone(),
                    coordinates,
                );
                entry.names = Some(names);
                entries.push(entry);
            }
        }
    }
    Ok((entries, problems))
}

/// Reads every molecule of `input`: the name of a file, or a SMILES
/// string. The format of a file comes from its extension. `charge` is the
/// total charge of each molecule of an XYZ file.
///
/// Returns the molecules, and a message for each record that could not be
/// read.
///
/// # Errors
///
/// Returns a message if the file cannot be read at all. If `input` is not
/// a readable file and is not SMILES, the message has both errors: the
/// input can be a file name with a typo or a SMILES string with a typo.
pub fn read_input(input: &str, charge: i32) -> Result<(Vec<Entry>, Vec<String>), String> {
    let path = Path::new(input);
    match std::fs::read_to_string(path) {
        Ok(text) => {
            read(&text, Format::of(path)?, charge).map_err(|e| format!("{}: {e}", path.display()))
        }
        Err(read_error) => match smiles::parse(input) {
            Ok(_) => read(input, Format::Smiles, 0),
            Err(smiles_error) => Err(format!(
                "cannot read {}: {read_error}; it is also not SMILES: {smiles_error}",
                path.display()
            )),
        },
    }
}

/// Returns `molecule` with every hydrogen as an atom, and 3D positions
/// minimised with the Universal Force Field from the 3D guess of its
/// layout.
pub fn relaxed(molecule: &Molecule) -> Result<(Molecule, Positions), String> {
    let guess = mm_layout::layout(molecule)
        .to_3d_guess()
        .map_err(|e| format!("no 3D guess: {e}"))?;
    let conformer = Conformer::new(molecule, &guess).map_err(|e| e.to_string())?;
    let with_hydrogens = add_hydrogens(conformer).map_err(|e| e.to_string())?;
    let mut uff = Uff::assign(with_hydrogens.all_atom()).map_err(|e| e.to_string())?;
    let found = minimise(&mut uff, with_hydrogens.positions(), Limits::default())
        .map_err(|e| e.to_string())?;
    Ok((with_hydrogens.into_parts().0, found.positions))
}
