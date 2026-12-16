//! Helpers that the tests of this crate share: the paths of the fixtures,
//! the library of components, and small mmCIF files.

// Each test file uses only some of these helpers. The others are dead code in
// that test binary.
#![allow(dead_code)]

use std::path::{Path, PathBuf};

use mm_bio::structure::Library;
use mm_parse::ccd::{self, Component, CoordinateSet};
use mm_space::Point3;

/// Returns the directory of the fixtures of this crate.
pub fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data")
}

/// Returns the text of the fixture `name`.
pub fn fixture(name: &str) -> String {
    let path = data().join(name);
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// Returns a library of every component that the fixtures use: the amino
/// acids, nucleotides and water that `mm-parse` tests with, and the
/// components in `tests/data/components`.
pub fn library() -> Library {
    let parse = Path::new(env!("CARGO_MANIFEST_DIR")).join("../parse/tests/data");
    let mut library = Library::new();
    for directory in [parse, data().join("components")] {
        for entry in std::fs::read_dir(&directory).unwrap() {
            let path = entry.unwrap().path();
            if path.extension().is_some_and(|extension| extension == "cif") {
                let text = std::fs::read_to_string(&path).unwrap();
                library.extend(ccd::parse(&text).unwrap());
            }
        }
    }
    library
}

/// The header of an `_atom_site` loop with the columns that [`row`]
/// writes.
pub const ATOM_SITE: &str = "loop_\n_atom_site.label_atom_id\n_atom_site.label_alt_id\n\
    _atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n\
    _atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n\
    _atom_site.auth_seq_id\n_atom_site.pdbx_PDB_model_num\n";

/// Returns one row under [`ATOM_SITE`], for an atom of residue 1 of
/// chain A.
pub fn row(atom: &str, component: &str, at: Point3, model: u32) -> String {
    // Names such as `O5'` need quoting.
    format!(
        "\"{atom}\" . {component} A 1 {} {} {} 1.0 1 {model}\n",
        at.x, at.y, at.z
    )
}

/// Returns an mmCIF file with one residue of `component`. The file has
/// each atom for which `keep` returns true, at the position that `place`
/// returns for its ideal coordinates.
pub fn alone(
    component: &Component,
    keep: impl Fn(&str) -> bool,
    place: impl Fn(Point3) -> Point3,
) -> String {
    let ideal = component.positions(CoordinateSet::Ideal).unwrap();
    let mut text = format!("data_ONE\n{ATOM_SITE}");
    for (atom, at) in ideal.iter() {
        let name = component.atom_name(atom);
        if keep(name) {
            text.push_str(&row(name, component.id(), place(at), 1));
        }
    }
    text
}
