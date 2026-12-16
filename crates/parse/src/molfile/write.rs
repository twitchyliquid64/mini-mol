//! The Molfile writers: [`write`], [`write_flat`] and [`write_space`].

use std::fmt::Write;

use mm_core::{Atom, AtomId, BondId, Molecule};
use mm_layout::{Layout, WedgeStyle};
use mm_space::Conformer;
use thiserror::Error;

use super::charged_hydrogens;

/// The largest number of atoms, and of bonds, that a V2000 Molfile holds.
/// The counts line has three digits for each.
pub const MAX_COUNT: usize = 999;

/// The error for a molecule with more atoms or bonds than a V2000 Molfile
/// holds ([`MAX_COUNT`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
#[error(
    "a V2000 Molfile holds at most {MAX_COUNT} atoms and {MAX_COUNT} bonds, \
     not {atoms} atoms and {bonds} bonds"
)]
pub struct TooLarge {
    pub atoms: usize,
    pub bonds: usize,
}

/// The first and third lines of a Molfile. The default leaves both empty.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Header<'a> {
    /// The title of the molecule. Only its first line is written.
    pub title: &'a str,
    /// A free comment. Only its first line is written.
    pub comment: &'a str,
}

/// Writes `molecule` as a Molfile with no coordinates. Every coordinate is
/// zero, so the file has no stereo.
///
/// # Errors
///
/// Returns [`TooLarge`] if the molecule has more than [`MAX_COUNT`] atoms
/// or bonds.
pub fn write(molecule: &Molecule, header: Header<'_>) -> Result<String, TooLarge> {
    let points = vec![[0.0; 3]; molecule.len()];
    block(
        molecule,
        header,
        &points,
        Dimension::None,
        &Marks::default(),
    )
}

/// Writes `layout` as a Molfile with 2D coordinates.
///
/// Each wedge of the layout is a wedge bond, with its narrow end as the
/// first atom of the bond line. A possible stereo double bond with no
/// stated geometry is a crossed bond (stereo field 3), so that a reader
/// does not read a geometry from the drawing.
///
/// # Errors
///
/// Returns [`TooLarge`] if the molecule has more than [`MAX_COUNT`] atoms
/// or bonds.
pub fn write_flat(layout: &Layout<'_>, header: Header<'_>) -> Result<String, TooLarge> {
    let molecule = layout.molecule();
    let points: Vec<[f64; 3]> = layout
        .iter()
        .map(|(_, point)| [point.x, point.y, 0.0])
        .collect();
    let marks = Marks {
        wedges: layout
            .wedges()
            .map(|(bond, wedge)| {
                let mark = match wedge.style {
                    WedgeStyle::Solid => 1,
                    WedgeStyle::Hashed => 6,
                };
                (bond, wedge.narrow, mark)
            })
            .collect(),
        crossed: unstated_bonds(molecule),
    };
    block(molecule, header, &points, Dimension::Flat, &marks)
}

/// Writes `conformer` as a Molfile with 3D coordinates.
///
/// The coordinates show a configuration at every centre and double bond,
/// also where the molecule states none. To keep the stereo of the
/// molecule, the writer marks each possible stereo double bond with no
/// stated geometry as a crossed bond (stereo field 3), and each possible
/// stereocentre with no stated configuration with a wavy bond (stereo
/// field 4) from the centre. It chooses a wavy bond that is not at an end
/// of a possible stereo double bond. A centre with no such bond gets no
/// mark.
///
/// # Errors
///
/// Returns [`TooLarge`] if the molecule has more than [`MAX_COUNT`] atoms
/// or bonds.
pub fn write_space(conformer: Conformer<'_>, header: Header<'_>) -> Result<String, TooLarge> {
    let molecule = conformer.molecule();
    let points: Vec<[f64; 3]> = conformer
        .positions()
        .iter()
        .map(|(_, point)| point.into())
        .collect();
    let crossed = unstated_bonds(molecule);
    let marks = Marks {
        wedges: unstated_centres(molecule)
            .into_iter()
            .filter_map(|centre| wavy_bond(molecule, centre).map(|bond| (bond, centre, 4)))
            .collect(),
        crossed,
    };
    block(molecule, header, &points, Dimension::Space, &marks)
}

/// The dimension field of the program line.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Dimension {
    None,
    Flat,
    Space,
}

/// The stereo fields of the bond block.
#[derive(Debug, Default)]
struct Marks {
    /// Single bonds with a mark: the bond, the atom to write first, and
    /// the stereo field (1, 4 or 6).
    wedges: Vec<(BondId, AtomId, u8)>,
    /// Double bonds with the stereo field 3.
    crossed: Vec<BondId>,
}

/// Returns the possible stereo double bonds of `molecule` with no stated
/// geometry. A molecule with an unknown hydrogen count has none.
fn unstated_bonds(molecule: &Molecule) -> Vec<BondId> {
    molecule.as_checked().map_or_else(
        |_| Vec::new(),
        |checked| {
            checked
                .possible_stereo()
                .bonds()
                .iter()
                .copied()
                .filter(|&id| molecule.bond(id).stereo().is_none())
                .collect()
        },
    )
}

/// Returns the possible stereocentres of `molecule` with no stated
/// configuration. A molecule with an unknown hydrogen count has none.
fn unstated_centres(molecule: &Molecule) -> Vec<AtomId> {
    molecule.as_checked().map_or_else(
        |_| Vec::new(),
        |checked| {
            checked
                .possible_stereo()
                .centres()
                .iter()
                .copied()
                .filter(|&id| molecule.atom(id).stereo().is_none())
                .collect()
        },
    )
}

/// Returns a single bond from `centre` that can carry a wavy bond: a bond
/// whose other atom is not an end of a possible stereo double bond.
fn wavy_bond(molecule: &Molecule, centre: AtomId) -> Option<BondId> {
    // A molecule with an unknown hydrogen count has no possible stereo, so
    // the error gives no wavy bond.
    let possible = molecule.as_checked().ok()?.possible_stereo();
    let at_double_bond = |atom: AtomId| {
        possible.bonds().iter().any(|&id| {
            let (a, b) = molecule.bond(id).atoms();
            a == atom || b == atom
        })
    };
    if at_double_bond(centre) {
        return None;
    }
    molecule
        .atom(centre)
        .bonds()
        .find(|(bond, other)| {
            bond.order() == mm_core::BondOrder::Single && !at_double_bond(other.id())
        })
        .map(|(bond, _)| bond.id())
}

/// Returns, for each atom, the implicit hydrogen count that the reader
/// infers when the valence field is not set.
fn inferred(molecule: &Molecule) -> Vec<u8> {
    let bare = molecule
        .with_atoms(|atom| {
            Some(Atom {
                hydrogens: None,
                ..*atom
            })
        })
        .infer_hydrogens();
    bare.atoms()
        .map(|atom| {
            atom.hydrogens
                .unwrap_or_else(|| charged_hydrogens(atom, atom.bond_sum()))
        })
        .collect()
}

/// Returns the first line of `text`.
fn first_line(text: &str) -> &str {
    text.lines().next().unwrap_or("")
}

/// Writes the Molfile.
fn block(
    molecule: &Molecule,
    header: Header<'_>,
    points: &[[f64; 3]],
    dimension: Dimension,
    marks: &Marks,
) -> Result<String, TooLarge> {
    let (atoms, bonds) = (molecule.len(), molecule.bonds().len());
    if atoms > MAX_COUNT || bonds > MAX_COUNT {
        return Err(TooLarge { atoms, bonds });
    }
    let dimension = match dimension {
        Dimension::None | Dimension::Flat => "2D",
        Dimension::Space => "3D",
    };
    let chiral = u8::from(!molecule.stereocentres().is_empty());
    let mut text = String::new();
    // `write!` to a `String` cannot fail.
    let mut line = |args: std::fmt::Arguments<'_>| {
        text.write_fmt(args).expect("a String accepts every write");
        text.push('\n');
    };
    line(format_args!("{}", first_line(header.title)));
    line(format_args!("  mini-mol          {dimension}"));
    line(format_args!("{}", first_line(header.comment)));
    line(format_args!(
        "{atoms:3}{bonds:3}  0  0{chiral:3}  0  0  0  0  0999 V2000"
    ));

    let inferred = inferred(molecule);
    for ((atom, &[x, y, z]), inferred) in molecule.atoms().zip(points).zip(inferred) {
        let charge = match atom.charge {
            3 => 1,
            2 => 2,
            1 => 3,
            -1 => 5,
            -2 => 6,
            -3 => 7,
            _ => 0,
        };
        // The valence field is set only where the reader would infer a
        // different count. It holds at most 14.
        let valence = match atom.hydrogens {
            Some(count) if count != inferred => match atom.bond_sum().saturating_add(count) {
                0 => 15,
                total @ 1..=14 => total,
                _ => 0,
            },
            _ => 0,
        };
        let symbol = atom.symbol();
        line(format_args!(
            "{x:10.4}{y:10.4}{z:10.4} {symbol:<3} 0{charge:3}  0  0  0{valence:3}  0  0  0  0  0  0"
        ));
    }
    for bond in molecule.bonds() {
        let (a, b) = bond.atoms();
        let order = bond.order().valence();
        let wedge = marks.wedges.iter().find(|&&(id, _, _)| id == bond.id());
        let ((first, second), mark) = match wedge {
            Some(&(_, narrow, mark)) => {
                let other = bond
                    .other(narrow)
                    .expect("the narrow end is an atom of the bond");
                ((narrow, other), mark)
            }
            None => (
                (a, b),
                if marks.crossed.contains(&bond.id()) {
                    3
                } else {
                    0
                },
            ),
        };
        line(format_args!(
            "{:3}{:3}{order:3}{mark:3}",
            first.index() + 1,
            second.index() + 1
        ));
    }

    let charged: Vec<(usize, i32)> = molecule
        .atoms()
        .filter(|atom| atom.charge != 0)
        .map(|atom| (atom.id().index() + 1, i32::from(atom.charge)))
        .collect();
    let isotopes: Vec<(usize, i32)> = molecule
        .atoms()
        .filter_map(|atom| Some((atom.id().index() + 1, i32::from(atom.isotope?))))
        .collect();
    for (code, entries) in [("CHG", charged), ("ISO", isotopes)] {
        // A property line has at most eight entries.
        for chunk in entries.chunks(8) {
            let values: String = chunk
                .iter()
                .map(|(atom, value)| format!(" {atom:3} {value:3}"))
                .collect();
            line(format_args!("M  {code}{:3}{values}", chunk.len()));
        }
    }
    line(format_args!("M  END"));
    Ok(text)
}
