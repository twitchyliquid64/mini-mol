//! The PDB's Chemical Component Dictionary (CCD): every residue, ligand and
//! ion that appears in a PDB structure, one CIF data block per component.
//!
//! Each component lists its atoms in `_chem_comp_atom` and its bonds in
//! `_chem_comp_bond`. Every hydrogen is listed as an atom of its own and
//! every charge is given, so a [`Component`]'s molecule needs nothing
//! inferred: every atom's [`Atom::hydrogens`] is `Some(0)`.
//!
//! Atoms are named within their component (`CA`, `OXT`, `C1'`), and those
//! names are how the PDB refers to them. [`Component::atom`] looks one up.
//!
//! Bonds come as single, double and triple even in aromatic rings, a Kekulé
//! form, with a flag on each bond saying whether it is aromatic; that flag
//! becomes [`Bond::is_aromatic`](mm_core::Bond::is_aromatic). The rare `AROM`
//! order is an aromatic bond with no Kekulé order given, which the molecule
//! builder chooses.
//!
//! Each atom comes with two sets of coordinates, either of which may be
//! missing: [`Coordinates::Ideal`], made by a program from the bonds
//! alone, and [`Coordinates::Model`], taken from one structure the
//! component was seen in. [`Component::positions`] gives either, and
//! [`Component::conformer`] the component in that shape.
//!
//! Stereo is read from those coordinates. The CCD marks each stereocentre
//! `R` or `S` and each double bond with a geometry `E` or `Z`, labels a
//! molecule does not hold and that cannot be turned into what it does
//! hold without ranking the neighbours by the CIP rules. But the labels
//! say *where* the stereo is, and the coordinates show *which*: at each
//! atom and bond so marked, the molecule states what the ideal
//! coordinates show, or the model's if there are no ideal ones
//! ([`Component::stereo_from`]). Where no coordinates are given, or they
//! do not show it, the molecule states nothing, and
//! [`Component::unread_centres`] and [`Component::unread_bonds`] say
//! where.

use mm_core::{
    AromaticOrder, Atom, AtomId, AtomMap, BondError, BondId, BondOrder, BuildError, Element,
    Hydrogens, KekuleError, Locants, Molecule, MoleculeBuilder,
};
use mm_space::{Conformer, Point3, Positions, StereoMismatch, perceive_stereo};
use thiserror::Error;

use crate::cif::{self, Block, Row, Value};

/// One component of the dictionary.
#[derive(Debug, Clone, PartialEq)]
pub struct Component {
    id: String,
    name: Option<String>,
    molecule: Molecule,
    /// Every atom by its name, in the molecule's order.
    names: Locants,
    leaving: AtomMap<bool>,
    ideal: Option<Positions>,
    model: Option<Positions>,
    stereo_from: Option<Coordinates>,
    unread_centres: Vec<AtomId>,
    unread_bonds: Vec<BondId>,
}

/// One of the two sets of coordinates the CCD gives for a component.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Coordinates {
    /// Worked out by a program from the atoms and bonds alone, with ideal
    /// bond lengths and angles: `pdbx_model_Cartn_x_ideal` and its y and
    /// z.
    Ideal,
    /// As the component was found in one structure of the PDB:
    /// `model_Cartn_x` and its y and z.
    Model,
}

/// Why a component has no conformer from one of its sets of coordinates.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum NoConformer {
    /// The set is not given, or not for every atom.
    #[error("the component does not give those coordinates for every atom")]
    NotGiven,
    /// The set shows other stereo than the molecule states, which was
    /// read from the other set: the two disagree.
    #[error(transparent)]
    Stereo(#[from] StereoMismatch),
}

impl Component {
    /// The component's identifier: `"GLY"`, `"HOH"`.
    pub fn id(&self) -> &str {
        &self.id
    }

    /// The component's name, as the CCD gives it: `"GLYCINE"`.
    pub fn name(&self) -> Option<&str> {
        self.name.as_deref()
    }

    pub fn molecule(&self) -> &Molecule {
        &self.molecule
    }

    pub fn into_molecule(self) -> Molecule {
        self.molecule
    }

    /// The atom the component names `name`: `"CA"`, `"OXT"`.
    pub fn atom(&self, name: &str) -> Option<AtomId> {
        self.names.atom(name)
    }

    /// The name the component gives atom `id`.
    ///
    /// # Panics
    ///
    /// If `id` is not an atom of this component's molecule.
    pub fn atom_name(&self, id: AtomId) -> &str {
        self.names
            .label(id)
            .unwrap_or_else(|| panic!("{id:?} is not in this component"))
    }

    /// The component's atom names as a numbering: every atom, by the
    /// name the component gives it.
    pub fn locants(&self) -> &Locants {
        &self.names
    }

    /// Whether `atom` is one that leaves when the component is joined to
    /// another: the CCD's `pdbx_leaving_atom_flag`. An amino acid's `OXT`
    /// is, with the hydrogen on it and one of the nitrogen's, which
    /// together are the water lost in making a peptide bond.
    ///
    /// A component written without the flag has no such atoms.
    ///
    /// # Panics
    ///
    /// If `atom` is not an atom of this component's molecule.
    pub fn leaves(&self, atom: AtomId) -> bool {
        self.leaving[atom]
    }

    /// Where one of the component's sets of coordinates puts each atom,
    /// if the component gives that set for every atom.
    pub fn positions(&self, coordinates: Coordinates) -> Option<&Positions> {
        match coordinates {
            Coordinates::Ideal => self.ideal.as_ref(),
            Coordinates::Model => self.model.as_ref(),
        }
    }

    /// The component in the shape one of its sets of coordinates gives
    /// it.
    ///
    /// The set the molecule's stereo was read from
    /// ([`stereo_from`](Self::stereo_from)) always makes one. The other
    /// does unless it shows other stereo, which is a fault in the
    /// component.
    pub fn conformer(&self, coordinates: Coordinates) -> Result<Conformer<'_>, NoConformer> {
        let positions = self.positions(coordinates).ok_or(NoConformer::NotGiven)?;
        Conformer::new(&self.molecule, positions).map_err(|e| match e {
            mm_space::ConformerError::Stereo(mismatch) => NoConformer::Stereo(mismatch),
            mm_space::ConformerError::NotForThisMolecule(e) => {
                unreachable!("read with a position for each atom: {e}")
            }
        })
    }

    /// Which coordinates the molecule's stereo was read from: the ideal
    /// ones, or the model's where no ideal ones are given. `None` if
    /// neither is given, and the molecule then states no stereo.
    pub fn stereo_from(&self) -> Option<Coordinates> {
        self.stereo_from
    }

    /// The atoms the CCD marks as stereocentres, `R` or `S`, whose
    /// handedness the molecule does not state: no coordinates are given,
    /// or they do not show it.
    pub fn unread_centres(&self) -> &[AtomId] {
        &self.unread_centres
    }

    /// The bonds the CCD marks `E` or `Z` whose geometry the molecule
    /// does not state: no coordinates are given, or they do not show it.
    pub fn unread_bonds(&self) -> &[BondId] {
        &self.unread_bonds
    }

    /// Reads a component from its CIF data block.
    pub fn from_block(block: &Block<'_>) -> Result<Component, ComponentError> {
        read_component(block).map_err(|kind| ComponentError {
            component: block.name.to_owned(),
            kind,
        })
    }
}

/// Why a file of components could not be read.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum Error {
    #[error(transparent)]
    Cif(#[from] cif::Error),
    #[error(transparent)]
    Component(#[from] ComponentError),
}

/// Why one component could not be read.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("component {component}: {kind}")]
pub struct ComponentError {
    /// The name of the component's data block, which is its id.
    pub component: String,
    pub kind: ComponentErrorKind,
}

#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum ComponentErrorKind {
    #[error("no _{0} category")]
    MissingCategory(&'static str),
    #[error("no _{category}.{column} column")]
    MissingColumn {
        category: &'static str,
        column: &'static str,
    },
    #[error("_{category}.{column} has no value")]
    MissingValue {
        category: &'static str,
        column: &'static str,
    },
    #[error("atom {atom}: unknown element {symbol:?}")]
    UnknownElement { atom: String, symbol: String },
    #[error("atom {atom}: charge {charge:?} is not a whole number")]
    InvalidCharge { atom: String, charge: String },
    #[error("atom {atom}: coordinate {value:?} is not a finite number")]
    InvalidCoordinate { atom: String, value: String },
    #[error("atom {0} is listed twice")]
    DuplicateAtom(String),
    #[error("a bond names atom {0}, which is not listed")]
    UnknownAtom(String),
    #[error("bond {atom_1}-{atom_2}: unsupported bond order {order:?}")]
    UnsupportedBondOrder {
        atom_1: String,
        atom_2: String,
        order: String,
    },
    /// A triple bond flagged aromatic: in a Kekulé form an aromatic bond
    /// is single or double.
    #[error("bond {atom_1}-{atom_2}: a triple bond cannot be aromatic")]
    AromaticTriple { atom_1: String, atom_2: String },
    #[error(transparent)]
    Bond(#[from] BondError),
    #[error(transparent)]
    Kekule(#[from] KekuleError),
}

/// Reads every component in `input`, a CCD file such as `components.cif` or
/// one component's own file.
pub fn parse(input: &str) -> Result<Vec<Component>, Error> {
    components(input).collect()
}

/// Reads the components of `input` one at a time, for files too large to
/// hold parsed all at once.
pub fn components(input: &str) -> impl Iterator<Item = Result<Component, Error>> + '_ {
    cif::blocks(input).map(|block| Ok(Component::from_block(&block?)?))
}

type Kind = ComponentErrorKind;

fn read_component(block: &Block<'_>) -> Result<Component, Kind> {
    let chem_comp = category(block, "chem_comp")?;
    let info = chem_comp.rows().next().ok_or(Kind::MissingValue {
        category: "chem_comp",
        column: "id",
    })?;
    let id = required(&info, "chem_comp", "id")?.to_owned();
    let name = info.get("name").and_then(Value::as_text).map(str::to_owned);

    let mut builder = MoleculeBuilder::new();
    let mut names = Locants::new();
    let mut ideal = Some(Vec::new());
    let mut model = Some(Vec::new());
    let mut centres = Vec::new();
    let mut leaving = Vec::new();
    for row in category(block, "chem_comp_atom")?.rows() {
        let atom_name = required(&row, "chem_comp_atom", "atom_id")?;
        let symbol = required(&row, "chem_comp_atom", "type_symbol")?;
        let (element, isotope) = element(symbol).ok_or_else(|| Kind::UnknownElement {
            atom: atom_name.to_owned(),
            symbol: symbol.to_owned(),
        })?;
        let charge = match column(&row, "chem_comp_atom", "charge")?.as_text() {
            None => 0,
            Some(charge) => charge.parse().map_err(|_| Kind::InvalidCharge {
                atom: atom_name.to_owned(),
                charge: charge.to_owned(),
            })?,
        };

        let atom = builder.add_atom(Atom {
            element,
            charge,
            isotope,
            hydrogens: Some(0),
        });
        if names.insert(atom_name, atom).is_err() {
            return Err(Kind::DuplicateAtom(atom_name.to_owned()));
        }
        if marked(&row, &["R", "S"]) {
            centres.push(atom);
        }
        leaving.push(
            row.get("pdbx_leaving_atom_flag")
                .and_then(Value::as_text)
                .is_some_and(|flag| flag.eq_ignore_ascii_case("Y")),
        );
        for (points, columns) in [(&mut ideal, IDEAL), (&mut model, MODEL)] {
            match point(&row, atom_name, columns)? {
                Some(point) => points.iter_mut().for_each(|points| points.push(point)),
                // A set that leaves an atom out is not given.
                None => *points = None,
            }
        }
    }
    let [ideal, model] = [ideal, model].map(|points| {
        Positions::from_points(points?).map_or_else(|e| unreachable!("each was checked: {e}"), Some)
    });

    // A component of one atom, an ion, has no bonds and no bond category.
    let mut double_bonds = Vec::new();
    if let Some(bonds) = block.category("chem_comp_bond") {
        for row in bonds.rows() {
            let name_1 = required(&row, "chem_comp_bond", "atom_id_1")?;
            let name_2 = required(&row, "chem_comp_bond", "atom_id_2")?;
            let order = required(&row, "chem_comp_bond", "value_order")?;
            let atom = |name: &str| {
                names
                    .atom(name)
                    .ok_or_else(|| Kind::UnknownAtom(name.to_owned()))
            };
            let (a, b) = (atom(name_1)?, atom(name_2)?);
            let flagged = row
                .get("pdbx_aromatic_flag")
                .and_then(Value::as_text)
                .is_some_and(|flag| flag.eq_ignore_ascii_case("Y"));
            match bond_order(order) {
                Some(Order::Kekule(order)) if flagged => {
                    let order = order.try_into().map_err(|_| Kind::AromaticTriple {
                        atom_1: name_1.to_owned(),
                        atom_2: name_2.to_owned(),
                    })?;
                    builder.add_aromatic_bond(a, b, order)?
                }
                Some(Order::Kekule(order)) => builder.add_bond(a, b, order)?,
                Some(Order::Aromatic) => builder.add_aromatic_bond(a, b, AromaticOrder::Open)?,
                None => {
                    return Err(Kind::UnsupportedBondOrder {
                        atom_1: name_1.to_owned(),
                        atom_2: name_2.to_owned(),
                        order: order.to_owned(),
                    });
                }
            }
            if marked(&row, &["E", "Z"]) {
                double_bonds.push((a, b));
            }
        }
    }

    let molecule = builder.build(Hydrogens::AsStated).map_err(|e| match e {
        BuildError::Kekule(e) => e,
        BuildError::Stereo(e) => unreachable!("no stereo is set: {e}"),
    })?;
    let double_bonds: Vec<BondId> = double_bonds
        .into_iter()
        .map(|(a, b)| molecule.bond_between(a, b).expect("just added").id())
        .collect();

    let stereo_from = match (&ideal, &model) {
        (Some(_), _) => Some(Coordinates::Ideal),
        (None, Some(_)) => Some(Coordinates::Model),
        (None, None) => None,
    };
    let (molecule, unread_centres, unread_bonds) = match ideal.as_ref().or(model.as_ref()) {
        Some(positions) => {
            let read = perceive_stereo(&molecule, positions, centres, double_bonds)
                .unwrap_or_else(|e| unreachable!("read with a position for each atom: {e}"));
            (read.molecule, read.unclear_centres, read.unclear_bonds)
        }
        None => (molecule, centres, double_bonds),
    };

    Ok(Component {
        id,
        name,
        molecule,
        names,
        leaving: leaving.into(),
        ideal,
        model,
        stereo_from,
        unread_centres,
        unread_bonds,
    })
}

/// The columns of `_chem_comp_atom` holding x, y and z.
const IDEAL: [&str; 3] = [
    "pdbx_model_Cartn_x_ideal",
    "pdbx_model_Cartn_y_ideal",
    "pdbx_model_Cartn_z_ideal",
];
const MODEL: [&str; 3] = ["model_Cartn_x", "model_Cartn_y", "model_Cartn_z"];

/// Whether the row's `pdbx_stereo_config` is one of `marks`: `R` or `S`
/// for an atom, `E` or `Z` for a bond. Anything else, `N` or nothing, is
/// no stereo.
fn marked(row: &Row<'_, '_>, marks: &[&str]) -> bool {
    row.get("pdbx_stereo_config")
        .and_then(Value::as_text)
        .is_some_and(|config| marks.iter().any(|mark| config.eq_ignore_ascii_case(mark)))
}

/// Where `columns` put the atom of `row`, or `None` if they do not say:
/// a column is not there, or holds `?` or `.`.
fn point(
    row: &Row<'_, '_>,
    atom: &str,
    columns: [&'static str; 3],
) -> Result<Option<Point3>, Kind> {
    let mut point = [0.0; 3];
    for (coordinate, column) in point.iter_mut().zip(columns) {
        let Some(value) = row.get(column).and_then(Value::as_text) else {
            return Ok(None);
        };
        *coordinate = value
            .parse()
            .ok()
            .filter(|x: &f64| x.is_finite())
            .ok_or_else(|| Kind::InvalidCoordinate {
                atom: atom.to_owned(),
                value: value.to_owned(),
            })?;
    }
    Ok(Some(point.into()))
}

fn category<'b, 'a>(
    block: &'b Block<'a>,
    name: &'static str,
) -> Result<&'b cif::Category<'a>, Kind> {
    block.category(name).ok_or(Kind::MissingCategory(name))
}

fn column<'a>(
    row: &Row<'_, 'a>,
    category: &'static str,
    column: &'static str,
) -> Result<Value<'a>, Kind> {
    row.get(column)
        .ok_or(Kind::MissingColumn { category, column })
}

/// A column that must hold a value, not `?` or `.`.
fn required<'a>(
    row: &Row<'_, 'a>,
    category: &'static str,
    name: &'static str,
) -> Result<&'a str, Kind> {
    column(row, category, name)?
        .as_text()
        .ok_or(Kind::MissingValue {
            category,
            column: name,
        })
}

/// The element a CCD type symbol names, and the isotope if the symbol names
/// one. The CCD writes two-letter symbols in capitals (`CL`, `FE`); some
/// files write deuterium as `D`.
fn element(symbol: &str) -> Option<(Element, Option<u16>)> {
    if symbol.eq_ignore_ascii_case("D") {
        return Some((Element::Hydrogen, Some(2)));
    }
    let mut chars = symbol.chars();
    let first = chars.next()?.to_ascii_uppercase();
    let rest = chars.as_str().to_ascii_lowercase();
    Some((Element::from_symbol(&format!("{first}{rest}"))?, None))
}

/// What a CCD bond order code says.
enum Order {
    Kekule(BondOrder),
    /// `AROM`: aromatic, with the Kekulé order left open.
    Aromatic,
}

/// The CCD's bond order codes. It also has `DELO`, `PI`, `POLY` and `QUAD`,
/// which a molecule cannot yet hold.
fn bond_order(code: &str) -> Option<Order> {
    match code.to_ascii_uppercase().as_str() {
        "SING" => Some(Order::Kekule(BondOrder::Single)),
        "DOUB" => Some(Order::Kekule(BondOrder::Double)),
        "TRIP" => Some(Order::Kekule(BondOrder::Triple)),
        "AROM" => Some(Order::Aromatic),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn element_symbols_ignore_case() {
        assert_eq!(element("CL"), Some((Element::Chlorine, None)));
        assert_eq!(element("Fe"), Some((Element::Iron, None)));
        assert_eq!(element("C"), Some((Element::Carbon, None)));
        assert_eq!(element("D"), Some((Element::Hydrogen, Some(2))));
        assert_eq!(element("XX"), None);
        assert_eq!(element(""), None);
    }

    fn read(input: &str) -> Result<Component, ComponentError> {
        let block = cif::parse(input).unwrap().remove(0);
        Component::from_block(&block)
    }

    #[test]
    fn errors() {
        let header = "data_X\n_chem_comp.id X\n";
        let atoms = "loop_\n_chem_comp_atom.atom_id\n_chem_comp_atom.type_symbol\n\
                     _chem_comp_atom.charge\nA C 0\nB O 0\n";

        let kind = |input: String| read(&input).unwrap_err().kind;

        assert_eq!(kind(header.into()), Kind::MissingCategory("chem_comp_atom"));
        assert_eq!(
            kind(format!(
                "{header}_chem_comp_atom.atom_id A\n_chem_comp_atom.type_symbol Xx\n\
                 _chem_comp_atom.charge 0\n"
            )),
            Kind::UnknownElement {
                atom: "A".into(),
                symbol: "Xx".into()
            }
        );
        assert_eq!(
            kind(format!(
                "{header}_chem_comp_atom.atom_id A\n_chem_comp_atom.type_symbol C\n\
                 _chem_comp_atom.charge one\n"
            )),
            Kind::InvalidCharge {
                atom: "A".into(),
                charge: "one".into()
            }
        );
        assert_eq!(
            kind(format!(
                "{header}loop_\n_chem_comp_atom.atom_id\n_chem_comp_atom.type_symbol\n\
                 _chem_comp_atom.charge\nA C 0\nA C 0\n"
            )),
            Kind::DuplicateAtom("A".into())
        );

        let bond = |a: &str, b: &str, order: &str| {
            format!(
                "{header}{atoms}_chem_comp_bond.atom_id_1 {a}\n\
                 _chem_comp_bond.atom_id_2 {b}\n_chem_comp_bond.value_order {order}\n"
            )
        };
        assert_eq!(kind(bond("A", "Z", "SING")), Kind::UnknownAtom("Z".into()));
        assert_eq!(
            kind(bond("A", "B", "QUAD")),
            Kind::UnsupportedBondOrder {
                atom_1: "A".into(),
                atom_2: "B".into(),
                order: "QUAD".into()
            }
        );
        assert!(matches!(
            kind(bond("A", "A", "SING")),
            Kind::Bond(BondError::SelfBond(_))
        ));
        assert!(read(&bond("A", "B", "doub")).is_ok());

        let aromatic = |order: &str| {
            format!(
                "{}_chem_comp_bond.pdbx_aromatic_flag Y\n",
                bond("A", "B", order)
            )
        };
        assert_eq!(
            kind(aromatic("TRIP")),
            Kind::AromaticTriple {
                atom_1: "A".into(),
                atom_2: "B".into()
            }
        );
        let flagged = read(&aromatic("DOUB")).unwrap();
        let only = flagged.molecule().bonds().next().unwrap();
        assert!(only.is_aromatic());
        assert_eq!(only.order(), BondOrder::Double);
    }

    #[test]
    fn errors_name_the_component() {
        let err = read("data_XYZ\n_chem_comp.id XYZ\n").unwrap_err();
        assert_eq!(err.component, "XYZ");
        assert_eq!(
            err.to_string(),
            "component XYZ: no _chem_comp_atom category"
        );
    }
}
