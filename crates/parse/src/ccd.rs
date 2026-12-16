//! The PDB Chemical Component Dictionary (CCD): every residue, ligand and
//! ion that occurs in a PDB structure, with one CIF data block for each
//! component.
//!
//! Each component lists its atoms in `_chem_comp_atom` and its bonds in
//! `_chem_comp_bond`. Every hydrogen is an explicit atom and every charge
//! is given. The molecule of a [`Component`] therefore needs no inference:
//! the [`Atom::hydrogens`] of every atom is `Some(0)`.
//!
//! Each atom has a name that is unique in its component (`CA`, `OXT`,
//! `C1'`). The PDB refers to atoms by these names. [`Component::atom`]
//! returns the atom for a name.
//!
//! Bonds are single, double or triple, also in aromatic rings (a Kekulé
//! form). A flag on each bond records whether the bond is aromatic. That
//! flag becomes [`Bond::is_stated_aromatic`](mm_core::Bond::is_stated_aromatic). The
//! rare `AROM` order is an aromatic bond with no Kekulé order. The
//! molecule builder assigns its order.
//!
//! Each atom has two sets of coordinates, and either set can be absent.
//! [`CoordinateSet::Ideal`] is calculated by a program from the bonds alone.
//! [`CoordinateSet::Model`] is copied from one structure that contains the
//! component. [`Component::positions`] returns either set, and
//! [`Component::conformer`] returns the component with those coordinates.
//!
//! Stereochemistry is perceived from those coordinates. The CCD labels
//! each stereocentre `R` or `S` and each stereo double bond `E` or `Z`. A
//! molecule does not store these labels, and conversion to the
//! representation that it does store would need a ranking of the
//! neighbours by the CIP rules. The labels are therefore used only to
//! identify the stereo atoms and bonds. The configuration of each one comes
//! from the ideal coordinates, or from the model coordinates if there are
//! no ideal ones ([`Component::stereo_from`]). If there are no coordinates,
//! or they do not determine the configuration, the molecule records no
//! stereo for that atom or bond. [`Component::unclear_centres`] and
//! [`Component::unclear_bonds`] list those atoms and bonds.

use mm_core::{
    AromaticOrder, Atom, AtomId, AtomMap, BondError, BondId, BondOrder, BuildError,
    CheckedMolecule, Element, Hydrogens, KekuleError, Locants, Molecule, MoleculeBuilder,
};
use mm_space::{Conformer, Point3, Positions, StereoMismatch, perceive_stereo};
use thiserror::Error;

use crate::cif::{self, Block, Row, Value};

/// One component of the dictionary.
#[derive(Debug, Clone, PartialEq)]
pub struct Component {
    id: String,
    name: Option<String>,
    /// Every atom has a hydrogen count of zero, so the molecule is checked.
    molecule: CheckedMolecule,
    /// The name of every atom, in the atom order of the molecule.
    names: Locants,
    leaving: AtomMap<bool>,
    ideal: Option<Positions>,
    model: Option<Positions>,
    stereo_from: Option<CoordinateSet>,
    unclear_centres: Vec<AtomId>,
    unclear_bonds: Vec<BondId>,
}

/// One of the two sets of coordinates that the CCD gives for a component.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CoordinateSet {
    /// Coordinates calculated by a program from the atoms and bonds alone,
    /// with ideal bond lengths and angles: `pdbx_model_Cartn_x_ideal` and
    /// the matching y and z columns.
    Ideal,
    /// Coordinates of the component in one structure of the PDB:
    /// `model_Cartn_x` and the matching y and z columns.
    Model,
}

/// The reason that a component has no conformer from one of its sets of
/// coordinates.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum NoConformer {
    /// The set is absent, or it does not have coordinates for every atom.
    #[error("the component does not give those coordinates for every atom")]
    NotGiven,
    /// The stereo of the coordinates in the set is different from the stereo
    /// of the molecule. The stereo of the molecule was perceived from the
    /// other set, so the two sets disagree.
    #[error(transparent)]
    Stereo(#[from] StereoMismatch),
}

impl Component {
    /// Returns the identifier of the component: `"GLY"`, `"HOH"`.
    pub fn id(&self) -> &str {
        &self.id
    }

    /// Returns the name of the component, as the CCD gives it: `"GLYCINE"`.
    pub fn name(&self) -> Option<&str> {
        self.name.as_deref()
    }

    /// Returns the molecule. Every hydrogen is an explicit atom, so every
    /// atom has a hydrogen count of zero.
    pub fn molecule(&self) -> &CheckedMolecule {
        &self.molecule
    }

    /// Returns the molecule and discards the check of the hydrogen counts.
    pub fn into_molecule(self) -> Molecule {
        self.molecule.into_molecule()
    }

    /// Returns the molecule with its check of the hydrogen counts.
    pub fn into_checked(self) -> CheckedMolecule {
        self.molecule
    }

    /// Returns the atom that has the name `name` in the component, for
    /// example `"CA"` or `"OXT"`. Returns `None` if no atom has that name.
    pub fn atom(&self, name: &str) -> Option<AtomId> {
        self.names.atom(name)
    }

    /// Returns the name of atom `id` in the component.
    ///
    /// # Panics
    ///
    /// Panics if `id` is not an atom of the molecule of this component.
    pub fn atom_name(&self, id: AtomId) -> &str {
        self.names
            .label(id)
            .unwrap_or_else(|| panic!("{id:?} is not in this component"))
    }

    /// Returns the atom names of the component as [`Locants`]: every atom,
    /// labelled with its name in the component.
    pub fn locants(&self) -> &Locants {
        &self.names
    }

    /// Returns `true` if `atom` is a leaving atom: an atom that is removed
    /// when the component bonds to another component. This is the
    /// `pdbx_leaving_atom_flag` of the CCD.
    ///
    /// For example, the leaving atoms of an amino acid are `OXT`, the
    /// hydrogen on `OXT` and one hydrogen of the nitrogen. Together they are
    /// the water that is lost when a peptide bond forms.
    ///
    /// A component that does not have the flag has no leaving atoms.
    ///
    /// # Panics
    ///
    /// Panics if `atom` is not an atom of the molecule of this component.
    pub fn leaves(&self, atom: AtomId) -> bool {
        self.leaving[atom]
    }

    /// Returns the position of each atom in one of the sets of coordinates
    /// of the component, or `None` if the component does not give that set
    /// for every atom.
    pub fn positions(&self, coordinates: CoordinateSet) -> Option<&Positions> {
        match coordinates {
            CoordinateSet::Ideal => self.ideal.as_ref(),
            CoordinateSet::Model => self.model.as_ref(),
        }
    }

    /// Returns the component as a conformer with one of its sets of
    /// coordinates.
    ///
    /// # Errors
    ///
    /// Returns [`NoConformer::NotGiven`] if the component does not give
    /// that set for every atom.
    ///
    /// Returns [`NoConformer::Stereo`] if the stereo of the coordinates is
    /// different from the stereo of the molecule. This cannot occur for
    /// the set that the stereo was perceived from
    /// ([`stereo_from`](Self::stereo_from)). For the other set, it shows
    /// an inconsistency in the component.
    pub fn conformer(&self, coordinates: CoordinateSet) -> Result<Conformer<'_>, NoConformer> {
        let positions = self.positions(coordinates).ok_or(NoConformer::NotGiven)?;
        Conformer::new(&self.molecule, positions).map_err(|e| match e {
            mm_space::ConformerError::Stereo(mismatch) => NoConformer::Stereo(mismatch),
            mm_space::ConformerError::NotForThisMolecule(e) => {
                unreachable!("read with a position for each atom: {e}")
            }
            mm_space::ConformerError::Wildcard(atom) => {
                unreachable!("the reader makes each atom from an element: atom {atom}")
            }
        })
    }

    /// Returns the set of coordinates that the stereo of the molecule was
    /// perceived from: the ideal coordinates, or the model coordinates if
    /// there are no ideal ones. Returns `None` if the component has neither
    /// set. The molecule then has no stereo.
    pub fn stereo_from(&self) -> Option<CoordinateSet> {
        self.stereo_from
    }

    /// Returns the atoms that the CCD labels as stereocentres (`R` or `S`)
    /// but whose configuration the molecule does not record. This occurs
    /// if there are no coordinates, or if the coordinates do not determine
    /// the configuration.
    pub fn unclear_centres(&self) -> &[AtomId] {
        &self.unclear_centres
    }

    /// Returns the bonds that the CCD labels `E` or `Z` but whose
    /// configuration the molecule does not record. This occurs if there are
    /// no coordinates, or if the coordinates do not determine the
    /// configuration.
    pub fn unclear_bonds(&self) -> &[BondId] {
        &self.unclear_bonds
    }

    /// Parses a component from its CIF data block.
    ///
    /// # Errors
    ///
    /// Returns a [`ComponentError`] if a required category, column or value
    /// is missing, or if an atom or a bond is not valid.
    pub fn from_block(block: &Block<'_>) -> Result<Component, ComponentError> {
        read_component(block).map_err(|kind| ComponentError {
            component: block.name.to_owned(),
            kind,
        })
    }
}

/// The reason that a file of components could not be parsed.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum Error {
    #[error(transparent)]
    Cif(#[from] cif::Error),
    #[error(transparent)]
    Component(#[from] ComponentError),
}

/// The reason that one component could not be parsed.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("component {component}: {kind}")]
pub struct ComponentError {
    /// The name of the data block of the component, which is its id.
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
    /// A triple bond has the aromatic flag. In a Kekulé form, an aromatic
    /// bond is single or double.
    #[error("bond {atom_1}-{atom_2}: a triple bond cannot be aromatic")]
    AromaticTriple { atom_1: String, atom_2: String },
    #[error(transparent)]
    Bond(#[from] BondError),
    #[error(transparent)]
    Kekule(#[from] KekuleError),
}

/// Parses every component in `input`. The input is a CCD file, such as
/// `components.cif` or the file of one component.
///
/// # Errors
///
/// Returns the first [`enum@Error`] found: a CIF syntax error or a component
/// that is not valid.
pub fn parse(input: &str) -> Result<Vec<Component>, Error> {
    components(input).collect()
}

/// Parses the components of `input` one at a time. Use this for files that
/// are too large to keep in memory in parsed form.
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
            kind: element.into(),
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
                // If a set has no position for an atom, the set is not used.
                None => *points = None,
            }
        }
    }
    let [ideal, model] = [ideal, model].map(|points| {
        Positions::from_points(points?).map_or_else(|e| unreachable!("each was checked: {e}"), Some)
    });

    // A component with one atom (an ion) has no bonds and no bond category.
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
        (Some(_), _) => Some(CoordinateSet::Ideal),
        (None, Some(_)) => Some(CoordinateSet::Model),
        (None, None) => None,
    };
    let (molecule, unclear_centres, unclear_bonds) = match ideal.as_ref().or(model.as_ref()) {
        Some(positions) => {
            let read = perceive_stereo(&molecule, positions, centres, double_bonds)
                .unwrap_or_else(|e| unreachable!("read with a position for each atom: {e}"));
            (read.molecule, read.unclear_centres, read.unclear_bonds)
        }
        None => (molecule, centres, double_bonds),
    };
    let molecule = molecule
        .checked()
        .expect("every atom was added with a hydrogen count of zero");

    Ok(Component {
        id,
        name,
        molecule,
        names,
        leaving: leaving.into(),
        ideal,
        model,
        stereo_from,
        unclear_centres,
        unclear_bonds,
    })
}

/// The columns of `_chem_comp_atom` that contain x, y and z.
const IDEAL: [&str; 3] = [
    "pdbx_model_Cartn_x_ideal",
    "pdbx_model_Cartn_y_ideal",
    "pdbx_model_Cartn_z_ideal",
];
const MODEL: [&str; 3] = ["model_Cartn_x", "model_Cartn_y", "model_Cartn_z"];

/// Returns `true` if the `pdbx_stereo_config` of the row is one of
/// `marks`: `R` or `S` for an atom, `E` or `Z` for a bond. Any other value
/// (`N` or no value) means no stereo.
fn marked(row: &Row<'_, '_>, marks: &[&str]) -> bool {
    row.get("pdbx_stereo_config")
        .and_then(Value::as_text)
        .is_some_and(|config| marks.iter().any(|mark| config.eq_ignore_ascii_case(mark)))
}

/// Returns the position that `columns` give the atom of `row`. Returns
/// `Ok(None)` if a column is absent or its value is `?` or `.`.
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

/// Returns the value of a column that must have a value other than `?`
/// or `.`.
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

/// Returns the element for a CCD type symbol, and the isotope if the
/// symbol specifies one. The CCD writes two-letter symbols in capitals
/// (`CL`, `FE`). Some files write deuterium as `D`.
fn element(symbol: &str) -> Option<(Element, Option<u16>)> {
    if symbol.eq_ignore_ascii_case("D") {
        return Some((Element::Hydrogen, Some(2)));
    }
    let mut chars = symbol.chars();
    let first = chars.next()?.to_ascii_uppercase();
    let rest = chars.as_str().to_ascii_lowercase();
    Some((Element::from_symbol(&format!("{first}{rest}"))?, None))
}

/// The meaning of a CCD bond order code.
enum Order {
    Kekule(BondOrder),
    /// `AROM`: aromatic, with no Kekulé order given.
    Aromatic,
}

/// Returns the bond order for a CCD bond order code, or `None` for a code
/// that is not supported. The CCD also has `DELO`, `PI`, `POLY` and
/// `QUAD`, which a molecule cannot represent yet.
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
        assert!(only.is_stated_aromatic());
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
