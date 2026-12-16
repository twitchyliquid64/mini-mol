//! mmCIF structure files, as the PDB distributes them: the coordinates of
//! each atom of a model, and the connections between atoms that the file
//! records.
//!
//! This module parses the file and does not interpret it. An [`AtomSite`]
//! is one row of `_atom_site`: the name of an atom, its residue and chain,
//! and its coordinates. A [`Connection`] is one row of `_struct_conn`. The
//! parser validates the text: a coordinate must be a finite number and a
//! sequence number must be an integer. It does no chemistry. `_atom_site`
//! has no bonds, and the molecule that the atoms form depends on their
//! components. The `mm_bio::structure` module combines the two.
//!
//! The mmCIF dictionary has two names for each item: the one that the PDB
//! assigns (`label_`) and the one that the authors gave (`auth_`). The
//! `label_` names are always present and always unique, so they identify
//! an [`AtomSite`]. The `auth_` names are kept in separate fields.

use mm_core::BondOrder;
use mm_space::Point3;
use thiserror::Error;

use crate::cif::{self, Block, Row, Value};

/// The atoms of a structure file and the connections between them.
#[derive(Debug, Clone, PartialEq)]
pub struct File<'a> {
    /// The name of the data block. For a PDB entry, this is the entry id.
    pub name: &'a str,
    /// Every row of `_atom_site`, in file order. This includes every model
    /// and every alternate location.
    pub sites: Vec<AtomSite<'a>>,
    /// Every row of `_struct_conn`. Empty if the file has none.
    pub connections: Vec<Connection<'a>>,
}

/// Identifies the residue of a file that an atom is in.
///
/// Waters and ligands have no sequence number, and all the waters
/// associated with one chain share a `label_asym_id`. The author sequence
/// number is therefore also needed to distinguish residues.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct ResidueKey<'a> {
    /// `label_asym_id`: one chain of a polymer, one ligand, or a group of
    /// waters.
    pub chain: &'a str,
    /// `label_seq_id`: the position of the residue in the sequence of its
    /// polymer, starting from 1. `None` for a residue that is not in a
    /// polymer.
    pub sequence: Option<u32>,
    /// `auth_seq_id`: the number that the authors gave the residue.
    pub author_sequence: Option<i32>,
    /// `pdbx_PDB_ins_code`: the insertion code, which distinguishes
    /// residues that the authors gave the same number.
    pub insertion: Option<&'a str>,
}

/// One row of `_atom_site`: an atom, or one alternate location of an
/// atom.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AtomSite<'a> {
    /// `pdbx_PDB_model_num`, or 1 if the file does not number its models.
    pub model: u32,
    pub residue: ResidueKey<'a>,
    /// `label_comp_id`: the component of the residue, for example `ALA` or
    /// `HOH`.
    pub component: &'a str,
    /// `label_atom_id`: the name of the atom in its component, for example
    /// `CA`.
    pub atom: &'a str,
    /// `label_alt_id`: the alternate location that this row is, for an atom
    /// that the structure has in more than one position.
    pub alternate: Option<&'a str>,
    /// `type_symbol`, as written in the file: `C`, `FE`.
    pub element: Option<&'a str>,
    pub position: Point3,
    /// `occupancy`: the fraction of the copies in the crystal in which the
    /// atom is at this position. The value is as written in the file. It is
    /// not checked to be between 0 and 1.
    pub occupancy: Option<f64>,
    /// `B_iso_or_equiv`: the temperature factor, in Å².
    pub b_factor: Option<f64>,
    /// `auth_asym_id`: the name that the authors gave the chain.
    pub author_chain: Option<&'a str>,
    /// `label_entity_id`: the entity (one of the distinct molecules of the
    /// file) that the chain is a copy of.
    pub entity: Option<&'a str>,
    /// `true` if `group_PDB` is `HETATM`: the atom is not in a standard
    /// residue of a polymer.
    pub hetero: bool,
}

/// The kind of a [`Connection`]: `_struct_conn.conn_type_id`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ConnectionKind {
    /// `covale` and its variants: a covalent bond.
    Covalent,
    /// `disulf`: a bond between two sulfurs.
    Disulfide,
    /// `metalc`: coordination of an atom to a metal.
    Metal,
    /// `hydrog`: a hydrogen bond.
    HydrogenBond,
    /// Any other kind, such as a salt bridge.
    Other,
}

/// One end of a [`Connection`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Partner<'a> {
    pub residue: ResidueKey<'a>,
    pub component: &'a str,
    pub atom: &'a str,
    pub alternate: Option<&'a str>,
    /// The symmetry operation that moves the atom to its position in the
    /// connection, as written in the file. `1_555` is the identity.
    pub symmetry: Option<&'a str>,
}

/// One row of `_struct_conn`: a connection between two atoms that the
/// file records. The file does not record the bonds inside a component or
/// along a polymer chain.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Connection<'a> {
    pub kind: ConnectionKind,
    pub partners: [Partner<'a>; 2],
    /// `pdbx_value_order`, if it is present and is `sing`, `doub` or `trip`.
    pub order: Option<BondOrder>,
}

impl Connection<'_> {
    /// Returns `true` if both partners have the same symmetry operation. A
    /// connection to a symmetry mate is not a bond between two atoms of the
    /// file.
    pub fn is_within_the_model(&self) -> bool {
        let [a, b] = self.partners;
        a.symmetry == b.symmetry
    }
}

/// The reason that a structure file could not be parsed.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum Error {
    #[error(transparent)]
    Cif(#[from] cif::Error),
    #[error("the file has no data block")]
    NoBlock,
    #[error("no _{0} category")]
    MissingCategory(&'static str),
    #[error("_{category}, row {row}: no value for {column}")]
    MissingValue {
        category: &'static str,
        column: &'static str,
        /// The row number, starting from 1.
        row: usize,
    },
    #[error("_{category}, row {row}: {column} is {value:?}, which is not a number it can be")]
    InvalidNumber {
        category: &'static str,
        column: &'static str,
        /// The row number, starting from 1.
        row: usize,
        value: String,
    },
}

/// Parses the first data block of `input`. A file from the PDB has only
/// one data block.
///
/// # Errors
///
/// Returns [`Error::NoBlock`] if `input` has no data block, and the errors
/// of [`File::from_block`] otherwise.
pub fn parse(input: &str) -> Result<File<'_>, Error> {
    let block = cif::blocks(input).next().ok_or(Error::NoBlock)??;
    File::from_block(&block)
}

impl<'a> File<'a> {
    /// Parses a structure from its CIF data block.
    ///
    /// # Errors
    ///
    /// Returns an [`enum@Error`] if the block has no `_atom_site` category, if a
    /// required value is missing, or if a number is not valid.
    pub fn from_block(block: &Block<'a>) -> Result<File<'a>, Error> {
        let atoms = block
            .category(ATOM_SITE)
            .ok_or(Error::MissingCategory(ATOM_SITE))?;
        let sites = atoms
            .rows()
            .enumerate()
            .map(|(i, row)| site(&Cells::new(&row, ATOM_SITE, i + 1)))
            .collect::<Result<_, _>>()?;
        let connections = match block.category(STRUCT_CONN) {
            Some(category) => category
                .rows()
                .enumerate()
                .map(|(i, row)| connection(&Cells::new(&row, STRUCT_CONN, i + 1)))
                .collect::<Result<_, _>>()?,
            None => Vec::new(),
        };
        Ok(File {
            name: block.name,
            sites,
            connections,
        })
    }
}

const ATOM_SITE: &str = "atom_site";
const STRUCT_CONN: &str = "struct_conn";

fn site<'a>(cells: &Cells<'_, '_, 'a>) -> Result<AtomSite<'a>, Error> {
    let [x, y, z] = ["Cartn_x", "Cartn_y", "Cartn_z"].map(|column| {
        let text = cells.required(column)?;
        number::<f64>(cells, column, text).and_then(|x| match x.is_finite() {
            true => Ok(x),
            false => Err(cells.invalid(column, text)),
        })
    });
    Ok(AtomSite {
        model: cells.number("pdbx_PDB_model_num")?.unwrap_or(1),
        residue: ResidueKey {
            chain: cells.required("label_asym_id")?,
            sequence: cells.number("label_seq_id")?,
            author_sequence: cells.number("auth_seq_id")?,
            insertion: cells.text("pdbx_PDB_ins_code"),
        },
        component: cells.required("label_comp_id")?,
        atom: cells.required("label_atom_id")?,
        alternate: cells.text("label_alt_id"),
        element: cells.text("type_symbol"),
        position: Point3::new(x?, y?, z?),
        occupancy: cells.number("occupancy")?,
        b_factor: cells.number("B_iso_or_equiv")?,
        author_chain: cells.text("auth_asym_id"),
        entity: cells.text("label_entity_id"),
        hetero: cells.text("group_PDB") == Some("HETATM"),
    })
}

fn connection<'a>(cells: &Cells<'_, '_, 'a>) -> Result<Connection<'a>, Error> {
    let kind = match cells
        .required("conn_type_id")?
        .to_ascii_lowercase()
        .as_str()
    {
        "disulf" => ConnectionKind::Disulfide,
        "metalc" => ConnectionKind::Metal,
        "hydrog" => ConnectionKind::HydrogenBond,
        kind if kind.starts_with("covale") => ConnectionKind::Covalent,
        _ => ConnectionKind::Other,
    };
    let order = cells.text("pdbx_value_order").and_then(|order| {
        match order.to_ascii_lowercase().as_str() {
            "sing" => Some(BondOrder::Single),
            "doub" => Some(BondOrder::Double),
            "trip" => Some(BondOrder::Triple),
            _ => None,
        }
    });
    Ok(Connection {
        kind,
        partners: [partner(cells, &PARTNER_1)?, partner(cells, &PARTNER_2)?],
        order,
    })
}

/// The columns of `_struct_conn` that describe one partner.
struct PartnerColumns {
    chain: &'static str,
    sequence: &'static str,
    author_sequence: &'static str,
    insertion: &'static str,
    component: &'static str,
    atom: &'static str,
    alternate: &'static str,
    symmetry: &'static str,
}

const PARTNER_1: PartnerColumns = PartnerColumns {
    chain: "ptnr1_label_asym_id",
    sequence: "ptnr1_label_seq_id",
    author_sequence: "ptnr1_auth_seq_id",
    insertion: "pdbx_ptnr1_PDB_ins_code",
    component: "ptnr1_label_comp_id",
    atom: "ptnr1_label_atom_id",
    alternate: "pdbx_ptnr1_label_alt_id",
    symmetry: "ptnr1_symmetry",
};

const PARTNER_2: PartnerColumns = PartnerColumns {
    chain: "ptnr2_label_asym_id",
    sequence: "ptnr2_label_seq_id",
    author_sequence: "ptnr2_auth_seq_id",
    insertion: "pdbx_ptnr2_PDB_ins_code",
    component: "ptnr2_label_comp_id",
    atom: "ptnr2_label_atom_id",
    alternate: "pdbx_ptnr2_label_alt_id",
    symmetry: "ptnr2_symmetry",
};

fn partner<'a>(cells: &Cells<'_, '_, 'a>, columns: &PartnerColumns) -> Result<Partner<'a>, Error> {
    Ok(Partner {
        residue: ResidueKey {
            chain: cells.required(columns.chain)?,
            sequence: cells.number(columns.sequence)?,
            author_sequence: cells.number(columns.author_sequence)?,
            insertion: cells.text(columns.insertion),
        },
        component: cells.required(columns.component)?,
        atom: cells.required(columns.atom)?,
        alternate: cells.text(columns.alternate),
        symmetry: cells.text(columns.symmetry),
    })
}

/// One row, with its category and row number for error messages.
struct Cells<'r, 'c, 'a> {
    row: &'r Row<'c, 'a>,
    category: &'static str,
    /// The row number, starting from 1.
    number: usize,
}

impl<'r, 'c, 'a> Cells<'r, 'c, 'a> {
    fn new(row: &'r Row<'c, 'a>, category: &'static str, number: usize) -> Self {
        Cells {
            row,
            category,
            number,
        }
    }

    /// Returns the value of `column`, or `None` if the column is absent or
    /// its value is `?` or `.`.
    fn text(&self, column: &str) -> Option<&'a str> {
        self.row.get(column).and_then(Value::as_text)
    }

    fn required(&self, column: &'static str) -> Result<&'a str, Error> {
        self.text(column).ok_or(Error::MissingValue {
            category: self.category,
            column,
            row: self.number,
        })
    }

    fn number<T: std::str::FromStr>(&self, column: &'static str) -> Result<Option<T>, Error> {
        self.text(column)
            .map(|text| number(self, column, text))
            .transpose()
    }

    fn invalid(&self, column: &'static str, value: &str) -> Error {
        Error::InvalidNumber {
            category: self.category,
            column,
            row: self.number,
            value: value.to_owned(),
        }
    }
}

fn number<T: std::str::FromStr>(
    cells: &Cells<'_, '_, '_>,
    column: &'static str,
    text: &str,
) -> Result<T, Error> {
    text.parse().map_err(|_| cells.invalid(column, text))
}

#[cfg(test)]
mod tests {
    use super::*;

    const WATER: &str = "data_W\nloop_\n_atom_site.group_PDB\n_atom_site.label_atom_id\n\
        _atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n\
        _atom_site.auth_seq_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n\
        _atom_site.occupancy\n";

    #[test]
    fn a_row_is_read_as_written() {
        let input = format!("{WATER}HETATM O HOH A . 101 1.5 -2 0.25 0.5\n");
        let file = parse(&input).unwrap();
        assert_eq!(file.name, "W");
        assert!(file.connections.is_empty());
        let [site] = file.sites[..] else {
            panic!("one row")
        };
        assert_eq!(site.model, 1);
        assert_eq!(site.component, "HOH");
        assert_eq!(site.atom, "O");
        assert_eq!(site.residue.chain, "A");
        assert_eq!(site.residue.sequence, None);
        assert_eq!(site.residue.author_sequence, Some(101));
        assert_eq!(site.position, Point3::new(1.5, -2.0, 0.25));
        assert_eq!(site.occupancy, Some(0.5));
        assert_eq!(site.b_factor, None);
        assert!(site.hetero);
    }

    #[test]
    fn optional_columns_are_read() {
        let input = "data_X\nloop_\n_atom_site.group_PDB\n_atom_site.type_symbol\n\
            _atom_site.label_atom_id\n_atom_site.label_alt_id\n_atom_site.label_comp_id\n\
            _atom_site.label_asym_id\n_atom_site.label_entity_id\n_atom_site.label_seq_id\n\
            _atom_site.pdbx_PDB_ins_code\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n\
            _atom_site.Cartn_z\n_atom_site.B_iso_or_equiv\n_atom_site.auth_seq_id\n\
            _atom_site.auth_asym_id\n_atom_site.pdbx_PDB_model_num\n\
            ATOM N N B SER A 1 12 A 0 0 0 20.5 52 H 2\n";
        let file = parse(input).unwrap();
        let [site] = file.sites[..] else {
            panic!("one row")
        };
        assert_eq!(site.model, 2);
        assert_eq!(site.element, Some("N"));
        assert_eq!(site.alternate, Some("B"));
        assert_eq!(site.entity, Some("1"));
        assert_eq!(site.residue.sequence, Some(12));
        assert_eq!(site.residue.insertion, Some("A"));
        assert_eq!(site.residue.author_sequence, Some(52));
        assert_eq!(site.author_chain, Some("H"));
        assert_eq!(site.b_factor, Some(20.5));
        assert!(!site.hetero);
    }

    #[test]
    fn a_bad_row_is_named() {
        let err = |row: &str| parse(&format!("{WATER}{row}\n")).unwrap_err();
        assert_eq!(
            err("HETATM O HOH A . 101 1.5 -2 nan 1"),
            Error::InvalidNumber {
                category: "atom_site",
                column: "Cartn_z",
                row: 1,
                value: "nan".into()
            }
        );
        assert_eq!(
            err("HETATM O HOH A x 101 1.5 -2 0 1"),
            Error::InvalidNumber {
                category: "atom_site",
                column: "label_seq_id",
                row: 1,
                value: "x".into()
            }
        );
        assert_eq!(
            err("HETATM O HOH A . 101 ? -2 0 1"),
            Error::MissingValue {
                category: "atom_site",
                column: "Cartn_x",
                row: 1
            }
        );
        assert_eq!(
            parse("data_W\n_cell.length_a 1\n").unwrap_err(),
            Error::MissingCategory("atom_site")
        );
        assert_eq!(parse("").unwrap_err(), Error::NoBlock);
    }

    #[test]
    fn connections_are_read_with_their_kind_and_partners() {
        let input = format!(
            "{WATER}HETATM O HOH A . 101 0 0 0 1\nloop_\n_struct_conn.conn_type_id\n\
             _struct_conn.ptnr1_label_asym_id\n_struct_conn.ptnr1_label_comp_id\n\
             _struct_conn.ptnr1_label_seq_id\n_struct_conn.ptnr1_label_atom_id\n\
             _struct_conn.ptnr1_symmetry\n_struct_conn.ptnr2_label_asym_id\n\
             _struct_conn.ptnr2_label_comp_id\n_struct_conn.ptnr2_label_seq_id\n\
             _struct_conn.ptnr2_label_atom_id\n_struct_conn.ptnr2_symmetry\n\
             _struct_conn.pdbx_value_order\n\
             disulf A CYS 3 SG 1_555 A CYS 40 SG 1_555 ?\n\
             covale_base A LYS 5 NZ 1_555 B RET . C15 2_655 doub\n\
             metalc A HIS 9 NE2 1_555 C ZN . ZN 1_555 ?\n"
        );
        let file = parse(&input).unwrap();
        let [disulfide, covalent, metal] = file.connections[..] else {
            panic!("three rows")
        };
        assert_eq!(disulfide.kind, ConnectionKind::Disulfide);
        assert_eq!(disulfide.order, None);
        assert_eq!(disulfide.partners[1].residue.sequence, Some(40));
        assert_eq!(disulfide.partners[1].atom, "SG");
        assert!(disulfide.is_within_the_model());
        assert_eq!(covalent.kind, ConnectionKind::Covalent);
        assert_eq!(covalent.order, Some(BondOrder::Double));
        assert!(!covalent.is_within_the_model());
        assert_eq!(metal.kind, ConnectionKind::Metal);
    }

    #[test]
    fn hydrogen_bonds_and_other_connections_have_their_own_kinds() {
        let input = format!(
            "{WATER}HETATM O HOH A . 101 0 0 0 1\nloop_\n_struct_conn.conn_type_id\n\
             _struct_conn.ptnr1_label_asym_id\n_struct_conn.ptnr1_label_comp_id\n\
             _struct_conn.ptnr1_label_atom_id\n_struct_conn.ptnr2_label_asym_id\n\
             _struct_conn.ptnr2_label_comp_id\n_struct_conn.ptnr2_label_atom_id\n\
             hydrog A DG N1 B DC N3\n\
             saltbr A LYS NZ A ASP OD1\n"
        );
        let file = parse(&input).unwrap();
        let kinds: Vec<_> = file.connections.iter().map(|c| c.kind).collect();
        assert_eq!(kinds, [ConnectionKind::HydrogenBond, ConnectionKind::Other]);
    }
}
