//! The log P and molar refractivity of Wildman and Crippen (J. Chem. Inf.
//! Comput. Sci. 1999, 39, 868–873), as RDKit calculates them.
//!
//! Each atom, including each hydrogen atom, gets the type of the first row
//! of the table `data/crippen.txt` whose SMARTS pattern matches with the
//! first pattern atom on that atom. The type gives a contribution to log P
//! and to MR. An atom that no row matches contributes 0.

use std::sync::LazyLock;

use mm_core::{
    Atom, AtomId, AtomMap, BondOrder, CheckedMolecule, Element, Hydrogens, Molecule,
    MoleculeBuilder,
};
use mm_query::{MatchOptions, Query, Target, Uniqueness};

use crate::Descriptors;
use crate::lipinski::pattern;

/// The table of atom types, copied from RDKit. See the header of the file.
const TABLE: &str = include_str!("data/crippen.txt");

/// One row of the table.
struct AtomType {
    pattern: Query,
    log_p: f64,
    mr: f64,
}

static TYPES: LazyLock<Vec<AtomType>> = LazyLock::new(|| {
    TABLE
        .lines()
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let number = |i: usize| -> f64 {
                fields
                    .get(i)
                    .filter(|text| !text.is_empty())
                    .map_or(0.0, |text| {
                        text.parse()
                            .unwrap_or_else(|_| panic!("a number in the Crippen table: {line}"))
                    })
            };
            AtomType {
                pattern: pattern(fields[1]),
                log_p: number(2),
                mr: number(3),
            }
        })
        .collect()
});

/// The contribution of one atom, with its hydrogens, to log P and to MR.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Contribution {
    pub log_p: f64,
    pub mr: f64,
}

impl Descriptors {
    /// Returns the Wildman–Crippen log P (the octanol–water partition
    /// coefficient), as RDKit's `Crippen.MolLogP`.
    pub fn crippen_log_p(&self) -> f64 {
        self.crippen().iter().map(|(_, c)| c.log_p).sum()
    }

    /// Returns the Wildman–Crippen molar refractivity, as RDKit's
    /// `Crippen.MolMR`.
    pub fn crippen_mr(&self) -> f64 {
        self.crippen().iter().map(|(_, c)| c.mr).sum()
    }

    /// Returns the contribution of each atom of the input molecule to
    /// [`crippen_log_p`](Self::crippen_log_p) and
    /// [`crippen_mr`](Self::crippen_mr). The contribution of an atom
    /// includes the contributions of its implicit hydrogens and its plain
    /// hydrogen atoms. A plain hydrogen atom contributes 0 itself. The
    /// contributions sum to the totals.
    pub fn crippen_contributions(&self) -> &AtomMap<Contribution> {
        self.crippen()
    }

    fn crippen(&self) -> &AtomMap<Contribution> {
        self.crippen.get_or_init(|| {
            let folded = self.crippen_of_folded();
            self.folded
                .iter()
                .map(|(_, id)| id.map_or_else(Contribution::default, |id| folded[id]))
                .collect()
        })
    }

    /// Returns the contribution of each atom of the folded molecule, with
    /// the contributions of its hydrogens.
    fn crippen_of_folded(&self) -> AtomMap<Contribution> {
        let (all_atom, parents) = with_hydrogen_atoms(&self.molecule);
        let target = Target::new(&all_atom);
        let options = MatchOptions {
            uniqueness: Uniqueness::Mapping,
            ..MatchOptions::default()
        };
        let mut types: AtomMap<Option<&AtomType>> = AtomMap::new(&all_atom, None);
        for atom_type in TYPES.iter() {
            if types.values().iter().all(Option::is_some) {
                break;
            }
            for found in atom_type.pattern.matches(&target, options) {
                let first = found.atoms()[0];
                types[first].get_or_insert(atom_type);
            }
        }
        let mut contributions = AtomMap::new(&self.molecule, Contribution::default());
        for (atom, atom_type) in types.iter() {
            // A wildcard has no atom type. A hydrogen on a wildcard also
            // contributes nothing.
            let Some(atom_type) = atom_type.filter(|_| !all_atom.atom(parents[atom]).is_wildcard())
            else {
                continue;
            };
            let to = &mut contributions[parents[atom]];
            to.log_p += atom_type.log_p;
            to.mr += atom_type.mr;
        }
        contributions
    }
}

/// Returns a copy of `molecule` with each implicit hydrogen as a hydrogen
/// atom, and for each atom of the copy, the atom of `molecule` that it
/// belongs to: itself, or the atom that a new hydrogen atom is bonded to.
///
/// The copy has the atoms of `molecule` first, with the same ids. It has
/// no stereo, because the atom types do not test stereo.
fn with_hydrogen_atoms(molecule: &Molecule) -> (CheckedMolecule, AtomMap<AtomId>) {
    let mut builder = MoleculeBuilder::new();
    let copies: Vec<AtomId> = molecule
        .atoms()
        .map(|atom| {
            builder.add_atom(Atom {
                hydrogens: Some(0),
                ..*atom
            })
        })
        .collect();
    for bond in molecule.bonds() {
        let (a, b) = bond.ends();
        builder
            .add_bond(copies[a.id().index()], copies[b.id().index()], bond.order())
            .expect("a bond of the molecule joins two distinct atoms once");
    }
    let mut parents: Vec<AtomId> = molecule.atoms().map(|atom| atom.id()).collect();
    for atom in molecule.atoms() {
        let count = atom.hydrogens.expect("Descriptors::new checks the counts");
        for _ in 0..count {
            let hydrogen = builder.add_atom(Atom {
                hydrogens: Some(0),
                ..Atom::from(Element::Hydrogen)
            });
            builder
                .add_bond(copies[atom.id().index()], hydrogen, BondOrder::Single)
                .expect("a new atom, bonded once");
            parents.push(atom.id());
        }
    }
    let all_atom = builder
        .build(Hydrogens::AsStated)
        .expect("a copy with no stereo and no open aromatic bonds")
        .checked()
        .expect("every hydrogen count is zero");
    (all_atom, parents.into())
}
