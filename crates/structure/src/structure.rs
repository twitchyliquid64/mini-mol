//! A structure: one molecule, the coordinates of its atoms, and the
//! chains and residues that the file groups them into.

use mm_core::{AtomId, AtomMap, Molecule};
use mm_parse::mmcif;
use mm_space::{Conformer, Ensemble, Positions, StereoMismatch};

use crate::Library;
use crate::read::{self, Error};

/// The contents of a structure file, as one molecule.
///
/// The whole file is one [`Molecule`]: every chain, ligand, ion and
/// water, with the bonds that the components and connections of the file
/// define. Most of these parts are not bonded to each other, which a
/// [`Molecule`] permits. Chains and residues are tables that index the
/// molecule, in the same way as [`Locants`](mm_core::Locants): a
/// [`Residue`] lists its atoms, and a [`Site`] records the residue of an
/// atom.
///
/// The molecule is not split into chains or residues, for two reasons.
/// Disulfides, glycans and covalent ligands cross residues and chains.
/// A search for atoms near other atoms needs one numbering of atoms.
///
/// Only atoms with coordinates in the file are in the molecule. If each
/// neighbour of an atom is modelled, or is a leaving atom that a bond to
/// another residue replaces, the atom has the hydrogen count of its
/// component.
/// If a neighbour is not modelled, the atom has
/// [`Atom::hydrogens`](mm_core::Atom::hydrogens) `None`, because the
/// molecule is incomplete there.
/// [`missing_atoms`](Self::missing_atoms) lists the residues concerned.
///
/// At the stereocentres and double bonds that its components mark, the
/// molecule has the configuration that its first model shows. So
/// [`conformer`](Self::conformer) always succeeds. Where that
/// configuration differs from the component (for example a D-alanine
/// labelled `ALA`), the molecule has the modelled configuration and
/// [`departures`](Self::departures) lists the atom or bond.
#[derive(Debug, Clone, PartialEq)]
pub struct Structure {
    pub(crate) molecule: Molecule,
    pub(crate) models: Ensemble,
    pub(crate) sites: AtomMap<Site>,
    pub(crate) residues: Vec<Residue>,
    pub(crate) chains: Vec<Chain>,
    pub(crate) missing_atoms: Vec<MissingAtoms>,
    pub(crate) gaps: Vec<Gap>,
    pub(crate) unread: Vec<Unread>,
    pub(crate) departures: StereoMismatch,
}

/// Selects which alternate location of an atom to read.
///
/// Where a crystal has a side chain in two conformations, the file lists
/// its atoms twice, labelled `A` and `B`. A molecule has each atom once,
/// so the reader selects one alternate for each residue. Every atom of a
/// residue comes from the same alternate, together with the atoms that
/// have no alternate.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum Alternates {
    /// The alternate whose atoms have the highest mean occupancy. If two
    /// alternates have the same mean occupancy, the reader selects the
    /// alternate that the file lists first.
    #[default]
    MostOccupied,
    /// The alternate with this name, in every residue that has it. A
    /// residue that does not have it is read as
    /// [`MostOccupied`](Self::MostOccupied).
    Named(String),
}

impl Structure {
    /// Parses the structure in `input`, an mmCIF file. For each residue,
    /// reads the [most occupied](Alternates::MostOccupied) alternate
    /// location.
    ///
    /// # Errors
    ///
    /// Returns an [`Error`] if `input` is not valid mmCIF, or if its atoms
    /// cannot be assembled into a structure. In particular, `library`
    /// must contain every component that the file names.
    pub fn parse(input: &str, library: &Library) -> Result<Structure, Error> {
        Structure::read(&mmcif::parse(input)?, library, &Alternates::MostOccupied)
    }

    /// Builds a structure from the rows of a parsed mmCIF file.
    ///
    /// # Errors
    ///
    /// Returns an [`Error`] if the atoms cannot be assembled into a
    /// structure. In particular, `library` must contain every component
    /// that the file names.
    pub fn read(
        file: &mmcif::File<'_>,
        library: &Library,
        alternates: &Alternates,
    ) -> Result<Structure, Error> {
        read::read(file, library, alternates)
    }

    /// Returns every atom of the file, as one molecule.
    pub fn molecule(&self) -> &Molecule {
        &self.molecule
    }

    /// Returns the models of the file. A crystal structure has one model
    /// and most NMR structures have many. Each model has a position for
    /// every atom of the molecule.
    pub fn models(&self) -> &Ensemble {
        &self.models
    }

    /// Returns the positions of the atoms in the first model.
    pub fn positions(&self) -> &Positions {
        self.models.first()
    }

    /// Returns the molecule with the coordinates of the first model.
    pub fn conformer(&self) -> Conformer<'_> {
        Conformer::new(&self.molecule, self.models.first())
            .expect("the stereo was read from these positions, and no CCD atom is a wildcard")
    }

    /// Returns the molecule with the coordinates of the model at index
    /// `model`, counted from 0.
    ///
    /// # Errors
    ///
    /// Returns [`StereoMismatch`] if the model shows a different
    /// configuration from the first model: a stereocentre that is
    /// inverted or planar. The first model never gives an error.
    ///
    /// # Panics
    ///
    /// Panics if there is no model at index `model`.
    pub fn conformer_of(&self, model: usize) -> Result<Conformer<'_>, StereoMismatch> {
        Conformer::new(&self.molecule, &self.models.frames()[model]).map_err(|e| match e {
            mm_space::ConformerError::Stereo(mismatch) => mismatch,
            mm_space::ConformerError::NotForThisMolecule(e) => {
                unreachable!("each model has a position for each atom: {e}")
            }
            mm_space::ConformerError::Wildcard(atom) => {
                unreachable!(
                    "each atom comes from a CCD component, which has no wildcard: atom {atom}"
                )
            }
        })
    }

    /// Returns the chains, in the order in which the file first names
    /// them.
    pub fn chains(&self) -> &[Chain] {
        &self.chains
    }

    /// Returns the chain with the id `id`.
    ///
    /// # Panics
    ///
    /// Panics if `id` is not a chain of this structure.
    pub fn chain(&self, id: ChainId) -> &Chain {
        &self.chains[id.index()]
    }

    /// Returns the chain whose `label_asym_id` is `name`, if there is one.
    pub fn chain_named(&self, name: &str) -> Option<&Chain> {
        self.chains.iter().find(|chain| chain.name == name)
    }

    /// Returns every residue, in the order in which the file first lists
    /// them.
    pub fn residues(&self) -> &[Residue] {
        &self.residues
    }

    /// Returns the residue with the id `id`.
    ///
    /// # Panics
    ///
    /// Panics if `id` is not a residue of this structure.
    pub fn residue(&self, id: ResidueId) -> &Residue {
        &self.residues[id.index()]
    }

    /// Returns the [`Site`] of each atom: the data that the file has for
    /// the atom, other than its coordinates.
    pub fn sites(&self) -> &AtomMap<Site> {
        &self.sites
    }

    /// Returns the [`Site`] of atom `id`: the data that the file has for
    /// the atom, other than its coordinates.
    ///
    /// # Panics
    ///
    /// Panics if `id` is not an atom of the molecule of this structure.
    pub fn site(&self, id: AtomId) -> &Site {
        &self.sites[id]
    }

    /// Returns the atom of `residue` with the name `name`, for example
    /// `"CA"`, if the residue has one.
    ///
    /// # Panics
    ///
    /// Panics if `residue` is not a residue of this structure.
    pub fn atom(&self, residue: ResidueId, name: &str) -> Option<AtomId> {
        self.residue(residue)
            .atoms
            .iter()
            .copied()
            .find(|&atom| self.sites[atom].name == name)
    }

    /// Returns the residues that have unmodelled atoms, with the names of
    /// those atoms. A typical case is the end of a side chain that is too
    /// disordered to model.
    ///
    /// Hydrogens are not included, because most files have none. An atom
    /// that leaves when its residue is joined to another is also not
    /// included, such as the `OXT` of a residue in a peptide bond.
    pub fn missing_atoms(&self) -> &[MissingAtoms] {
        &self.missing_atoms
    }

    /// Returns the gaps in the sequence numbers of each chain. A gap
    /// marks residues that are in the molecule that was studied but not
    /// in the model.
    ///
    /// Residues missing from either end of a chain make no gap in the
    /// numbers and are not listed.
    pub fn gaps(&self) -> &[Gap] {
        &self.gaps
    }

    /// Returns the atoms of the file that are not in the molecule because
    /// their component has no atom of that name. Most are hydrogens of a
    /// charged terminus, such as the `H3` of the first nitrogen of a
    /// chain, which the component definition does not include.
    pub fn unread(&self) -> &[Unread] {
        &self.unread
    }

    /// Returns the places where the first model shows a different
    /// configuration from the one that a component specifies.
    ///
    /// - [`Opposite`](mm_space::Disagreement::Opposite): a stereocentre
    ///   has the opposite configuration, or a double bond has the opposite
    ///   geometry. The molecule has the modelled configuration.
    /// - [`NotShown`](mm_space::Disagreement::NotShown): the model is too
    ///   planar or too twisted to show either configuration. The molecule
    ///   has no configuration there.
    ///
    /// These are findings for the validation of a model. They are not
    /// errors in reading the file.
    pub fn departures(&self) -> &StereoMismatch {
        &self.departures
    }
}

/// The identifier of a chain of a [`Structure`]. It is valid only for the
/// structure that it comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct ChainId(pub(crate) u32);

impl ChainId {
    /// Returns the index of the chain in [`Structure::chains`].
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// The identifier of a residue of a [`Structure`]. It is valid only for
/// the structure that it comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct ResidueId(pub(crate) u32);

impl ResidueId {
    /// Returns the index of the residue in [`Structure::residues`].
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// One chain of the file: one strand of a polymer, one ligand, or the
/// waters associated with a strand. It corresponds to an mmCIF
/// `label_asym_id`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Chain {
    pub(crate) id: ChainId,
    pub(crate) name: String,
    pub(crate) author_name: Option<String>,
    pub(crate) entity: Option<String>,
    pub(crate) residues: Vec<ResidueId>,
}

impl Chain {
    pub fn id(&self) -> ChainId {
        self.id
    }

    /// Returns the `label_asym_id` of the chain, for example `"A"`.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// Returns the name that the authors gave the chain, `auth_asym_id`.
    /// A ligand and its waters share this name with the strand that they
    /// are next to.
    pub fn author_name(&self) -> Option<&str> {
        self.author_name.as_deref()
    }

    /// Returns the entity of the chain, `label_entity_id`. An entity is
    /// one of the distinct molecules of the file, and a chain is one copy
    /// of it.
    pub fn entity(&self) -> Option<&str> {
        self.entity.as_deref()
    }

    /// Returns the residues of the chain, in file order.
    pub fn residues(&self) -> &[ResidueId] {
        &self.residues
    }
}

/// One residue: the atoms of one component, in a chain.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Residue {
    pub(crate) id: ResidueId,
    pub(crate) component: String,
    pub(crate) chain: ChainId,
    pub(crate) number: Option<u32>,
    pub(crate) author_number: Option<i32>,
    pub(crate) insertion: Option<String>,
    pub(crate) atoms: Vec<AtomId>,
}

impl Residue {
    pub fn id(&self) -> ResidueId {
        self.id
    }

    /// Returns the id of the component of the residue, for example
    /// `"ALA"`.
    pub fn component(&self) -> &str {
        &self.component
    }

    pub fn chain(&self) -> ChainId {
        self.chain
    }

    /// Returns the position of the residue in the sequence of its polymer,
    /// counted from 1: `label_seq_id`. Returns `None` for a ligand or a
    /// water.
    pub fn number(&self) -> Option<u32> {
        self.number
    }

    /// Returns the number that the authors gave the residue,
    /// `auth_seq_id`. Publications use this number.
    pub fn author_number(&self) -> Option<i32> {
        self.author_number
    }

    /// Returns the insertion code, `pdbx_PDB_ins_code`: the letter that
    /// distinguishes residues with the same author number.
    pub fn insertion(&self) -> Option<&str> {
        self.insertion.as_deref()
    }

    /// Returns the modelled atoms of the residue, in file order.
    pub fn atoms(&self) -> &[AtomId] {
        &self.atoms
    }
}

/// The data that a structure file has for one atom, other than its
/// coordinates.
#[derive(Debug, Clone, PartialEq)]
pub struct Site {
    pub(crate) residue: ResidueId,
    pub(crate) name: String,
    pub(crate) occupancy: Occupancy,
    pub(crate) b_factor: Option<f64>,
    pub(crate) alternate: Option<String>,
}

impl Site {
    /// Returns the residue of the atom.
    pub fn residue(&self) -> ResidueId {
        self.residue
    }

    /// Returns the name of the atom in its component, for example `"CA"`.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// Returns the occupancy: the fraction of the copies in the crystal in
    /// which the atom is at its position in the first model. If the file
    /// gives no occupancy, returns [`Occupancy::FULL`].
    pub fn occupancy(&self) -> Occupancy {
        self.occupancy
    }

    /// Returns the temperature factor (B factor) of the atom in the first
    /// model, in Å². It measures the spread of the atom about its
    /// position.
    pub fn b_factor(&self) -> Option<f64> {
        self.b_factor
    }

    /// Returns the name of the alternate location that was read, if the
    /// file has the atom in more than one.
    pub fn alternate(&self) -> Option<&str> {
        self.alternate.as_deref()
    }
}

/// An occupancy: a fraction from 0 to 1.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Occupancy(f64);

impl Occupancy {
    /// Full occupancy: the atom is present in every copy.
    pub const FULL: Occupancy = Occupancy(1.0);

    /// Creates an occupancy. Returns `None` unless `share` is from 0 to 1.
    pub fn new(share: f64) -> Option<Occupancy> {
        (0.0..=1.0).contains(&share).then_some(Occupancy(share))
    }

    pub const fn get(self) -> f64 {
        self.0
    }
}

/// The atoms of the component of a residue that are not modelled.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MissingAtoms {
    pub residue: ResidueId,
    /// The names of the atoms in the component, in component order.
    pub atoms: Vec<String>,
}

/// A gap in the sequence numbers of a chain.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Gap {
    /// The last residue before the gap.
    pub after: ResidueId,
    /// The first residue after the gap.
    pub before: ResidueId,
    /// The number of residues in the gap.
    pub residues: u32,
}

/// An atom of the file that is not in the molecule.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Unread {
    /// The residue that the file assigns it to.
    pub residue: ResidueId,
    /// The name that the file gives it.
    pub name: String,
}
