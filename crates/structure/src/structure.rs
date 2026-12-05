//! A structure: one molecule, where its atoms were found, and the chains
//! and residues the file sorts them into.

use mm_core::{AtomId, AtomMap, Molecule};
use mm_parse::mmcif;
use mm_space::{Conformer, Ensemble, Positions, StereoMismatch};

use crate::Library;
use crate::read::{self, Error};

/// Everything a structure file holds, as one molecule.
///
/// The whole file is one [`Molecule`]: every chain, ligand, ion and
/// water, bonded where the file's components and connections say. Most of
/// it is not joined to the rest, which a molecule does not mind. Chains
/// and residues are tables laid over that molecule, as a
/// [`Locants`](mm_core::Locants) is: a [`Residue`] lists its atoms, and a
/// [`Site`] says which residue an atom is in. Disulfides, glycans and
/// covalent ligands cross residues and chains, and a search for what is
/// near what wants one numbering of atoms, so the molecule is not cut up
/// along them.
///
/// Only atoms the file gives a place are in the molecule. An atom whose
/// neighbours are all there, or have left as its residue was joined to
/// the next, has the hydrogen count its component gives it; one with a
/// neighbour not modelled has [`Atom::hydrogens`](mm_core::Atom::hydrogens)
/// `None`, since the molecule around it is not all there.
/// [`missing_atoms`](Self::missing_atoms) says where.
///
/// The molecule states the stereo its first model shows, at the centres
/// and double bonds its components mark, so [`conformer`](Self::conformer)
/// always makes one. Where that is not what the component states, a
/// D-alanine labelled `ALA` say, the molecule has what was modelled and
/// [`departures`](Self::departures) lists the place.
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

/// Which of an atom's alternate locations to read.
///
/// Where a crystal holds a side chain in two shapes, the file lists its
/// atoms twice over, marked `A` and `B`. A molecule has each atom once,
/// so one is chosen as the file is read, residue by residue: every atom
/// of a residue comes from the same alternate, with the atoms that have
/// only one place.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum Alternates {
    /// The alternate whose atoms are, on average, most occupied. The
    /// first written, between two that are equal.
    #[default]
    MostOccupied,
    /// The alternate with this name, in every residue that has it. One
    /// that does not is read as [`MostOccupied`](Self::MostOccupied).
    Named(String),
}

impl Structure {
    /// Reads the structure in `input`, an mmCIF file, taking each
    /// alternate location that is [most occupied](Alternates::MostOccupied).
    ///
    /// `library` must hold every component the file names.
    pub fn parse(input: &str, library: &Library) -> Result<Structure, Error> {
        Structure::read(&mmcif::parse(input)?, library, &Alternates::MostOccupied)
    }

    /// Makes a structure of the rows of a file already read.
    pub fn read(
        file: &mmcif::File<'_>,
        library: &Library,
        alternates: &Alternates,
    ) -> Result<Structure, Error> {
        read::read(file, library, alternates)
    }

    /// Every atom of the file, as one molecule.
    pub fn molecule(&self) -> &Molecule {
        &self.molecule
    }

    /// The file's models: one for a crystal structure, many for most
    /// from NMR. Each has every atom of the molecule.
    pub fn models(&self) -> &Ensemble {
        &self.models
    }

    /// Where the first model puts each atom.
    pub fn positions(&self) -> &Positions {
        self.models.first()
    }

    /// The molecule in the shape of the first model.
    pub fn conformer(&self) -> Conformer<'_> {
        Conformer::new(&self.molecule, self.models.first())
            .expect("the molecule's stereo was read from these positions")
    }

    /// The molecule in the shape of one of the models, counting from 0.
    ///
    /// The first always makes one. Another does unless it shows other
    /// stereo than the first: a centre with the other hand, or flat.
    ///
    /// # Panics
    ///
    /// If there is no such model.
    pub fn conformer_of(&self, model: usize) -> Result<Conformer<'_>, StereoMismatch> {
        Conformer::new(&self.molecule, &self.models.frames()[model]).map_err(|e| match e {
            mm_space::ConformerError::Stereo(mismatch) => mismatch,
            mm_space::ConformerError::NotForThisMolecule(e) => {
                unreachable!("each model has a position for each atom: {e}")
            }
        })
    }

    /// The chains, in the order the file first names them.
    pub fn chains(&self) -> &[Chain] {
        &self.chains
    }

    /// # Panics
    ///
    /// If `id` is not a chain of this structure.
    pub fn chain(&self, id: ChainId) -> &Chain {
        &self.chains[id.index()]
    }

    /// The chain the file names `name`, its `label_asym_id`.
    pub fn chain_named(&self, name: &str) -> Option<&Chain> {
        self.chains.iter().find(|chain| chain.name == name)
    }

    /// Every residue, chain by chain, in the order written.
    pub fn residues(&self) -> &[Residue] {
        &self.residues
    }

    /// # Panics
    ///
    /// If `id` is not a residue of this structure.
    pub fn residue(&self, id: ResidueId) -> &Residue {
        &self.residues[id.index()]
    }

    /// What the file says of each atom beyond where it is.
    pub fn sites(&self) -> &AtomMap<Site> {
        &self.sites
    }

    /// What the file says of atom `id` beyond where it is.
    ///
    /// # Panics
    ///
    /// If `id` is not an atom of this structure's molecule.
    pub fn site(&self, id: AtomId) -> &Site {
        &self.sites[id]
    }

    /// The atom of `residue` named `name`: `"CA"`.
    ///
    /// # Panics
    ///
    /// If `residue` is not a residue of this structure.
    pub fn atom(&self, residue: ResidueId, name: &str) -> Option<AtomId> {
        self.residue(residue)
            .atoms
            .iter()
            .copied()
            .find(|&atom| self.sites[atom].name == name)
    }

    /// The residues not all of whose atoms were modelled, and which
    /// atoms: the end of a side chain too disordered to see, say.
    ///
    /// Hydrogens are not counted, since most files have none. Nor is an
    /// atom that leaves when its residue is joined to another, as a
    /// residue's `OXT` does in a peptide bond.
    pub fn missing_atoms(&self) -> &[MissingAtoms] {
        &self.missing_atoms
    }

    /// The places a chain's sequence numbers skip: residues that are in
    /// the molecule that was studied but not in the model.
    ///
    /// Residues missing from either end of a chain leave no skip and are
    /// not listed.
    pub fn gaps(&self) -> &[Gap] {
        &self.gaps
    }

    /// The atoms of the file left out of the molecule because their
    /// component has no atom of that name. Most are hydrogens of a
    /// charged end, such as the `H3` of a chain's first nitrogen, which
    /// the component is written without.
    pub fn unread(&self) -> &[Unread] {
        &self.unread
    }

    /// Where the first model shows other stereo than a component
    /// states: [`Opposite`](mm_space::Disagreement::Opposite) where a
    /// centre has the other hand or a double bond the other geometry,
    /// which the molecule then states as modelled, and
    /// [`NotShown`](mm_space::Disagreement::NotShown) where the model is
    /// too flat or twisted to show either, and the molecule states
    /// nothing.
    ///
    /// These are what a check of the model looks for. None of them is
    /// an error in reading it.
    pub fn departures(&self) -> &StereoMismatch {
        &self.departures
    }
}

/// A chain of a [`Structure`], named only by the structure it is in.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct ChainId(pub(crate) u32);

impl ChainId {
    /// Where the chain is in [`Structure::chains`].
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// A residue of a [`Structure`], named only by the structure it is in.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct ResidueId(pub(crate) u32);

impl ResidueId {
    /// Where the residue is in [`Structure::residues`].
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// One of the file's chains: one strand of a polymer, or one ligand, or
/// the waters around a strand. The mmCIF `label_asym_id`.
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

    /// The chain's `label_asym_id`: `"A"`.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// The name the authors gave it, `auth_asym_id`, which a ligand and
    /// its waters share with the strand they sit by.
    pub fn author_name(&self) -> Option<&str> {
        self.author_name.as_deref()
    }

    /// Which of the file's distinct molecules this is a copy of:
    /// `label_entity_id`.
    pub fn entity(&self) -> Option<&str> {
        self.entity.as_deref()
    }

    /// The chain's residues, in the order written.
    pub fn residues(&self) -> &[ResidueId] {
        &self.residues
    }
}

/// One residue: a component's worth of atoms, in a chain.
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

    /// The id of the residue's component: `"ALA"`.
    pub fn component(&self) -> &str {
        &self.component
    }

    pub fn chain(&self) -> ChainId {
        self.chain
    }

    /// Where the residue is in its polymer's sequence, counting from 1:
    /// `label_seq_id`. `None` for a ligand or a water.
    pub fn number(&self) -> Option<u32> {
        self.number
    }

    /// The number the authors gave it, `auth_seq_id`, which is the one
    /// papers use.
    pub fn author_number(&self) -> Option<i32> {
        self.author_number
    }

    /// The letter that tells apart residues the authors gave one
    /// number: `pdbx_PDB_ins_code`.
    pub fn insertion(&self) -> Option<&str> {
        self.insertion.as_deref()
    }

    /// The residue's atoms that are in the model, in the order written.
    pub fn atoms(&self) -> &[AtomId] {
        &self.atoms
    }
}

/// What a structure file says of one atom, beyond where it is.
#[derive(Debug, Clone, PartialEq)]
pub struct Site {
    pub(crate) residue: ResidueId,
    pub(crate) name: String,
    pub(crate) occupancy: Occupancy,
    pub(crate) b_factor: Option<f64>,
    pub(crate) alternate: Option<String>,
}

impl Site {
    /// The residue the atom is in.
    pub fn residue(&self) -> ResidueId {
        self.residue
    }

    /// The atom's name in its component: `"CA"`.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// The share of the crystal's copies in which the atom is where the
    /// first model has it.
    pub fn occupancy(&self) -> Occupancy {
        self.occupancy
    }

    /// The atom's temperature factor in the first model, in Å²: how
    /// far it is smeared about its place.
    pub fn b_factor(&self) -> Option<f64> {
        self.b_factor
    }

    /// Which alternate location was read, for an atom the file has in
    /// more than one.
    pub fn alternate(&self) -> Option<&str> {
        self.alternate.as_deref()
    }
}

/// A share between none and all: a number from 0 to 1.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Occupancy(f64);

impl Occupancy {
    /// There in every copy.
    pub const FULL: Occupancy = Occupancy(1.0);

    /// `None` unless `share` is from 0 to 1.
    pub fn new(share: f64) -> Option<Occupancy> {
        (0.0..=1.0).contains(&share).then_some(Occupancy(share))
    }

    pub const fn get(self) -> f64 {
        self.0
    }
}

/// The atoms of a residue's component that the model leaves out.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MissingAtoms {
    pub residue: ResidueId,
    /// Their names in the component, in its order.
    pub atoms: Vec<String>,
}

/// A skip in a chain's sequence numbers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Gap {
    /// The last residue before the skip.
    pub after: ResidueId,
    /// The first residue after it.
    pub before: ResidueId,
    /// How many residues are skipped.
    pub residues: u32,
}

/// An atom of the file that is not in the molecule.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Unread {
    /// The residue the file puts it in.
    pub residue: ResidueId,
    /// The name the file gives it.
    pub name: String,
}
