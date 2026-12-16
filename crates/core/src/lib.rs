//! Core types for mini-mol: the molecular graph (atoms, bonds, rings and
//! stereochemistry), element data, atom labels, and molecule comparison.
//!
//! An atom has no name. A [`Locants`] is a table from labels to atoms. It
//! holds one numbering of a molecule, such as the numbering of a ring
//! system or the PDB atom names of a residue.

pub mod atoms;
pub mod bonds;
pub mod canon;
pub mod checked;
pub mod configuration;
pub mod elements;
pub mod fold;
pub mod formula;
pub mod hybridisation;
mod isotopes;
pub mod kekule;
pub mod locants;
pub mod maps;
pub mod matching;
pub mod molecule;
pub mod orbitals;
pub mod periodic;
pub mod possible;
pub mod rings;
pub mod stereo;
mod view;
mod weights;

pub use atoms::{Atom, AtomKind};
pub use bonds::{AromaticOrder, Bond, BondEdit, BondId, BondOrder, TripleAromaticBond};
pub use canon::{Canonical, CanonicalRanking};
pub use checked::CheckedMolecule;
pub use configuration::{Configuration, Orbital, Subshell};
pub use elements::Element;
pub use fold::Folded;
pub use formula::Formula;
pub use hybridisation::Hybridisation;
pub use kekule::KekuleError;
pub use locants::{Label, LocantError, Locants};
pub use maps::{AtomMap, BondMap, IdMap, RingMap, RingSystemMap};
pub use matching::{Matching, StereoMatching};
pub use molecule::{
    AtomId, AtomRef, BondError, BondRef, BuildCheckedError, BuildError, Hydrogens, Molecule,
    MoleculeBuilder, UnknownHydrogens,
};
pub use orbitals::{Occupant, ValenceOrbitals};
pub use periodic::{Block, Group, Period};
pub use possible::PossibleStereo;
pub use rings::{Aromaticity, Huckel, Ring, RingId, RingSystem, RingSystemId};
pub use stereo::{BondStereo, Geometry, Neighbour, StereoError, Tetrahedral, Winding};
