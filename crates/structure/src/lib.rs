//! Structures: what a file of an experiment holds beyond one shape of one
//! molecule.
//!
//! A file from the PDB lists atoms: a name, a residue, a chain and a
//! place for each. A [`Structure`] is those atoms as one
//! [`Molecule`](mm_core::Molecule), with:
//!
//! - where each model puts them, an [`Ensemble`](mm_space::Ensemble);
//! - the file's [`Chain`]s and [`Residue`]s, as tables over the molecule;
//! - for each atom a [`Site`]: its name, residue, occupancy and
//!   temperature factor;
//! - what is not there: [`Structure::missing_atoms`] and
//!   [`Structure::gaps`];
//! - where the model's stereo is not its components':
//!   [`Structure::departures`].
//!
//! # What it takes to read one
//!
//! The file gives no bonds. They come from the components its residues
//! name, so reading takes a [`Library`] of those, from the PDB's Chemical
//! Component Dictionary:
//!
//! ```no_run
//! use mm_space::{CLASH_TOLERANCE, clashes};
//! use mm_structure::{Library, Structure};
//!
//! let components = std::fs::read_to_string("components.cif").unwrap();
//! let library = Library::parse(&components).unwrap();
//! let file = std::fs::read_to_string("1crn.cif").unwrap();
//! let crambin = Structure::parse(&file, &library).unwrap();
//!
//! // One molecule, hydrogens counted though the file has none.
//! assert_eq!(crambin.molecule().formula().to_string(), "C202H317N55O64S6");
//!
//! // Residues and their atoms, by the file's names.
//! let chain = crambin.chain_named("A").unwrap();
//! let third = crambin.residue(chain.residues()[2]);
//! assert_eq!(third.component(), "CYS");
//! let sulfur = crambin.atom(third.id(), "SG").unwrap();
//! assert_eq!(crambin.site(sulfur).occupancy().get(), 1.0);
//!
//! // The first model as a conformer, for anything that works on one.
//! let conformer = crambin.conformer();
//! println!("{} clashes", clashes(conformer, CLASH_TOLERANCE).len());
//! ```
//!
//! # What is and is not a bond
//!
//! Within a residue, the component's bonds between atoms that are both
//! modelled. Along a polymer, a bond from each residue to the one
//! numbered next in its chain: `C` to `N`, or `O3'` to `P`. Elsewhere,
//! the covalent bonds and disulfides of the file's `_struct_conn`.
//!
//! A metal's coordination is not a bond, nor is a hydrogen bond, though
//! `_struct_conn` lists both. And no bond is guessed from how near two
//! atoms are: a cyclic peptide whose file does not say it is closed is
//! read open, and [`Structure::missing_atoms`] shows its loose ends.
//!
//! # What is and is not known
//!
//! Only atoms the file places are atoms of the molecule. The hydrogens
//! most files leave out are counted on the atoms that bear them, from
//! the component, less any given up in joining residues: a peptide
//! nitrogen has one, and a sulfur in a disulfide none.
//!
//! An atom beside one that should be there and is not, at the end of a
//! side chain cut short or the edge of a loop left out, has
//! [`Atom::hydrogens`](mm_core::Atom::hydrogens) `None`. The molecule is
//! not whole there, and says so in the one way it can.
//!
//! Charges are the component's: an arginine is charged and an aspartate
//! is not, whatever the pH of the crystal.
//!
//! # Stereo
//!
//! For a file, the coordinates are what is known. At each centre and
//! double bond a component marks, the molecule states what the first
//! model shows, so the molecule and the model always agree and
//! [`Structure::conformer`] cannot fail. Where that differs from the
//! component, a threonine built with the wrong hand at its beta carbon,
//! [`Structure::departures`] lists it. A later model that shows other
//! stereo than the first is refused by [`Structure::conformer_of`].

mod library;
mod read;
mod structure;

pub use library::Library;
pub use read::Error;
pub use structure::{
    Alternates, Chain, ChainId, Gap, MissingAtoms, Occupancy, Residue, ResidueId, Site, Structure,
    Unread,
};
