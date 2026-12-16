//! Macromolecular structures read from mmCIF files.
//!
//! A structure file from the PDB lists atoms. Each atom has a name, a
//! residue, a chain and coordinates. A [`Structure`] holds those atoms as
//! one [`Molecule`](mm_core::Molecule), with:
//!
//! - the coordinates of each model, as an
//!   [`Ensemble`](mm_space::Ensemble);
//! - the [`Chain`]s and [`Residue`]s of the file, as tables that index the
//!   molecule;
//! - a [`Site`] for each atom: its name, residue, occupancy and
//!   temperature factor;
//! - the parts that are not modelled: [`Structure::missing_atoms`] and
//!   [`Structure::gaps`];
//! - the places where the stereochemistry of the model differs from that
//!   of its components: [`Structure::departures`].
//!
//! # Reading a structure
//!
//! The file has no bonds. The bonds come from the components that its
//! residues name. So the reader needs a [`Library`] of those components,
//! from the Chemical Component Dictionary of the PDB:
//!
//! ```no_run
//! use mm_space::{CLASH_TOLERANCE, clashes};
//! use mm_bio::structure::{Library, Structure};
//!
//! let components = std::fs::read_to_string("components.cif").unwrap();
//! let library = Library::parse(&components).unwrap();
//! let file = std::fs::read_to_string("1crn.cif").unwrap();
//! let crambin = Structure::parse(&file, &library).unwrap();
//!
//! // The result is one molecule. The file has no hydrogens, so they are
//! // implicit.
//! assert_eq!(crambin.molecule().formula().to_string(), "C202H317N55O64S6");
//!
//! // Look up residues and their atoms by the names in the file.
//! let chain = crambin.chain_named("A").unwrap();
//! let third = crambin.residue(chain.residues()[2]);
//! assert_eq!(third.component(), "CYS");
//! let sulfur = crambin.atom(third.id(), "SG").unwrap();
//! assert_eq!(crambin.site(sulfur).occupancy().get(), 1.0);
//!
//! // The first model as a conformer, for functions that take one.
//! let conformer = crambin.conformer();
//! println!("{} clashes", clashes(conformer, CLASH_TOLERANCE).len());
//! ```
//!
//! # Bonds
//!
//! The molecule has bonds from three sources:
//!
//! - Within a residue: the bonds of the component between atoms that are
//!   both modelled.
//! - Along a polymer: a bond from each residue to the residue with the
//!   next sequence number in its chain, `C` to `N` or `O3'` to `P`.
//! - Elsewhere: the covalent bonds and disulfides of the `_struct_conn`
//!   category of the file.
//!
//! Metal coordination and hydrogen bonds are not bonds of the molecule,
//! although `_struct_conn` lists both. No bond is inferred from the
//! distance between two atoms. So the reader reads a cyclic peptide as
//! linear if its file does not record the closing bond.
//! [`Structure::missing_atoms`] then lists the `OXT` of its last residue.
//!
//! # Hydrogens and charges
//!
//! Only atoms with coordinates in the file are atoms of the molecule.
//! Most files have no hydrogens. Those hydrogens are implicit: each atom
//! has the hydrogen count of its component, minus the hydrogens lost in
//! bonds between residues. For example, a peptide nitrogen has one
//! hydrogen and a sulfur in a disulfide has none.
//!
//! If an atom has a neighbour in its component that is not modelled, the
//! atom has [`Atom::hydrogens`](mm_core::Atom::hydrogens) `None`. This
//! occurs at the end of a truncated side chain or at the edge of an
//! unmodelled loop. The unknown hydrogen count marks the place where the
//! molecule is incomplete.
//!
//! Formal charges are those of the component. For example, an arginine is
//! charged and an aspartate is not, at any pH of the crystal.
//!
//! Functions that need every hydrogen count return
//! [`UnknownHydrogens`](mm_core::UnknownHydrogens) for such a molecule.
//! These include the recognition functions of this crate, which take a
//! [`CheckedMolecule`](mm_core::CheckedMolecule). Use
//! [`Molecule::as_checked`](mm_core::Molecule::as_checked) to check the
//! molecule of a structure. To get the sequence of a chain that is not completely modelled, use the
//! component of each residue ([`Residue::component`]) with
//! [`AminoAcid::from_code`](crate::AminoAcid::from_code). The [`Chain`]
//! and [`Residue`] of this module are tables of the names in the file.
//! They are not [`crate::Chain`] and [`crate::Residue`], which are
//! recognised from the atoms.
//!
//! # Stereochemistry
//!
//! For a structure file, the coordinates are the source of the
//! stereochemistry. At each stereocentre and double bond that a component
//! marks, the molecule has the configuration that the first model shows.
//! So the molecule and the first model always agree, and
//! [`Structure::conformer`] cannot fail. Where that configuration differs
//! from the component (for example a threonine built with the wrong
//! configuration at its β carbon), [`Structure::departures`] lists it. If
//! a later model shows a different configuration from the first,
//! [`Structure::conformer_of`] returns an error.

mod library;
mod read;
mod types;

pub use library::Library;
pub use read::Error;
pub use types::{
    Alternates, Chain, ChainId, Gap, MissingAtoms, Occupancy, Residue, ResidueId, Site, Structure,
    Unread,
};
