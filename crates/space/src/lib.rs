//! 3D coordinates for the atoms of a [`Molecule`](mm_core::Molecule), and
//! the calculations that use them.
//!
//! A molecule holds no coordinates. This crate stores coordinates
//! separately and indexes them by [`AtomId`](mm_core::AtomId):
//!
//! - [`Point3`] is a position and [`Vec3`] is a displacement between two
//!   positions, both in ångströms. A [`Direction`] is a unit vector. An
//!   [`Angle`] is an angle with an explicit unit.
//! - [`Positions`] holds one position for each atom of a molecule. A
//!   [`Conformer`] is a molecule together with its positions. Its
//!   constructor checks that the atom counts match and that the
//!   coordinates agree with the stereochemistry of the molecule. An
//!   [`Ensemble`] holds several sets of positions of one molecule.
//! - [`Rigid`] is a rigid motion: a rotation and a translation.
//!   [`superposition`] calculates the rigid motion that superposes one
//!   set of points on another, and the [`rmsd`] that remains.
//! - [`angle`] and [`dihedral`] measure angles between points. A
//!   conformer has methods with the same names.
//! - A [`Grid`] is a spatial index that returns the atoms near a point
//!   without a scan of all atoms. [`clashes`] returns the pairs of atoms
//!   that are too close together.
//! - [`surface`] returns the van der Waals or solvent-accessible surface
//!   of a molecule as dots.
//! - A [`Lattice`] is a regular box of points. [`sample`] calculates a
//!   field at each point and writes the values to a [`Samples`]
//!   destination, such as a [`Volume`] in memory. [`isosurface`] makes
//!   a triangle [`Mesh`] of the surface where the field has one value.
//! - [`bond_length`] returns the typical length of a bond, from its
//!   elements, its order and its aromaticity.
//! - [`guess_bonds`] guesses the bonds, bond orders and charges of atoms
//!   from their elements and positions, as for an XYZ file.
//! - [`perceive_stereo`] is the reverse of the check that a conformer
//!   makes. It records on a molecule the stereochemistry of its
//!   coordinates.
//!
//! The coordinate system is right-handed. No axis has a fixed meaning
//! such as "up".

mod angle;
mod bonds;
mod clash;
mod conformer;
mod eigen;
mod ensemble;
mod grid;
mod hydrogens;
mod isosurface;
mod lattice;
mod lengths;
mod measure;
mod point;
mod positions;
mod rigid;
pub mod stereo;
mod superpose;
mod surface;

pub use angle::Angle;
pub use bonds::{BOND_TOLERANCE, GuessError, Guessed, guess_bonds};
pub use clash::{CLASH_TOLERANCE, Clash, clashes};
pub use conformer::{Conformer, ConformerError, Moved};
pub use ensemble::{DifferentMolecule, Ensemble};
pub use grid::{Grid, Near};
pub use hydrogens::{AllAtom, HydrogensNotAtoms, WithHydrogens, add_hydrogens};
pub use isosurface::{IsosurfaceError, Mesh, isosurface};
pub use lattice::{Full, InvalidLattice, Lattice, Samples, Volume, sample};
pub use lengths::bond_length;
pub use measure::{angle, dihedral};
pub use point::{Direction, Point3, Vec3};
pub use positions::{NotFinite, Positions};
pub use rigid::Rigid;
pub use stereo::{
    Disagreement, NotForThisMolecule, Perceived, StereoMismatch, chirality_volume, perceive_stereo,
    shown_geometry, shown_winding,
};
pub use superpose::{Superposition, rmsd, superposition};
pub use surface::{SurfaceDot, WATER, surface};
