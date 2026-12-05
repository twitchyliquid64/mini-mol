//! Molecules in space: where the atoms of a [`Molecule`](mm_core::Molecule)
//! are, and what follows from that.
//!
//! A molecule holds no coordinates. Here they are laid over one, by
//! [`AtomId`](mm_core::AtomId):
//!
//! - [`Point3`] is a place and [`Vec3`] the step between two, in
//!   ångströms; a [`Direction`] is a way to point, and an [`Angle`] says
//!   its unit.
//! - [`Positions`] is a place for every atom of a molecule, and a
//!   [`Conformer`] is a molecule and its positions together: checked to
//!   fit, and to show the stereo the molecule states. An [`Ensemble`] is
//!   several positions of one molecule.
//! - [`Rigid`] moves things without changing their shape, and
//!   [`superposition`] finds the rigid motion that lays one set of points
//!   over another, with the [`rmsd`] left between them.
//! - [`angle`] and [`dihedral`] measure, as do a conformer's methods of
//!   the same names.
//! - A [`Grid`] finds the atoms near a place without looking at them
//!   all, and [`clashes`] the atoms in each other's way.
//! - [`surface`] is the outside of a molecule, as dots: what a solvent
//!   or another molecule can touch.
//! - [`perceive_stereo`] goes the other way from the conformer's check:
//!   it states on a molecule the stereo its coordinates show.
//!
//! Coordinates are right-handed, and nothing here says which way is up.

mod angle;
mod clash;
mod conformer;
mod eigen;
mod ensemble;
mod grid;
mod hydrogens;
mod measure;
mod point;
mod positions;
mod rigid;
pub mod stereo;
mod superpose;
mod surface;

pub use angle::Angle;
pub use clash::{CLASH_TOLERANCE, Clash, clashes};
pub use conformer::{Conformer, ConformerError, Moved};
pub use ensemble::{DifferentMolecule, Ensemble};
pub use grid::{Grid, Near};
pub use hydrogens::{AllAtom, HydrogensNotAtoms, WithHydrogens, add_hydrogens};
pub use measure::{angle, dihedral};
pub use point::{Direction, Point3, Vec3};
pub use positions::{NotFinite, Positions};
pub use rigid::Rigid;
pub use stereo::{
    Disagreement, NotForThisMolecule, Perceived, StereoMismatch, perceive_stereo, shown_geometry,
    shown_winding,
};
pub use superpose::{Superposition, rmsd, superposition};
pub use surface::{SurfaceDot, WATER, surface};
