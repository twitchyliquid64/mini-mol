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
//! - [`Rigid`] moves things without changing their shape.
//! - [`angle`] and [`dihedral`] measure, as do a conformer's methods of
//!   the same names.
//! - [`perceive_stereo`] goes the other way from the conformer's check:
//!   it states on a molecule the stereo its coordinates show.
//!
//! Coordinates are right-handed, and nothing here says which way is up.

mod angle;
mod conformer;
mod ensemble;
mod measure;
mod point;
mod positions;
mod rigid;
pub mod stereo;

pub use angle::Angle;
pub use conformer::{Conformer, ConformerError};
pub use ensemble::{DifferentMolecule, Ensemble};
pub use measure::{angle, dihedral};
pub use point::{Direction, Point3, Vec3};
pub use positions::{NotFinite, Positions};
pub use rigid::Rigid;
pub use stereo::{
    Disagreement, NotForThisMolecule, Perceived, StereoMismatch, perceive_stereo, shown_geometry,
    shown_winding,
};
