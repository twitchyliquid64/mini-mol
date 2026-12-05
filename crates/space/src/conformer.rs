//! A molecule in a shape: the molecule and where its atoms are.

use std::ops::Deref;

use mm_core::{AtomId, Molecule};
use thiserror::Error;

use crate::positions::Positions;
use crate::stereo::{self, NotForThisMolecule, StereoMismatch};
use crate::{Angle, angle, dihedral};

/// A molecule in one shape: the molecule, and where each of its atoms is.
///
/// A conformer borrows both, so it is cheap to make and to copy, and
/// whatever measures or draws it has the two together and cannot mismatch
/// them. One exists only if the positions
///
/// - place **every atom** of the molecule, each somewhere **finite**
///   (which [`Positions`] sees to), and
/// - **show the stereo the molecule states**: every tetrahedral centre
///   with the hand it is stated to have, and every double bond cis or
///   trans as stated.
///
/// So a conformer of L-alanine is of L-alanine, and coordinates of its
/// mirror image are refused. A molecule that states no stereo asks
/// nothing of its coordinates: to state what they show, see
/// [`perceive_stereo`](crate::perceive_stereo).
///
/// Neither the molecule nor the positions can change, so this stays true.
/// To move a conformer, move its positions ([`Positions::moved`]) and make
/// a conformer of the result: a rigid motion keeps everything checked
/// here.
///
/// The positions read straight through: `conformer.position(id)`.
///
/// ```
/// use mm_core::Molecule;
/// use mm_space::{Conformer, Point3, Positions};
///
/// let water: Molecule = mm_parse::smiles::parse("O").unwrap().into_molecule();
/// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
/// let conformer = Conformer::new(&water, &positions).unwrap();
/// assert_eq!(conformer.molecule().len(), 1);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Conformer<'a> {
    molecule: &'a Molecule,
    positions: &'a Positions,
}

/// Why positions do not make a conformer of a molecule.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum ConformerError {
    #[error(transparent)]
    NotForThisMolecule(#[from] NotForThisMolecule),
    #[error(transparent)]
    Stereo(#[from] StereoMismatch),
}

impl<'a> Conformer<'a> {
    /// `molecule` with its atoms where `positions` has them.
    pub fn new(
        molecule: &'a Molecule,
        positions: &'a Positions,
    ) -> Result<Conformer<'a>, ConformerError> {
        if !positions.fits(molecule) {
            return Err(NotForThisMolecule {
                positions: positions.len(),
                molecule: molecule.len(),
            }
            .into());
        }
        stereo::check(molecule, positions)?;
        Ok(Conformer {
            molecule,
            positions,
        })
    }

    /// The molecule this is a shape of.
    pub fn molecule(&self) -> &'a Molecule {
        self.molecule
    }

    /// Where the atoms are, without the molecule.
    pub fn positions(&self) -> &'a Positions {
        self.positions
    }

    /// How far apart atoms `a` and `b` are, in ångströms.
    ///
    /// # Panics
    ///
    /// If either is not of this conformer's molecule.
    pub fn distance(&self, a: AtomId, b: AtomId) -> f64 {
        self.position(a).distance(self.position(b))
    }

    /// The angle at atom `vertex` between atoms `a` and `b`, as
    /// [`angle`] has it. The atoms need not be bonded.
    ///
    /// # Panics
    ///
    /// If any of the three is not of this conformer's molecule.
    pub fn angle(&self, a: AtomId, vertex: AtomId, b: AtomId) -> Option<Angle> {
        angle(self.position(a), self.position(vertex), self.position(b))
    }

    /// The dihedral angle of four atoms in a row, as [`dihedral`] has it:
    /// how far `d` is turned from `a` about the line from `b` to `c`. The
    /// atoms need not be bonded.
    ///
    /// # Panics
    ///
    /// If any of the four is not of this conformer's molecule.
    pub fn dihedral(&self, a: AtomId, b: AtomId, c: AtomId, d: AtomId) -> Option<Angle> {
        let [a, b, c, d] = [a, b, c, d].map(|id| self.position(id));
        dihedral(a, b, c, d)
    }
}

impl Deref for Conformer<'_> {
    type Target = Positions;

    fn deref(&self) -> &Positions {
        self.positions
    }
}
