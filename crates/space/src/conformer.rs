//! A molecule in a shape: the molecule and where its atoms are.

use std::ops::Deref;

use mm_core::{AtomId, Molecule};
use thiserror::Error;

use crate::positions::{NotFinite, Positions};
use crate::stereo::{self, NotForThisMolecule, StereoMismatch};
use crate::{Angle, Rigid, angle, dihedral};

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
/// To move a conformer, ask it for itself [moved](Self::moved): a rigid
/// motion keeps everything checked here, so what comes back is known to
/// be a conformer still.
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

    /// The molecule in the same shape somewhere else: every atom moved
    /// by `motion`.
    ///
    /// A rigid motion keeps every distance and every hand, so the
    /// result needs no checking to be a conformer: ask it for
    /// [one](Moved::conformer). To show a molecule from where most of
    /// it can be seen, move it by its
    /// [`broadside`](Positions::broadside).
    ///
    /// Fails only if an atom lands somewhere not finite, which takes
    /// coordinates or a shift near the largest number an `f64` holds.
    ///
    /// ```
    /// use mm_space::{Angle, Conformer, Direction, Point3, Positions, Rigid};
    ///
    /// let alanine = mm_parse::smiles::parse("C[C@H](N)C(=O)O").unwrap().into_molecule();
    /// let points = [
    ///     [-0.7, 1.3, 0.5], [0.0, 0.0, 0.0], [-0.9, -1.1, -0.3],
    ///     [1.3, -0.2, 0.7], [1.4, -0.9, 1.7], [2.3, 0.5, 0.2],
    /// ];
    /// let positions = Positions::from_points(points.map(Point3::from)).unwrap();
    /// let alanine = Conformer::new(&alanine, &positions).unwrap();
    ///
    /// let turn = Rigid::rotation(Direction::Y, Angle::from_degrees(100.0));
    /// let turned = alanine.moved(&turn).unwrap();
    /// // Still L-alanine, with nothing to check and nothing to unwrap.
    /// let conformer: Conformer<'_> = turned.conformer();
    /// assert!((conformer.position(alanine.molecule().atoms().next().unwrap().id()).y - 1.3).abs() < 1e-12);
    /// ```
    pub fn moved(&self, motion: &Rigid) -> Result<Moved<'a>, NotFinite> {
        Ok(Moved {
            molecule: self.molecule,
            positions: self.positions.moved(motion)?,
        })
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

/// A conformer moved: the molecule, and its atoms in their new places.
/// What [`Conformer::moved`] gives.
///
/// A [`Conformer`] borrows its positions, and the new ones need
/// somewhere to live: here. Ask for the [conformer](Self::conformer) to
/// measure or draw it. The positions read straight through, as a
/// conformer's do.
#[derive(Debug, Clone, PartialEq)]
pub struct Moved<'a> {
    molecule: &'a Molecule,
    positions: Positions,
}

impl<'a> Moved<'a> {
    /// The molecule where it now is. This cannot fail: the motion was
    /// rigid, and what it moved was a conformer.
    pub fn conformer(&self) -> Conformer<'_> {
        Conformer {
            molecule: self.molecule,
            positions: &self.positions,
        }
    }

    /// The molecule this is a shape of.
    pub fn molecule(&self) -> &'a Molecule {
        self.molecule
    }

    /// Where the atoms now are, without the molecule.
    pub fn positions(&self) -> &Positions {
        &self.positions
    }

    /// Where the atoms now are, to keep.
    pub fn into_positions(self) -> Positions {
        self.positions
    }
}

impl Deref for Moved<'_> {
    type Target = Positions;

    fn deref(&self) -> &Positions {
        &self.positions
    }
}
