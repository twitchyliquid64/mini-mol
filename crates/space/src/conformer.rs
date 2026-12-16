//! Conformers: a molecule together with the positions of its atoms.

use std::ops::Deref;

use mm_core::{AtomId, Element, Molecule};
use thiserror::Error;

use crate::positions::{NotFinite, Positions};
use crate::stereo::{self, NotForThisMolecule, StereoMismatch};
use crate::{Angle, Rigid, angle, dihedral};

/// One conformation of a molecule: the molecule and the position of each
/// of its atoms.
///
/// A conformer borrows the molecule and the positions, so it is cheap to
/// make and to copy. Code that measures or draws a conformer receives
/// both parts together and cannot pair a molecule with the wrong
/// positions. [`Conformer::new`] succeeds only if the positions:
///
/// - have a **finite** position for **every atom** of the molecule
///   ([`Positions`] guarantees that each position is finite), and
/// - **agree with the stereochemistry of the molecule**: each
///   tetrahedral centre has the specified configuration, and each double
///   bond has the specified cis or trans geometry.
///
/// The molecule must also have **no wildcard atom**. Every atom of a
/// conformer has an element.
///
/// For example, a conformer of L-alanine cannot have the coordinates of
/// D-alanine, because `new` rejects them. If the molecule specifies no
/// stereochemistry, `new` makes no stereochemistry check. To record on a
/// molecule the stereochemistry of its coordinates, see
/// [`perceive_stereo`](crate::perceive_stereo).
///
/// The molecule and the positions are immutable, so these guarantees
/// hold for the lifetime of the conformer. To move a conformer, call
/// [`moved`](Self::moved). A rigid motion keeps both guarantees, so the
/// result is a valid conformer without a second check.
///
/// A conformer dereferences to its [`Positions`], so you can call their
/// methods directly: `conformer.position(id)`.
///
/// ```
/// use mm_core::Molecule;
/// use mm_space::{Conformer, Point3, Positions};
///
/// let water: Molecule = mm_parse::smiles::molecule("O").unwrap().into_molecule();
/// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
/// let conformer = Conformer::new(&water, &positions).unwrap();
/// assert_eq!(conformer.molecule().len(), 1);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Conformer<'a> {
    molecule: &'a Molecule,
    positions: &'a Positions,
}

/// The reason that positions do not make a valid conformer of a
/// molecule.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum ConformerError {
    #[error(transparent)]
    NotForThisMolecule(#[from] NotForThisMolecule),
    #[error(transparent)]
    Stereo(#[from] StereoMismatch),
    /// The molecule has a wildcard atom. A wildcard has no element, so it
    /// has no radius and no bond lengths. The value is the id of the
    /// first wildcard atom.
    #[error("atom {0} is a wildcard atom, and a conformer cannot have a wildcard atom")]
    Wildcard(AtomId),
}

impl<'a> Conformer<'a> {
    /// Makes a conformer of `molecule` with its atoms at `positions`.
    ///
    /// # Errors
    ///
    /// - Returns [`ConformerError::NotForThisMolecule`] if the number of
    ///   positions is not equal to the number of atoms.
    /// - Returns [`ConformerError::Wildcard`] if `molecule` has a wildcard
    ///   atom. The error gives the id of the first wildcard atom.
    /// - Returns [`ConformerError::Stereo`] if the coordinates do not
    ///   agree with the stereochemistry that `molecule` specifies. The
    ///   error lists each centre and double bond that disagrees.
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
        if let Some(wildcard) = molecule.atoms().find(|atom| atom.is_wildcard()) {
            return Err(ConformerError::Wildcard(wildcard.id()));
        }
        stereo::check(molecule, positions)?;
        Ok(Conformer {
            molecule,
            positions,
        })
    }

    /// Makes a conformer of the same molecule with its atoms at
    /// `positions`. Use this for positions that a minimisation or a
    /// simulation returns.
    ///
    /// # Errors
    ///
    /// Returns the errors of [`Conformer::new`].
    pub fn with_positions(
        &self,
        positions: &'a Positions,
    ) -> Result<Conformer<'a>, ConformerError> {
        Conformer::new(self.molecule, positions)
    }

    /// Returns the molecule of this conformer.
    pub fn molecule(&self) -> &'a Molecule {
        self.molecule
    }

    /// Returns the positions of the atoms, without the molecule.
    pub fn positions(&self) -> &'a Positions {
        self.positions
    }

    /// Returns the element of atom `atom`. A conformer has no wildcard
    /// atom, so each atom has an element.
    ///
    /// # Panics
    ///
    /// Panics if `atom` is out of range for the molecule of this
    /// conformer.
    pub fn element(&self, atom: AtomId) -> Element {
        self.molecule
            .atom(atom)
            .element()
            .expect("`Conformer::new` refuses a molecule with a wildcard atom")
    }

    /// Returns this conformer with `motion` applied to every atom.
    ///
    /// A rigid motion keeps every distance and every chirality, so the
    /// result is a valid conformer without a second check. Call
    /// [`Moved::conformer`] to get it. To orient a molecule so that a
    /// view along the z axis shows its largest projection, move it by
    /// its [`broadside`](Positions::broadside) motion.
    ///
    /// # Errors
    ///
    /// Returns [`NotFinite`] if a moved coordinate overflows `f64`.
    /// This occurs only for coordinates or translations near
    /// `f64::MAX`.
    ///
    /// # Examples
    ///
    /// ```
    /// use mm_space::{Angle, Conformer, Direction, Point3, Positions, Rigid};
    ///
    /// let alanine = mm_parse::smiles::molecule("C[C@H](N)C(=O)O").unwrap();
    /// let points = [
    ///     [-0.7, 1.3, 0.5], [0.0, 0.0, 0.0], [-0.9, -1.1, -0.3],
    ///     [1.3, -0.2, 0.7], [1.4, -0.9, 1.7], [2.3, 0.5, 0.2],
    /// ];
    /// let positions = Positions::from_points(points.map(Point3::from)).unwrap();
    /// let alanine = Conformer::new(&alanine, &positions).unwrap();
    ///
    /// let turn = Rigid::rotation(Direction::Y, Angle::from_degrees(100.0));
    /// let turned = alanine.moved(&turn).unwrap();
    /// // The result is still a valid conformer of L-alanine.
    /// let conformer: Conformer<'_> = turned.conformer();
    /// assert!((conformer.position(alanine.molecule().atoms().next().unwrap().id()).y - 1.3).abs() < 1e-12);
    /// ```
    pub fn moved(&self, motion: &Rigid) -> Result<Moved<'a>, NotFinite> {
        Ok(Moved {
            molecule: self.molecule,
            positions: self.positions.moved(motion)?,
        })
    }

    /// Returns the distance between atoms `a` and `b`, in ångströms.
    ///
    /// # Panics
    ///
    /// Panics if either id is out of range for this conformer's
    /// molecule.
    pub fn distance(&self, a: AtomId, b: AtomId) -> f64 {
        self.position(a).distance(self.position(b))
    }

    /// Returns the angle at atom `vertex` between atoms `a` and `b`, as
    /// [`angle`] defines it. The atoms need not be bonded.
    ///
    /// Returns `None` if `a` or `b` has the same position as `vertex`.
    ///
    /// # Panics
    ///
    /// Panics if any of the three ids is out of range for this
    /// conformer's molecule.
    pub fn angle(&self, a: AtomId, vertex: AtomId, b: AtomId) -> Option<Angle> {
        angle(self.position(a), self.position(vertex), self.position(b))
    }

    /// Returns the dihedral angle of the atom sequence `a`, `b`, `c`,
    /// `d`, as [`dihedral`] defines it. This is the rotation of `d` from
    /// `a` about the axis from `b` to `c`. The atoms need not be bonded.
    ///
    /// Returns `None` if `a`, `b` and `c` are collinear, or `b`, `c` and
    /// `d` are.
    ///
    /// # Panics
    ///
    /// Panics if any of the four ids is out of range for this
    /// conformer's molecule.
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

/// A moved conformer: the molecule and the new positions of its atoms.
/// This is the return type of [`Conformer::moved`].
///
/// A [`Conformer`] borrows its positions, so this type owns the new
/// positions. Call [`conformer`](Self::conformer) to measure or draw the
/// result. Like a conformer, this type dereferences to its
/// [`Positions`].
#[derive(Debug, Clone, PartialEq)]
pub struct Moved<'a> {
    molecule: &'a Molecule,
    positions: Positions,
}

impl<'a> Moved<'a> {
    /// Returns the moved conformer.
    ///
    /// This cannot fail, because a rigid motion of a valid conformer is
    /// a valid conformer.
    pub fn conformer(&self) -> Conformer<'_> {
        Conformer {
            molecule: self.molecule,
            positions: &self.positions,
        }
    }

    /// Returns the molecule of this conformer.
    pub fn molecule(&self) -> &'a Molecule {
        self.molecule
    }

    /// Returns the new positions of the atoms, without the molecule.
    pub fn positions(&self) -> &Positions {
        &self.positions
    }

    /// Consumes this value and returns the new positions.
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
