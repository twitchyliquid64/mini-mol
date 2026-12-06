//! Several sets of positions of one molecule.

use thiserror::Error;

use crate::positions::Positions;

/// One or more [`Positions`] of the same molecule. Examples are the
/// models of an NMR structure and the frames of a simulation.
///
/// An ensemble is never empty, and all its frames have the same number
/// of atoms. Like [`Positions`], an ensemble holds no reference to the
/// molecule. To make a [`Conformer`](crate::Conformer), pass the
/// molecule and one frame to [`Conformer::new`](crate::Conformer::new).
#[derive(Debug, Clone, PartialEq)]
pub struct Ensemble {
    /// The frames. The vector is never empty, and all frames have the
    /// same number of atoms.
    frames: Vec<Positions>,
}

/// The error for two sets of positions that have different numbers of
/// atoms, and so cannot be of the same molecule.
///
/// [`Ensemble::push`], [`Positions::rmsd`] and
/// [`Positions::superposition_onto`] return it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
#[error("positions for {found} atoms added to an ensemble of positions for {expected}")]
pub struct DifferentMolecule {
    /// The number of atoms in the existing positions.
    pub expected: usize,
    /// The number of atoms in the positions that were added or compared.
    pub found: usize,
}

impl Ensemble {
    /// Makes an ensemble with one frame.
    pub fn new(first: Positions) -> Ensemble {
        Ensemble {
            frames: vec![first],
        }
    }

    /// Appends a frame after the existing frames.
    ///
    /// # Errors
    ///
    /// Returns [`DifferentMolecule`] if `positions` does not have the
    /// same number of atoms as the existing frames. The ensemble is then
    /// unchanged.
    pub fn push(&mut self, positions: Positions) -> Result<(), DifferentMolecule> {
        let expected = self.atoms();
        if positions.len() != expected {
            return Err(DifferentMolecule {
                expected,
                found: positions.len(),
            });
        }
        self.frames.push(positions);
        Ok(())
    }

    /// Returns the first frame. An ensemble always has one.
    pub fn first(&self) -> &Positions {
        &self.frames[0]
    }

    /// Returns all frames, in the order they were added. The slice is
    /// never empty.
    pub fn frames(&self) -> &[Positions] {
        &self.frames
    }

    /// Returns the number of atoms in each frame.
    pub fn atoms(&self) -> usize {
        self.first().len()
    }
}

impl From<Positions> for Ensemble {
    fn from(first: Positions) -> Ensemble {
        Ensemble::new(first)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Point3;

    fn positions(atoms: usize, z: f64) -> Positions {
        Positions::from_points((0..atoms).map(|i| Point3::new(i as f64, 0.0, z))).unwrap()
    }

    #[test]
    fn every_frame_places_the_same_atoms() {
        let mut ensemble = Ensemble::new(positions(3, 0.0));
        ensemble.push(positions(3, 1.0)).unwrap();
        assert_eq!(
            ensemble.push(positions(2, 2.0)),
            Err(DifferentMolecule {
                expected: 3,
                found: 2
            })
        );
        assert_eq!(ensemble.frames().len(), 2);
        assert_eq!(ensemble.atoms(), 3);
        assert_eq!(ensemble.first(), &positions(3, 0.0));
        assert_eq!(ensemble.frames()[1], positions(3, 1.0));
    }
}
