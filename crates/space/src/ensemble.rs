//! Several shapes of one molecule.

use thiserror::Error;

use crate::positions::Positions;

/// One or more [`Positions`] of the same molecule: the models of an NMR
/// structure, the frames of a simulation.
///
/// There is always a first, and all place the same number of atoms. Like
/// the positions in it, an ensemble does not hold the molecule: make a
/// [`Conformer`](crate::Conformer) of any one of them with it.
#[derive(Debug, Clone, PartialEq)]
pub struct Ensemble {
    /// Never empty, and all of one length.
    frames: Vec<Positions>,
}

/// Positions were added to an ensemble whose others place a different
/// number of atoms, so they cannot be of the same molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
#[error("positions for {found} atoms added to an ensemble of positions for {expected}")]
pub struct DifferentMolecule {
    /// How many atoms the ensemble's positions place.
    pub expected: usize,
    /// How many the ones added do.
    pub found: usize,
}

impl Ensemble {
    /// An ensemble of one.
    pub fn new(first: Positions) -> Ensemble {
        Ensemble {
            frames: vec![first],
        }
    }

    /// Adds another, after those already there.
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

    /// The first, which there always is.
    pub fn first(&self) -> &Positions {
        &self.frames[0]
    }

    /// All of them, in the order added. Never empty.
    pub fn frames(&self) -> &[Positions] {
        &self.frames
    }

    /// How many atoms each places.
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
