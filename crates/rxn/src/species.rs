//! One molecule of a reaction: [`Species`].

use mm_core::{AtomId, AtomMap, Molecule, UnknownHydrogens};
use mm_parse::smiles;
use thiserror::Error;

use crate::MapNumber;

/// One molecule of a reaction, with the atom map of each atom.
///
/// The atom maps are not part of the molecule. They are in an [`AtomMap`]
/// beside it. The hydrogen count of every atom is known.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Species {
    molecule: Molecule,
    maps: AtomMap<Option<MapNumber>>,
}

/// The reason that a [`Species`] could not be made.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum SpeciesError {
    #[error(transparent)]
    UnknownHydrogens(#[from] UnknownHydrogens),
    /// The atom maps are for a molecule with a different number of atoms.
    #[error("the molecule has {atoms} atoms, but there are {maps} atom maps")]
    WrongAtomCount { atoms: usize, maps: usize },
    #[error("two atoms of one molecule have the atom map {0}")]
    DuplicateMap(MapNumber),
}

impl Species {
    /// Makes a species from a molecule and the atom map of each atom.
    ///
    /// # Errors
    ///
    /// Returns a [`SpeciesError`] if the hydrogen count of an atom is not
    /// known, if `maps` does not have one value for each atom, or if two
    /// atoms have the same map number.
    pub fn new(
        molecule: Molecule,
        maps: AtomMap<Option<MapNumber>>,
    ) -> Result<Species, SpeciesError> {
        molecule.check_hydrogens()?;
        if maps.len() != molecule.len() {
            return Err(SpeciesError::WrongAtomCount {
                atoms: molecule.len(),
                maps: maps.len(),
            });
        }
        let mut numbers: Vec<MapNumber> = maps.values().iter().flatten().copied().collect();
        numbers.sort_unstable();
        match numbers.windows(2).find(|pair| pair[0] == pair[1]) {
            Some(pair) => Err(SpeciesError::DuplicateMap(pair[0])),
            None => Ok(Species { molecule, maps }),
        }
    }

    /// Makes a species with no atom maps.
    ///
    /// # Errors
    ///
    /// Returns [`UnknownHydrogens`] if the hydrogen count of an atom is not
    /// known.
    pub fn unmapped(molecule: Molecule) -> Result<Species, UnknownHydrogens> {
        molecule.check_hydrogens()?;
        let maps = AtomMap::new(&molecule, None);
        Ok(Species { molecule, maps })
    }

    /// Returns the molecule.
    pub fn molecule(&self) -> &Molecule {
        &self.molecule
    }

    /// Returns the molecule, and discards the atom maps.
    pub fn into_molecule(self) -> Molecule {
        self.molecule
    }

    /// Returns the atom map of each atom.
    pub fn maps(&self) -> &AtomMap<Option<MapNumber>> {
        &self.maps
    }

    /// Returns the atom map of `atom`.
    ///
    /// # Panics
    ///
    /// Panics if `atom` is not an atom of the molecule.
    pub fn map(&self, atom: AtomId) -> Option<MapNumber> {
        self.maps[atom]
    }

    /// Returns the atom with the atom map `map`.
    pub fn atom_with(&self, map: MapNumber) -> Option<AtomId> {
        self.maps
            .iter()
            .find_map(|(atom, &found)| (found == Some(map)).then_some(atom))
    }

    /// Returns the map numbers of the atoms, in the order of the atoms.
    pub fn map_numbers(&self) -> impl Iterator<Item = MapNumber> + '_ {
        self.maps.values().iter().flatten().copied()
    }

    /// Returns the canonical SMILES of the molecule, without atom maps.
    pub fn canonical_smiles(&self) -> String {
        smiles::write_canonical(&self.molecule).expect("a species has known hydrogen counts")
    }

    /// Returns the SMILES of the molecule with its atom maps, with the
    /// atoms in their stored order.
    pub fn to_smiles(&self) -> String {
        smiles::write_with_classes(&self.molecule, &self.classes())
    }

    /// Returns the SMILES of the canonical form of the molecule, with its
    /// atom maps.
    ///
    /// The order of the atoms does not depend on the atom maps. A plain
    /// explicit hydrogen atom becomes an implicit hydrogen, so its atom map
    /// is not written.
    pub fn to_canonical_smiles(&self) -> String {
        let canonical = self
            .molecule
            .canonical_form()
            .expect("a species has known hydrogen counts");
        let mut classes: AtomMap<Option<u32>> = AtomMap::new(canonical.molecule(), None);
        for (atom, map) in self.maps.iter() {
            if let (Some(new), Some(map)) = (canonical.map()[atom], map) {
                classes[new] = Some(map.get());
            }
        }
        smiles::write_with_classes(canonical.molecule(), &classes)
    }

    /// Returns the atom maps as the atom classes of a SMILES.
    fn classes(&self) -> AtomMap<Option<u32>> {
        self.maps
            .values()
            .iter()
            .map(|map| map.map(MapNumber::get))
            .collect()
    }
}
