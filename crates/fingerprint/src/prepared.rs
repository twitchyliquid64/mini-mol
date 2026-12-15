//! A molecule that is ready for every generator.

use mm_core::{AtomId, AtomMap, BondId, BondMap, Molecule, UnknownHydrogens};
use mm_query::Target;

/// A molecule that is ready for every generator: the molecule with its
/// hydrogen atoms folded into hydrogen counts, the aromaticity of its
/// bonds, and the map back to the atoms and bonds of the molecule of the
/// caller.
///
/// RDKit removes the same hydrogen atoms when it reads a SMILES string, so
/// the fingerprint of a molecule with hydrogen atoms is the fingerprint of
/// the same molecule with hydrogen counts. The atoms and bonds of the bit
/// information ([`BitInfo`](crate::BitInfo)) are those of the molecule of
/// the caller.
///
/// The aromaticity is Hückel's rule of `mm-core`
/// ([`Aromaticity::default`](mm_core::Aromaticity::default)), not the model
/// of RDKit. The bits are therefore equal to those of RDKit only where the
/// two models agree.
#[derive(Debug, Clone)]
pub struct Prepared {
    molecule: Molecule,
    aromatic_bonds: BondMap<bool>,
    source_atoms: AtomMap<AtomId>,
    source_bonds: BondMap<BondId>,
}

impl Prepared {
    /// Prepares `molecule` for the generators.
    ///
    /// # Errors
    ///
    /// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an
    /// atom is not known.
    pub fn new(molecule: &Molecule) -> Result<Prepared, UnknownHydrogens> {
        let (folded, map) = molecule.fold_hydrogens()?.into_parts();
        let target = Target::new(&folded)?;
        let aromatic_bonds = BondMap::from_fn(&folded, |id| {
            let (a, b) = folded.bond(id).atoms();
            target.is_aromatic_bond(a, b)
        });
        let mut back: Vec<Option<AtomId>> = vec![None; folded.len()];
        map.iter()
            .filter_map(|(source, copy)| copy.map(|copy| (source, copy)))
            .for_each(|(source, copy)| back[copy.index()] = Some(source));
        let source_atoms = AtomMap::from_fn(&folded, |id| {
            back[id.index()].expect("each atom of the folded molecule comes from the source")
        });
        let source_bonds = BondMap::from_fn(&folded, |id| {
            let (a, b) = folded.bond(id).atoms();
            molecule
                .bond_between(source_atoms[a], source_atoms[b])
                .expect("each bond of the folded molecule is a bond of the source")
                .id()
        });
        Ok(Prepared {
            molecule: folded,
            aromatic_bonds,
            source_atoms,
            source_bonds,
        })
    }

    /// Returns the molecule without plain hydrogen atoms, on which the
    /// generators work.
    pub fn molecule(&self) -> &Molecule {
        &self.molecule
    }

    /// Returns a target for substructure search on
    /// [`molecule`](Self::molecule).
    pub(crate) fn target(&self) -> Target<'_> {
        Target::new(&self.molecule).expect("the folded molecule has known hydrogen counts")
    }

    /// Returns whether bond `id` of [`molecule`](Self::molecule) is
    /// aromatic.
    pub(crate) fn is_aromatic_bond(&self, id: BondId) -> bool {
        self.aromatic_bonds[id]
    }

    /// Returns the atom of the molecule of the caller that atom `id` of
    /// [`molecule`](Self::molecule) comes from.
    pub fn source_atom(&self, id: AtomId) -> AtomId {
        self.source_atoms[id]
    }

    /// Returns the bond of the molecule of the caller that bond `id` of
    /// [`molecule`](Self::molecule) comes from.
    pub fn source_bond(&self, id: BondId) -> BondId {
        self.source_bonds[id]
    }
}
