//! The RDKit path fingerprint, as RDKit's `GetRDKitFPGenerator`.
//!
//! The port follows `RDKitFPGenerator.cpp` and `generateBondHashes` in
//! `FingerprintUtil.cpp` of RDKit 2026.09.3. The paths and subgraphs come
//! from [`subgraphs`](crate::subgraphs).

use mm_core::{BondId, BondOrder, Molecule};

use crate::result::{Feature, Folding, Origin};
use crate::subgraphs::{Hydrogens, bond_paths, subgraphs};
use crate::{CountBounds, FingerprintError, Prepared, hash};

/// The bond hash of an aromatic bond: `Bond::AROMATIC` of RDKit.
const AROMATIC: u32 = 12;

/// The options of a [`Paths`] generator. The default is the default of
/// RDKit's `GetRDKitFPGenerator`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PathOptions {
    /// The smallest number of bonds of a path. At least 1.
    pub min_bonds: u32,
    /// The largest number of bonds of a path.
    pub max_bonds: u32,
    /// Whether the features are all connected subgraphs (true), or only
    /// linear paths (false).
    pub branched: bool,
    /// Whether the bond hashes include the bond order. If false, every
    /// bond has the same hash.
    pub bond_order: bool,
    /// The number of bits of a folded result.
    pub size: u32,
    /// The number of bits that each feature sets.
    pub bits_per_feature: u32,
    /// The count simulation of the bit result, or `None` for no count
    /// simulation.
    pub count_simulation: Option<CountBounds>,
}

impl Default for PathOptions {
    fn default() -> PathOptions {
        PathOptions {
            min_bonds: 1,
            max_bonds: 7,
            branched: true,
            bond_order: true,
            size: 2048,
            bits_per_feature: 2,
            count_simulation: None,
        }
    }
}

/// An RDKit path fingerprint generator: each feature is a path or a
/// branched subgraph of bonds.
///
/// ```
/// use mm_fingerprint::{PathOptions, Paths, Prepared};
///
/// let molecule = mm_parse::smiles::parse("CCO").unwrap().into_molecule();
/// let paths = Paths::new(PathOptions::default()).unwrap();
/// let bits = paths.bits(&Prepared::new(&molecule).unwrap());
/// // RDKit gives the same bits.
/// assert_eq!(bits.to_bit_list(), "562,1183,1308,1339,1728,1772");
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Paths {
    options: PathOptions,
    folding: Folding,
}

impl Paths {
    /// Returns a generator with `options`.
    ///
    /// # Errors
    ///
    /// Returns [`FingerprintError::PathLengths`] if the smallest number of
    /// bonds is 0 or larger than the largest, and the errors of
    /// [`Morgan::new`](crate::Morgan::new) for the size, the bits for each
    /// feature and the count simulation.
    pub fn new(options: PathOptions) -> Result<Paths, FingerprintError> {
        if options.min_bonds == 0 || options.min_bonds > options.max_bonds {
            return Err(FingerprintError::PathLengths {
                min: options.min_bonds,
                max: options.max_bonds,
            });
        }
        let folding = Folding {
            size: options.size,
            bits_per_feature: options.bits_per_feature,
            count_simulation: options.count_simulation.clone(),
        };
        folding.check()?;
        Ok(Paths { options, folding })
    }

    /// Returns the options.
    pub fn options(&self) -> &PathOptions {
        &self.options
    }

    /// Returns the paths or subgraphs and their codes. The code is the same
    /// for a sparse and a folded result.
    fn features(&self, prepared: &Prepared, _hashed: bool) -> Vec<Feature> {
        let molecule = prepared.molecule();
        let (min, max) = (
            self.options.min_bonds as usize,
            self.options.max_bonds as usize,
        );
        let found = if self.options.branched {
            subgraphs(molecule, min, max)
        } else {
            bond_paths(molecule, min, max, Hydrogens::Included)
        };
        // The atom invariant of RDKit's `RDKitFPAtomInvGenerator`.
        let invariants: Vec<u32> = molecule
            .atoms()
            .map(|atom| {
                let aromatic = atom
                    .bonds()
                    .any(|(bond, _)| prepared.is_aromatic_bond(bond.id()));
                (u32::from(atom.element.atomic_number()) % 128) << 1 | u32::from(aromatic)
            })
            .collect();
        found
            .into_iter()
            .map(|bonds| Feature {
                code: u64::from(self.code(prepared, &invariants, &bonds)),
                origin: Origin::Path { bonds },
            })
            .collect()
    }

    /// Returns the code of a path or subgraph, as RDKit's
    /// `generateBondHashes` and the hash of the sorted bond hashes.
    fn code(&self, prepared: &Prepared, invariants: &[u32], bonds: &[BondId]) -> u32 {
        let molecule: &Molecule = prepared.molecule();
        let ends: Vec<_> = bonds.iter().map(|&id| molecule.bond(id).atoms()).collect();
        // The number of bonds of the subgraph at each atom.
        let degree = |atom| {
            ends.iter()
                .filter(|&&(a, b)| a == atom || b == atom)
                .count() as u32
        };
        let mut hashes: Vec<u32> = bonds
            .iter()
            .zip(&ends)
            .map(|(&id, &(a, b))| {
                // The number of other bonds of the subgraph that share an
                // atom with this bond.
                let neighbours = ends
                    .iter()
                    .filter(|&&(c, d)| (c, d) != (a, b) && (c == a || c == b || d == a || d == b))
                    .count() as u32;
                let mut first = (invariants[a.index()], degree(a));
                let mut second = (invariants[b.index()], degree(b));
                if first < second {
                    std::mem::swap(&mut first, &mut second);
                }
                let bond_hash = if !self.options.bond_order {
                    1
                } else if prepared.is_aromatic_bond(id) {
                    AROMATIC
                } else {
                    match molecule.bond(id).order() {
                        BondOrder::Single => 1,
                        BondOrder::Double => 2,
                        BondOrder::Triple => 3,
                    }
                };
                let mut code = neighbours;
                [bond_hash, first.0, first.1, second.0, second.1]
                    .into_iter()
                    .for_each(|value| hash::combine(&mut code, value));
                code
            })
            .collect();
        if hashes.len() == 1 {
            return hashes[0];
        }
        hashes.sort_unstable();
        // The number of atoms tells C1CC1 from CC(C)C.
        let mut atoms: Vec<_> = ends.iter().flat_map(|&(a, b)| [a, b]).collect();
        atoms.sort_unstable();
        atoms.dedup();
        hashes.push(atoms.len() as u32);
        hash::sequence(hashes)
    }
}

crate::generator::impl_generator!(Paths);

#[cfg(test)]
mod tests {
    use super::*;

    fn prepared(smiles: &str) -> Prepared {
        Prepared::new(&mm_parse::smiles::parse(smiles).unwrap().into_molecule()).unwrap()
    }

    #[test]
    fn the_path_lengths_must_be_in_order_and_at_least_1() {
        let options = |min_bonds, max_bonds| PathOptions {
            min_bonds,
            max_bonds,
            ..PathOptions::default()
        };
        assert!(Paths::new(options(1, 1)).is_ok());
        assert_eq!(
            Paths::new(options(0, 7)),
            Err(FingerprintError::PathLengths { min: 0, max: 7 })
        );
        assert_eq!(
            Paths::new(options(3, 2)),
            Err(FingerprintError::PathLengths { min: 3, max: 2 })
        );
    }

    #[test]
    fn the_atom_count_tells_a_ring_from_a_branch() {
        // Both molecules have 3 bonds, and each bond shares an atom with
        // the 2 others. Only the number of atoms differs.
        let generator = Paths::new(PathOptions {
            min_bonds: 3,
            max_bonds: 3,
            bits_per_feature: 1,
            ..PathOptions::default()
        })
        .unwrap();
        let ring = generator.sparse_counts(&prepared("C1CC1"));
        let branch = generator.sparse_counts(&prepared("CC(C)C"));
        assert_eq!((ring.total(), branch.total()), (1, 1));
        assert_ne!(ring.iter().next(), branch.iter().next());
    }
}
