//! The shared function that makes a fingerprint from the codes of the
//! environments, as `getFingerprintHelper` in RDKit's
//! `FingerprintGenerator.cpp`.
//!
//! Each kind of fingerprint only makes a list of [`Feature`]s. The
//! functions of this module take the code of each feature modulo the size,
//! add the extra bits of each feature, and apply the count simulation. The
//! folding is therefore the same for every kind.

use std::collections::BTreeMap;

use mm_core::{AtomId, BondId, Molecule};
use mm_similarity::{BitFingerprint, CountFingerprint};

use crate::random::Twister;
use crate::{FingerprintError, Prepared};

/// One environment of a molecule and its code.
#[derive(Debug, Clone)]
pub(crate) struct Feature {
    /// The code of the environment. A folded result takes it modulo the
    /// size.
    pub(crate) code: u64,
    /// The atoms and bonds of the environment, as ids of the prepared
    /// molecule.
    pub(crate) origin: Origin,
}

/// The atoms and bonds of an environment, as ids of the prepared molecule.
#[derive(Debug, Clone)]
pub(crate) enum Origin {
    /// A Morgan environment: a centre, a radius and the bonds within the
    /// radius.
    Morgan {
        centre: AtomId,
        radius: u32,
        bonds: Vec<BondId>,
    },
    /// An atom pair and the topological distance between the two atoms.
    AtomPair {
        first: AtomId,
        second: AtomId,
        distance: u32,
    },
    /// A path of atoms, as a topological torsion.
    Torsion { atoms: Vec<AtomId> },
    /// The bonds of a path or of a branched subgraph.
    Path { bonds: Vec<BondId> },
}

/// An environment of the bit information, with the atoms and bonds of the
/// molecule of the caller.
///
/// A new kind of fingerprint can add a variant, so a `match` needs a
/// wildcard arm.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum Environment {
    /// A Morgan environment: the atoms and bonds within `radius` bonds of
    /// `centre`. `atoms` includes the centre. RDKit's bit information has
    /// the centre and the radius.
    Morgan {
        /// The central atom.
        centre: AtomId,
        /// The radius, in bonds.
        radius: u32,
        /// The atoms of the environment, in increasing order.
        atoms: Vec<AtomId>,
        /// The bonds of the environment, in increasing order.
        bonds: Vec<BondId>,
    },
    /// An atom pair and the topological distance between the two atoms.
    AtomPair {
        /// The first atom.
        first: AtomId,
        /// The second atom.
        second: AtomId,
        /// The number of bonds of the shortest path between the atoms.
        distance: u32,
    },
    /// The atoms of a topological torsion, in the order of the path.
    Torsion {
        /// The atoms of the path.
        atoms: Vec<AtomId>,
    },
    /// The bonds of a path or of a branched subgraph of the RDKit path
    /// fingerprint.
    Path {
        /// The bonds, in increasing order.
        bonds: Vec<BondId>,
    },
}

impl Environment {
    /// Returns the atoms of the environment in `molecule`, the molecule of
    /// the caller, in increasing order. The atoms of a path are the atoms
    /// of its bonds.
    ///
    /// # Panics
    ///
    /// Panics if a bond of a path is not in `molecule`, which is the case
    /// only for an environment of a different molecule.
    pub fn atoms(&self, molecule: &Molecule) -> Vec<AtomId> {
        let mut atoms = match self {
            Environment::Morgan { atoms, .. } | Environment::Torsion { atoms } => atoms.clone(),
            Environment::AtomPair { first, second, .. } => vec![*first, *second],
            Environment::Path { bonds } => bonds
                .iter()
                .flat_map(|&id| {
                    let (a, b) = molecule.bond(id).atoms();
                    [a, b]
                })
                .collect(),
        };
        atoms.sort_unstable();
        atoms.dedup();
        atoms
    }

    /// Returns the environment of `origin` with the ids of the molecule of
    /// the caller.
    fn from_origin(origin: &Origin, prepared: &Prepared) -> Environment {
        let atom = |id: AtomId| prepared.source_atom(id);
        let sorted_bonds = |bonds: &[BondId]| {
            let mut bonds: Vec<_> = bonds.iter().map(|&id| prepared.source_bond(id)).collect();
            bonds.sort_unstable();
            bonds
        };
        match origin {
            Origin::Morgan {
                centre,
                radius,
                bonds,
            } => {
                let molecule = prepared.molecule();
                let mut atoms: Vec<_> = bonds
                    .iter()
                    .flat_map(|&id| {
                        let (a, b) = molecule.bond(id).atoms();
                        [atom(a), atom(b)]
                    })
                    .chain([atom(*centre)])
                    .collect();
                atoms.sort_unstable();
                atoms.dedup();
                Environment::Morgan {
                    centre: atom(*centre),
                    radius: *radius,
                    atoms,
                    bonds: sorted_bonds(bonds),
                }
            }
            Origin::AtomPair {
                first,
                second,
                distance,
            } => Environment::AtomPair {
                first: atom(*first),
                second: atom(*second),
                distance: *distance,
            },
            Origin::Torsion { atoms } => Environment::Torsion {
                atoms: atoms.iter().map(|&id| atom(id)).collect(),
            },
            Origin::Path { bonds } => Environment::Path {
                bonds: sorted_bonds(bonds),
            },
        }
    }
}

/// The environments that set each bit of a fingerprint, from `explain`.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct BitInfo {
    bits: BTreeMap<u32, Vec<Environment>>,
}

impl BitInfo {
    /// Returns the environments that set `bit`, in the order in which the
    /// generator made them. A bit that is not set has none.
    pub fn get(&self, bit: u32) -> &[Environment] {
        self.bits.get(&bit).map_or(&[], Vec::as_slice)
    }

    /// Returns each bit that is set with its environments, in increasing
    /// order of bit.
    pub fn iter(&self) -> impl Iterator<Item = (u32, &[Environment])> {
        self.bits
            .iter()
            .map(|(&bit, environments)| (bit, environments.as_slice()))
    }
}

/// The bounds of the count simulation, as `countBounds` of RDKit.
///
/// With count simulation, each code has one bit for each bound. The bit of
/// a bound is set if the code occurs at least that number of times. The
/// codes are taken modulo the size divided by the number of bounds.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CountBounds(Vec<u32>);

impl CountBounds {
    /// Returns the bounds `bounds`.
    ///
    /// # Errors
    ///
    /// Returns [`FingerprintError::NoCountBounds`] if `bounds` is empty.
    pub fn new(bounds: Vec<u32>) -> Result<CountBounds, FingerprintError> {
        if bounds.is_empty() {
            return Err(FingerprintError::NoCountBounds);
        }
        Ok(CountBounds(bounds))
    }

    /// Returns the bounds.
    pub fn bounds(&self) -> &[u32] {
        &self.0
    }
}

/// The bounds of RDKit: 1, 2, 4 and 8.
impl Default for CountBounds {
    fn default() -> CountBounds {
        CountBounds(vec![1, 2, 4, 8])
    }
}

/// How the shared function makes a result from the features: the size, the
/// number of bits for each feature and the count simulation.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Folding {
    pub(crate) size: u32,
    pub(crate) bits_per_feature: u32,
    pub(crate) count_simulation: Option<CountBounds>,
}

impl Folding {
    /// Checks the options, as RDKit does before it makes a fingerprint.
    ///
    /// # Errors
    ///
    /// Returns [`FingerprintError::ZeroSize`] if the size is 0,
    /// [`FingerprintError::ZeroBitsPerFeature`] if the number of bits for
    /// each feature is 0, and [`FingerprintError::CountBoundsSize`] if the
    /// number of count bounds is not less than the size.
    pub(crate) fn check(&self) -> Result<(), FingerprintError> {
        if self.size == 0 {
            return Err(FingerprintError::ZeroSize);
        }
        if self.bits_per_feature == 0 {
            return Err(FingerprintError::ZeroBitsPerFeature);
        }
        match &self.count_simulation {
            Some(bounds) if bounds.0.len() >= self.size as usize => {
                Err(FingerprintError::CountBoundsSize {
                    bounds: bounds.0.len(),
                    size: self.size,
                })
            }
            _ => Ok(()),
        }
    }

    /// Returns the sparse counts: the code of each feature, not folded,
    /// with the extra bits of each feature.
    pub(crate) fn sparse_counts(&self, features: &[Feature]) -> CountFingerprint {
        CountFingerprint::sparse(
            features
                .iter()
                .flat_map(|feature| self.ids(feature.code, None))
                .map(|id| (id, 1)),
        )
    }

    /// Returns the counts folded to the size, with no count simulation.
    pub(crate) fn counts(&self, features: &[Feature]) -> CountFingerprint {
        let size = u64::from(self.size);
        CountFingerprint::folded(
            self.size,
            features
                .iter()
                .flat_map(|feature| self.ids(feature.code, Some(size)))
                .map(|id| (id, 1)),
        )
        .expect("each id is less than the size")
    }

    /// Returns the bits, with the count simulation if it is on, and for
    /// each bit the features that set it.
    pub(crate) fn bits<'f>(
        &self,
        features: &'f [Feature],
    ) -> (BitFingerprint, BTreeMap<u32, Vec<&'f Feature>>) {
        let bounds = self.count_simulation.as_ref().map(CountBounds::bounds);
        let modulus = u64::from(self.size / bounds.map_or(1, |b| b.len() as u32));
        let mut counts: BTreeMap<u64, Vec<&Feature>> = BTreeMap::new();
        features.iter().for_each(|feature| {
            self.ids(feature.code, Some(modulus))
                .for_each(|id| counts.entry(id).or_default().push(feature));
        });
        let bit = |id: u64| u32::try_from(id).expect("an id is less than the size");
        let set: BTreeMap<u32, Vec<&Feature>> = match bounds {
            None => counts.into_iter().map(|(id, f)| (bit(id), f)).collect(),
            Some(bounds) => counts
                .into_iter()
                .flat_map(|(id, f)| {
                    let n = bounds.len() as u64;
                    bounds
                        .iter()
                        .zip(0..)
                        .filter(|&(&bound, _)| f.len() >= bound as usize)
                        .map(|(_, i)| (bit(id * n + i), f.clone()))
                        .collect::<Vec<_>>()
                })
                .collect(),
        };
        let fingerprint = BitFingerprint::from_bits(self.size, set.keys().copied())
            .expect("each bit is less than the size");
        (fingerprint, set)
    }

    /// Returns the bits and the bit information.
    pub(crate) fn explain(
        &self,
        features: &[Feature],
        prepared: &Prepared,
    ) -> (BitFingerprint, BitInfo) {
        let (fingerprint, set) = self.bits(features);
        let bits = set
            .into_iter()
            .map(|(bit, features)| {
                let environments = features
                    .iter()
                    .map(|feature| Environment::from_origin(&feature.origin, prepared))
                    .collect();
                (bit, environments)
            })
            .collect();
        (fingerprint, BitInfo { bits })
    }

    /// Returns the ids of the bits of one feature: the code, then the extra
    /// bits from the random source seeded with the code. Each id is taken
    /// modulo `modulus` if it is given.
    fn ids(&self, code: u64, modulus: Option<u64>) -> impl Iterator<Item = u64> {
        let reduce = move |id: u64| modulus.map_or(id, |m| id % m);
        // RDKit seeds the twister with the code converted to 32 bits.
        let mut twister = (self.bits_per_feature > 1).then(|| Twister::new(code as u32));
        std::iter::once(reduce(code)).chain((1..self.bits_per_feature).map(move |_| {
            let twister = twister.as_mut().expect("the twister exists for extra bits");
            reduce(u64::from(twister.next_uniform()))
        }))
    }
}
