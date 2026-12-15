//! Atom pairs and topological torsions, as RDKit's `GetAtomPairGenerator`
//! and `GetTopologicalTorsionGenerator`.
//!
//! The port follows `AtomPairGenerator.cpp`,
//! `TopologicalTorsionGenerator.cpp` and `getAtomCode` in
//! `FingerprintUtil.cpp` of RDKit 2026.09.3. The paths of the torsions
//! follow `findAllPathsOfLengthsMtoN` in `Subgraphs.cpp`.

use std::collections::{HashSet, VecDeque};

use mm_algo::{CentreLabel, cip_labels};
use mm_core::{AtomId, AtomRef, BondOrder, Element, Hybridisation, Molecule};

use crate::result::{Feature, Folding, Origin};
use crate::{CountBounds, FingerprintError, Prepared, hash};

/// The number of bits of the branch count in an atom code.
const BRANCH_BITS: u32 = 3;
/// The largest branch count plus one: a count is taken modulo this value.
const MAX_BRANCHES: u32 = (1 << BRANCH_BITS) - 1;
/// The number of bits of the π electron count in an atom code.
const PI_BITS: u32 = 2;
/// The largest π electron count plus one: a count is taken modulo this
/// value.
const MAX_PI: u32 = (1 << PI_BITS) - 1;
/// The number of bits of the element type in an atom code.
const TYPE_BITS: u32 = 4;
/// The number of bits of an atom code with no chirality.
const CODE_SIZE: u32 = TYPE_BITS + PI_BITS + BRANCH_BITS;
/// The number of bits of the chirality in an atom code.
const CHIRAL_BITS: u32 = 2;
/// The number of bits of the distance in an atom pair code.
const PATH_BITS: u32 = 5;
/// The largest distance of an atom pair plus one.
const MAX_PATH: u32 = (1 << PATH_BITS) - 1;

/// The atomic numbers of the element types of an atom code, from
/// `atomNumberTypes` in RDKit's `FingerprintUtil.h`. An element that is not
/// in the table has the last type.
const TYPES: [u8; 15] = [5, 6, 7, 8, 9, 14, 15, 16, 17, 33, 34, 35, 51, 52, 53];

/// Returns the number of π electrons of an atom, as RDKit's
/// `numPiElectrons`: 1 for an aromatic atom, 0 for an sp³ atom, and
/// otherwise the sum of the bond orders minus the number of bonds.
pub(crate) fn pi_electrons(prepared: &Prepared, atom: AtomRef<'_>) -> u32 {
    let aromatic = atom
        .bonds()
        .any(|(bond, _)| prepared.is_aromatic_bond(bond.id()));
    if aromatic {
        1
    } else if atom.hybridisation() == Some(Hybridisation::Sp3) {
        0
    } else {
        atom.bonds()
            .map(|(bond, _)| match bond.order() {
                BondOrder::Single => 0,
                BondOrder::Double => 1,
                BondOrder::Triple => 2,
            })
            .sum()
    }
}

/// Returns the atom code of each atom, as RDKit's `getAtomCode` with no
/// branch subtraction: the branch count, the π electron count and the
/// element type, and with chirality the R or S label.
pub fn atom_codes(prepared: &Prepared, chirality: bool) -> Vec<u32> {
    let molecule = prepared.molecule();
    let labels = chirality
        .then(|| cip_labels(molecule).expect("the prepared molecule has known hydrogen counts"));
    molecule
        .atoms()
        .map(|atom| {
            let branches = atom.degree() as u32 % MAX_BRANCHES;
            let pi = pi_electrons(prepared, atom) % MAX_PI;
            let number = atom.element.atomic_number();
            let index = TYPES
                .iter()
                .position(|&t| t >= number)
                .filter(|&i| TYPES[i] == number)
                .unwrap_or(TYPES.len()) as u32;
            let chiral = match labels.as_ref().and_then(|l| l.centre(atom.id())) {
                Some(CentreLabel::R) => 1,
                Some(CentreLabel::S) => 2,
                _ => 0,
            };
            branches | pi << BRANCH_BITS | index << (BRANCH_BITS + PI_BITS) | chiral << CODE_SIZE
        })
        .collect()
}

/// Returns the number of bonds of the shortest path from `from` to each
/// atom, or `None` for an atom in another fragment.
fn distances(molecule: &Molecule, from: AtomId) -> Vec<Option<u32>> {
    let mut result = vec![None; molecule.len()];
    result[from.index()] = Some(0);
    let mut queue = VecDeque::from([from]);
    while let Some(atom) = queue.pop_front() {
        let next = result[atom.index()].map(|d| d + 1);
        molecule.atom(atom).neighbours().for_each(|neighbour| {
            if result[neighbour.id().index()].is_none() {
                result[neighbour.id().index()] = next;
                queue.push_back(neighbour.id());
            }
        });
    }
    result
}

/// The options of an atom pair fingerprint.
///
/// The default is the default of RDKit's `GetAtomPairGenerator`: distances
/// 1 to 30, 2048 bits, count simulation with the bounds 1, 2, 4 and 8, and
/// no chirality.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AtomPairOptions {
    /// The smallest distance of a pair, in bonds.
    pub min_distance: u32,
    /// The largest distance of a pair, in bonds. At most 30.
    pub max_distance: u32,
    /// The number of bits of a folded result.
    pub size: u32,
    /// Whether the atom codes include the R or S label of each
    /// stereocentre.
    pub chirality: bool,
    /// The count simulation of the bit result, or `None` for no count
    /// simulation.
    pub count_simulation: Option<CountBounds>,
}

impl Default for AtomPairOptions {
    fn default() -> AtomPairOptions {
        AtomPairOptions {
            min_distance: 1,
            max_distance: MAX_PATH - 1,
            size: 2048,
            chirality: false,
            count_simulation: Some(CountBounds::default()),
        }
    }
}

/// An atom pair fingerprint generator.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AtomPairs {
    options: AtomPairOptions,
    folding: Folding,
}

impl AtomPairs {
    /// Returns a generator with `options`.
    ///
    /// # Errors
    ///
    /// Returns [`FingerprintError::Distances`] if the smallest distance is
    /// larger than the largest, or the largest is more than 30, and the
    /// errors of [`Morgan::new`](crate::Morgan::new) for the size and the
    /// count simulation.
    pub fn new(options: AtomPairOptions) -> Result<AtomPairs, FingerprintError> {
        if options.min_distance > options.max_distance || options.max_distance >= MAX_PATH {
            return Err(FingerprintError::Distances {
                min: options.min_distance,
                max: options.max_distance,
            });
        }
        let folding = Folding {
            size: options.size,
            bits_per_feature: 1,
            count_simulation: options.count_simulation.clone(),
        };
        folding.check()?;
        Ok(AtomPairs { options, folding })
    }

    /// Returns the options.
    pub fn options(&self) -> &AtomPairOptions {
        &self.options
    }

    /// Returns the pairs and their codes. A sparse result has the packed
    /// code of RDKit's `getAtomPairCode`, and a folded result has the hash.
    fn features(&self, prepared: &Prepared, hashed: bool) -> Vec<Feature> {
        let molecule = prepared.molecule();
        let chirality = self.options.chirality;
        let codes = atom_codes(prepared, chirality);
        let extra = if chirality { CHIRAL_BITS } else { 0 };
        let limit = (1u32 << (CODE_SIZE + extra)) - 1;
        molecule
            .atoms()
            .flat_map(|first| {
                let distances = distances(molecule, first.id());
                let codes = &codes;
                molecule
                    .atoms()
                    .skip(first.id().index() + 1)
                    .filter_map(move |second| {
                        let distance = distances[second.id().index()]?;
                        if distance < self.options.min_distance
                            || distance > self.options.max_distance
                        {
                            return None;
                        }
                        let a = codes[first.id().index()] % limit;
                        let b = codes[second.id().index()] % limit;
                        let (low, high) = (a.min(b), a.max(b));
                        let code = if hashed {
                            hash::sequence([low, distance, high])
                        } else {
                            distance | low << PATH_BITS | high << (PATH_BITS + CODE_SIZE + extra)
                        };
                        Some(Feature {
                            code: u64::from(code),
                            origin: Origin::AtomPair {
                                first: first.id(),
                                second: second.id(),
                                distance,
                            },
                        })
                    })
            })
            .collect()
    }
}

crate::generator::impl_generator!(AtomPairs);

/// The options of a topological torsion fingerprint.
///
/// The default is the default of RDKit's `GetTopologicalTorsionGenerator`:
/// paths of 4 atoms, 2048 bits, count simulation with the bounds 1, 2, 4
/// and 8, and no chirality.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TorsionOptions {
    /// The number of atoms of a path. At least 2, and at most 7 so that the
    /// packed code fits in 64 bits.
    pub atoms: u32,
    /// The number of bits of a folded result.
    pub size: u32,
    /// Whether the atom codes include the R or S label of each
    /// stereocentre.
    pub chirality: bool,
    /// The count simulation of the bit result, or `None` for no count
    /// simulation.
    pub count_simulation: Option<CountBounds>,
}

impl Default for TorsionOptions {
    fn default() -> TorsionOptions {
        TorsionOptions {
            atoms: 4,
            size: 2048,
            chirality: false,
            count_simulation: Some(CountBounds::default()),
        }
    }
}

/// A topological torsion fingerprint generator.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Torsions {
    options: TorsionOptions,
    folding: Folding,
}

impl Torsions {
    /// Returns a generator with `options`.
    ///
    /// # Errors
    ///
    /// Returns [`FingerprintError::TorsionAtoms`] if the number of atoms
    /// is less than 2 or more than 7, and the errors of
    /// [`Morgan::new`](crate::Morgan::new) for the size and the count
    /// simulation.
    pub fn new(options: TorsionOptions) -> Result<Torsions, FingerprintError> {
        let shift = CODE_SIZE + if options.chirality { CHIRAL_BITS } else { 0 };
        if options.atoms < 2 || options.atoms * shift > 64 {
            return Err(FingerprintError::TorsionAtoms(options.atoms));
        }
        let folding = Folding {
            size: options.size,
            bits_per_feature: 1,
            count_simulation: options.count_simulation.clone(),
        };
        folding.check()?;
        Ok(Torsions { options, folding })
    }

    /// Returns the options.
    pub fn options(&self) -> &TorsionOptions {
        &self.options
    }

    /// Returns the torsions and their codes. A sparse result has the packed
    /// code of RDKit's `getTopologicalTorsionCode`, and a folded result has
    /// the hash.
    fn features(&self, prepared: &Prepared, hashed: bool) -> Vec<Feature> {
        let chirality = self.options.chirality;
        // RDKit subtracts 2 from each atom code of a torsion, so that an
        // atom inside a path has the branches that are not on the path.
        let codes: Vec<u32> = atom_codes(prepared, chirality)
            .into_iter()
            .map(|code| code.wrapping_sub(2))
            .collect();
        let shift = CODE_SIZE + if chirality { CHIRAL_BITS } else { 0 };
        paths(prepared.molecule(), self.options.atoms as usize)
            .into_iter()
            .filter_map(|path| {
                let last = path.len() - 1;
                let mut visited = HashSet::new();
                // A path that visits an atom twice is not a torsion, except
                // a path that closes a ring at its first atom.
                let repeated = path
                    .iter()
                    .enumerate()
                    .any(|(i, &atom)| !visited.insert(atom) && !(i == last && atom == path[0]));
                if repeated {
                    return None;
                }
                let path_codes: Vec<u32> = path
                    .iter()
                    .enumerate()
                    .map(|(i, atom)| {
                        let code = codes[atom.index()] % ((1 << CODE_SIZE) - 1) + 1;
                        if i == 0 || i == last { code } else { code - 1 }
                    })
                    .collect();
                let ordered = canonical_direction(&path_codes);
                let code = if hashed {
                    u64::from(hash::sequence(ordered.iter().copied()))
                } else {
                    ordered
                        .iter()
                        .zip(0..)
                        .fold(0u64, |code, (&c, i)| code | u64::from(c) << (shift * i))
                };
                Some(Feature {
                    code,
                    origin: Origin::Torsion { atoms: path },
                })
            })
            .collect()
    }
}

crate::generator::impl_generator!(Torsions);

/// Returns the codes of a path in the direction that RDKit uses: reversed
/// if the first code that differs from its mirror is larger.
fn canonical_direction(codes: &[u32]) -> Vec<u32> {
    let reverse = codes
        .iter()
        .zip(codes.iter().rev())
        .take(codes.len() / 2)
        .find(|(a, b)| a != b)
        .is_some_and(|(a, b)| a > b);
    if reverse {
        codes.iter().rev().copied().collect()
    } else {
        codes.to_vec()
    }
}

/// Returns the paths of `length` atoms, as RDKit's
/// `findAllPathsOfLengthsMtoN` with no bonds, no hydrogens and every path:
/// each path is a list of atoms. A path of `length` atoms can end at its
/// first atom, and so close a ring of `length - 1` atoms. Of the paths
/// with the same bonds, only the first in the order of RDKit is kept.
fn paths(molecule: &Molecule, length: usize) -> Vec<Vec<AtomId>> {
    let heavy = |atom: AtomRef<'_>| atom.element != Element::Hydrogen;
    let mut paths: Vec<Vec<AtomId>> = molecule.atoms().map(|atom| vec![atom.id()]).collect();
    (1..length).for_each(|_| {
        paths = paths
            .iter()
            .flat_map(|path| {
                let end = molecule.atom(*path.last().expect("a path has an atom"));
                let mut next: Vec<AtomRef<'_>> = end
                    .neighbours()
                    .filter(|n| heavy(end) && heavy(*n))
                    .collect();
                next.sort_unstable_by_key(|n| n.id());
                next.into_iter().filter_map(move |n| {
                    let closes = path.len() + 1 == length
                        && length > 3
                        && path.len() >= 2
                        && path[path.len() - 2] != n.id();
                    (!path.contains(&n.id()) || closes).then(|| {
                        let mut longer = path.clone();
                        longer.push(n.id());
                        longer
                    })
                })
            })
            .collect();
    });
    let mut seen = HashSet::new();
    paths
        .into_iter()
        .filter(|path| {
            let mut bonds: Vec<_> = path
                .windows(2)
                .map(|pair| {
                    molecule
                        .bond_between(pair[0], pair[1])
                        .expect("consecutive atoms of a path are bonded")
                        .id()
                })
                .collect();
            bonds.sort_unstable();
            seen.insert(bonds)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn distances_must_be_in_order_and_at_most_30() {
        let options = |min_distance, max_distance| AtomPairOptions {
            min_distance,
            max_distance,
            ..AtomPairOptions::default()
        };
        assert!(AtomPairs::new(options(1, 30)).is_ok());
        assert_eq!(
            AtomPairs::new(options(3, 2)),
            Err(FingerprintError::Distances { min: 3, max: 2 })
        );
        assert!(AtomPairs::new(options(1, 31)).is_err());
    }

    #[test]
    fn a_torsion_needs_two_to_seven_atoms() {
        let options = |atoms| TorsionOptions {
            atoms,
            ..TorsionOptions::default()
        };
        assert!(Torsions::new(options(7)).is_ok());
        assert_eq!(
            Torsions::new(options(1)),
            Err(FingerprintError::TorsionAtoms(1))
        );
        assert_eq!(
            Torsions::new(options(8)),
            Err(FingerprintError::TorsionAtoms(8))
        );
    }

    #[test]
    fn a_torsion_can_close_a_three_membered_ring() {
        // Cyclopropane has one torsion: a path of four atoms that returns
        // to its first atom. RDKit gives the same count.
        let molecule = mm_parse::smiles::parse("C1CC1").unwrap().into_molecule();
        let prepared = Prepared::new(&molecule).unwrap();
        let torsions = Torsions::new(TorsionOptions::default()).unwrap();
        assert_eq!(torsions.sparse_counts(&prepared).total(), 1);
    }
}
