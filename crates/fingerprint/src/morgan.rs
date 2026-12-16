//! Morgan fingerprints (ECFP and FCFP), as RDKit's `GetMorganGenerator`.
//!
//! The port follows `MorganGenerator.cpp` and `getConnectivityInvariants`
//! in `FingerprintUtil.cpp` of RDKit 2026.09.3.

use std::collections::HashSet;

use mm_algo::{CentreLabel, CipLabels, DoubleBondLabel, cip_labels};
use mm_core::{AtomId, BondId, BondOrder, Element, Molecule};

use crate::features::FeatureDefinitions;
use crate::result::{Feature, Folding, Origin};
use crate::{CountBounds, FingerprintError, Prepared, hash};

/// The atom invariants that a Morgan fingerprint starts from.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Invariants {
    /// The connectivity invariants of ECFP: atomic number, total degree,
    /// total hydrogen count, charge, the difference between the mass of an
    /// isotope and the standard atomic weight, and optionally whether the
    /// atom is in a ring.
    Connectivity {
        /// Whether the invariant includes ring membership. RDKit's default
        /// is `true`.
        ring_membership: bool,
    },
    /// The feature invariants of FCFP: bit `i` of the invariant is set if
    /// the atom matches pattern `i` of the definitions.
    Feature(FeatureDefinitions),
}

/// The options of a Morgan fingerprint.
///
/// The default is the default of RDKit's `GetMorganGenerator`: radius 3,
/// 2048 bits, bond types, the connectivity invariants with ring membership,
/// no chirality and no count simulation.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MorganOptions {
    /// The largest radius, in bonds.
    pub radius: u32,
    /// The number of bits of a folded result.
    pub size: u32,
    /// Whether the codes include the R or S label of each stereocentre and
    /// the E or Z label of each double bond.
    pub chirality: bool,
    /// Whether the codes include the bond types. If not, every bond has the
    /// same invariant.
    pub bond_types: bool,
    /// The atom invariants of radius 0.
    pub invariants: Invariants,
    /// The count simulation of the bit result, or `None` for no count
    /// simulation.
    pub count_simulation: Option<CountBounds>,
    /// Whether an environment that covers the same bonds as an environment
    /// of a smaller radius, or of the same radius at another atom, is also
    /// a feature.
    pub redundant_environments: bool,
    /// Whether atoms with an invariant of 0 make no environments. This
    /// applies to feature invariants, where an atom that matches no pattern
    /// has 0.
    pub only_nonzero_invariants: bool,
}

impl Default for MorganOptions {
    fn default() -> MorganOptions {
        MorganOptions {
            radius: 3,
            size: 2048,
            chirality: false,
            bond_types: true,
            invariants: Invariants::Connectivity {
                ring_membership: true,
            },
            count_simulation: None,
            redundant_environments: false,
            only_nonzero_invariants: false,
        }
    }
}

impl MorganOptions {
    /// Returns the options of ECFP4: radius 2, 2048 bits.
    pub fn ecfp4() -> MorganOptions {
        MorganOptions {
            radius: 2,
            ..MorganOptions::default()
        }
    }

    /// Returns the options of ECFP6: radius 3, 2048 bits.
    pub fn ecfp6() -> MorganOptions {
        MorganOptions::default()
    }

    /// Returns the options of FCFP4: radius 2, 2048 bits, and the feature
    /// invariants of RDKit.
    pub fn fcfp4() -> MorganOptions {
        MorganOptions {
            radius: 2,
            invariants: Invariants::Feature(FeatureDefinitions::default()),
            ..MorganOptions::default()
        }
    }

    /// Returns the options of FCFP6: radius 3, 2048 bits, and the feature
    /// invariants of RDKit.
    pub fn fcfp6() -> MorganOptions {
        MorganOptions {
            invariants: Invariants::Feature(FeatureDefinitions::default()),
            ..MorganOptions::default()
        }
    }
}

/// A Morgan fingerprint generator.
///
/// ```
/// use mm_fingerprint::{Morgan, MorganOptions, Prepared};
///
/// let ethanol = mm_parse::smiles::molecule("CCO")?;
/// let prepared = Prepared::new(&ethanol)?;
/// let morgan = Morgan::new(MorganOptions::ecfp4())?;
/// // RDKit sets the same 6 bits.
/// assert_eq!(
///     morgan.bits(&prepared).ones().collect::<Vec<_>>(),
///     [80, 222, 294, 807, 1057, 1410]
/// );
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Morgan {
    options: MorganOptions,
    folding: Folding,
}

impl Morgan {
    /// Returns a generator with `options`.
    ///
    /// # Errors
    ///
    /// Returns [`FingerprintError::ZeroSize`] if the size is 0, and
    /// [`FingerprintError::CountBoundsSize`] if the count simulation has
    /// at least as many bounds as the size.
    pub fn new(options: MorganOptions) -> Result<Morgan, FingerprintError> {
        let folding = Folding {
            size: options.size,
            bits_per_feature: 1,
            count_simulation: options.count_simulation.clone(),
        };
        folding.check()?;
        Ok(Morgan { options, folding })
    }

    /// Returns the options.
    pub fn options(&self) -> &MorganOptions {
        &self.options
    }

    /// Returns the atom invariants of radius 0, one for each atom of the
    /// prepared molecule.
    pub fn atom_invariants(&self, prepared: &Prepared) -> Vec<u32> {
        match &self.options.invariants {
            Invariants::Connectivity { ring_membership } => {
                connectivity_invariants(prepared.molecule(), *ring_membership)
            }
            Invariants::Feature(definitions) => definitions.invariants(prepared),
        }
    }

    /// Returns the environments and their codes. The codes of a Morgan
    /// fingerprint are the same for a folded and a sparse result.
    fn features(&self, prepared: &Prepared, _hashed: bool) -> Vec<Feature> {
        let molecule = prepared.molecule();
        let options = &self.options;
        let labels = options.chirality.then(|| {
            cip_labels(molecule).expect("the prepared molecule has known hydrogen counts")
        });
        let invariants = self.atom_invariants(prepared);
        let bond_invariants: Vec<u32> = molecule
            .bonds()
            .map(|bond| self.bond_invariant(prepared, bond.id(), labels.as_ref()))
            .collect();
        let atoms = molecule.len();
        let words = molecule.bonds().len().div_ceil(64);

        let mut features: Vec<Feature> = molecule
            .atoms()
            .filter(|atom| !options.only_nonzero_invariants || invariants[atom.id().index()] != 0)
            .map(|atom| Feature {
                code: u64::from(invariants[atom.id().index()]),
                origin: Origin::Morgan {
                    centre: atom.id(),
                    radius: 0,
                    bonds: Vec::new(),
                },
            })
            .collect();

        let mut current = invariants.clone();
        let mut neighbourhoods: Vec<Vec<u64>> = vec![vec![0; words]; atoms];
        let mut seen: HashSet<Vec<u64>> = HashSet::new();
        let mut dead = vec![false; atoms];
        let mut chiral = vec![false; atoms];

        for layer in 0..options.radius {
            let mut round = neighbourhoods.clone();
            let mut next = vec![0u32; atoms];
            let mut this_round: Vec<(Vec<u64>, u32, AtomId)> = Vec::new();
            for atom in molecule.atoms() {
                let index = atom.id().index();
                if dead[index] {
                    continue;
                }
                if atom.degree() == 0 {
                    dead[index] = true;
                    continue;
                }
                let mut pairs: Vec<(i32, u32)> = atom
                    .bonds()
                    .map(|(bond, other)| {
                        let bond_index = bond.id().index();
                        let other = other.id().index();
                        let set = &mut round[index];
                        set[bond_index / 64] |= 1 << (bond_index % 64);
                        set.iter_mut()
                            .zip(&neighbourhoods[other])
                            .for_each(|(word, theirs)| *word |= theirs);
                        // RDKit stores the bond invariant as a signed
                        // integer and sorts the pairs with it.
                        (bond_invariants[bond_index] as i32, current[other])
                    })
                    .collect();
                pairs.sort_unstable();

                let mut code = layer;
                hash::combine(&mut code, current[index]);
                let mut looks_chiral = atom.stereo().is_some();
                pairs
                    .iter()
                    .enumerate()
                    .for_each(|(i, &(bond, neighbour))| {
                        hash::combine(&mut code, hash::pair(bond as u32, neighbour));
                        if options.chirality && looks_chiral && !chiral[index] {
                            // A centre with a bond that is not single, or with two
                            // neighbours that have the same invariant, gets no
                            // chirality in its code.
                            let repeated = i > 0 && pairs[i - 1].1 == neighbour;
                            if bond != SINGLE as i32 || repeated {
                                looks_chiral = false;
                            }
                        }
                    });
                if options.chirality && looks_chiral {
                    chiral[index] = true;
                    let label = labels.as_ref().and_then(|labels| labels.centre(atom.id()));
                    hash::combine(
                        &mut code,
                        match label {
                            Some(CentreLabel::R) => 3,
                            Some(CentreLabel::S) => 2,
                            _ => 1,
                        },
                    );
                }
                next[index] = code;
                this_round.push((round[index].clone(), code, atom.id()));
            }

            // Among the environments with the same bonds, the one with the
            // lowest code is kept, then the one with the lowest atom index.
            // RDKit compares two bond sets as numbers, with the highest bond
            // most significant. This order sets the order of the
            // environments in the bit information.
            this_round.sort_unstable_by(|(a, code_a, atom_a), (b, code_b, atom_b)| {
                a.iter()
                    .rev()
                    .cmp(b.iter().rev())
                    .then(code_a.cmp(code_b))
                    .then(atom_a.cmp(atom_b))
            });
            this_round.into_iter().for_each(|(bonds, code, centre)| {
                let index = centre.index();
                if options.redundant_environments || !seen.contains(&bonds) {
                    if !options.only_nonzero_invariants || invariants[index] != 0 {
                        features.push(Feature {
                            code: u64::from(code),
                            origin: Origin::Morgan {
                                centre,
                                radius: layer + 1,
                                bonds: bond_ids(molecule, &bonds),
                            },
                        });
                        seen.insert(bonds);
                    }
                } else {
                    dead[index] = true;
                }
            });

            current = next;
            neighbourhoods = round;
        }
        features
    }

    /// Returns the invariant of a bond, as `MorganBondInvGenerator`: the
    /// value of the RDKit bond type, or 1 for every bond if the bond types
    /// are not used. With chirality, a double bond with stereo has
    /// `100 + 10 · 2 + s`, where `s` is 3 for E and 2 for Z.
    fn bond_invariant(&self, prepared: &Prepared, id: BondId, labels: Option<&CipLabels>) -> u32 {
        if !self.options.bond_types {
            return 1;
        }
        let bond = prepared.molecule().bond(id);
        if prepared.is_aromatic_bond(id) {
            return AROMATIC;
        }
        let stereo = labels
            .filter(|_| bond.order() == BondOrder::Double && bond.stereo().is_some())
            .map(|labels| match labels.bond(id) {
                Some(DoubleBondLabel::E | DoubleBondLabel::SeqTrans) => STEREO_E,
                Some(DoubleBondLabel::Z | DoubleBondLabel::SeqCis) => STEREO_Z,
                None => STEREO_NONE,
            });
        match (bond.order(), stereo) {
            (BondOrder::Single, _) => SINGLE,
            (BondOrder::Double, None | Some(STEREO_NONE)) => DOUBLE,
            (BondOrder::Double, Some(stereo)) => 100 + 10 * DOUBLE + stereo,
            (BondOrder::Triple, _) => TRIPLE,
        }
    }
}

/// The values of `Bond::BondType` in RDKit's `Bond.h`.
const SINGLE: u32 = 1;
const DOUBLE: u32 = 2;
const TRIPLE: u32 = 3;
const AROMATIC: u32 = 12;

/// The values of `Bond::BondStereo` in RDKit's `Bond.h`.
const STEREO_NONE: u32 = 0;
const STEREO_Z: u32 = 2;
const STEREO_E: u32 = 3;

/// Returns the bonds of a bond set.
fn bond_ids(molecule: &Molecule, set: &[u64]) -> Vec<BondId> {
    molecule
        .bonds()
        .map(|bond| bond.id())
        .filter(|id| set[id.index() / 64] & (1 << (id.index() % 64)) != 0)
        .collect()
}

/// Returns the connectivity invariant of each atom, as RDKit's
/// `getConnectivityInvariants`.
pub(crate) fn connectivity_invariants(molecule: &Molecule, ring_membership: bool) -> Vec<u32> {
    molecule
        .atoms()
        .map(|atom| {
            let hydrogens = atom.hydrogens.unwrap_or(0);
            let explicit_hydrogens = atom
                .neighbours()
                .filter(|n| n.is(Element::Hydrogen))
                .count();
            // RDKit converts the difference to an integer, which truncates
            // towards zero. A wildcard has the mass 0 and the difference 0.
            // Its isotope is a label, not a mass.
            let delta_mass = atom.element().map_or(0, |element| {
                let weight = element.standard_weight();
                let mass = atom.isotope.map_or(weight, |number| {
                    element.isotope_mass(number).unwrap_or(f64::from(number))
                });
                (mass - weight) as i32
            });
            let ring = (ring_membership && atom.is_in_ring()).then_some(1);
            hash::sequence(
                [
                    u32::from(atom.atomic_number()),
                    atom.degree() as u32 + u32::from(hydrogens),
                    u32::from(hydrogens) + explicit_hydrogens as u32,
                    i32::from(atom.charge) as u32,
                    delta_mass as u32,
                ]
                .into_iter()
                .chain(ring),
            )
        })
        .collect()
}

crate::generator::impl_generator!(Morgan);
