//! The environment of each carbon atom: [`carbons`].
//!
//! The environment of a carbon is its hybridisation class, and for a
//! saturated carbon also its substitution, the groups next to it and
//! whether it is a bridgehead. The rules of substitution and elimination
//! use these facts.

use std::collections::{HashMap, HashSet};
use std::fmt;
use std::ops::{BitOr, BitOrAssign};

use mm_core::{Aromaticity, AtomId, AtomMap, AtomRef, BondOrder, Element, Molecule};

use crate::Reactant;

/// The environment of one carbon atom, as [`carbons`] gives it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Carbon {
    /// A carbon with single bonds only.
    Saturated(Saturated),
    /// A carbon of a C=C that is not in an aromatic ring.
    Vinylic,
    /// A carbon of an aromatic ring.
    Aryl,
    /// A carbon of a triple bond.
    Alkynyl,
    /// A carbon with a double bond to an atom that is not carbon.
    Heteroatom,
}

impl Carbon {
    /// Returns the environment of a saturated carbon, or `None` for a
    /// carbon of any other class.
    pub const fn saturated(self) -> Option<Saturated> {
        match self {
            Carbon::Saturated(saturated) => Some(saturated),
            Carbon::Vinylic | Carbon::Aryl | Carbon::Alkynyl | Carbon::Heteroatom => None,
        }
    }

    /// Returns the name of the class, for example `vinylic`.
    pub const fn name(self) -> &'static str {
        match self {
            Carbon::Saturated(_) => "saturated",
            Carbon::Vinylic => "vinylic",
            Carbon::Aryl => "aryl",
            Carbon::Alkynyl => "alkynyl",
            Carbon::Heteroatom => "heteroatom",
        }
    }
}

/// The environment of a carbon with single bonds only.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Saturated {
    /// The number of carbon neighbours.
    pub substitution: Substitution,
    /// The groups on the neighbours of the carbon.
    pub adjacent: Adjacent,
    /// Whether the carbon is a bridgehead of a bridged ring system. Bredt's
    /// rule forbids a double bond at a bridgehead of a small bridged ring
    /// system. See [`carbons`] for the definition.
    pub bridgehead: bool,
    /// The branches at the β carbons: the largest number of heavy atoms,
    /// other than this carbon, on one saturated carbon neighbour. For the
    /// CH₂Br carbon of a primary alkyl bromide it is 0 for ethyl, 1 for
    /// propyl, 2 for isobutyl and 3 for neopentyl. A carbon with no
    /// saturated carbon neighbour has 0.
    pub beta_branches: u8,
}

/// The number of carbon neighbours of a saturated carbon.
///
/// The order is the order of the number of carbon neighbours.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Substitution {
    /// No carbon neighbours, as in methanol or chloromethane.
    Methyl,
    /// One carbon neighbour.
    Primary,
    /// Two carbon neighbours.
    Secondary,
    /// Three carbon neighbours.
    Tertiary,
    /// Four carbon neighbours.
    Quaternary,
}

impl Substitution {
    /// Returns the substitution for `count` carbon neighbours, or `None` if
    /// `count` is more than 4.
    pub const fn from_count(count: usize) -> Option<Substitution> {
        match count {
            0 => Some(Substitution::Methyl),
            1 => Some(Substitution::Primary),
            2 => Some(Substitution::Secondary),
            3 => Some(Substitution::Tertiary),
            4 => Some(Substitution::Quaternary),
            _ => None,
        }
    }

    /// Returns the name of the substitution, for example `secondary`.
    pub const fn name(self) -> &'static str {
        match self {
            Substitution::Methyl => "methyl",
            Substitution::Primary => "primary",
            Substitution::Secondary => "secondary",
            Substitution::Tertiary => "tertiary",
            Substitution::Quaternary => "quaternary",
        }
    }
}

/// The set of groups on the neighbours of a saturated carbon.
///
/// A carbon can have several members: the CH₂ of allylbenzene is
/// allylic and benzylic. Combine members with `|` and test them with
/// [`contains`](Self::contains).
#[derive(Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct Adjacent(u8);

impl Adjacent {
    /// The empty set.
    pub const NONE: Adjacent = Adjacent(0);
    /// A neighbour is a carbon of a C=C that is not in an aromatic ring
    /// ([`Carbon::Vinylic`]).
    pub const ALLYLIC: Adjacent = Adjacent(1);
    /// A neighbour is a carbon of an aromatic ring ([`Carbon::Aryl`]).
    pub const BENZYLIC: Adjacent = Adjacent(1 << 1);
    /// A neighbour is a carbon of a C≡C. The carbon of a nitrile does not
    /// count.
    pub const PROPARGYLIC: Adjacent = Adjacent(1 << 2);
    /// A neighbour is the carbon of a C=O: the carbon is α to an aldehyde,
    /// a ketone, an acid or one of its derivatives.
    pub const CARBONYL: Adjacent = Adjacent(1 << 3);
    /// A neighbour is an atom other than carbon or hydrogen that has a lone
    /// pair: the nitrogen of an amine, the oxygen of an alcohol or an ether,
    /// a sulfur, a halogen. The atom of a leaving group counts. The carbon
    /// of a chloroalkane is therefore α to a heteroatom.
    pub const HETEROATOM: Adjacent = Adjacent(1 << 4);

    /// Every member with its name, in the order of the constants above.
    const NAMED: [(Adjacent, &'static str); 5] = [
        (Adjacent::ALLYLIC, "allylic"),
        (Adjacent::BENZYLIC, "benzylic"),
        (Adjacent::PROPARGYLIC, "propargylic"),
        (Adjacent::CARBONYL, "α to C=O"),
        (Adjacent::HETEROATOM, "α to a heteroatom"),
    ];

    /// Returns `true` if every member of `other` is in this set.
    pub const fn contains(self, other: Adjacent) -> bool {
        self.0 & other.0 == other.0
    }

    /// Returns `true` if the set has no members.
    pub const fn is_empty(self) -> bool {
        self.0 == 0
    }

    /// Returns the set of the members of both sets.
    pub const fn union(self, other: Adjacent) -> Adjacent {
        Adjacent(self.0 | other.0)
    }

    /// Iterates over the names of the members, for example `allylic`.
    pub fn names(self) -> impl Iterator<Item = &'static str> {
        Adjacent::NAMED
            .into_iter()
            .filter(move |(member, _)| self.contains(*member))
            .map(|(_, name)| name)
    }
}

impl BitOr for Adjacent {
    type Output = Adjacent;

    fn bitor(self, other: Adjacent) -> Adjacent {
        self.union(other)
    }
}

impl BitOrAssign for Adjacent {
    fn bitor_assign(&mut self, other: Adjacent) {
        *self = self.union(other);
    }
}

/// Shows the names of the members, for example `Adjacent(allylic |
/// benzylic)`.
impl fmt::Debug for Adjacent {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let names: Vec<&str> = self.names().collect();
        write!(f, "Adjacent({})", names.join(" | "))
    }
}

/// Returns the environment of each carbon of the molecule of `reactant`.
/// The map has `None` for an atom that is not carbon.
///
/// The classes are tested in this order, and the first that applies is the
/// class of the carbon:
///
/// 1. [`Alkynyl`](Carbon::Alkynyl): the carbon has a triple bond. The
///    carbon of a nitrile is alkynyl.
/// 2. [`Aryl`](Carbon::Aryl): the carbon is in a ring that is aromatic by
///    Hückel's rule ([`Aromaticity::default`]).
/// 3. [`Heteroatom`](Carbon::Heteroatom): the carbon has a double bond to
///    an atom that is not carbon. The central carbon of a ketene is in this
///    class.
/// 4. [`Vinylic`](Carbon::Vinylic): the carbon has a double bond to carbon.
/// 5. [`Saturated`](Carbon::Saturated): the carbon has single bonds only.
///    The charge is not tested: the carbon of a carbocation or a carbanion
///    with single bonds only is saturated.
///
/// A saturated carbon is a bridgehead if two rings of the molecule share a
/// path of two or more bonds, and the carbon is an end of that path. The
/// two bridgeheads of norbornane are bridgeheads. The atoms that two fused
/// rings share (one bond, as in decalin) and a spiro atom (no bond) are not
/// bridgeheads, because Bredt's rule does not apply to them.
///
/// ```
/// use mm_react::{Adjacent, Carbon, Reactant, Substitution, carbons};
///
/// // Allylbenzene. The CH₂ is allylic and benzylic.
/// let mol = mm_parse::smiles::molecule("C=CCc1ccccc1").unwrap();
/// let found = carbons(&Reactant::new(&mol));
/// let Some(Carbon::Saturated(ch2)) = found.values()[2] else {
///     panic!("the CH₂ is saturated");
/// };
/// assert_eq!(ch2.substitution, Substitution::Secondary);
/// assert!(ch2.adjacent.contains(Adjacent::ALLYLIC | Adjacent::BENZYLIC));
/// ```
pub fn carbons(reactant: &Reactant) -> AtomMap<Option<Carbon>> {
    let mol = reactant.molecule();
    let bridgeheads = bridgeheads(mol);
    let classes = AtomMap::from_fn(mol, |id| class(mol.atom(id)));
    AtomMap::from_fn(mol, |id| {
        let class = classes[id]?;
        Some(match class {
            Class::Saturated => {
                Carbon::Saturated(saturated(mol.atom(id), &classes, bridgeheads.contains(&id)))
            }
            Class::Other(carbon) => carbon,
        })
    })
}

/// The class of a carbon before the environment of a saturated carbon is
/// known.
#[derive(Clone, Copy)]
enum Class {
    Saturated,
    Other(Carbon),
}

/// Returns the class of `atom`, or `None` if it is not carbon.
fn class(atom: AtomRef<'_>) -> Option<Class> {
    if !atom.is(Element::Carbon) {
        return None;
    }
    let has = |order: BondOrder, carbon: bool| {
        atom.bonds()
            .any(|(bond, to)| bond.order() == order && (to.is(Element::Carbon)) == carbon)
    };
    Some(match () {
        () if atom
            .bonds()
            .any(|(bond, _)| bond.order() == BondOrder::Triple) =>
        {
            Class::Other(Carbon::Alkynyl)
        }
        () if atom.in_aromatic_ring(Aromaticity::default()) => Class::Other(Carbon::Aryl),
        () if has(BondOrder::Double, false) => Class::Other(Carbon::Heteroatom),
        () if has(BondOrder::Double, true) => Class::Other(Carbon::Vinylic),
        () => Class::Saturated,
    })
}

/// Returns the environment of the saturated carbon `atom`.
fn saturated(atom: AtomRef<'_>, classes: &AtomMap<Option<Class>>, bridgehead: bool) -> Saturated {
    let carbons = atom
        .neighbours()
        .filter(|to| to.is(Element::Carbon))
        .count();
    let adjacent = atom
        .neighbours()
        .map(|to| match classes[to.id()] {
            Some(Class::Other(Carbon::Vinylic)) => Adjacent::ALLYLIC,
            Some(Class::Other(Carbon::Aryl)) => Adjacent::BENZYLIC,
            Some(Class::Other(Carbon::Alkynyl)) if has_triple_to_carbon(to) => {
                Adjacent::PROPARGYLIC
            }
            Some(Class::Other(Carbon::Heteroatom)) if has_double_to_oxygen(to) => {
                Adjacent::CARBONYL
            }
            Some(_) => Adjacent::NONE,
            None if !to.is(Element::Hydrogen) && to.lone_pairs().is_some_and(|n| n > 0) => {
                Adjacent::HETEROATOM
            }
            None => Adjacent::NONE,
        })
        .fold(Adjacent::NONE, Adjacent::union);
    let beta_branches = atom
        .neighbours()
        .filter(|to| matches!(classes[to.id()], Some(Class::Saturated)))
        .map(|to| to.heavy_neighbours().filter(|next| *next != atom).count())
        .max()
        .unwrap_or(0);
    Saturated {
        // A carbon has at most four neighbours. A carbon with more (as in a
        // carbon cluster) counts as quaternary.
        substitution: Substitution::from_count(carbons).unwrap_or(Substitution::Quaternary),
        adjacent,
        bridgehead,
        beta_branches: u8::try_from(beta_branches).expect("an atom has few neighbours"),
    }
}

fn has_triple_to_carbon(atom: AtomRef<'_>) -> bool {
    atom.bonds()
        .any(|(bond, to)| bond.order() == BondOrder::Triple && to.is(Element::Carbon))
}

fn has_double_to_oxygen(atom: AtomRef<'_>) -> bool {
    atom.bonds()
        .any(|(bond, to)| bond.order() == BondOrder::Double && to.is(Element::Oxygen))
}

/// Returns the bridgeheads of `mol`: the ends of each path of two or more
/// bonds that two rings share.
fn bridgeheads(mol: &Molecule) -> HashSet<AtomId> {
    let rings = mol.rings();
    rings
        .iter()
        .enumerate()
        .flat_map(|(i, a)| rings[i + 1..].iter().map(move |b| (a, b)))
        .filter(|(a, b)| a.system() == b.system())
        .flat_map(|(a, b)| {
            let shared: Vec<_> = a
                .bonds()
                .iter()
                .filter(|bond| b.bonds().contains(bond))
                .collect();
            // The ends of the shared path are the atoms that are in exactly
            // one shared bond.
            let ends: Vec<AtomId> = if shared.len() < 2 {
                Vec::new()
            } else {
                let mut counts: HashMap<AtomId, usize> = HashMap::new();
                shared.iter().for_each(|&&bond| {
                    let (x, y) = mol.bond(bond).atoms();
                    *counts.entry(x).or_default() += 1;
                    *counts.entry(y).or_default() += 1;
                });
                counts
                    .into_iter()
                    .filter(|&(_, count)| count == 1)
                    .map(|(atom, _)| atom)
                    .collect()
            };
            ends
        })
        .collect()
}
