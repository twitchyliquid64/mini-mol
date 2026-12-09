//! Fractional atomic numbers for the duplicate atoms of rings with the
//! maximum number of non-cumulative double bonds (mancude rings), such as
//! benzene and pyridine.
//!
//! A ring of this kind has more than one Kekulé form. The duplicate atom
//! that a double bond adds would then depend on the Kekulé form that the
//! molecule stores. To prevent this, the duplicate atom of a ring atom gets
//! the mean of the atomic numbers of the ring neighbours that its double
//! bond can go to. The method is that of `Mancude.cpp` in the CIP labeler
//! of RDKit.

use std::cmp::Ordering;
use std::collections::VecDeque;

use mm_core::{AtomId, AtomMap, BondOrder, Element, Molecule};

/// A positive rational number: an atomic number or the mean of atomic
/// numbers.
#[derive(Debug, Clone, Copy)]
pub(super) struct Fraction {
    numerator: i32,
    denominator: i32,
}

impl Fraction {
    /// Returns the whole number `value`.
    pub(super) fn whole(value: u8) -> Fraction {
        Fraction {
            numerator: i32::from(value),
            denominator: 1,
        }
    }

    /// Returns whether the value is a mean of more than one atomic number.
    pub(super) fn is_averaged(self) -> bool {
        self.denominator > 1
    }
}

impl PartialEq for Fraction {
    fn eq(&self, other: &Fraction) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Fraction {}

impl PartialOrd for Fraction {
    fn partial_cmp(&self, other: &Fraction) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Fraction {
    fn cmp(&self, other: &Fraction) -> Ordering {
        // Both denominators are positive, so cross-multiplication keeps the
        // order.
        let left = i64::from(self.numerator) * i64::from(other.denominator);
        let right = i64::from(other.numerator) * i64::from(self.denominator);
        left.cmp(&right)
    }
}

/// The kind of an atom that can be part of a mancude ring.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    /// A neutral carbon-group atom with one double bond and two single
    /// bonds: `=C(X)-`.
    CarbonDouble,
    /// A neutral nitrogen-group atom with one double bond and one single
    /// bond: `=N-`.
    NitrogenDouble,
    /// A positive nitrogen-group atom with one double bond and two single
    /// bonds: `=[N+]<`.
    NitrogenCation,
    /// A negative nitrogen-group atom with two single bonds: `-[N-]-`.
    NitrogenAnion,
    /// A negative carbon-group atom with three single bonds: `-[C-](X)-`.
    CarbonAnion,
    /// A positive oxygen with one double bond and one single bond:
    /// `-[O+]=`.
    OxygenCation,
    /// Any other atom.
    Other,
}

/// Returns the bond order of a bond as a number.
fn order(order: BondOrder) -> u32 {
    match order {
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
    }
}

/// Returns the kind of each atom of `molecule` before the atoms that cannot
/// be part of a mancude ring are removed.
fn seed(molecule: &Molecule) -> AtomMap<Kind> {
    AtomMap::from_fn(molecule, |id| {
        let atom = molecule.atom(id);
        if !atom.bonds().any(|(bond, _)| bond.is_in_ring()) {
            return Kind::Other;
        }
        // The count of single bonds (with the hydrogens), double bonds and
        // other bonds, each in its own byte, as in RDKit.
        let hydrogens = u32::from(atom.hydrogens.unwrap_or(0));
        let bonds: u32 = atom
            .bonds()
            .map(|(bond, _)| match order(bond.order()) {
                1 => 0x1,
                2 => 0x100,
                _ => 0x0100_0000,
            })
            .sum();
        let counts = hydrogens + bonds;
        let carbon = matches!(
            atom.element,
            Element::Carbon | Element::Silicon | Element::Germanium
        );
        let nitrogen = matches!(
            atom.element,
            Element::Nitrogen | Element::Phosphorus | Element::Arsenic
        );
        match (atom.charge, counts) {
            (0, 0x0102) if carbon => Kind::CarbonDouble,
            (-1, 0x0003) if carbon => Kind::CarbonAnion,
            (0, 0x0101) if nitrogen => Kind::NitrogenDouble,
            (-1, 0x0002) if nitrogen => Kind::NitrogenAnion,
            (1, 0x0102) if nitrogen => Kind::NitrogenCation,
            (1, 0x0101) if atom.element == Element::Oxygen => Kind::OxygenCation,
            _ => Kind::Other,
        }
    })
}

/// Returns the ring neighbours of `id`.
fn ring_neighbours(molecule: &Molecule, id: AtomId) -> impl Iterator<Item = AtomId> + '_ {
    molecule
        .atom(id)
        .bonds()
        .filter(|(bond, _)| bond.is_in_ring())
        .map(|(_, neighbour)| neighbour.id())
}

/// Sets the kind of each atom with fewer than two ring neighbours of a kind
/// other than [`Kind::Other`] to [`Kind::Other`], until no such atom
/// remains.
fn relax(molecule: &Molecule, kinds: &mut AtomMap<Kind>) {
    let typed_neighbours = |kinds: &AtomMap<Kind>, id: AtomId| {
        ring_neighbours(molecule, id)
            .filter(|&n| kinds[n] != Kind::Other)
            .count()
    };
    let mut counts = AtomMap::from_fn(molecule, |id| typed_neighbours(kinds, id));
    let mut queue: VecDeque<AtomId> = kinds
        .iter()
        .filter(|&(id, &kind)| kind != Kind::Other && counts[id] <= 1)
        .map(|(id, _)| id)
        .collect();
    while let Some(id) = queue.pop_front() {
        if kinds[id] == Kind::Other {
            continue;
        }
        kinds[id] = Kind::Other;
        for neighbour in ring_neighbours(molecule, id) {
            if kinds[neighbour] != Kind::Other {
                counts[neighbour] -= 1;
                if counts[neighbour] == 1 {
                    queue.push_back(neighbour);
                }
            }
        }
    }
}

/// Returns the number of the part of each atom: the connected components of
/// the atoms of a kind other than [`Kind::Other`], through ring bonds. The
/// parts are numbered from 1. An atom of [`Kind::Other`] has 0.
fn parts(molecule: &Molecule, kinds: &AtomMap<Kind>) -> (AtomMap<usize>, usize) {
    let mut parts = AtomMap::new(molecule, 0);
    let mut count = 0;
    for start in molecule.atoms().map(|atom| atom.id()) {
        if parts[start] != 0 || kinds[start] == Kind::Other {
            continue;
        }
        count += 1;
        parts[start] = count;
        let mut stack = vec![start];
        while let Some(id) = stack.pop() {
            for neighbour in ring_neighbours(molecule, id) {
                if parts[neighbour] == 0 && kinds[neighbour] != Kind::Other {
                    parts[neighbour] = count;
                    stack.push(neighbour);
                }
            }
        }
    }
    (parts, count)
}

/// Returns the atomic number of the duplicate atoms of each atom of
/// `molecule`. The value is the atomic number of the atom, or a mean for an
/// atom of a mancude ring.
///
/// The hydrogen counts of `molecule` must be known.
pub(super) fn fractions(molecule: &Molecule) -> AtomMap<Fraction> {
    let mut fractions = AtomMap::from_fn(molecule, |id| {
        Fraction::whole(molecule.atom(id).element.atomic_number())
    });
    let mut kinds = seed(molecule);
    if kinds
        .values()
        .iter()
        .all(|&kind| matches!(kind, Kind::Other | Kind::CarbonDouble))
    {
        // RDKit starts only if an atom of another kind than `=C(X)-` is in
        // a ring. Benzene has no such atom, and its fractions are whole.
        return fractions;
    }
    relax(molecule, &mut kinds);
    let (parts, count) = parts(molecule, &kinds);
    if count == 0 {
        return fractions;
    }

    // The mean of the atomic numbers of the neighbours in the same part.
    let mut resonant = vec![false; count + 1];
    for (id, &part) in parts.iter().filter(|&(_, &part)| part != 0) {
        if matches!(kinds[id], Kind::CarbonAnion | Kind::NitrogenAnion) {
            resonant[part] = true;
        }
        let (numerator, denominator) = molecule
            .atom(id)
            .neighbours()
            .filter(|neighbour| parts[neighbour.id()] == part)
            .fold((0, 0), |(sum, n), neighbour| {
                (sum + i32::from(neighbour.element.atomic_number()), n + 1)
            });
        fractions[id] = Fraction {
            numerator,
            denominator,
        };
    }
    if !resonant.iter().any(|&r| r) {
        return fractions;
    }

    // A part with a negative atom: its charge moves through the double
    // bonds, so every atom of the part gets the same mean.
    let mut numerators = vec![0i32; count + 1];
    let mut denominators = vec![0i32; count + 1];
    for (id, &part) in parts
        .iter()
        .filter(|&(_, &part)| part != 0 && resonant[part])
    {
        denominators[part] += 1;
        numerators[part] += molecule
            .atom(id)
            .bonds()
            .filter(|(bond, neighbour)| order(bond.order()) > 1 && parts[neighbour.id()] == part)
            .map(|(bond, neighbour)| {
                let extra = i32::try_from(order(bond.order()) - 1).expect("a bond order is small");
                extra * i32::from(neighbour.element.atomic_number())
            })
            .sum::<i32>();
    }
    for (id, &part) in parts.iter() {
        if part != 0 && resonant[part] && denominators[part] != 0 {
            fractions[id] = Fraction {
                numerator: numerators[part],
                denominator: denominators[part],
            };
        }
    }
    fractions
}
