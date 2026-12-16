//! Removes the covalent bonds between metals and non-metals:
//! [`disconnect_metals`].

use std::cell::LazyCell;
use std::collections::BTreeMap;
use std::sync::LazyLock;

use mm_core::{
    Atom, AtomId, AtomMap, AtomRef, BondEdit, BondMap, Element, Hydrogens, Molecule,
    MoleculeBuilder, UnknownHydrogens,
};
use mm_parse::smarts;
use mm_query::{MatchOptions, Query, Target};

use crate::data::metals::{METAL_TO_N_O_F, METAL_TO_NON_METAL};
use crate::data::valences::valences;

/// The two patterns of a bond to remove. The metal is the first atom of
/// each pattern.
static BONDS: LazyLock<[Query; 2]> = LazyLock::new(|| {
    [METAL_TO_N_O_F, METAL_TO_NON_METAL].map(|pattern| {
        smarts::parse(pattern)
            .unwrap_or_else(|error| panic!("a metal pattern is not valid: {error}"))
    })
});

/// The bonds that were removed from one non-metal atom.
#[derive(Debug, Default)]
struct Cut {
    /// The metal and the order of each removed bond.
    bonds: Vec<(AtomId, i32)>,
    /// The metal of the removed bond that is a dative bond, if there is
    /// one. A dative bond does not use the valence of the non-metal.
    dative: Option<AtomId>,
}

impl Cut {
    /// Returns the sum of the orders of the removed bonds. The dative bond
    /// is not counted.
    fn order(&self) -> i32 {
        let all: i32 = self.bonds.iter().map(|&(_, order)| order).sum();
        all - i32::from(self.dative.is_some())
    }
}

/// Returns whether the valence of `atom` is larger than every valence that
/// RDKit allows for it. The reader of RDKit makes one single bond from
/// such an atom to a metal a dative bond (`cleanUpOrganometallics` in
/// `Code/GraphMol/MolOps.cpp`). Hydrogen, helium, fluorine and neon have
/// no dative bonds.
fn is_over_valent(atom: AtomRef<'_>) -> bool {
    use Element::{Fluorine, Helium, Hydrogen, Neon};
    // A wildcard has no valences, so it is never over-valent.
    let Some(element) = atom.element() else {
        return false;
    };
    if matches!(element, Hydrogen | Helium | Fluorine | Neon) {
        return false;
    }
    // A charged atom has the valences of the element with the same number
    // of electrons.
    let highest = match atom.charge {
        0 => valences(element).last().map(|&v| i32::from(v)),
        _ => atom.valences().last().map(|&v| i32::from(v)),
    };
    let valence = i32::from(atom.bond_sum()) + i32::from(atom.hydrogens.unwrap_or(0));
    highest.is_some_and(|highest| highest > 0 && valence > highest)
}

/// Returns `molecule` with the covalent bonds between metals and
/// non-metals removed, and the charges that the ions then have. This is
/// the `MetalDisconnector` of RDKit, with its default options.
///
/// Two kinds of bond are removed:
///
/// - a bond between nitrogen, oxygen or fluorine and a metal. The metals
///   are those of RDKit's list: the alkali and alkaline earth metals, the
///   transition metals, and aluminium, gallium, indium, tin, thallium,
///   lead and bismuth.
/// - a bond between another non-metal (boron, aliphatic carbon, silicon,
///   phosphorus, arsenic, antimony, sulfur, selenium, tellurium, chlorine,
///   bromine or iodine) and a transition metal or aluminium.
///
/// For example, `CC(=O)O[Na]` gives `CC(=O)[O-].[Na+]`. A bond between
/// carbon and mercury, or between carbon and magnesium as in a Grignard
/// reagent, is not removed.
///
/// The charge of each non-metal atom is calculated from its valence after
/// the bonds are removed, with the valences that RDKit allows for the
/// element. The charge that the atom had is not used, because sources
/// often write it incorrectly. An oxygen with one bond left gets the
/// charge −1. A nitrogen with three bonds left gets no charge: its bond to
/// the metal was a dative bond. Each unit of negative charge on a non-metal
/// gives one unit of positive charge to a metal that it was bonded to.
///
/// A carbon with a double bond does not get a negative charge. It gets a
/// hydrogen, as in RDKit: `C=C[Cu]` gives `C=C` and `[Cu]`. A boron that
/// gets a negative charge gets hydrogens up to the valence 4.
///
/// mini-mol has no radicals and no dative bonds, which RDKit uses in this
/// calculation. An atom with fewer bonds and hydrogens than its valence,
/// such as the carbon of `[C]=O`, is treated as RDKit treats an atom with
/// radical electrons. An atom whose valence is larger than RDKit allows,
/// such as the nitrogen of `C[N](C)(C)[Cu]`, has one dative bond to a
/// metal, as the reader of RDKit decides. That bond gives no charge.
///
/// If a non-metal was bonded to two metals and gives charge to only one,
/// that metal is selected in canonical order
/// ([`Molecule::canonical_ranking`]). RDKit uses the order of the atoms.
///
/// The atoms stay in the same order. Plain hydrogen atoms become hydrogen
/// counts. A centre that loses a bond loses its configuration.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an atom
/// is not known.
pub fn disconnect_metals(molecule: &Molecule) -> Result<Molecule, UnknownHydrogens> {
    let folded = molecule.fold_hydrogens()?.into_molecule();
    let target = Target::new(folded.as_checked().expect("the hydrogen counts are known"));

    let mut removed: BondMap<bool> = BondMap::new(&folded, false);
    let mut cuts: BTreeMap<AtomId, Cut> = BTreeMap::new();
    // The positive charge that each metal gets from the non-metals.
    let mut excess: BTreeMap<AtomId, i32> = BTreeMap::new();
    for pattern in BONDS.iter() {
        for found in pattern.matches(&target, MatchOptions::default()) {
            let &[metal, other] = found.atoms() else {
                unreachable!("each pattern has two atoms");
            };
            let bond = folded
                .bond_between(metal, other)
                .expect("the pattern has a bond between its two atoms");
            removed[bond.id()] = true;
            excess.insert(metal, 0);
            let cut = cuts.entry(other).or_default();
            cut.bonds.push((metal, i32::from(bond.order().valence())));
        }
    }
    if cuts.is_empty() {
        return Ok(folded);
    }

    // The order of the atoms matters only if an atom must select one of
    // several metals.
    let ranking = LazyCell::new(|| {
        folded
            .canonical_ranking()
            .expect("the hydrogen counts are known")
    });
    let mut cuts: Vec<(AtomId, Cut)> = cuts.into_iter().collect();
    if cuts.iter().any(|(_, cut)| cut.bonds.len() > 1) {
        cuts.sort_by_key(|&(id, _)| ranking.rank(id));
        for (_, cut) in &mut cuts {
            cut.bonds.sort_by_key(|&(metal, _)| ranking.rank(metal));
        }
    }

    // An atom with too large a valence has one dative bond to a metal. The
    // metal with the fewest dative bonds so far is selected.
    let mut dative: BTreeMap<AtomId, usize> = BTreeMap::new();
    for (id, cut) in &mut cuts {
        if !is_over_valent(folded.atom(*id)) {
            continue;
        }
        cut.dative = cut
            .bonds
            .iter()
            .filter(|&&(_, order)| order == 1)
            .map(|&(metal, _)| metal)
            .min_by_key(|metal| dative.get(metal).copied().unwrap_or(0));
        if let Some(metal) = cut.dative {
            *dative.entry(metal).or_default() += 1;
        }
    }

    let mut atoms: AtomMap<Atom> = folded.atoms().map(|atom| *atom).collect();
    for (id, cut) in &cuts {
        let charges = charges_after(folded.atom(*id), cut);
        atoms[*id].charge = i8::try_from(charges.atom).unwrap_or(i8::MIN);
        atoms[*id].hydrogens = Some(charges.hydrogens);
        // The metals with the least charge so far get the charge first.
        let mut metals: Vec<AtomId> = cut.bonds.iter().map(|&(metal, _)| metal).collect();
        metals.sort_by_key(|metal| excess[metal]);
        for metal in metals.iter().cycle().take(charges.metals) {
            *excess.entry(*metal).or_default() += 1;
        }
    }
    for (&metal, &excess) in &excess {
        let atom = &mut atoms[metal];
        if let Some(charge) = metal_charge(
            atom.element()
                .expect("a metal pattern matches only elements"),
            i32::from(atom.charge),
            excess,
        ) {
            atom.charge = i8::try_from(charge).unwrap_or(i8::MAX);
        }
    }

    let mut builder = MoleculeBuilder::new();
    builder.append_with(
        &folded,
        |atom| Some(atoms[atom.id()]),
        |bond| match removed[bond.id()] {
            true => BondEdit::Remove,
            false => BondEdit::Keep,
        },
    );
    Ok(builder
        .build(Hydrogens::AsStated)
        .expect("a copy of a valid molecule with fewer bonds"))
}

/// The charges that follow from the removal of bonds from one non-metal
/// atom.
struct Charges {
    /// The new charge of the atom.
    atom: i32,
    /// The number of units of positive charge that go to the metals.
    metals: usize,
    /// The new hydrogen count of the atom.
    hydrogens: u8,
}

/// Calculates the charge of the non-metal `atom` after the bonds of `cut`
/// are removed, and the charge that the metals get.
///
/// This follows `MetalDisconnector::adjust_charges` of RDKit. In place of
/// the number of radical electrons of RDKit, this function uses the
/// difference between the valence of the atom and the lowest of its normal
/// valences that is not smaller.
fn charges_after(atom: AtomRef<'_>, cut: &Cut) -> Charges {
    let element = atom
        .element()
        .expect("a metal pattern matches only elements, so the non-metal is not a wildcard");
    let hydrogens = i32::from(atom.hydrogens.unwrap_or(0));
    let order = cut.order();
    let before = i32::from(atom.bond_sum()) + hydrogens - i32::from(cut.dative.is_some());
    let unpaired = atom
        .valences()
        .iter()
        .map(|&v| i32::from(v))
        .find(|&v| v >= before)
        .map_or(0, |v| v - before);
    let filled = before + unpaired - order;

    let allowed = valences(element);
    // The lowest allowed valence that is not smaller than the valence after
    // the cut. The difference is the charge.
    let fits = allowed
        .iter()
        .map(|&v| i32::from(v))
        .find(|&v| v >= filled)
        .filter(|_| allowed.first() != Some(&-1));
    let (mut charge, after, mut kept_unpaired) = match (fits, allowed.last()) {
        (Some(v), _) => (filled - v, filled, 0),
        // The valence is larger than every allowed valence.
        (None, Some(&last)) if allowed.first() != Some(&-1) => (-order, i32::from(last), 0),
        _ => (-order, 0, 0),
    };
    // An atom that had an unpaired electron keeps the electron of the bond
    // as an unpaired electron, and does not get the charge. An example is the
    // carbon of a carbonyl ligand that is written as `[C]=O`.
    if fits.is_some() && unpaired % 2 == 1 && charge < 0 {
        charge += 1;
        kept_unpaired = 1;
    }
    let removed = i32::try_from(cut.bonds.len()).unwrap_or(i32::MAX);
    let degree = i32::try_from(atom.degree()).unwrap_or(i32::MAX) - removed + hydrogens;
    // An atom with a double bond does not get a negative charge.
    if charge == -1 && after == degree + 1 {
        charge = 0;
    }
    // A carbon with a triple bond keeps the electrons of a dative bond, as
    // in `[C-]#[O+]`. The metal then gets no charge.
    let dative = charge == -1 && element == Element::Carbon && after == degree + 2;
    // An atom with no removed bond order had only a dative bond.
    let from_metals = if dative || order == 0 { 0 } else { charge } + kept_unpaired;

    // RDKit calculates the hydrogens of an atom that is written with no
    // brackets again. The count changes for a carbon with a double bond,
    // which gets no charge, and for a boron, whose anion has the valence 4.
    // An atom that had an unpaired electron gets no hydrogens.
    let left = before - order;
    let after_cut = Atom {
        charge: i8::try_from(charge).unwrap_or(i8::MIN),
        ..Atom::new(element)
    };
    let added = after_cut
        .valences()
        .iter()
        .map(|&v| i32::from(v))
        .find(|&v| v >= left)
        .filter(|_| unpaired == 0)
        .map_or(0, |v| v - left);
    Charges {
        atom: charge,
        metals: usize::try_from(-from_metals).unwrap_or(0),
        hydrogens: u8::try_from(hydrogens + added).unwrap_or(u8::MAX),
    }
}

/// Calculates the charge of a metal of `element` with the charge `current`
/// that gets `excess` units of positive charge from the atoms that it was
/// bonded to.
///
/// Returns `None` if the charge of the metal does not change. This follows
/// `MetalDisconnector::adjust_charges` of RDKit.
fn metal_charge(element: Element, current: i32, excess: i32) -> Option<i32> {
    let allowed = valences(element);
    let highest = allowed.iter().copied().max().map_or(-1, i32::from);
    // The charge is not made larger than the highest allowed valence.
    if highest != -1 && current >= highest {
        return None;
    }
    // The function accepts a positive charge from the source as correct.
    // It adds the charge from the removed bonds to it.
    let wanted = excess + current.max(0);
    // If the list ends with a real valence, that valence is the limit. A
    // list that ends with -1 has no limit.
    let limited = match allowed.last() {
        Some(&last) if last != -1 && allowed.first() != Some(&-1) => wanted.min(i32::from(last)),
        _ => wanted,
    };
    (limited > current).then_some(limited)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn both_patterns_are_valid() {
        assert!(BONDS.iter().all(|pattern| pattern.len() == 2));
    }

    #[test]
    fn a_metal_charge_stops_at_the_last_allowed_valence() {
        // Aluminium has the valence 3 only.
        assert_eq!(metal_charge(Element::Aluminium, 0, 3), Some(3));
        assert_eq!(metal_charge(Element::Aluminium, 0, 4), Some(3));
        assert_eq!(metal_charge(Element::Aluminium, 3, 1), None);
        // The list of magnesium ends with -1.
        assert_eq!(metal_charge(Element::Magnesium, 0, 3), Some(3));
        // Iron has no list.
        assert_eq!(metal_charge(Element::Iron, 2, 1), Some(3));
        assert_eq!(metal_charge(Element::Iron, 0, 0), None);
    }
}
