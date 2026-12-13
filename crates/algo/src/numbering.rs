//! Standard numbering of ring systems that have a fixed numbering. For
//! example, the atoms of purine are numbered 1 to 9 in any input order,
//! and the carbons of a steroid 1 to 17.
//!
//! [`ring_numberings`] recognises the common parent rings by their
//! skeletons and gives each matching ring system its [`Locants`]. A parent
//! is identified only by its ring bonds and the elements of its ring
//! atoms. It is therefore found with any substituents and at any degree of
//! saturation: piperidine is numbered as pyridine, as it is in
//! nomenclature.
//!
//! This module is a table. It is not the full IUPAC ring numbering, which
//! names any fused ring system by rule. Benzene and naphthalene are
//! omitted deliberately. Their ring atoms are all carbon, so the
//! substituents and their seniority determine which atom is 1. That is a
//! nomenclature task.

use mm_core::{AtomId, Element, Locants, Molecule, RingSystem, RingSystemId, UnknownHydrogens};

/// A ring system that has a standard numbering.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RingNumbering {
    /// The name of the parent ring that defines the numbering. It is the
    /// name of the unsaturated parent: `"purine"`, `"pyridine"` (also for
    /// piperidine), `"steroid"`.
    pub parent: &'static str,
    /// The id of the ring system. [`Molecule::ring_system`] returns the
    /// ring system for it.
    pub system: RingSystemId,
    /// The locant of each ring atom, in order: `1`, `2`, `3`, `3a`, `4`.
    pub locants: Locants,
}

/// A parent ring: its atoms in numbering order, and the bonds between
/// them.
struct Parent {
    name: &'static str,
    /// Each atom as its element symbol followed by its locant, in locant
    /// order: `N1 C2`.
    atoms: &'static str,
    /// Each ring bond as two locants: `1-2 2-3`.
    bonds: &'static str,
}

/// The bonds of a five-membered ring, and of a six-membered ring.
const FIVE: &str = "1-2 2-3 3-4 4-5 5-1";
const SIX: &str = "1-2 2-3 3-4 4-5 5-6 6-1";
/// The bonds of a five-membered ring fused to a six-membered ring, and of
/// two fused six-membered rings, numbered as in indole and quinoline.
const FIVE_SIX: &str = "1-2 2-3 3-3a 3a-4 4-5 5-6 6-7 7-7a 7a-1 3a-7a";
const SIX_SIX: &str = "1-2 2-3 3-4 4-4a 4a-5 5-6 6-7 7-8 8-8a 8a-1 4a-8a";

const fn parent(name: &'static str, atoms: &'static str, bonds: &'static str) -> Parent {
    Parent { name, atoms, bonds }
}

const PARENTS: &[Parent] = &[
    parent("pyrrole", "N1 C2 C3 C4 C5", FIVE),
    parent("furan", "O1 C2 C3 C4 C5", FIVE),
    parent("thiophene", "S1 C2 C3 C4 C5", FIVE),
    parent("pyrazole", "N1 N2 C3 C4 C5", FIVE),
    parent("imidazole", "N1 C2 N3 C4 C5", FIVE),
    parent("isoxazole", "O1 N2 C3 C4 C5", FIVE),
    parent("oxazole", "O1 C2 N3 C4 C5", FIVE),
    parent("isothiazole", "S1 N2 C3 C4 C5", FIVE),
    parent("thiazole", "S1 C2 N3 C4 C5", FIVE),
    parent("1,2,3-triazole", "N1 N2 N3 C4 C5", FIVE),
    parent("1,2,4-triazole", "N1 N2 C3 N4 C5", FIVE),
    parent("tetrazole", "N1 N2 N3 N4 C5", FIVE),
    parent("pyridine", "N1 C2 C3 C4 C5 C6", SIX),
    parent("pyridazine", "N1 N2 C3 C4 C5 C6", SIX),
    parent("pyrimidine", "N1 C2 N3 C4 C5 C6", SIX),
    parent("pyrazine", "N1 C2 C3 N4 C5 C6", SIX),
    parent("1,3,5-triazine", "N1 C2 N3 C4 N5 C6", SIX),
    parent("pyran", "O1 C2 C3 C4 C5 C6", SIX),
    parent("1,4-oxazine", "O1 C2 C3 N4 C5 C6", SIX),
    parent("1,4-dioxine", "O1 C2 C3 O4 C5 C6", SIX),
    parent("indole", "N1 C2 C3 C3a C4 C5 C6 C7 C7a", FIVE_SIX),
    parent("benzofuran", "O1 C2 C3 C3a C4 C5 C6 C7 C7a", FIVE_SIX),
    parent("benzothiophene", "S1 C2 C3 C3a C4 C5 C6 C7 C7a", FIVE_SIX),
    parent("indazole", "N1 N2 C3 C3a C4 C5 C6 C7 C7a", FIVE_SIX),
    parent("benzimidazole", "N1 C2 N3 C3a C4 C5 C6 C7 C7a", FIVE_SIX),
    parent("benzoxazole", "O1 C2 N3 C3a C4 C5 C6 C7 C7a", FIVE_SIX),
    parent("benzothiazole", "S1 C2 N3 C3a C4 C5 C6 C7 C7a", FIVE_SIX),
    parent("quinoline", "N1 C2 C3 C4 C4a C5 C6 C7 C8 C8a", SIX_SIX),
    parent("isoquinoline", "C1 N2 C3 C4 C4a C5 C6 C7 C8 C8a", SIX_SIX),
    parent("quinazoline", "N1 C2 N3 C4 C4a C5 C6 C7 C8 C8a", SIX_SIX),
    parent("quinoxaline", "N1 C2 C3 N4 C4a C5 C6 C7 C8 C8a", SIX_SIX),
    parent("pteridine", "N1 C2 N3 C4 C4a N5 C6 C7 N8 C8a", SIX_SIX),
    parent(
        "purine",
        "N1 C2 N3 C4 C5 C6 N7 C8 N9",
        "1-2 2-3 3-4 4-5 5-6 6-1 5-7 7-8 8-9 9-4",
    ),
    // Rings A to D of gonane. A and B share 5-10, B and C share 8-9, and
    // C and D share 13-14.
    parent(
        "steroid",
        "C1 C2 C3 C4 C5 C6 C7 C8 C9 C10 C11 C12 C13 C14 C15 C16 C17",
        "1-2 2-3 3-4 4-5 5-10 10-1 5-6 6-7 7-8 8-9 9-10 \
         9-11 11-12 12-13 13-14 14-8 14-15 15-16 16-17 17-13",
    ),
];

/// The maximum number of mappings of a parent onto a ring system that are
/// examined. The most symmetrical skeleton in the table is a six-membered
/// ring, which has twelve mappings.
const MAX_MAPPINGS: usize = 48;

impl Parent {
    /// Returns the element and locant of each atom, in locant order.
    fn atoms(&self) -> Vec<(Element, &'static str)> {
        self.atoms
            .split(' ')
            .map(|atom| {
                let symbol = atom.trim_end_matches(|c: char| !c.is_ascii_uppercase());
                let element = Element::from_symbol(symbol).expect("a parent's atoms are elements");
                (element, &atom[symbol.len()..])
            })
            .collect()
    }

    /// Returns each bond as the indices of its two atoms in
    /// [`atoms`](Parent::atoms).
    fn bonds(&self, atoms: &[(Element, &'static str)]) -> Vec<(usize, usize)> {
        let place = |locant: &str| {
            atoms
                .iter()
                .position(|&(_, l)| l == locant)
                .expect("a parent's bonds join its atoms")
        };
        self.bonds
            .split_whitespace()
            .map(|bond| {
                let (a, b) = bond.split_once('-').expect("a bond is two locants");
                (place(a), place(b))
            })
            .collect()
    }
}

/// Returns the numbering of each ring system of `mol` that matches a known
/// parent ring, in order of ring system.
///
/// Some parents can be numbered in more than one direction. For example,
/// pyridine can be numbered in either direction from its nitrogen. In that
/// case, the lowest locants go first to ring atoms other than carbon that
/// have a hydrogen or a substituent (the NH of an imidazole is 1). They
/// go next to every ring atom that has a substituent (2-methylpyridine,
/// not 6-methylpyridine). IUPAC then ranks the substituents, but this
/// function does not. 3-ethyl-5-methylpyridine can therefore get its two
/// locants in the opposite order.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the hydrogen count of an atom is
/// unknown. The direction of a numbering depends on which ring atoms have
/// a hydrogen.
pub fn ring_numberings(mol: &Molecule) -> Result<Vec<RingNumbering>, UnknownHydrogens> {
    mol.check_hydrogens()?;
    let numberings = mol
        .ring_systems()
        .iter()
        .filter_map(|system| {
            let (parent, atoms) = PARENTS.iter().find_map(|parent| {
                let atoms = numbered(mol, system, parent)?;
                Some((parent, atoms))
            })?;
            let labels = parent.atoms().into_iter().map(|(_, locant)| locant);
            Some(RingNumbering {
                parent: parent.name,
                system: system.id(),
                locants: Locants::from_pairs(labels.zip(atoms))
                    .expect("a parent's locants and a mapping's atoms are each distinct"),
            })
        })
        .collect();
    Ok(numberings)
}

/// Returns the atoms of `system` in the numbering order of `parent`, or
/// `None` if the system does not match that parent.
fn numbered(mol: &Molecule, system: &RingSystem, parent: &Parent) -> Option<Vec<AtomId>> {
    let atoms = parent.atoms();
    if atoms.len() != system.atoms().len() {
        return None;
    }
    let in_system = |atom: AtomId| system.atoms().binary_search(&atom).is_ok();
    // Whether a ring atom has a substituent other than hydrogen, and
    // whether it has a hydrogen.
    let substituted = |atom: AtomId| {
        mol.atom(atom)
            .neighbours()
            .any(|n| !in_system(n.id()) && n.element != Element::Hydrogen)
    };
    let has_hydrogen = |atom: AtomId| {
        mol.atom(atom).hydrogens.is_some_and(|count| count > 0)
            || mol
                .atom(atom)
                .neighbours()
                .any(|n| n.element == Element::Hydrogen)
    };

    system
        .skeleton_mappings(mol, &parent.bonds(&atoms), MAX_MAPPINGS)
        .into_iter()
        .map(|mapping| -> Vec<AtomId> { mapping.iter().map(|&i| system.atoms()[i]).collect() })
        .filter(|order| {
            order
                .iter()
                .zip(&atoms)
                .all(|(&atom, &(element, _))| mol.atom(atom).element == element)
        })
        // `min_by_key` takes the first best order. Thus ties always give
        // the same result.
        .min_by_key(|order| {
            let places = |wanted: &dyn Fn(AtomId) -> bool| -> Vec<usize> {
                (0..order.len()).filter(|&i| wanted(order[i])).collect()
            };
            let hetero = |atom: AtomId| {
                mol.atom(atom).element != Element::Carbon
                    && (has_hydrogen(atom) || substituted(atom))
            };
            (places(&hetero), places(&substituted))
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Checks that the atoms of every parent are elements with distinct
    /// locants, that its bonds connect them into one component, and that no
    /// two parents are the same.
    #[test]
    fn parents_are_well_formed() {
        for (i, parent) in PARENTS.iter().enumerate() {
            let atoms = parent.atoms();
            let bonds = parent.bonds(&atoms);
            let mut locants: Vec<&str> = atoms.iter().map(|&(_, l)| l).collect();
            locants.sort_unstable();
            locants.dedup();
            assert_eq!(locants.len(), atoms.len(), "{}", parent.name);
            let mut reached = vec![false; atoms.len()];
            reached[0] = true;
            for _ in 0..atoms.len() {
                for &(a, b) in &bonds {
                    if reached[a] || reached[b] {
                        (reached[a], reached[b]) = (true, true);
                    }
                }
            }
            assert!(reached.iter().all(|&r| r), "{}", parent.name);
            for other in &PARENTS[i + 1..] {
                assert_ne!(parent.name, other.name);
                assert!(
                    (parent.atoms, parent.bonds) != (other.atoms, other.bonds),
                    "{} and {}",
                    parent.name,
                    other.name
                );
            }
        }
    }
}
