//! The numbering of ring systems that have one of their own: purine's
//! atoms are 1 to 9 however purine is written, and a steroid's carbons 1
//! to 17.
//!
//! [`ring_numberings`] knows the commoner parent rings by their skeletons
//! and gives each ring system that is one its [`Locants`]. A parent is
//! told by its ring bonds and its ring atoms' elements alone, so it is
//! found whatever is on it and however saturated it is: piperidine is
//! numbered as pyridine, as it is when named.
//!
//! This is not all of IUPAC's ring numbering, which names any fused ring
//! system by rule; it is a table. Benzene and naphthalene are left out on
//! purpose: every atom of theirs is alike, so which is 1 is decided by
//! what is on the ring and how senior each group is, which is naming.

use mm_core::{AtomId, Element, Locants, Molecule, RingSystem};

/// A ring system with a numbering of its own.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RingNumbering {
    /// The parent ring whose numbering it is, by its unsaturated name:
    /// `"purine"`, `"pyridine"` for piperidine too, `"steroid"`.
    pub parent: &'static str,
    /// Which ring system, as an index into
    /// [`Molecule::ring_systems`].
    pub system: usize,
    /// The label of each ring atom, in order: `1`, `2`, `3`, `3a`, `4`.
    pub locants: Locants,
}

/// A parent ring: its atoms in the order they are numbered, and the bonds
/// between them.
struct Parent {
    name: &'static str,
    /// Each atom as its symbol and its locant, in order of locant: `N1 C2`.
    atoms: &'static str,
    /// Each ring bond as two locants: `1-2 2-3`.
    bonds: &'static str,
}

/// The bonds round a ring of five, and of six.
const FIVE: &str = "1-2 2-3 3-4 4-5 5-1";
const SIX: &str = "1-2 2-3 3-4 4-5 5-6 6-1";
/// The bonds of a five-membered ring fused to a six-membered one, and of
/// two six-membered rings fused, numbered as indole and quinoline are.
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
    // Rings A to D of gonane: A and B share 5-10, B and C 8-9, C and D
    // 13-14.
    parent(
        "steroid",
        "C1 C2 C3 C4 C5 C6 C7 C8 C9 C10 C11 C12 C13 C14 C15 C16 C17",
        "1-2 2-3 3-4 4-5 5-10 10-1 5-6 6-7 7-8 8-9 9-10 \
         9-11 11-12 12-13 13-14 14-8 14-15 15-16 16-17 17-13",
    ),
];

/// The most ways of laying a parent over a ring system that are looked
/// at. The most symmetrical skeleton here is a ring of six, with twelve.
const MAX_MAPPINGS: usize = 48;

impl Parent {
    /// Each atom's element and locant, in order of locant.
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

    /// Each bond as the places of its two atoms in [`atoms`](Parent::atoms).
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

/// The numbering of each ring system of `mol` that is a parent ring known
/// here, in order of ring system.
///
/// Where a parent's atoms can be numbered more than one way round, as
/// pyridine's can from its nitrogen, the lowest numbers go first to ring
/// atoms other than carbon that carry a hydrogen or a substituent (the
/// NH of an imidazole is 1), then to every ring atom with a substituent
/// (2-methylpyridine, not 6-). IUPAC goes on to rank the substituents;
/// this does not, so 3-ethyl-5-methylpyridine may have its two numbers the
/// other way round.
pub fn ring_numberings(mol: &Molecule) -> Vec<RingNumbering> {
    mol.ring_systems()
        .iter()
        .enumerate()
        .filter_map(|(index, system)| {
            let (parent, atoms) = PARENTS.iter().find_map(|parent| {
                let atoms = numbered(mol, system, parent)?;
                Some((parent, atoms))
            })?;
            let labels = parent.atoms().into_iter().map(|(_, locant)| locant);
            Some(RingNumbering {
                parent: parent.name,
                system: index,
                locants: Locants::from_pairs(labels.zip(atoms))
                    .expect("a parent's locants and a mapping's atoms are each distinct"),
            })
        })
        .collect()
}

/// The atoms of `system` in the order `parent` numbers them, if it is
/// that parent.
fn numbered(mol: &Molecule, system: &RingSystem, parent: &Parent) -> Option<Vec<AtomId>> {
    let atoms = parent.atoms();
    if atoms.len() != system.atoms().len() {
        return None;
    }
    let in_system = |atom: AtomId| system.atoms().binary_search(&atom).is_ok();
    // Whether something other than hydrogen hangs off a ring atom, and
    // whether a hydrogen does.
    let substituted = |atom: AtomId| {
        mol.atom(atom)
            .neighbours()
            .any(|(n, _)| !in_system(n.id()) && n.element != Element::Hydrogen)
    };
    let has_hydrogen = |atom: AtomId| {
        mol.atom(atom).hydrogens.unwrap_or(0) > 0
            || mol
                .atom(atom)
                .neighbours()
                .any(|(n, _)| n.element == Element::Hydrogen)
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
        // The first of the best, so that ties fall the same way each time.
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

    /// Every parent's atoms are elements with distinct locants, its bonds
    /// join them into one piece, and no two parents are alike.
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
