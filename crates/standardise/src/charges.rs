//! The operations that move hydrogens to change charges: [`uncharge`] and
//! [`reionise`].

use std::cell::LazyCell;
use std::collections::HashSet;
use std::sync::LazyLock;

use mm_core::{Atom, AtomId, AtomMap, Element, Molecule};
use mm_core::{CanonicalRanking, UnknownHydrogens};
use mm_parse::smarts;
use mm_query::{MatchOptions, Query, Target};

use crate::data::acid_base::ACID_BASE_PAIRS;
use crate::data::charges::{
    CHARGE_CORRECTIONS, EARLY_ATOMS, NEGATIVE, NEGATIVE_ACID, POSITIVE_WITH_HYDROGEN,
    POSITIVE_WITHOUT_HYDROGEN,
};

/// Parses a pattern of a constant table.
///
/// # Panics
///
/// Panics if the pattern is not valid SMARTS. A test parses each table.
pub(crate) fn pattern(name: &str, smarts: &str) -> Query {
    smarts::parse(smarts)
        .unwrap_or_else(|error| panic!("the pattern of {name} is not valid: {error}"))
}

/// The patterns of [`uncharge`].
struct Sites {
    positive_with_hydrogen: Query,
    positive_without_hydrogen: Query,
    negative: Query,
    negative_acid: Query,
}

static SITES: LazyLock<Sites> = LazyLock::new(|| Sites {
    positive_with_hydrogen: pattern("a positive atom with a hydrogen", POSITIVE_WITH_HYDROGEN),
    positive_without_hydrogen: pattern(
        "a positive atom with no hydrogen",
        POSITIVE_WITHOUT_HYDROGEN,
    ),
    negative: pattern("a negative atom", NEGATIVE),
    negative_acid: pattern("the anion of an acid", NEGATIVE_ACID),
});

/// An acid and its conjugate base, as patterns. The last atom of each
/// pattern is the atom that loses or gains the hydrogen.
struct AcidBase {
    acid: Query,
    base: Query,
}

/// The pairs of [`ACID_BASE_PAIRS`], in the same order.
static ACIDS: LazyLock<Vec<AcidBase>> = LazyLock::new(|| {
    ACID_BASE_PAIRS
        .iter()
        .map(|(name, acid, base)| AcidBase {
            acid: pattern(name, acid),
            base: pattern(name, base),
        })
        .collect()
});

/// The patterns of [`CHARGE_CORRECTIONS`], each with its charge.
static CORRECTIONS: LazyLock<Vec<(Query, i8)>> = LazyLock::new(|| {
    CHARGE_CORRECTIONS
        .iter()
        .map(|&(smarts, charge)| (pattern("a charge correction", smarts), charge))
        .collect()
});

/// Returns whether the element of `atom` is an early element, as RDKit
/// defines it ([`EARLY_ATOMS`]). A wildcard has the atomic number 0, so it
/// is not an early element.
fn is_early(atom: Atom) -> bool {
    EARLY_ATOMS.contains(&atom.atomic_number())
}

/// Returns the sum of the charges of the atoms of `molecule`.
fn total_charge(molecule: &Molecule) -> i32 {
    molecule.atoms().map(|atom| i32::from(atom.charge)).sum()
}

/// Returns a copy of `atom` with its charge changed by `charge` and its
/// implicit hydrogen count changed by `hydrogens`.
fn changed(atom: Atom, charge: i8, hydrogens: i8) -> Atom {
    Atom {
        charge: atom.charge.saturating_add(charge),
        hydrogens: atom.hydrogens.map(|h| h.saturating_add_signed(hydrogens)),
        ..atom
    }
}

/// Returns `molecule` with its charges removed where a change of a
/// hydrogen count can remove them. This is the `Uncharger` of RDKit, with
/// its default options.
///
/// A negative atom gains a hydrogen and a positive atom loses one. A
/// carboxylate becomes the acid, and an ammonium becomes the amine. The
/// operation keeps the charges that it cannot remove, and the charges that
/// balance them:
///
/// - A positive atom with no hydrogen keeps its charge. An example is the
///   nitrogen of a quaternary ammonium. For each such charge, one negative atom keeps
///   its charge, so that the molecule stays neutral. The negative atoms
///   that are not anions of acids get their hydrogens first, then the
///   anions of acids, each group in canonical order. Betaine
///   `C[N+](C)(C)CC(=O)[O-]` does not change.
/// - A negative atom next to a positive atom keeps its charge, as in a
///   nitro group or an N-oxide.
/// - A positive atom with a hydrogen loses the hydrogen only while the sum
///   of the charges is positive. A zwitterion whose negative atom cannot
///   change therefore keeps both charges.
///
/// For the elements to the left of carbon, a charge has the opposite
/// effect on the number of bonds. A negative boron loses a hydrogen
/// (`C[BH-](C)C` gives `CB(C)C`), and a negative boron with no hydrogen
/// keeps its charge. A positive carbon gains a hydrogen.
///
/// [`mm_algo::neutralise`] is a different operation. It removes each
/// charge that a change of a hydrogen count can remove, if the result has
/// a normal valence. It does not keep the sum of the charges at zero, so
/// it gives `C[N+](C)(C)CC(=O)O` for betaine.
///
/// The canonical order here is that of
/// [`Molecule::canonical_ranking`], which is not that of RDKit. If only
/// some of the negative atoms of one group can get a hydrogen, the two
/// toolkits can select different atoms. If only some of the positive
/// atoms can lose their charge, this function also takes them in
/// canonical order, so that the result does not depend on the order of
/// the atoms. RDKit takes them in the order of the input.
///
/// The atoms stay in the same order. Plain hydrogen atoms become hydrogen
/// counts.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an atom
/// is not known.
pub fn uncharge(molecule: &Molecule) -> Result<Molecule, UnknownHydrogens> {
    let folded = molecule.fold_hydrogens()?.into_molecule();
    let target = Target::new(folded.as_checked().expect("the hydrogen counts are known"));
    // Each pattern is one atom, so each match is one atom. A wildcard is
    // never a site: it keeps its charge and its hydrogen count.
    let found = |pattern: &Query| {
        let mut atoms: Vec<AtomId> = pattern
            .matches(&target, MatchOptions::default())
            .map(|found| found.atoms()[0])
            .filter(|&id| !folded.atom(id).is_wildcard())
            .collect();
        atoms.sort_unstable();
        atoms
    };
    let ranking = LazyCell::new(|| {
        folded
            .canonical_ranking()
            .expect("the hydrogen counts are known")
    });
    let by_rank = |atoms: &mut Vec<AtomId>| atoms.sort_by_key(|&id| ranking.rank(id));

    let mut positive = found(&SITES.positive_with_hydrogen);
    let mut negative = found(&SITES.negative);
    let mut acids = found(&SITES.negative_acid);
    // The positive charge that cannot be removed. A positive atom with a
    // hydrogen can always lose the hydrogen or, for carbon and the early
    // elements, gain one.
    // The charge of a positive wildcard also cannot be removed.
    let fixed: i32 = found(&SITES.positive_without_hydrogen)
        .iter()
        .map(|&id| folded.atom(id))
        .chain(
            folded
                .atoms()
                .filter(|atom| atom.is_wildcard() && atom.charge > 0),
        )
        .map(|atom| i32::from(atom.charge))
        .sum();
    // The order matters only if some negative atoms keep their charge.
    if fixed > 0 {
        by_rank(&mut negative);
        by_rank(&mut acids);
    }

    // An anion of an acid next to a positive atom balances one unit of the
    // charge of that atom, and keeps its own charge. An example is one
    // oxygen of a nitrate.
    let mut balanced: AtomMap<i8> = AtomMap::new(&folded, 0);
    let mut free_acids = Vec::new();
    for &id in &acids {
        let beside = folded.atom(id).neighbours().find(|to| to.charge > 0);
        match beside {
            Some(to) if balanced[to.id()] < to.charge => balanced[to.id()] += 1,
            _ => free_acids.push(id),
        }
    }
    let removable: Vec<AtomId> = negative
        .iter()
        .copied()
        .filter(|id| !acids.contains(id))
        .chain(free_acids)
        .collect();

    let mut atoms: AtomMap<Atom> = folded.atoms().map(|atom| *atom).collect();
    // The number of negative atoms that lose their charge. The loop stops
    // when this number is zero. RDKit does not test for a negative number.
    // If the number starts below zero, the loop does not stop early, and
    // every negative atom loses its charge. This function does the same.
    let mut surplus = i32::try_from(removable.len()).unwrap_or(i32::MAX) - fixed;
    if surplus != 0 {
        for &id in &removable {
            let atom = atoms[id];
            let early = is_early(atom);
            if early && atom.hydrogens == Some(0) {
                continue;
            }
            atoms[id] = changed(atom, 1, if early { -1 } else { 1 });
            surplus -= 1;
            if surplus == 0 {
                break;
            }
        }
    }

    let mut net: i32 = atoms
        .values()
        .iter()
        .map(|atom| i32::from(atom.charge))
        .sum();
    if net > 0 {
        let on_positive: i32 = positive.iter().map(|&id| i32::from(atoms[id].charge)).sum();
        // The order matters only if some positive atoms keep their charge.
        if on_positive > net {
            by_rank(&mut positive);
        }
        for &id in &positive {
            while atoms[id].charge > 0 && net > 0 {
                let atom = atoms[id];
                let gains = atom.is(Element::Carbon) || is_early(atom);
                if !gains && atom.hydrogens == Some(0) {
                    break;
                }
                atoms[id] = changed(atom, -1, if gains { 1 } else { -1 });
                net -= 1;
            }
        }
    }
    Ok(folded.with_atoms(|atom| Some(atoms[atom.id()])))
}

/// Returns `molecule` with its hydrogens moved so that the strongest acids
/// are ionised first. This is the `Reionizer` of RDKit, with its list of
/// acids.
///
/// The operation has two parts:
///
/// 1. **Charge corrections.** A single atom of lithium, sodium or
///    potassium with no charge gets the charge +1. Magnesium and calcium
///    get +2, and chlorine gets −1. If the corrections made the molecule
///    more positive and it is not neutral, the strongest acids that still
///    have their hydrogens lose them, one for each unit of charge.
/// 2. **Hydrogen moves.** While the molecule has an acid with its hydrogen
///    that is stronger than an acid that is ionised, the hydrogen moves
///    from the stronger acid to the anion of the weaker acid. For example,
///    `[O-]c1ccc(cc1)C(=O)O` gives `Oc1ccc(cc1)C(=O)[O-]`.
///
/// The strength of an acid is its position in RDKit's ordered list of
/// acids. The operation does not calculate a pKa.
///
/// If an acid occurs more than once, the atom with the lowest canonical
/// rank ([`Molecule::canonical_ranking`]) is used. The result therefore
/// does not depend on the order of the atoms. RDKit uses the first
/// occurrence that its search finds, which depends on the order of the
/// atoms.
///
/// The atoms stay in the same order. Plain hydrogen atoms become hydrogen
/// counts.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an atom
/// is not known.
pub fn reionise(molecule: &Molecule) -> Result<Molecule, UnknownHydrogens> {
    let folded = molecule.fold_hydrogens()?.into_molecule();
    let start = total_charge(&folded);
    let mut current = corrected(&folded);

    let now = total_charge(&current);
    if now != 0 {
        for _ in 0..(now - start).max(0) {
            let Some((_, acid)) = strongest_protonated(&current) else {
                break;
            };
            current = moved(&current, [(acid, -1)]);
        }
    }

    // The pairs of atoms between which a hydrogen has moved. A second move
    // between the same atoms means that the moves repeat without end.
    let mut pairs: HashSet<(AtomId, AtomId)> = HashSet::new();
    while let (Some((acid_strength, acid)), Some((base_strength, base))) =
        (strongest_protonated(&current), weakest_ionised(&current))
    {
        // A lower position in the list is a stronger acid.
        let pair = (acid.min(base), acid.max(base));
        if acid_strength >= base_strength || acid == base || !pairs.insert(pair) {
            break;
        }
        current = moved(&current, [(acid, -1), (base, 1)]);
    }
    Ok(current)
}

/// Returns `molecule` with the charge corrections made.
fn corrected(molecule: &Molecule) -> Molecule {
    let target = Target::new(
        molecule
            .as_checked()
            .expect("the hydrogen counts are known"),
    );
    let mut atoms: AtomMap<Atom> = molecule.atoms().map(|atom| *atom).collect();
    for (pattern, charge) in CORRECTIONS.iter() {
        for found in pattern.matches(&target, MatchOptions::default()) {
            atoms[found.atoms()[0]].charge = *charge;
        }
    }
    molecule.with_atoms(|atom| Some(atoms[atom.id()]))
}

/// Returns `molecule` after each atom of `moves` gains (`1`) or loses
/// (`-1`) one hydrogen as H⁺. The charge of the atom changes by the same
/// number.
pub(crate) fn moved(
    molecule: &Molecule,
    moves: impl IntoIterator<Item = (AtomId, i8)>,
) -> Molecule {
    let mut atoms: AtomMap<Atom> = molecule.atoms().map(|atom| *atom).collect();
    for (id, by) in moves {
        atoms[id] = changed(atoms[id], by, by);
    }
    molecule.with_atoms(|atom| Some(atoms[atom.id()]))
}

/// Finds the strongest acid of `molecule` that has its hydrogen.
///
/// Returns the position of the acid in [`ACIDS`] and the atom with the
/// hydrogen, or `None` if no acid pattern matches.
fn strongest_protonated(molecule: &Molecule) -> Option<(usize, AtomId)> {
    let site = Site::new(molecule);
    ACIDS
        .iter()
        .enumerate()
        .find_map(|(at, pair)| Some((at, site.last_atom(&pair.acid, true)?)))
}

/// Finds the weakest acid of `molecule` that is ionised.
///
/// Returns the position of the acid in [`ACIDS`] and the negative atom, or
/// `None` if no base pattern matches.
fn weakest_ionised(molecule: &Molecule) -> Option<(usize, AtomId)> {
    let site = Site::new(molecule);
    ACIDS
        .iter()
        .enumerate()
        .rev()
        .find_map(|(at, pair)| Some((at, site.last_atom(&pair.base, false)?)))
}

/// A molecule prepared for the search for an acid or a base.
struct Site<'m> {
    target: Target<'m>,
    ranking: LazyCell<CanonicalRanking, Box<dyn FnOnce() -> CanonicalRanking + 'm>>,
}

impl<'m> Site<'m> {
    fn new(molecule: &'m Molecule) -> Site<'m> {
        Site {
            target: Target::new(
                molecule
                    .as_checked()
                    .expect("the hydrogen counts are known"),
            ),
            ranking: LazyCell::new(Box::new(|| {
                molecule
                    .canonical_ranking()
                    .expect("the hydrogen counts are known")
            })),
        }
    }

    /// Returns the atom that the last atom of `pattern` matches. If the
    /// pattern matches more than once, returns the atom with the lowest
    /// canonical rank. If `with_hydrogen` is true, only an atom with an
    /// implicit hydrogen counts.
    fn last_atom(&self, pattern: &Query, with_hydrogen: bool) -> Option<AtomId> {
        let last = pattern.atoms().last()?;
        let molecule = self.target.molecule();
        let mut atoms: Vec<AtomId> = pattern
            .matches(&self.target, MatchOptions::default())
            .map(|found| found[last])
            .filter(|&id| !with_hydrogen || molecule.atom(id).hydrogens != Some(0))
            .collect();
        atoms.sort_unstable();
        atoms.dedup();
        match atoms[..] {
            [] => None,
            [only] => Some(only),
            // The ranking is calculated only if there is a choice.
            _ => atoms.into_iter().min_by_key(|&id| self.ranking.rank(id)),
        }
    }
}

#[cfg(test)]
mod tests {
    use mm_query::{AtomPrimitive, Expr};

    use super::*;

    #[test]
    fn every_pattern_is_valid() {
        assert_eq!(ACIDS.len(), ACID_BASE_PAIRS.len());
        assert_eq!(CORRECTIONS.len(), CHARGE_CORRECTIONS.len());
        assert!(!SITES.negative.is_empty());
    }

    /// Returns whether `expr` contains the primitive `Charge(-1)`.
    fn is_negative(expr: &Expr<AtomPrimitive>) -> bool {
        match expr {
            Expr::Primitive(primitive) => *primitive == AtomPrimitive::Charge(-1),
            Expr::Not(inner) => is_negative(inner),
            Expr::And(items) | Expr::Or(items) => items.iter().any(is_negative),
        }
    }

    #[test]
    fn the_acid_atom_is_the_last_atom_of_each_pattern() {
        // The base pattern has the same atoms with one negative charge.
        // The last atom of the base is negative, and the last atom of the
        // acid is not. The other atoms of the two patterns agree.
        for (name, pair) in ACID_BASE_PAIRS
            .iter()
            .map(|(name, ..)| name)
            .zip(ACIDS.iter())
        {
            assert_eq!(pair.acid.len(), pair.base.len(), "{name}");
            let negative = |query: &Query| -> Vec<bool> {
                query
                    .atoms()
                    .map(|atom| is_negative(query.atom_expr(atom)))
                    .collect()
            };
            let (acid, base) = (negative(&pair.acid), negative(&pair.base));
            let (Some((false, acid_rest)), Some((true, base_rest))) =
                (acid.split_last(), base.split_last())
            else {
                panic!("{name}: the last atom of the base is not the only new anion");
            };
            assert_eq!(acid_rest, base_rest, "{name}");
        }
    }
}
