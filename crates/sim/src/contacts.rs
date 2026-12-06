//! Selection of the atom pairs that have non-bonded interactions.

use mm_core::AtomId;
use mm_space::{AllAtom, Grid};

/// Selects the pairs of atoms that have a non-bonded term: a van der
/// Waals term in [`Uff`](crate::Uff), or an electrostatic term in
/// [`Coulomb`](crate::Coulomb).
///
/// Atoms that are bonded to each other or to a common atom never have a
/// non-bonded term. The bond and angle terms describe their interaction.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum Contacts {
    /// Every pair. This is correct for a small molecule. For `n` atoms
    /// there are about `n²/2` pairs, which is too many for a protein.
    #[default]
    All,
    /// The pairs that are at most this many ångströms apart in the
    /// conformer used to assign the parameters.
    ///
    /// The pair list is made once and does not update. Atoms that start
    /// further apart and later approach each other have no term. Use a
    /// distance larger than the interaction range, or assign the
    /// parameters again as the atoms move.
    Within(f64),
}

/// Returns the pairs that `contacts` selects. Each pair is the indices
/// of its two atoms in the order of the molecule's atoms, with the lower
/// index first. No pair has atoms that are bonded to each other or to a
/// common atom.
pub(crate) fn pairs(all_atom: AllAtom<'_>, contacts: Contacts) -> Vec<(usize, usize)> {
    let molecule = all_atom.molecule();
    let ids: Vec<AtomId> = molecule.atoms().map(|atom| atom.id()).collect();
    let near = |a: usize, b: usize| {
        let (a, b) = (molecule.atom(ids[a]), molecule.atom(ids[b]));
        a.neighbours()
            .any(|n| n.id() == b.id() || n.neighbours().any(|m| m.id() == b.id()))
    };
    let count = molecule.len();
    match contacts {
        Contacts::All => (0..count)
            .flat_map(|a| (a + 1..count).map(move |b| (a, b)))
            .filter(|&(a, b)| !near(a, b))
            .collect(),
        Contacts::Within(reach) => Grid::new(all_atom.positions())
            .pairs_within(reach)
            .into_iter()
            .map(|(a, b, _)| (a.index().min(b.index()), a.index().max(b.index())))
            .filter(|&(a, b)| !near(a, b))
            .collect(),
    }
}
