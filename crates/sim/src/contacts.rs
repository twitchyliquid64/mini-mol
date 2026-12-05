//! Which pairs of atoms act on each other through space.

use mm_core::AtomId;
use mm_space::{AllAtom, Grid};

/// Which pairs of atoms have a term for acting on each other through
/// space: a van der Waals term in [`Uff`](crate::Uff), and the pull or
/// push of their charges in [`Coulomb`](crate::Coulomb).
///
/// Atoms bonded to each other or to a common atom never have one: what
/// they do to each other is in the terms for the bond and the angle.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum Contacts {
    /// Every pair. Right for a molecule; for `n` atoms there are about
    /// `n²/2`, which for a protein is too many.
    #[default]
    All,
    /// The pairs within this many ångströms of each other in the
    /// conformer the parameters are assigned for. The list is made once:
    /// atoms that start further apart and come together later do not see
    /// each other, so make it generous, or assign again as things move.
    Within(f64),
}

/// The pairs `contacts` says, each as the places of its two atoms in the
/// order of the molecule's atoms, the lower first: none bonded to each
/// other or to a common atom.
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
