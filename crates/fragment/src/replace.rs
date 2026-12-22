//! The side chains of a core and the core without its side chains: see
//! [`replace_core`] and [`replace_side_chains`].

use std::collections::{HashMap, HashSet};

use mm_core::{Atom, AtomId, AtomMap, BondOrder, CheckedMolecule, MoleculeBuilder, Neighbour};

use crate::build::{build_with_inferred_counts, with_effective_stereo};

/// A bond between a core atom and an atom that is not in the core.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Cut {
    /// The core atom.
    pub(crate) core: AtomId,
    /// The atom that is not in the core.
    pub(crate) side: AtomId,
    pub(crate) order: BondOrder,
    /// The position of the core atom in the list of core atoms.
    pub(crate) position: usize,
    /// The label of the wildcard atom that replaces the removed end.
    pub(crate) label: u16,
}

/// Which end of each [`Cut`] stays in the result.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Keep {
    Core,
    SideChains,
}

/// Removes the core from `molecule` and returns the side chains, as
/// RDKit's `ReplaceCore` does.
///
/// `core` lists the atoms of the core. The usual source is a substructure
/// match (`Match::atoms` of `mm-query`), which lists the atoms in the order
/// of the query atoms.
///
/// The result has each atom that is not in `core`. For each bond between a
/// core atom and another atom, the result has a wildcard atom in the place
/// of the core atom, with a bond of the same order. Each wildcard atom has
/// a label, as its isotope: `[1*]`, `[2*]`, and so on.
///
/// The labels are in the order of the core atoms in `core`. If one core
/// atom has more than one side chain, the side chain with the smaller atom
/// id gets the smaller label. RDKit gives those side chains an order
/// that depends on addresses in memory.
///
/// A side chain that is bonded to the core at two atoms gets two wildcard
/// atoms: the result for tetralin and its benzene ring is `[1*]CCCC[2*]`.
/// The result has more than one part if the core has more than one side
/// chain. If each atom is in `core`, the result is empty.
///
/// The molecule holds one Kekulé form of each aromatic ring. If `core`
/// has only a part of an aromatic ring, the order of the bond to a
/// wildcard atom is the order in that Kekulé form.
///
/// # Stereo
///
/// A tetrahedral centre beside the core keeps its chirality, with the
/// wildcard atom in the place of the core atom. A double bond beside the
/// core keeps its geometry in the same way. A double bond between a core
/// atom and a side chain atom loses its geometry.
///
/// A stated configuration that gives no stereoisomer is removed, in the
/// molecule and then in the result
/// ([`CheckedMolecule::effective_stereo`]).
///
/// # Panics
///
/// Panics if an id in `core` is out of range. This occurs when the id
/// comes from a different molecule.
///
/// ```
/// use mm_fragment::replace_core;
/// use mm_parse::smiles;
///
/// // The atoms 3 to 8 are the pyrimidine ring.
/// let molecule = smiles::molecule("BrCCc1cncnc1C(=O)O")?;
/// let ring: Vec<_> = molecule.atoms().map(|atom| atom.id()).skip(3).take(6).collect();
/// let side_chains = replace_core(&molecule, &ring);
/// assert_eq!(smiles::write_canonical(&side_chains), "[1*]CCBr.[2*]C(=O)O");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn replace_core(molecule: &CheckedMolecule, core: &[AtomId]) -> CheckedMolecule {
    let mut cuts = cuts(molecule, core);
    // Two cuts of one side chain atom at one core atom do not occur, so
    // the key gives one order.
    cuts.sort_by_key(|cut| (cut.position, cut.side));
    part(molecule, core, &numbered(cuts), Keep::SideChains).0
}

/// Removes the side chains of the core from `molecule` and returns the
/// core, as RDKit's `ReplaceSidechains` does.
///
/// `core` lists the atoms of the core, as for [`replace_core`].
///
/// The result has each atom of `core`. For each bond between a core atom
/// and another atom, the result has a wildcard atom in the place of the
/// other atom. Each wildcard atom has a label, as its isotope: `[1*]`,
/// `[2*]`, and so on. The labels are in the order of the core atoms in
/// `core`, and then in the order of the bonds of one core atom.
///
/// The bond to a wildcard atom is always a single bond, as in RDKit: the
/// result for cyclohexanone and its ring is `[1*]C1CCCCC1`. The hydrogen
/// count of a core atom that loses a double bond or a triple bond in this
/// way is inferred again.
///
/// # Differences from RDKit
///
/// - Each bond to a side chain gets its own wildcard atom. If one side
///   chain atom has bonds to two core atoms, RDKit changes that atom to
///   one wildcard atom with two bonds.
/// - A wildcard atom has no charge. RDKit changes the side chain atom to a
///   wildcard atom and keeps its charge: its result for nitrobenzene and
///   the benzene ring is `[1*+]c1ccccc1`.
/// - RDKit does not infer the hydrogen count of a core atom that the
///   SMILES writes in brackets. For the nitrogen of `C[N+](C)=O` as the
///   core, RDKit gives `[1*][N+]([2*])[3*]` and this function gives
///   `[1*][NH+]([2*])[3*]`.
///
/// # Stereo
///
/// A tetrahedral centre in the core keeps its chirality, with the wildcard
/// atom in the place of the side chain atom. A double bond in the core
/// keeps its geometry in the same way.
///
/// A stated configuration that gives no stereoisomer is removed, in the
/// molecule and then in the result
/// ([`CheckedMolecule::effective_stereo`]).
///
/// # Panics
///
/// Panics if an id in `core` is out of range. This occurs when the id
/// comes from a different molecule.
///
/// ```
/// use mm_fragment::replace_side_chains;
/// use mm_parse::smiles;
///
/// // The atoms 3 to 8 are the pyrimidine ring.
/// let molecule = smiles::molecule("BrCCc1cncnc1C(=O)O")?;
/// let ring: Vec<_> = molecule.atoms().map(|atom| atom.id()).skip(3).take(6).collect();
/// let core = replace_side_chains(&molecule, &ring);
/// assert_eq!(smiles::write_canonical(&core), "[1*]c1cncnc1[2*]");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn replace_side_chains(molecule: &CheckedMolecule, core: &[AtomId]) -> CheckedMolecule {
    part(molecule, core, &numbered(cuts(molecule, core)), Keep::Core).0
}

/// Returns each bond between an atom of `core` and an atom that is not in
/// `core`, in the order of the core atoms and then in the order of the
/// bonds of one core atom. An atom that is in `core` more than once counts
/// at its first position.
fn cuts(molecule: &CheckedMolecule, core: &[AtomId]) -> Vec<Cut> {
    let in_core: HashSet<AtomId> = core.iter().copied().collect();
    let mut seen = HashSet::new();
    core.iter()
        .enumerate()
        .filter(|&(_, &id)| seen.insert(id))
        .flat_map(|(position, &id)| {
            molecule
                .atom(id)
                .bonds()
                .filter(|(_, other)| !in_core.contains(&other.id()))
                .map(move |(bond, other)| Cut {
                    core: id,
                    side: other.id(),
                    order: bond.order(),
                    position,
                    label: 0,
                })
                .collect::<Vec<_>>()
        })
        .collect()
}

/// Returns `cuts` with the labels 1, 2, 3 and so on, in order.
fn numbered(cuts: Vec<Cut>) -> Vec<Cut> {
    cuts.into_iter()
        .zip(1u16..)
        .map(|(cut, label)| Cut { label, ..cut })
        .collect()
}

/// Returns the core of `molecule` or its side chains, with a wildcard atom
/// for each cut, and the wildcard atom of each cut, in the order of
/// `cuts`. The label of a wildcard atom is the label of its cut.
///
/// `core` lists the atoms on the core end of the cuts. Each bond between
/// an atom of `core` and another atom must be in `cuts`, or the result
/// does not have that bond.
pub(crate) fn part(
    molecule: &CheckedMolecule,
    core: &[AtomId],
    cuts: &[Cut],
    keep: Keep,
) -> (CheckedMolecule, Vec<AtomId>) {
    let mut in_core = AtomMap::new(molecule, false);
    for &id in core {
        in_core[id] = true;
    }
    let is_kept = |id: AtomId| in_core[id] == (keep == Keep::Core);
    let ends = |cut: &Cut| match keep {
        Keep::Core => (cut.core, cut.side),
        Keep::SideChains => (cut.side, cut.core),
    };
    // The bond from a core atom to a wildcard atom is a single bond.
    let order = |cut: &Cut| match keep {
        Keep::Core => BondOrder::Single,
        Keep::SideChains => cut.order,
    };
    let lowered: HashSet<AtomId> = cuts
        .iter()
        .filter(|cut| order(cut) != cut.order)
        .map(|cut| ends(cut).0)
        .collect();

    // A stated configuration that gives no stereoisomer is not copied. If
    // it is copied, the labels of the wildcard atoms can give it a meaning
    // that the molecule does not have.
    let molecule = &with_effective_stereo(molecule);
    // The stereo is set below, because a wildcard atom replaces a removed
    // neighbour of a centre or of a double bond.
    let plain = molecule.without_stereo(|_| true, |_| true);
    let mut builder = MoleculeBuilder::new();
    let map = builder.append(&plain, |atom| {
        is_kept(atom.id()).then(|| Atom {
            hydrogens: atom.hydrogens.filter(|_| !lowered.contains(&atom.id())),
            ..*atom
        })
    });
    let copy = |id: AtomId| map[id].expect("a kept atom has a copy");

    // For each cut, from its kept end and its removed end to the wildcard
    // atom that replaces the removed end.
    let made: Vec<((AtomId, AtomId), AtomId)> = cuts
        .iter()
        .map(|cut| {
            let (kept, removed) = ends(cut);
            let wildcard = builder.add_atom(Atom {
                isotope: Some(cut.label),
                ..Atom::wildcard()
            });
            builder
                .add_bond(copy(kept), wildcard, order(cut))
                .expect("the wildcard atom is new, so the bond is new");
            ((kept, removed), wildcard)
        })
        .collect();
    let wildcards: HashMap<(AtomId, AtomId), AtomId> = made.iter().copied().collect();
    // Returns the atom of the result in the place of `neighbour`, which is
    // a neighbour of the kept atom `atom`.
    let beside = |atom: AtomId, neighbour: AtomId| match map[neighbour] {
        Some(kept) => kept,
        None => wildcards[&(atom, neighbour)],
    };

    for centre in molecule
        .stereocentres()
        .iter()
        .filter(|centre| is_kept(centre.centre()))
    {
        let neighbours = centre.neighbours().map(|neighbour| match neighbour {
            Neighbour::Atom(id) => Neighbour::Atom(beside(centre.centre(), id)),
            other => other,
        });
        builder
            .set_tetrahedral(copy(centre.centre()), neighbours, centre.winding())
            .expect("the centre has a copy or a wildcard atom for each neighbour");
    }
    for bond in molecule.bonds().filter(|bond| bond.stereo().is_some()) {
        let (a, b) = bond.atoms();
        if !(is_kept(a) && is_kept(b)) {
            continue;
        }
        let other = |end: AtomId, across: AtomId| {
            molecule
                .atom(end)
                .neighbours()
                .map(|neighbour| neighbour.id())
                .find(|&id| id != across)
                .expect("an end of a double bond with a geometry has a neighbour")
        };
        let (beside_a, beside_b) = (other(a, b), other(b, a));
        let geometry = molecule
            .geometry(bond.id(), beside_a, beside_b)
            .expect("the bond has a geometry and the atoms are neighbours of its ends");
        builder
            .set_bond_stereo(
                (copy(a), beside(a, beside_a)),
                (copy(b), beside(b, beside_b)),
                geometry,
            )
            .expect("each end has a copy or a wildcard atom for its neighbour");
    }
    // The removal of atoms can make two neighbours of a centre equal.
    let result = with_effective_stereo(&build_with_inferred_counts(builder, molecule, &map));
    (
        result,
        made.into_iter().map(|(_, wildcard)| wildcard).collect(),
    )
}
