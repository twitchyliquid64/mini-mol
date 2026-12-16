//! Paths and subgraphs of bonds, as `Subgraphs.cpp` of RDKit 2026.09.3.

use std::collections::HashSet;

use mm_core::{AtomId, AtomRef, BondId, Element, Molecule};

/// Whether a search uses the bonds to hydrogen atoms.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Hydrogens {
    /// The search uses every bond.
    Included,
    /// The search does not use a bond to a hydrogen atom.
    Excluded,
}

/// Returns the paths of `min_atoms` to `max_atoms` atoms, as RDKit's
/// `findAllPathsOfLengthsMtoN` with `useBonds` false and every path. Each
/// path is a list of atoms, and the paths are in increasing order of
/// length.
///
/// A path does not visit an atom twice, with one exception: a path of
/// `max_atoms` atoms can end at an atom of the path that is not the atom
/// before the last, and so close a ring. Of the paths with the same set of
/// bonds, only the first in the order of RDKit is kept.
pub(crate) fn atom_paths(
    molecule: &Molecule,
    min_atoms: usize,
    max_atoms: usize,
    hydrogens: Hydrogens,
) -> Vec<Vec<AtomId>> {
    let usable =
        |atom: AtomRef<'_>| hydrogens == Hydrogens::Included || atom.element != Element::Hydrogen;
    let mut paths: Vec<Vec<AtomId>> = molecule.atoms().map(|atom| vec![atom.id()]).collect();
    let mut found = Vec::new();
    for length in 1..=max_atoms {
        if length >= min_atoms {
            found.extend(unique_bonds(molecule, &paths));
        }
        if length == max_atoms {
            break;
        }
        // RDKit allows a ring closure only in the step to the largest
        // length.
        let closes = length + 1 == max_atoms && max_atoms > 2;
        paths = paths
            .iter()
            .flat_map(|path| {
                let end = molecule.atom(*path.last().expect("a path has an atom"));
                let mut next: Vec<AtomRef<'_>> = end
                    .neighbours()
                    .filter(|n| usable(end) && usable(*n))
                    .collect();
                next.sort_unstable_by_key(|n| n.id());
                next.into_iter().filter_map(move |n| {
                    let closure = closes && path.len() >= 2 && path[path.len() - 2] != n.id();
                    (!path.contains(&n.id()) || closure).then(|| {
                        let mut longer = path.clone();
                        longer.push(n.id());
                        longer
                    })
                })
            })
            .collect();
    }
    found
}

/// Returns the paths of `paths` that have a new set of bonds, in order.
fn unique_bonds(molecule: &Molecule, paths: &[Vec<AtomId>]) -> Vec<Vec<AtomId>> {
    let mut seen = HashSet::new();
    paths
        .iter()
        .filter(|path| {
            let mut bonds = path_bonds(molecule, path);
            bonds.sort_unstable();
            seen.insert(bonds)
        })
        .cloned()
        .collect()
}

/// Returns the bonds between the consecutive atoms of a path.
pub(crate) fn path_bonds(molecule: &Molecule, path: &[AtomId]) -> Vec<BondId> {
    path.windows(2)
        .map(|pair| {
            molecule
                .bond_between(pair[0], pair[1])
                .expect("consecutive atoms of a path are bonded")
                .id()
        })
        .collect()
}

/// Returns the paths of `min_bonds` to `max_bonds` bonds, as RDKit's
/// `findAllPathsOfLengthsMtoN` with `useBonds` true: each path is a list
/// of bonds in the order of the path.
pub(crate) fn bond_paths(
    molecule: &Molecule,
    min_bonds: usize,
    max_bonds: usize,
    hydrogens: Hydrogens,
) -> Vec<Vec<BondId>> {
    atom_paths(molecule, min_bonds + 1, max_bonds + 1, hydrogens)
        .iter()
        .map(|path| path_bonds(molecule, path))
        .collect()
}

/// Returns the connected subgraphs of `min_bonds` to `max_bonds` bonds, as
/// RDKit's `findAllSubgraphsOfLengthsMtoN` with every bond. Each subgraph
/// is a list of bonds, and each set of bonds occurs once. The subgraphs
/// are in increasing order of size.
pub(crate) fn subgraphs(
    molecule: &Molecule,
    min_bonds: usize,
    max_bonds: usize,
) -> Vec<Vec<BondId>> {
    // The bonds that share an atom with each bond.
    let neighbours: Vec<Vec<BondId>> = molecule
        .bonds()
        .map(|bond| {
            let (a, b) = bond.atoms();
            [a, b]
                .into_iter()
                .flat_map(|atom| molecule.atom(atom).bonds().map(|(other, _)| other.id()))
                .filter(|&other| other != bond.id())
                .collect()
        })
        .collect();
    let mut found = vec![Vec::new(); max_bonds + 1];
    let mut forbidden = vec![false; molecule.bonds().len()];
    molecule.bonds().for_each(|bond| {
        forbidden[bond.id().index()] = true;
        let search = Search {
            neighbours: &neighbours,
            min_bonds,
            max_bonds,
        };
        search.walk(
            &mut vec![bond.id()],
            neighbours[bond.id().index()].clone(),
            forbidden.clone(),
            &mut found,
        );
    });
    found.into_iter().flatten().collect()
}

/// The fixed data of the search of [`subgraphs`].
struct Search<'a> {
    neighbours: &'a [Vec<BondId>],
    min_bonds: usize,
    max_bonds: usize,
}

impl Search<'_> {
    /// Extends `subgraph` by each candidate bond, as RDKit's
    /// `recurseWalkRange`. A bond in `forbidden` is in the subgraph, or it
    /// was used in an earlier branch of the search. Each set of bonds is
    /// therefore found once.
    fn walk(
        &self,
        subgraph: &mut Vec<BondId>,
        mut candidates: Vec<BondId>,
        mut forbidden: Vec<bool>,
        found: &mut [Vec<Vec<BondId>>],
    ) {
        let size = subgraph.len();
        if size >= self.min_bonds {
            found[size].push(subgraph.clone());
        }
        if size >= self.max_bonds {
            return;
        }
        while let Some(next) = candidates.pop() {
            if std::mem::replace(&mut forbidden[next.index()], true) {
                continue;
            }
            let mut stack = candidates.clone();
            stack.extend(
                self.neighbours[next.index()]
                    .iter()
                    .filter(|bond| !forbidden[bond.index()]),
            );
            subgraph.push(next);
            self.walk(subgraph, stack, forbidden.clone(), found);
            subgraph.pop();
        }
    }
}

#[cfg(test)]
mod tests {

    use super::*;

    fn sizes(found: &[Vec<BondId>]) -> Vec<usize> {
        found.iter().map(Vec::len).collect()
    }

    #[test]
    fn each_connected_set_of_bonds_occurs_once() {
        // Isobutane: 3 single bonds, 3 pairs, and the whole molecule.
        assert_eq!(
            sizes(&subgraphs(
                &mm_parse::smiles::molecule("CC(C)C").unwrap(),
                1,
                3
            )),
            [1, 1, 1, 2, 2, 2, 3]
        );
        // Cyclobutane: 4 bonds, 4 paths of 2, 4 paths of 3, and the ring.
        let ring = subgraphs(&mm_parse::smiles::molecule("C1CCC1").unwrap(), 1, 4);
        assert_eq!(ring.len(), 13);
        let sets: HashSet<Vec<BondId>> = ring
            .into_iter()
            .map(|mut bonds| {
                bonds.sort_unstable();
                bonds
            })
            .collect();
        assert_eq!(sets.len(), 13);
    }

    #[test]
    fn a_linear_path_does_not_branch() {
        // Isobutane has no linear path of 3 bonds.
        let found = bond_paths(
            &mm_parse::smiles::molecule("CC(C)C").unwrap(),
            1,
            3,
            Hydrogens::Included,
        );
        assert_eq!(sizes(&found), [1, 1, 1, 2, 2, 2]);
    }

    #[test]
    fn only_the_largest_paths_close_a_ring() {
        // A path of 3 bonds round cyclopropane closes the ring only when 3
        // is the largest length.
        let cyclopropane = mm_parse::smiles::molecule("C1CC1").unwrap();
        assert_eq!(
            bond_paths(&cyclopropane, 3, 3, Hydrogens::Included).len(),
            1
        );
        assert_eq!(
            bond_paths(&cyclopropane, 3, 4, Hydrogens::Included).len(),
            0
        );
    }
}
