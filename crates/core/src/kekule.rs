//! Kekulisation: assigns single and double orders to aromatic bonds that
//! the source gave an open order, as SMILES does for `c1ccccc1`.
//!
//! Each atom of an open bond needs either one double bond among its open
//! bonds or none. The atom needs one if its bonds and hydrogens, with every
//! open bond counted as single, are less than its valence. For example, the
//! `c` of benzene has two bonds and a valence of four, and the `n` of
//! pyridine has two bonds and a valence of three. The atom needs none if
//! its bonds and hydrogens already equal its valence. Examples are the
//! `[nH]` of pyrrole, the `o` of furan, and a carbon with a double bond to
//! an atom outside the ring, as in 2-pyridone. An unknown hydrogen count is
//! treated as zero. An atom with an unknown count therefore gets a double
//! bond and not a hydrogen. SMILES uses the same rule.
//!
//! The atoms that need a double bond are then matched in pairs along open
//! bonds, each atom exactly once (a perfect matching). The bonds of the
//! matching become double, and the other open bonds stay single. If no
//! perfect matching exists, there is no Kekulé form. Examples are `c1cccc1`,
//! and pyrrole written with `n` in place of `[nH]`.

use thiserror::Error;

use crate::{Atom, AtomId, Bond, BondOrder, Element};

/// The error when no assignment of single and double orders to the open
/// aromatic bonds around an atom is valid.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
#[error("no arrangement of single and double bonds fits the aromatic bonds around atom {atom}")]
pub struct KekuleError {
    /// The atom with the lowest id in the connected group of aromatic atoms
    /// that has no perfect matching.
    pub atom: AtomId,
}

/// Assigns the order of each bond in `open`. On entry, all these bonds are
/// single.
///
/// Returns a [`KekuleError`] if the atoms that need a double bond have no
/// perfect matching along the open bonds.
pub(crate) fn assign(
    atoms: &[Atom],
    bonds: &mut [Bond],
    adjacency: &[Vec<usize>],
    open: &[usize],
) -> Result<(), KekuleError> {
    if open.is_empty() {
        return Ok(());
    }
    let mut is_open = vec![false; bonds.len()];
    for &bond in open {
        is_open[bond] = true;
    }

    let needs_double: Vec<bool> = (0..atoms.len())
        .map(|i| {
            let on_open = adjacency[i].iter().any(|&b| is_open[b]);
            on_open && spare_valence(&atoms[i], adjacency[i].iter().map(|&b| &bonds[b])) > 0
        })
        .collect();

    // Find the open bonds that can become double. Both ends must need one.
    let mut options: Vec<Vec<(usize, usize)>> = vec![Vec::new(); atoms.len()];
    for &bond in open {
        let (a, b) = (bonds[bond].a.index(), bonds[bond].b.index());
        if needs_double[a] && needs_double[b] {
            options[a].push((bond, b));
            options[b].push((bond, a));
        }
    }

    // Pair each connected group separately. A failure in one group then
    // does not make the search backtrack through another group.
    let mut matched: Vec<Option<usize>> = vec![None; atoms.len()];
    let mut seen = vec![false; atoms.len()];
    for start in 0..atoms.len() {
        if !needs_double[start] || seen[start] {
            continue;
        }
        let mut group = vec![start];
        seen[start] = true;
        let mut i = 0;
        while i < group.len() {
            for &(_, next) in &options[group[i]] {
                if !seen[next] {
                    seen[next] = true;
                    group.push(next);
                }
            }
            i += 1;
        }
        if !pair_off(&group, &options, &mut matched) {
            let atom = group.iter().min().copied().unwrap_or(start);
            return Err(KekuleError {
                atom: AtomId(atom as u32),
            });
        }
    }

    for (i, bond) in matched.into_iter().enumerate() {
        if let Some(bond) = bond {
            // Each double bond is recorded at both ends. Set it only once.
            if bonds[bond].a.index() == i {
                bonds[bond].order = BondOrder::Double;
            }
        }
    }
    Ok(())
}

/// Finds a perfect matching of the atoms of `group` along their `options`,
/// by a backtracking search. Returns whether a matching exists.
///
/// The search always matches the unmatched atom with the fewest remaining
/// choices first. Rings and chains therefore need no backtracking, and the
/// search backtracks only at atoms with more than one valid choice.
pub(crate) fn pair_off(
    group: &[usize],
    options: &[Vec<(usize, usize)>],
    matched: &mut [Option<usize>],
) -> bool {
    let mut next = None;
    let mut fewest = usize::MAX;
    for &atom in group {
        if matched[atom].is_some() {
            continue;
        }
        let choices = options[atom]
            .iter()
            .filter(|&&(_, other)| matched[other].is_none())
            .count();
        if choices == 0 {
            return false;
        }
        if choices < fewest {
            fewest = choices;
            next = Some(atom);
        }
    }
    let Some(atom) = next else {
        return true;
    };
    for &(bond, other) in &options[atom] {
        if matched[other].is_some() {
            continue;
        }
        matched[atom] = Some(bond);
        matched[other] = Some(bond);
        if pair_off(group, options, matched) {
            return true;
        }
        matched[atom] = None;
        matched[other] = None;
    }
    false
}

/// Returns the difference between the bond order sum plus hydrogens of
/// `atom`, with every open bond counted as single, and the smallest of its
/// valences that is not less than that total. Returns 0 if the total equals
/// that valence or is larger than every valence.
pub(crate) fn spare_valence<'b>(atom: &Atom, bonds: impl Iterator<Item = &'b Bond>) -> u8 {
    let used = bonds
        .map(|bond| bond.order.valence())
        .fold(atom.hydrogens.unwrap_or(0), u8::saturating_add);
    valences(atom)
        .iter()
        .find(|&&v| v >= used)
        .map_or(0, |&v| v - used)
}

/// Returns the valences of `atom`, adjusted for its charge.
///
/// A charged main-group atom has the valences of the isoelectronic
/// neutral element: the element whose atomic number is the atomic number
/// of the atom minus its charge. That element must be a main-group element
/// of the same period. For example, N⁺ has the valences of carbon, O⁻ those
/// of fluorine, and C⁻ those of nitrogen. Returns an empty slice for a
/// charged atom that is not main-group, or if no such element exists.
///
/// The isoelectronic element of Pb²⁺ is mercury, which is not main-group,
/// so Pb²⁺ has no valences. RDKit uses the same rule.
pub(crate) fn valences(atom: &Atom) -> &'static [u8] {
    let Some(element) = atom.element() else {
        return &[];
    };
    if atom.charge == 0 {
        return element.normal_valences();
    }
    if !element.group().is_main_group() {
        return &[];
    }
    let number = i16::from(element.atomic_number()) - i16::from(atom.charge);
    Element::ALL
        .iter()
        .find(|e| {
            i16::from(e.atomic_number()) == number
                && e.period() == element.period()
                && e.group().is_main_group()
        })
        .map_or(&[], |e| e.normal_valences())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn charged(element: Element, charge: i8) -> Atom {
        Atom {
            charge,
            ..Atom::new(element)
        }
    }

    #[test]
    fn charged_atoms_bond_like_their_isoelectronic_neighbour() {
        assert_eq!(valences(&charged(Element::Nitrogen, 1)), [4]);
        assert_eq!(valences(&charged(Element::Oxygen, -1)), [1]);
        assert_eq!(valences(&charged(Element::Oxygen, 1)), [3, 5]);
        assert_eq!(valences(&charged(Element::Carbon, -1)), [3, 5]);
        assert_eq!(valences(&charged(Element::Carbon, 1)), [3]);
        assert_eq!(valences(&charged(Element::Sulfur, 1)), [3, 5]);
        assert_eq!(valences(&charged(Element::Hydrogen, 1)), [] as [u8; 0]);
        assert_eq!(valences(&charged(Element::Iron, 2)), [] as [u8; 0]);
    }

    #[test]
    fn charged_atoms_next_to_the_d_block_have_no_valences() {
        // The isoelectronic elements are mercury, cadmium, zinc and
        // scandium. None of them is main-group.
        assert_eq!(valences(&charged(Element::Lead, 2)), [] as [u8; 0]);
        assert_eq!(valences(&charged(Element::Tin, 2)), [] as [u8; 0]);
        assert_eq!(valences(&charged(Element::Gallium, 1)), [] as [u8; 0]);
        assert_eq!(valences(&charged(Element::Potassium, -2)), [] as [u8; 0]);
        // Pb⁴⁺ has no valence electrons, and Bi⁺ is isoelectronic with lead.
        assert_eq!(valences(&charged(Element::Bismuth, 1)), [2, 4]);
    }
}
