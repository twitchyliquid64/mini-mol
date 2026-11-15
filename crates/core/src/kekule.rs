//! Choosing single and double bonds for aromatic bonds whose order the source
//! left open, as SMILES does for `c1ccccc1`.
//!
//! Each atom on such a bond either needs one double bond among them or none.
//! It needs one when its bonds and hydrogens leave a valence to spare once
//! every open bond counts as single: benzene's `c` has two bonds and wants
//! four, pyridine's `n` has two and wants three. It needs none when they
//! already fill it: pyrrole's `[nH]`, furan's `o`, or a carbon with a double
//! bond out of the ring, as in 2-pyridone. An atom whose hydrogens are not
//! known counts them as zero, so the double bond is taken before any
//! hydrogen: the rule SMILES itself uses.
//!
//! The atoms that need one are then paired off along open bonds, every one
//! exactly once; the bonds that pair them become double and the rest single.
//! If they cannot all be paired, there is no Kekulé form: `c1cccc1`, or
//! pyrrole written with `n` where it needs `[nH]`.

use thiserror::Error;

use crate::{Atom, AtomId, Bond, BondOrder, Element};

/// The aromatic bonds around an atom could not be made single and double.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
#[error("no arrangement of single and double bonds fits the aromatic bonds around atom {atom:?}")]
pub struct KekuleError {
    /// The lowest-numbered atom of the group of aromatic atoms that could
    /// not be paired.
    pub atom: AtomId,
}

/// Sets the order of each bond in `open`, which come in as single.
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

    // The open bonds a double bond could go on: both ends need one.
    let mut options: Vec<Vec<(usize, usize)>> = vec![Vec::new(); atoms.len()];
    for &bond in open {
        let (a, b) = (bonds[bond].a.index(), bonds[bond].b.index());
        if needs_double[a] && needs_double[b] {
            options[a].push((bond, b));
            options[b].push((bond, a));
        }
    }

    // Pair each connected group on its own, so a failure in one group
    // never sends the search back through another.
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
            // Each double bond is recorded at both ends; set it once.
            if bonds[bond].a.index() == i {
                bonds[bond].order = BondOrder::Double;
            }
        }
    }
    Ok(())
}

/// Pairs off every atom of `group` along its `options`, by search: the
/// unpaired atom with the fewest choices left goes first, so rings and
/// chains settle without backtracking and only genuinely open choices are
/// ever retried.
fn pair_off(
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

/// How far `atom` falls short of its smallest valence that its bonds and
/// hydrogens fit within, with every open bond counted as single. Zero if
/// it is already there or no valence fits.
fn spare_valence<'b>(atom: &Atom, bonds: impl Iterator<Item = &'b Bond>) -> u8 {
    let used = bonds
        .map(|bond| bond.order.valence())
        .fold(atom.hydrogens.unwrap_or(0), u8::saturating_add);
    valences(atom)
        .iter()
        .find(|&&v| v >= used)
        .map_or(0, |&v| v - used)
}

/// The valences of `atom`, allowing for its charge: a charged main-group
/// atom bonds like the neutral element of its period with as many valence
/// electrons. N⁺ bonds like carbon, O⁻ like fluorine, C⁻ like nitrogen.
pub(crate) fn valences(atom: &Atom) -> &'static [u8] {
    let element = atom.element;
    if atom.charge == 0 {
        return element.normal_valences();
    }
    if !element.group().is_main_group() {
        return &[];
    }
    let electrons = i16::from(element.valence_electrons()) - i16::from(atom.charge);
    Element::ALL
        .iter()
        .find(|e| {
            e.period() == element.period()
                && e.group().is_main_group()
                && i16::from(e.valence_electrons()) == electrons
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
}
