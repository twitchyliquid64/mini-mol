//! The nuclei and the number of electrons of a molecule.

use mm_core::{AtomId, Element};
use mm_space::AllAtom;

use crate::{BOHR, NotComputed};

/// A nucleus: its charge and its position.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Nucleus {
    /// The charge, in units of the elementary charge: the atomic number.
    pub charge: f64,
    /// The position, in bohr.
    pub at: [f64; 3],
}

/// The input of a calculation: the nuclei of a molecule and its number of
/// electrons.
///
/// The nuclei are in atom order. The index of a nucleus is the index of
/// its atom in that order.
#[derive(Debug, Clone, PartialEq)]
pub struct System {
    ids: Vec<AtomId>,
    elements: Vec<Element>,
    nuclei: Vec<Nucleus>,
    electrons: i64,
}

impl System {
    /// Creates the system of a molecule from the elements, positions and
    /// formal charges of its atoms. It does not use the bonds.
    ///
    /// # Errors
    ///
    /// Returns [`NotComputed::Coincident`] if two nuclei are at the same
    /// position.
    pub fn new(all_atom: AllAtom<'_>) -> Result<System, NotComputed> {
        let molecule = all_atom.molecule();
        let ids: Vec<AtomId> = molecule.atoms().map(|atom| atom.id()).collect();
        let elements: Vec<Element> = molecule.atoms().map(|atom| atom.element).collect();
        let nuclei: Vec<Nucleus> = molecule
            .atoms()
            .map(|atom| {
                let at: [f64; 3] = all_atom.position(atom.id()).into();
                Nucleus {
                    charge: f64::from(atom.element.atomic_number()),
                    at: at.map(|x| x / BOHR),
                }
            })
            .collect();
        let coincident = nuclei.iter().enumerate().find_map(|(i, a)| {
            let j = nuclei[i + 1..]
                .iter()
                .position(|b| distance(a.at, b.at) < 1e-3)?;
            Some((ids[i], ids[i + 1 + j]))
        });
        if let Some((a, b)) = coincident {
            return Err(NotComputed::Coincident { a, b });
        }
        let protons: i64 = elements
            .iter()
            .map(|element| i64::from(element.atomic_number()))
            .sum();
        let charge: i64 = molecule.atoms().map(|atom| i64::from(atom.charge)).sum();
        Ok(System {
            ids,
            elements,
            nuclei,
            electrons: protons - charge,
        })
    }

    /// Returns the nuclei, in atom order.
    pub fn nuclei(&self) -> &[Nucleus] {
        &self.nuclei
    }

    /// Returns the element of each nucleus, in atom order.
    pub fn elements(&self) -> &[Element] {
        &self.elements
    }

    /// Returns the identifier of the atom of each nucleus, in atom order.
    pub fn atom_ids(&self) -> &[AtomId] {
        &self.ids
    }

    /// Returns the number of electrons: the sum of the atomic numbers
    /// minus the sum of the formal charges. The number is negative if the
    /// formal charges are larger than the atomic numbers.
    pub fn electrons(&self) -> i64 {
        self.electrons
    }

    /// Returns the repulsion energy between the nuclei, in hartree.
    pub fn nuclear_repulsion(&self) -> f64 {
        self.nuclei
            .iter()
            .enumerate()
            .flat_map(|(i, a)| self.nuclei[i + 1..].iter().map(move |b| (a, b)))
            .map(|(a, b)| a.charge * b.charge / distance(a.at, b.at))
            .sum()
    }
}

/// Returns the distance between two points.
pub(crate) fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(a, b)| (a - b).powi(2))
        .sum::<f64>()
        .sqrt()
}
