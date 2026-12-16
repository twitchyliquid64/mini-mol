//! The nuclei, the number of electrons and the spin multiplicity of a
//! molecule.

use std::fmt;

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

/// The spin multiplicity of a molecule: `2S + 1`, where `S` is the total
/// spin. It is one more than the number of unpaired electrons.
///
/// ```
/// use mm_qm::Multiplicity;
///
/// assert_eq!(Multiplicity::TRIPLET.unpaired(), 2);
/// assert_eq!(Multiplicity::new(4).unwrap().to_string(), "quartet");
/// assert_eq!(Multiplicity::new(0), None);
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Multiplicity(u32);

impl Multiplicity {
    /// All electrons are paired.
    pub const SINGLET: Multiplicity = Multiplicity(1);
    /// One unpaired electron, as in a radical.
    pub const DOUBLET: Multiplicity = Multiplicity(2);
    /// Two unpaired electrons with the same spin, as in O₂.
    pub const TRIPLET: Multiplicity = Multiplicity(3);

    /// Returns the multiplicity `value`, or `None` if `value` is zero.
    pub fn new(value: u32) -> Option<Multiplicity> {
        (value >= 1).then_some(Multiplicity(value))
    }

    /// Returns the multiplicity as a number: 1 for a singlet.
    pub fn get(self) -> u32 {
        self.0
    }

    /// Returns the number of unpaired electrons: the multiplicity minus
    /// one.
    pub fn unpaired(self) -> u32 {
        self.0 - 1
    }
}

impl fmt::Display for Multiplicity {
    /// Writes the name of the multiplicity, such as `triplet`, or
    /// `multiplicity 7` above a sextet.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let names = [
            "singlet", "doublet", "triplet", "quartet", "quintet", "sextet",
        ];
        match names.get(self.0 as usize - 1) {
            Some(name) => f.write_str(name),
            None => write!(f, "multiplicity {}", self.0),
        }
    }
}

/// The input of a calculation: the nuclei of a molecule, its number of
/// electrons and its spin multiplicity.
///
/// The nuclei are in atom order. The index of a nucleus is the index of
/// its atom in that order.
#[derive(Debug, Clone, PartialEq)]
pub struct System {
    ids: Vec<AtomId>,
    elements: Vec<Element>,
    nuclei: Vec<Nucleus>,
    electrons: i64,
    multiplicity: Multiplicity,
}

impl System {
    /// Creates the system of a molecule from the elements, positions and
    /// formal charges of its atoms. It does not use the bonds.
    ///
    /// The multiplicity is the lowest for the number of electrons: a
    /// singlet for an even number and a doublet for an odd number. Use
    /// [`with_multiplicity`](Self::with_multiplicity) for another one, for
    /// example a triplet for O₂.
    ///
    /// # Errors
    ///
    /// Returns [`NotComputed::Coincident`] if two nuclei are at the same
    /// position.
    pub fn new(all_atom: AllAtom<'_>) -> Result<System, NotComputed> {
        let molecule = all_atom.molecule();
        let ids: Vec<AtomId> = molecule.atoms().map(|atom| atom.id()).collect();
        let elements: Vec<Element> = molecule
            .atoms()
            .map(|atom| atom.element().expect("a conformer has no wildcard atom"))
            .collect();
        let nuclei: Vec<Nucleus> = molecule
            .atoms()
            .map(|atom| {
                let at: [f64; 3] = all_atom.position(atom.id()).into();
                Nucleus {
                    charge: f64::from(atom.atomic_number()),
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
        let electrons = protons - charge;
        let multiplicity = if electrons.rem_euclid(2) == 1 {
            Multiplicity::DOUBLET
        } else {
            Multiplicity::SINGLET
        };
        Ok(System {
            ids,
            elements,
            nuclei,
            electrons,
            multiplicity,
        })
    }

    /// Returns the system with the spin multiplicity `multiplicity`. The
    /// calculation checks that the number of electrons can have it.
    #[must_use]
    pub fn with_multiplicity(self, multiplicity: Multiplicity) -> System {
        System {
            multiplicity,
            ..self
        }
    }

    /// Returns the spin multiplicity.
    pub fn multiplicity(&self) -> Multiplicity {
        self.multiplicity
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
