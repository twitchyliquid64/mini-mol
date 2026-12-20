//! The nuclei, the number of electrons and the spin multiplicity of a
//! molecule.

use std::fmt;

use mm_core::{AtomId, Element};
use mm_space::{AllAtom, Point3};

use crate::{BOHR_IN_ANGSTROM, NotComputed};

/// A nucleus: its charge and its position.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Nucleus {
    /// The charge, in units of the elementary charge: the atomic number.
    pub charge: f64,
    /// The position, in bohr.
    pub at_bohr: [f64; 3],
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
    charge: i32,
    electrons: u32,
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
    /// Returns:
    ///
    /// - [`NotComputed::Coincident`] if two nuclei are at the same
    ///   position;
    /// - [`NotComputed::Charge`] if the sum of the formal charges is larger
    ///   than the sum of the atomic numbers, so that the number of electrons
    ///   is negative.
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
                    at_bohr: at.map(|x| x / BOHR_IN_ANGSTROM),
                }
            })
            .collect();
        apart(&ids, &nuclei)?;
        let protons: i64 = elements
            .iter()
            .map(|element| i64::from(element.atomic_number()))
            .sum();
        let charge: i32 = molecule.atoms().map(|atom| i32::from(atom.charge)).sum();
        let electrons = u32::try_from(protons - i64::from(charge))
            .map_err(|_| NotComputed::Charge { charge })?;
        let multiplicity = match electrons % 2 {
            1 => Multiplicity::DOUBLET,
            _ => Multiplicity::SINGLET,
        };
        Ok(System {
            ids,
            elements,
            nuclei,
            charge,
            electrons,
            multiplicity,
        })
    }

    /// Returns the system with the nuclei at `positions`, in ångströms and
    /// in atom order. The elements, the charge and the multiplicity do not
    /// change. Use it for a series of calculations in which the nuclei
    /// move, such as a scan along a bond.
    ///
    /// # Errors
    ///
    /// Returns [`NotComputed::Coincident`] if two nuclei are at the same
    /// position.
    ///
    /// # Panics
    ///
    /// Panics if the number of positions is not the number of nuclei.
    pub fn with_positions(&self, positions: &[Point3]) -> Result<System, NotComputed> {
        assert_eq!(
            positions.len(),
            self.nuclei.len(),
            "there must be one position for each nucleus"
        );
        let nuclei: Vec<Nucleus> = self
            .nuclei
            .iter()
            .zip(positions)
            .map(|(nucleus, &point)| {
                let at: [f64; 3] = point.into();
                Nucleus {
                    charge: nucleus.charge,
                    at_bohr: at.map(|x| x / BOHR_IN_ANGSTROM),
                }
            })
            .collect();
        apart(&self.ids, &nuclei)?;
        Ok(System {
            nuclei,
            ..self.clone()
        })
    }

    /// Returns the system with the spin multiplicity `multiplicity`.
    ///
    /// # Errors
    ///
    /// Returns [`NotComputed::Multiplicity`] if the number of electrons
    /// cannot have the multiplicity. The number of unpaired electrons must
    /// be at most the number of electrons, and the other electrons must
    /// make pairs.
    pub fn with_multiplicity(self, multiplicity: Multiplicity) -> Result<System, NotComputed> {
        let unpaired = multiplicity.unpaired();
        if unpaired > self.electrons || (self.electrons - unpaired) % 2 == 1 {
            return Err(NotComputed::Multiplicity {
                electrons: self.electrons,
                multiplicity,
            });
        }
        Ok(System {
            multiplicity,
            ..self
        })
    }

    /// Returns the number of alpha and beta electrons, in this order. The
    /// unpaired electrons are alpha electrons.
    pub(crate) fn spins(&self) -> (usize, usize) {
        let unpaired = self.multiplicity.unpaired();
        let beta = (self.electrons - unpaired) / 2;
        let count = |n: u32| usize::try_from(n).expect("a u32 fits in a usize");
        (count(beta + unpaired), count(beta))
    }

    /// Returns the spin multiplicity.
    pub fn multiplicity(&self) -> Multiplicity {
        self.multiplicity
    }

    /// Returns the nuclei, in atom order. Their positions are in bohr.
    pub fn nuclei(&self) -> &[Nucleus] {
        &self.nuclei
    }

    /// Returns the position of each nucleus in ångströms, in atom order.
    pub fn positions(&self) -> impl Iterator<Item = Point3> + '_ {
        self.nuclei.iter().map(|nucleus| {
            let [x, y, z] = nucleus.at_bohr.map(|x| x * BOHR_IN_ANGSTROM);
            Point3::new(x, y, z)
        })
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
    /// minus the [`charge`](Self::charge).
    pub fn electrons(&self) -> u32 {
        self.electrons
    }

    /// Returns the total charge: the sum of the formal charges of the
    /// atoms, in units of the elementary charge.
    pub fn charge(&self) -> i32 {
        self.charge
    }

    /// Returns the repulsion energy between the nuclei, in hartree.
    pub fn nuclear_repulsion(&self) -> f64 {
        self.nuclei
            .iter()
            .enumerate()
            .flat_map(|(i, a)| self.nuclei[i + 1..].iter().map(move |b| (a, b)))
            .map(|(a, b)| a.charge * b.charge / distance(a.at_bohr, b.at_bohr))
            .sum()
    }
}

/// Returns [`NotComputed::Coincident`] for the first two of `nuclei` that
/// are at the same position. `ids` are the atoms of the nuclei.
fn apart(ids: &[AtomId], nuclei: &[Nucleus]) -> Result<(), NotComputed> {
    let coincident = nuclei.iter().enumerate().find_map(|(i, a)| {
        let j = nuclei[i + 1..]
            .iter()
            .position(|b| distance(a.at_bohr, b.at_bohr) < 1e-3)?;
        Some((ids[i], ids[i + 1 + j]))
    });
    coincident.map_or(Ok(()), |(a, b)| Err(NotComputed::Coincident { a, b }))
}

/// Returns the distance between two points.
pub(crate) fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(a, b)| (a - b).powi(2))
        .sum::<f64>()
        .sqrt()
}

/// Returns the system of atoms with no bonds. Each atom is an element and a
/// position in ångströms.
#[cfg(test)]
pub(crate) fn system_of(atoms: &[(Element, [f64; 3])]) -> System {
    use mm_core::{Atom, Hydrogens, MoleculeBuilder};
    use mm_space::{Conformer, Positions};

    let mut builder = MoleculeBuilder::new();
    for &(element, _) in atoms {
        builder.add_atom(Atom {
            hydrogens: Some(0),
            ..Atom::new(element)
        });
    }
    let molecule = builder.build(Hydrogens::AsStated).unwrap();
    let points = atoms.iter().map(|&(_, [x, y, z])| Point3::new(x, y, z));
    let positions = Positions::from_points(points).unwrap();
    System::new(AllAtom::new(Conformer::new(&molecule, &positions).unwrap()).unwrap()).unwrap()
}
