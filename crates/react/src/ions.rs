//! The ionic view of a molecule: [`particles`].

use std::num::NonZeroI8;
use std::sync::LazyLock;

use mm_algo::components;
use mm_core::{
    Atom, AtomRef, BondEdit, BondRef, CheckedMolecule, Element, Hydrogens, Molecule,
    MoleculeBuilder,
};
use mm_parse::smiles;

use crate::data::ions::POLYATOMIC_IONS;

/// A common ion with more than one atom.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PolyatomicIon {
    /// NH₄⁺.
    Ammonium,
    /// OH⁻.
    Hydroxide,
    /// NO₃⁻.
    Nitrate,
    /// SO₄²⁻.
    Sulfate,
    /// HSO₄⁻.
    HydrogenSulfate,
    /// SO₃²⁻.
    Sulfite,
    /// CO₃²⁻.
    Carbonate,
    /// HCO₃⁻.
    HydrogenCarbonate,
    /// PO₄³⁻.
    Phosphate,
    /// CH₃COO⁻.
    Acetate,
}

impl PolyatomicIon {
    /// Returns the ions of the table, in the order of the table.
    pub fn all() -> impl Iterator<Item = PolyatomicIon> {
        POLYATOMIC_IONS.iter().map(|&(ion, _)| ion)
    }

    /// Returns the name of the ion, for example `hydrogen carbonate`.
    pub const fn name(self) -> &'static str {
        match self {
            PolyatomicIon::Ammonium => "ammonium",
            PolyatomicIon::Hydroxide => "hydroxide",
            PolyatomicIon::Nitrate => "nitrate",
            PolyatomicIon::Sulfate => "sulfate",
            PolyatomicIon::HydrogenSulfate => "hydrogen sulfate",
            PolyatomicIon::Sulfite => "sulfite",
            PolyatomicIon::Carbonate => "carbonate",
            PolyatomicIon::HydrogenCarbonate => "hydrogen carbonate",
            PolyatomicIon::Phosphate => "phosphate",
            PolyatomicIon::Acetate => "acetate",
        }
    }

    /// Returns the charge of the ion.
    pub const fn charge(self) -> i8 {
        match self {
            PolyatomicIon::Ammonium => 1,
            PolyatomicIon::Hydroxide
            | PolyatomicIon::Nitrate
            | PolyatomicIon::HydrogenSulfate
            | PolyatomicIon::HydrogenCarbonate
            | PolyatomicIon::Acetate => -1,
            PolyatomicIon::Sulfate | PolyatomicIon::Sulfite | PolyatomicIon::Carbonate => -2,
            PolyatomicIon::Phosphate => -3,
        }
    }

    /// Returns the SMILES of the ion, for example `[OH-]`.
    pub fn smiles(self) -> &'static str {
        POLYATOMIC_IONS
            .iter()
            .find(|&&(ion, _)| ion == self)
            .and_then(|&(_, forms)| forms.first().copied())
            .expect("the table has a row with a SMILES for each ion")
    }
}

/// An ion: one atom with a charge, or a [`PolyatomicIon`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Ion {
    /// One atom with a charge and no hydrogens, such as Na⁺, Cu²⁺ or Cl⁻.
    Monatomic {
        element: Element,
        /// The charge, which is not 0.
        charge: NonZeroI8,
    },
    /// An ion of the table of polyatomic ions.
    Polyatomic(PolyatomicIon),
}

impl Ion {
    /// Returns the ion of one atom of `element` with the charge `charge`,
    /// or `None` if `charge` is 0.
    ///
    /// ```
    /// use mm_core::Element;
    /// use mm_react::Ion;
    ///
    /// let copper = Ion::monatomic(Element::Copper, 2).unwrap();
    /// assert_eq!(copper.charge(), 2);
    /// assert_eq!(mm_parse::smiles::write_canonical(&copper.molecule()), "[Cu+2]");
    /// assert_eq!(Ion::monatomic(Element::Copper, 0), None);
    /// ```
    pub fn monatomic(element: Element, charge: i8) -> Option<Ion> {
        NonZeroI8::new(charge).map(|charge| Ion::Monatomic { element, charge })
    }

    /// Returns the charge of the ion.
    pub const fn charge(self) -> i8 {
        match self {
            Ion::Monatomic { charge, .. } => charge.get(),
            Ion::Polyatomic(ion) => ion.charge(),
        }
    }

    /// Returns `true` if the charge is positive.
    pub const fn is_cation(self) -> bool {
        self.charge() > 0
    }

    /// Returns `true` if the charge is negative.
    pub const fn is_anion(self) -> bool {
        self.charge() < 0
    }

    /// Returns the ion as a molecule.
    pub fn molecule(self) -> CheckedMolecule {
        match self {
            Ion::Monatomic { element, charge } => single_atom(element, charge.get()),
            Ion::Polyatomic(ion) => POLYATOMIC
                .iter()
                .find(|(found, _)| *found == ion)
                .map(|(_, molecule)| molecule.clone())
                .expect("the table has a row for each ion"),
        }
    }
}

/// One part of a molecule in the ionic view of [`particles`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Particle {
    /// An ion.
    Ion(Ion),
    /// One neutral atom of a metal, such as `[Zn]`.
    Metal(Element),
    /// A component that is not one of the ions and not a metal atom: a
    /// molecule, or an ion that the tables do not have. The molecule is in
    /// a box because it is much larger than the other variants.
    Molecule(Box<CheckedMolecule>),
}

impl Particle {
    /// Returns the ion, or `None` if the particle is not an ion.
    pub fn ion(&self) -> Option<Ion> {
        match self {
            Particle::Ion(ion) => Some(*ion),
            Particle::Metal(_) | Particle::Molecule(_) => None,
        }
    }

    /// Returns the particle as a molecule.
    pub fn molecule(&self) -> CheckedMolecule {
        match self {
            Particle::Ion(ion) => ion.molecule(),
            Particle::Metal(element) => single_atom(*element, 0),
            Particle::Molecule(molecule) => (**molecule).clone(),
        }
    }
}

/// Returns the particles of `molecule`: its ions, its metal atoms and its
/// other components, in the order of their first atoms.
///
/// A salt can be written in several ways. The function gives the same
/// particles for each: silver chloride is `[Ag]Cl`, `Cl[Ag]` or
/// `[Ag+].[Cl-]`, and each gives the ions Ag⁺ and Cl⁻.
///
/// First, a bond from a metal to oxygen, sulfur or a halogen is read as
/// ionic. For a metal of group 1 or group 2, a bond to nitrogen is also
/// ionic, and each hydrogen of the metal is a hydride ion. The metal gains
/// one positive charge for each bond order, and the other atom one
/// negative charge. The molecule is read in this way only if the result
/// is a set of known ions: each metal is then a single atom with a charge
/// from +1 to +3, and each other part is a monatomic anion or an ion of
/// the table of [`PolyatomicIon`]. If not, the bonds stay. Tin(IV)
/// chloride, a permanganate ion and a Grignard reagent therefore keep
/// their bonds to the metal.
///
/// Then each connected component is one particle:
///
/// - an ion of the table of [`PolyatomicIon`];
/// - a single atom with a charge and no hydrogens: a cation of a metal
///   with a charge from +1 to +3, the hydrogen ion, a halide ion, the
///   oxide ion, the sulfide ion or the hydride ion;
/// - a single neutral atom of a metal with no hydrogens;
/// - any other component, as a molecule.
///
/// The function does not ionise an acid: hydrogen chloride (`Cl`) is a
/// molecule. [`acidity`](crate::acidity) gives the strength of an acid.
///
/// ```
/// use mm_core::Element;
/// use mm_react::{Ion, Particle, PolyatomicIon, particles};
///
/// let copper = Particle::Ion(Ion::monatomic(Element::Copper, 2).unwrap());
/// let sulfate = Particle::Ion(Ion::Polyatomic(PolyatomicIon::Sulfate));
/// let written = mm_parse::smiles::molecule("[Cu+2].[O-]S([O-])(=O)=O").unwrap();
/// assert_eq!(particles(&written), [copper.clone(), sulfate.clone()]);
/// // The same salt with bonds from the copper to the oxygens.
/// let bonded = mm_parse::smiles::molecule("O=S1(=O)O[Cu]O1").unwrap();
/// assert_eq!(particles(&bonded), [sulfate, copper]);
/// ```
pub fn particles(molecule: &CheckedMolecule) -> Vec<Particle> {
    let split = split(molecule);
    let whole = split
        .as_ref()
        .filter(|split| {
            components(split)
                .iter()
                .all(|atoms| !matches!(particle(&split.fragment(atoms)), Particle::Molecule(_)))
        })
        .unwrap_or(molecule);
    components(whole)
        .iter()
        .map(|atoms| particle(&whole.fragment(atoms)))
        .collect()
}

/// The ions of the table, with each SMILES read.
static POLYATOMIC: LazyLock<Vec<(PolyatomicIon, CheckedMolecule)>> = LazyLock::new(|| {
    POLYATOMIC_IONS
        .iter()
        .flat_map(|&(ion, forms)| forms.iter().map(move |form| (ion, form)))
        .map(|(ion, form)| {
            let molecule = smiles::molecule(form)
                .unwrap_or_else(|error| panic!("the SMILES of {ion:?} is not valid: {error}"));
            (ion, molecule)
        })
        .collect()
});

/// Returns the molecule of one atom of `element` with the charge `charge`
/// and no hydrogens.
fn single_atom(element: Element, charge: i8) -> CheckedMolecule {
    let mut b = MoleculeBuilder::new();
    b.add_atom(Atom {
        kind: element.into(),
        charge,
        isotope: None,
        hydrogens: Some(0),
    });
    b.build_checked(Hydrogens::AsStated)
        .expect("one atom with a stated hydrogen count is a valid molecule")
}

fn is_metal(atom: AtomRef<'_>) -> bool {
    atom.element().is_some_and(Element::is_metal)
}

/// Returns `true` for a metal of group 1 or group 2.
fn is_s_block_metal(atom: AtomRef<'_>) -> bool {
    is_metal(atom)
        && atom
            .element()
            .is_some_and(|element| matches!(element.group().number(), 1 | 2))
}

/// Returns `true` if the bond from `metal` to `other` is read as ionic.
fn is_ionic(metal: AtomRef<'_>, other: AtomRef<'_>) -> bool {
    is_metal(metal)
        && match other.element() {
            Some(
                Element::Oxygen
                | Element::Sulfur
                | Element::Fluorine
                | Element::Chlorine
                | Element::Bromine
                | Element::Iodine,
            ) => true,
            Some(Element::Nitrogen) => is_s_block_metal(metal),
            _ => false,
        }
}

fn is_ionic_bond(bond: BondRef<'_>) -> bool {
    let (a, b) = bond.ends();
    is_ionic(a, b) || is_ionic(b, a)
}

/// Returns the number of hydride ions that the hydrogens of `atom` give.
fn hydrides(atom: AtomRef<'_>) -> i8 {
    if is_s_block_metal(atom) {
        i8::try_from(atom.hydrogens.unwrap_or(0)).expect("an atom has fewer than 128 hydrogens")
    } else {
        0
    }
}

/// Returns `molecule` with each ionic bond to a metal removed and with the
/// hydrogens of a metal of group 1 or group 2 as hydride ions. Returns
/// `None` if the molecule has no such bond and no such hydrogen, or if a
/// charge does not fit in an `i8`.
fn split(molecule: &CheckedMolecule) -> Option<CheckedMolecule> {
    // The sum of the orders of the ionic bonds of an atom.
    let ionic_valence = |atom: AtomRef<'_>| -> i8 {
        let orders: u8 = atom
            .bonds()
            .filter(|(bond, _)| is_ionic_bond(*bond))
            .map(|(bond, _)| bond.order().valence())
            .sum();
        i8::try_from(orders).expect("an atom has a valence below 128")
    };
    let hydride_count: i8 = molecule.atoms().map(hydrides).sum();
    if hydride_count == 0 && !molecule.bonds().any(is_ionic_bond) {
        return None;
    }
    let charges: Vec<i8> = molecule
        .atoms()
        .map(|atom| {
            let change = if is_metal(atom) {
                ionic_valence(atom).checked_add(hydrides(atom))
            } else {
                ionic_valence(atom).checked_neg()
            };
            change.and_then(|change| atom.charge.checked_add(change))
        })
        .collect::<Option<_>>()?;
    let mut charges = charges.into_iter();
    let mut b = MoleculeBuilder::new();
    b.append_with(
        molecule,
        |atom| {
            Some(Atom {
                charge: charges
                    .next()
                    .expect("the builder visits each atom one time, in order"),
                hydrogens: if hydrides(atom) > 0 {
                    Some(0)
                } else {
                    atom.hydrogens
                },
                ..*atom
            })
        },
        |bond| {
            if is_ionic_bond(bond) {
                BondEdit::Remove
            } else {
                BondEdit::Keep
            }
        },
    );
    (0..hydride_count).for_each(|_| {
        b.add_atom(Atom {
            kind: Element::Hydrogen.into(),
            charge: -1,
            isotope: None,
            hydrogens: Some(0),
        });
    });
    b.build_checked(Hydrogens::AsStated).ok()
}

/// Returns the particle of `component`, a molecule with one connected
/// component.
fn particle(component: &CheckedMolecule) -> Particle {
    let polyatomic = POLYATOMIC
        .iter()
        .find(|(_, molecule)| molecule.is_same_molecule(component))
        .map(|&(ion, _)| Particle::Ion(Ion::Polyatomic(ion)));
    polyatomic
        .or_else(|| monatomic(component))
        .unwrap_or_else(|| Particle::Molecule(Box::new(component.clone())))
}

/// Returns the particle of a molecule of one atom with no hydrogens: a
/// metal atom or a monatomic ion. Returns `None` for any other molecule.
fn monatomic(component: &Molecule) -> Option<Particle> {
    let mut atoms = component.atoms();
    let (Some(atom), None) = (atoms.next(), atoms.next()) else {
        return None;
    };
    let element = atom.element()?;
    if atom.hydrogens != Some(0) {
        return None;
    }
    let known = match (element, atom.charge) {
        (element, 0) => return element.is_metal().then_some(Particle::Metal(element)),
        (element, 1..=3) if element.is_metal() => true,
        (Element::Hydrogen, 1 | -1) => true,
        (Element::Fluorine | Element::Chlorine | Element::Bromine | Element::Iodine, -1) => true,
        (Element::Oxygen | Element::Sulfur, -2) => true,
        _ => false,
    };
    known
        .then(|| Ion::monatomic(element, atom.charge))
        .flatten()
        .map(Particle::Ion)
}
