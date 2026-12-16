//! Lone pairs, steric numbers and hybridisation, calculated from the bonds,
//! charge and hydrogens of an atom.
//!
//! There are three [`AtomRef`] methods, and each uses the one before it:
//!
//! - [`lone_pairs`](AtomRef::lone_pairs): the number of pairs of valence
//!   electrons that remain after the bonds and charge of the atom are
//!   accounted for.
//! - [`steric_number`](AtomRef::steric_number): the number of electron
//!   domains around the atom, as in VSEPR theory. Each bonded atom is one
//!   domain, whatever the bond order, and each lone pair is one domain. A
//!   steric number of 4 is tetrahedral, 3 is trigonal planar and 2 is
//!   linear. 5 and 6 are the trigonal bipyramid of PCl₅ and the octahedron
//!   of SF₆.
//! - [`hybridisation`](AtomRef::hybridisation): the steric number
//!   interpreted as sp, sp² or sp³, and then corrected for conjugated lone
//!   pairs. For example, an amide or pyrrole nitrogen has 4 domains, but
//!   its lone pair is in a p orbital that is shared with the adjacent π
//!   system, so the nitrogen is sp² and planar.
//!
//! A bond to a metal is counted like any other bond. Such a bond can be a
//! dative bond from a lone pair, as from the nitrogen of pyridine. In that
//! case, counting it as an ordinary bond uses one electron too many and
//! leaves one unpaired electron, which is ignored. The lone pair becomes
//! the domain of the bond, and the number of domains is the same. For a
//! metal atom, these methods return `None`, because the graph does not show
//! which d orbitals the metal uses.

use crate::molecule::AtomRef;
use crate::rings::is_metal;
use crate::{Aromaticity, Block, Element};

/// The hybridisation of an atom: the combination of its valence s and p
/// orbitals that forms the orbitals of its bonds and lone pairs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Hybridisation {
    /// No hybridisation, for an atom with one domain. An example is a
    /// hydrogen, which bonds with its 1s orbital only.
    S,
    /// Two domains, linear. Examples are an alkyne or nitrile carbon and
    /// the carbon of CO₂.
    Sp,
    /// Three domains, trigonal planar. The remaining p orbital holds a π
    /// bond or a conjugated lone pair, or is empty, as in a carbocation.
    Sp2,
    /// Four domains, tetrahedral.
    Sp3,
}

impl std::fmt::Display for Hybridisation {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Hybridisation::S => "s",
            Hybridisation::Sp => "sp",
            Hybridisation::Sp2 => "sp2",
            Hybridisation::Sp3 => "sp3",
        })
    }
}

impl<'m> AtomRef<'m> {
    /// Returns the number of lone pairs on the atom.
    ///
    /// The number is half of the valence electrons of the element, minus
    /// the charge, minus the bond order sum, minus the implicit hydrogen
    /// count. The division rounds down, so a remaining unpaired electron is
    /// not counted. Such an electron is a radical, as in the methyl radical
    /// `[CH3]`, or one electron of a pair donated to a metal, which the
    /// bond to the metal already counts (see the
    /// [module docs](crate::hybridisation)). For example, hydroxide has 3
    /// lone pairs, water has 2, ammonia has 1, and the ammonium ion and a
    /// carbocation have 0.
    ///
    /// Returns `None` if the number cannot be determined:
    ///
    /// - the implicit hydrogen count of the atom is unknown
    ///   ([`Molecule::infer_hydrogens`](crate::Molecule::infer_hydrogens));
    /// - the atom is a metal;
    /// - the bonds of the atom use more electrons than it has, as for a
    ///   carbon with five bonds.
    ///
    /// # Examples
    ///
    /// ```
    /// use mm_core::{Element, Hydrogens, MoleculeBuilder};
    ///
    /// let mut b = MoleculeBuilder::new();
    /// let o = b.add_atom(Element::Oxygen);
    /// let water = b.build(Hydrogens::Infer)?;
    /// assert_eq!(water.atom(o).lone_pairs(), Some(2));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn lone_pairs(self) -> Option<u8> {
        let element = self.element()?;
        if element.is_metal() || matches!(element.block(), Block::D | Block::F) {
            return None;
        }
        let bonded = i16::from(self.bond_sum()) + i16::from(self.hydrogens?);
        let left = i16::from(element.valence_electrons()) - i16::from(self.charge) - bonded;
        u8::try_from(left / 2).ok().filter(|_| left >= 0)
    }

    /// Returns the steric number: the number of electron domains around
    /// the atom.
    ///
    /// The steric number is the number of bonded atoms, including explicit
    /// and implicit hydrogens, plus the number of
    /// [lone pairs](Self::lone_pairs). A double or triple bond is one
    /// domain, as in VSEPR theory.
    ///
    /// The value has no correction for conjugation. For example, the
    /// nitrogen of pyrrole has a steric number of 4, although it is sp² and
    /// planar. [`hybridisation`](Self::hybridisation) applies that
    /// correction.
    ///
    /// Returns `None` if [`lone_pairs`](Self::lone_pairs) returns `None`.
    ///
    /// # Examples
    ///
    /// ```
    /// use mm_core::{BondOrder, Element, Hydrogens, MoleculeBuilder};
    ///
    /// // Formaldehyde. The carbon has two hydrogens and an oxygen. The
    /// // oxygen has one carbon and two lone pairs.
    /// let mut b = MoleculeBuilder::new();
    /// let c = b.add_atom(Element::Carbon);
    /// let o = b.add_atom(Element::Oxygen);
    /// b.add_bond(c, o, BondOrder::Double)?;
    /// let formaldehyde = b.build(Hydrogens::Infer)?;
    /// assert_eq!(formaldehyde.atom(c).steric_number(), Some(3));
    /// assert_eq!(formaldehyde.atom(o).steric_number(), Some(3));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn steric_number(self) -> Option<u8> {
        let lone_pairs = self.lone_pairs()?;
        let bonded = u8::try_from(self.degree()).ok()?;
        bonded.checked_add(self.hydrogens?)?.checked_add(lone_pairs)
    }

    /// Returns the hybridisation of the atom.
    ///
    /// The [steric number](Self::steric_number) gives the hybridisation: 1
    /// is s (for example a hydrogen), 2 is sp, 3 is sp² and 4 is sp³.
    ///
    /// A lone pair adjacent to a π system or to an empty p orbital
    /// conjugates with it, which changes sp³ to sp². This method applies
    /// that change to an atom with 4 domains, of which at least one is a
    /// lone pair, in two cases:
    ///
    /// - The atom is in a ring that is aromatic by Hückel's rule. Examples
    ///   are the nitrogen of pyrrole, the oxygen of furan and the sulfur of
    ///   thiophene, which contribute their lone pair to the ring.
    /// - The atom is a carbon, nitrogen or oxygen bonded to an atom with 2
    ///   or 3 domains, which has a p orbital available. Examples are the
    ///   nitrogen of an amide or aniline, the oxygen of an ester or phenol,
    ///   the oxygens of a carboxylate or a nitro group, and the carbon of
    ///   an allyl anion.
    ///
    /// The second rule applies only to these second-period elements,
    /// because the larger p orbitals of the third period conjugate weakly.
    /// For example, the phosphorus of triphenylphosphine stays pyramidal
    /// and sp³. The rule also excludes the halogens, which are always sp³.
    ///
    /// Returns `None` if [`steric_number`](Self::steric_number) returns
    /// `None`, and for steric numbers other than 1 through 4. PCl₅ and SF₆
    /// were traditionally described as sp³d and sp³d², but current bonding
    /// models give their d orbitals a very small role. Their steric
    /// numbers, 5 and 6, still give their geometries.
    ///
    /// # Examples
    ///
    /// ```
    /// use mm_core::{BondOrder, Element, Hybridisation, Hydrogens, MoleculeBuilder};
    ///
    /// // Acetonitrile, CH₃–C≡N.
    /// let mut b = MoleculeBuilder::new();
    /// let methyl = b.add_atom(Element::Carbon);
    /// let nitrile = b.add_atom(Element::Carbon);
    /// let n = b.add_atom(Element::Nitrogen);
    /// b.add_bond(methyl, nitrile, BondOrder::Single)?;
    /// b.add_bond(nitrile, n, BondOrder::Triple)?;
    /// let mol = b.build(Hydrogens::Infer)?;
    /// assert_eq!(mol.atom(methyl).hybridisation(), Some(Hybridisation::Sp3));
    /// assert_eq!(mol.atom(nitrile).hybridisation(), Some(Hybridisation::Sp));
    /// assert_eq!(mol.atom(n).hybridisation(), Some(Hybridisation::Sp));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn hybridisation(self) -> Option<Hybridisation> {
        let steric = self.steric_number()?;
        Some(match steric {
            1 => Hybridisation::S,
            2 => Hybridisation::Sp,
            3 => Hybridisation::Sp2,
            4 if self.conjugates()? => Hybridisation::Sp2,
            4 => Hybridisation::Sp3,
            _ => return None,
        })
    }

    /// Returns whether this atom, which has 4 domains, contributes a lone
    /// pair to an adjacent π system. See
    /// [`hybridisation`](Self::hybridisation) for the rules.
    fn conjugates(self) -> Option<bool> {
        if self.lone_pairs()? == 0 {
            return Some(false);
        }
        if self.in_aromatic_ring(Aromaticity::default()) {
            return Some(true);
        }
        let second_period = matches!(
            self.element(),
            Some(Element::Carbon | Element::Nitrogen | Element::Oxygen)
        );
        Some(
            second_period
                && self
                    .neighbours()
                    .any(|other| !is_metal(&other) && matches!(other.steric_number(), Some(2 | 3))),
        )
    }
}
