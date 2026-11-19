//! Lone pairs, steric numbers and hybridisation, worked out from an atom's
//! bonds, charge and hydrogens.
//!
//! Three steps, each built on the last and each an [`AtomRef`] method:
//!
//! - [`lone_pairs`](AtomRef::lone_pairs): the valence electrons the atom
//!   has left once its bonds and charge are paid for, in pairs.
//! - [`steric_number`](AtomRef::steric_number): how many electron domains
//!   surround the atom, as VSEPR counts them: one per bonded atom, whatever
//!   the bond's order, and one per lone pair. 4 is tetrahedral, 3 trigonal
//!   planar, 2 linear, and 5 and 6 the trigonal bipyramid and octahedron of
//!   PCl₅ and SF₆.
//! - [`hybridisation`](AtomRef::hybridisation): the steric number read as
//!   sp, sp² or sp³, then corrected for lone pairs that conjugate. An amide
//!   or pyrrole nitrogen counts 4 domains, but its lone pair sits in a p
//!   orbital, shared with the π system next to it, so it is sp² and flat.
//!
//! A bond to a metal counts like any other. Where it is really a lone pair
//! lent to the metal, as from the nitrogen of pyridine, counting it as a
//! bond uses one electron too many and leaves one over, which is dropped:
//! the pair becomes the bond's domain, and the count of domains comes out
//! the same. Metals themselves have no answer, there being no telling from
//! a graph which of their d orbitals are in use.

use crate::molecule::AtomRef;
use crate::rings::is_metal;
use crate::{Block, Element, Huckel};

/// How an atom's valence s and p orbitals mix to make the orbitals of its
/// bonds and lone pairs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Hybridisation {
    /// No mixing: a hydrogen, bonding through its 1s alone.
    S,
    /// Two domains, in a line: an alkyne or nitrile, CO₂'s carbon.
    Sp,
    /// Three domains, in a plane, with a p orbital left over for a π bond,
    /// a conjugated lone pair, or nothing, as in a carbocation.
    Sp2,
    /// Four domains, at the corners of a tetrahedron.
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
    /// The atom's lone pairs: its valence electrons, less its charge and
    /// the electrons it puts into bonds and hydrogens, halved.
    ///
    /// An odd electron left over is not a pair and not counted. It is a
    /// radical, as in the methyl radical `[CH3]`, or half of a pair lent to
    /// a metal, which the bond to it already counts (see the
    /// [module docs](crate::hybridisation)). Hydroxide has 3 lone pairs,
    /// water 2, ammonia 1, and the ammonium ion and a carbocation none.
    ///
    /// `None` when there is no telling: the atom's hydrogens are not yet
    /// known ([`Molecule::infer_hydrogens`](crate::Molecule::infer_hydrogens)),
    /// it is a metal, or its bonds use more electrons than it has, as a
    /// five-bonded carbon would.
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
        if is_metal(self.element) || matches!(self.element.block(), Block::D | Block::F) {
            return None;
        }
        let bonded = i16::from(self.bond_sum()) + i16::from(self.hydrogens?);
        let left = i16::from(self.element.valence_electrons()) - i16::from(self.charge) - bonded;
        u8::try_from(left / 2).ok().filter(|_| left >= 0)
    }

    /// The number of electron domains around the atom: its bonded atoms,
    /// hydrogens included however they are held, plus its
    /// [lone pairs](Self::lone_pairs). A double or triple bond is one
    /// domain, as VSEPR counts.
    ///
    /// This is the count alone, before any correction for conjugation: the
    /// nitrogen of pyrrole has 4, though it is sp² and flat. See
    /// [`hybridisation`](Self::hybridisation) for that.
    ///
    /// `None` when [`lone_pairs`](Self::lone_pairs) is.
    ///
    /// ```
    /// use mm_core::{BondOrder, Element, Hydrogens, MoleculeBuilder};
    ///
    /// // Formaldehyde: two hydrogens and an oxygen around the carbon, one
    /// // carbon and two lone pairs around the oxygen.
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

    /// The atom's hybridisation: its [steric number](Self::steric_number)
    /// read as sp (2), sp² (3) or sp³ (4), or s for a hydrogen (1).
    ///
    /// A lone pair beside a π system, or an empty p orbital, conjugates with
    /// it, turning sp³ to sp². That is taken to happen when an atom with 4
    /// domains, at least one of them a lone pair:
    ///
    /// - is on a ring that is aromatic by Hückel's rule, as the nitrogen of
    ///   pyrrole, the oxygen of furan and the sulfur of thiophene are, which
    ///   give their pair to the ring; or
    /// - is a carbon, nitrogen or oxygen bonded to an atom with a free p
    ///   orbital, one with 2 or 3 domains: the nitrogen of an amide or
    ///   aniline, the oxygen of an ester or phenol, the oxygens of a
    ///   carboxylate or a nitro group, an allyl anion's carbon.
    ///
    /// The second rule stops at the second period, since the larger p
    /// orbitals of the third conjugate weakly: triphenylphosphine's
    /// phosphorus stays pyramidal and sp³. It leaves out the halogens too,
    /// which are taken as sp³ wherever they are.
    ///
    /// `None` where [`steric_number`](Self::steric_number) is, and for
    /// steric numbers past 4. The sp³d and sp³d² long given to PCl₅ and SF₆
    /// have their d orbitals barely used, by today's account of their
    /// bonding; their steric numbers, 5 and 6, still give their shapes.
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

    /// Whether this atom, with 4 domains, gives a lone pair to a π system
    /// beside it. See [`hybridisation`](Self::hybridisation).
    fn conjugates(self) -> Option<bool> {
        if self.lone_pairs()? == 0 {
            return Some(false);
        }
        if self.rings().any(|ring| ring.huckel() == Huckel::Aromatic) {
            return Some(true);
        }
        let second_period = matches!(
            self.element,
            Element::Carbon | Element::Nitrogen | Element::Oxygen
        );
        Some(
            second_period
                && self.neighbours().any(|other| {
                    !is_metal(other.element) && matches!(other.steric_number(), Some(2 | 3))
                }),
        )
    }
}
