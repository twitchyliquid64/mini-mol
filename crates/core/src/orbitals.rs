//! What each of an atom's valence orbitals holds, in a molecule.
//!
//! An atom's [hybridisation](AtomRef::hybridisation) says how many of its
//! valence s and p orbitals mix into hybrids: four sp³, three sp² with one p
//! left over, or two sp with two p. [`AtomRef::valence_orbitals`] then fills
//! them:
//!
//! - each bond puts a σ bond in a hybrid, and each double or triple bond a π
//!   bond in one or two p orbitals;
//! - lone pairs go in the hybrids left, and then in a p orbital, which is
//!   where a conjugated lone pair sits: the nitrogen of pyrrole or an amide;
//! - an odd electron goes in a p orbital if there is one free, as in the
//!   methyl radical, or else in a hybrid;
//! - whatever is left is empty, as a carbocation's p orbital is.

use std::fmt;

use crate::molecule::AtomRef;
use crate::rings::is_metal;
use crate::{BondId, Hybridisation};

/// What one orbital of an atom holds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Occupant {
    /// A σ bond to another atom of the molecule, one electron from each.
    Sigma(BondId),
    /// A σ bond to a hydrogen held as a count on the atom
    /// ([`Atom::hydrogens`](crate::Atom::hydrogens)), not as an atom.
    Hydrogen,
    /// A σ bond to a metal, made with a pair this atom lends it: an ammine's
    /// nitrogen bound to copper. Told from a [`Sigma`](Self::Sigma) by the
    /// count of electrons: the pair leaves one over, which the bond is then
    /// taken to hold.
    Dative(BondId),
    /// One π bond of a double or triple bond, in a p orbital. A triple bond
    /// has two, in perpendicular p orbitals. In an aromatic ring this is the
    /// bond of the molecule's one Kekulé form; the π electrons are in truth
    /// spread around the ring.
    Pi(BondId),
    /// Two electrons of this atom's own.
    LonePair,
    /// A single unpaired electron.
    Radical,
    /// Nothing: the empty p orbital of a carbocation or a borane.
    Empty,
}

impl Occupant {
    /// The electrons this atom puts in the orbital: one for each bond it
    /// shares, two for a lone pair or a pair it lends.
    pub const fn electrons(self) -> u8 {
        match self {
            Occupant::Sigma(_) | Occupant::Hydrogen | Occupant::Pi(_) | Occupant::Radical => 1,
            Occupant::Dative(_) | Occupant::LonePair => 2,
            Occupant::Empty => 0,
        }
    }

    /// The bond the orbital is part of, if any. `None` for a bond to a
    /// hydrogen held as a count, which is not a bond of the molecule.
    pub const fn bond(self) -> Option<BondId> {
        match self {
            Occupant::Sigma(bond) | Occupant::Dative(bond) | Occupant::Pi(bond) => Some(bond),
            _ => None,
        }
    }
}

impl fmt::Display for Occupant {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Occupant::Sigma(_) => "σ",
            Occupant::Hydrogen => "σH",
            Occupant::Dative(_) => "dative",
            Occupant::Pi(_) => "π",
            Occupant::LonePair => "lone pair",
            Occupant::Radical => "radical",
            Occupant::Empty => "empty",
        })
    }
}

/// An atom's valence orbitals and what each holds. See the
/// [module docs](self).
///
/// Written with [`Display`](fmt::Display) as the hybrids and then the p
/// orbitals: `sp2 (σ, σ, lone pair) p (π)` for pyridine's nitrogen.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct ValenceOrbitals {
    hybridisation: Hybridisation,
    hybrids: Vec<Occupant>,
    p: Vec<Occupant>,
}

impl ValenceOrbitals {
    pub fn hybridisation(&self) -> Hybridisation {
        self.hybridisation
    }

    /// The hybrid orbitals: four for sp³, three for sp², two for sp. For a
    /// hydrogen, its one 1s orbital. σ bonds come first, in the order of
    /// [`AtomRef::bonds`], then bonds to hydrogens held as a count, then
    /// lone pairs, then anything else.
    pub fn hybrids(&self) -> &[Occupant] {
        &self.hybrids
    }

    /// The p orbitals left out of the hybrids: one for sp², two for sp, none
    /// for sp³ or a hydrogen. π bonds come first, then lone pairs, then
    /// anything else.
    pub fn p(&self) -> &[Occupant] {
        &self.p
    }

    /// Every orbital, the hybrids and then the p orbitals.
    pub fn all(&self) -> impl Iterator<Item = Occupant> + '_ {
        self.hybrids.iter().chain(&self.p).copied()
    }

    /// The electrons the atom puts into its orbitals, which is its valence
    /// electrons less its charge.
    pub fn electrons(&self) -> u8 {
        self.all().map(Occupant::electrons).sum()
    }

    /// The number of orbitals holding `occupant`, counting every bond as
    /// alike: `count(Occupant::Pi(any))` counts every π bond.
    pub fn count(&self, occupant: Occupant) -> usize {
        self.all()
            .filter(|o| std::mem::discriminant(o) == std::mem::discriminant(&occupant))
            .count()
    }
}

impl fmt::Display for ValenceOrbitals {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let list = |orbitals: &[Occupant]| {
            orbitals
                .iter()
                .map(Occupant::to_string)
                .collect::<Vec<_>>()
                .join(", ")
        };
        write!(f, "{} ({})", self.hybridisation, list(&self.hybrids))?;
        if !self.p.is_empty() {
            write!(f, " p ({})", list(&self.p))?;
        }
        Ok(())
    }
}

impl<'m> AtomRef<'m> {
    /// What each of the atom's valence orbitals holds. See the
    /// [module docs](crate::orbitals) for how they are filled.
    ///
    /// `None` where [`hybridisation`](Self::hybridisation) is, and where the
    /// bonds as drawn need more orbitals than the atom has: the S=O of DMSO
    /// or a sulfone, or a nitro group drawn with two N=O, are double bonds
    /// past an octet. Written with charges separated, `C[S+]([O-])C` and
    /// `C[N+](=O)[O-]`, they have an answer.
    ///
    /// ```
    /// use mm_core::{BondOrder, Element, Hydrogens, MoleculeBuilder, Occupant};
    ///
    /// // Formaldehyde's oxygen: a σ bond and two lone pairs in its sp²
    /// // hybrids, and the π bond in its p orbital.
    /// let mut b = MoleculeBuilder::new();
    /// let c = b.add_atom(Element::Carbon);
    /// let o = b.add_atom(Element::Oxygen);
    /// b.add_bond(c, o, BondOrder::Double)?;
    /// let formaldehyde = b.build(Hydrogens::Infer)?;
    /// let orbitals = formaldehyde.atom(o).valence_orbitals().unwrap();
    /// assert_eq!(orbitals.to_string(), "sp2 (σ, lone pair, lone pair) p (π)");
    /// assert_eq!(orbitals.count(Occupant::LonePair), 2);
    /// assert_eq!(orbitals.electrons(), 6);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn valence_orbitals(self) -> Option<ValenceOrbitals> {
        let hybridisation = self.hybridisation()?;
        let (hybrid_count, p_count) = match hybridisation {
            Hybridisation::S => (1, 0),
            Hybridisation::Sp => (2, 2),
            Hybridisation::Sp2 => (3, 1),
            Hybridisation::Sp3 => (4, 0),
        };
        let hydrogens = self.hydrogens?;
        let left = i16::from(self.element.valence_electrons())
            - i16::from(self.charge)
            - i16::from(self.bond_sum())
            - i16::from(hydrogens);
        let mut odd = left % 2 == 1;

        let mut hybrids = Vec::with_capacity(hybrid_count);
        let mut p = Vec::with_capacity(p_count);
        for (bond, other) in self.bonds() {
            let (id, order) = (bond.id(), bond.order().valence());
            if odd && order == 1 && is_metal(other.element) {
                hybrids.push(Occupant::Dative(id));
                odd = false;
            } else {
                hybrids.push(Occupant::Sigma(id));
            }
            p.extend((1..order).map(|_| Occupant::Pi(id)));
        }
        hybrids.extend((0..hydrogens).map(|_| Occupant::Hydrogen));
        for _ in 0..self.lone_pairs()? {
            if hybrids.len() < hybrid_count {
                hybrids.push(Occupant::LonePair);
            } else {
                p.push(Occupant::LonePair);
            }
        }
        if odd {
            if p.len() < p_count {
                p.push(Occupant::Radical);
            } else {
                hybrids.push(Occupant::Radical);
            }
        }
        if hybrids.len() > hybrid_count || p.len() > p_count {
            return None;
        }
        hybrids.resize(hybrid_count, Occupant::Empty);
        p.resize(p_count, Occupant::Empty);
        Some(ValenceOrbitals {
            hybridisation,
            hybrids,
            p,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Hydrogens;
    use crate::{Atom, BondOrder, Element, Molecule, MoleculeBuilder};

    /// Two atoms joined by a bond of `order`, hydrogens inferred.
    fn pair(a: Element, b: Element, order: BondOrder) -> Molecule {
        let mut builder = MoleculeBuilder::new();
        let x = builder.add_atom(a);
        let y = builder.add_atom(b);
        builder.add_bond(x, y, order).unwrap();
        builder.build(Hydrogens::Infer).unwrap()
    }

    fn first(mol: &Molecule) -> ValenceOrbitals {
        mol.atoms().next().unwrap().valence_orbitals().unwrap()
    }

    #[test]
    fn ethane_ethene_ethyne() {
        use Occupant::*;
        for (order, hybridisation, hybrids, p) in [
            (
                BondOrder::Single,
                Hybridisation::Sp3,
                &[Hydrogen, Hydrogen, Hydrogen][..],
                0,
            ),
            (
                BondOrder::Double,
                Hybridisation::Sp2,
                &[Hydrogen, Hydrogen][..],
                1,
            ),
            (BondOrder::Triple, Hybridisation::Sp, &[Hydrogen][..], 2),
        ] {
            let mol = pair(Element::Carbon, Element::Carbon, order);
            let bond = mol.bonds().next().unwrap().id();
            let orbitals = first(&mol);
            assert_eq!(orbitals.hybridisation(), hybridisation);
            assert_eq!(orbitals.hybrids()[0], Sigma(bond));
            assert_eq!(&orbitals.hybrids()[1..], hybrids);
            assert_eq!(orbitals.p(), vec![Pi(bond); p]);
            assert_eq!(orbitals.electrons(), 4);
        }
    }

    #[test]
    fn displayed_hybrids_then_p() {
        let methane = {
            let mut b = MoleculeBuilder::new();
            b.add_atom(Element::Carbon);
            b.build(Hydrogens::Infer).unwrap()
        };
        assert_eq!(first(&methane).to_string(), "sp3 (σH, σH, σH, σH)");
        let formaldehyde = pair(Element::Oxygen, Element::Carbon, BondOrder::Double);
        assert_eq!(
            first(&formaldehyde).to_string(),
            "sp2 (σ, lone pair, lone pair) p (π)"
        );
    }

    #[test]
    fn occupants_display() {
        let mol = pair(Element::Carbon, Element::Carbon, BondOrder::Single);
        let bond = mol.bonds().next().unwrap().id();
        let shown: Vec<_> = [
            Occupant::Sigma(bond),
            Occupant::Hydrogen,
            Occupant::Dative(bond),
            Occupant::Pi(bond),
            Occupant::LonePair,
            Occupant::Radical,
            Occupant::Empty,
        ]
        .iter()
        .map(Occupant::to_string)
        .collect();
        assert_eq!(
            shown,
            ["σ", "σH", "dative", "π", "lone pair", "radical", "empty"]
        );
    }

    #[test]
    fn a_carbocation_and_a_radical_differ_by_one_electron() {
        let methyl = |charge, hydrogens| {
            let mut b = MoleculeBuilder::new();
            b.add_atom(Atom {
                charge,
                hydrogens: Some(hydrogens),
                ..Atom::new(Element::Carbon)
            });
            first(&b.build(Hydrogens::AsStated).unwrap())
        };
        let cation = methyl(1, 3);
        let radical = methyl(0, 3);
        let anion = methyl(-1, 3);
        assert_eq!(cation.p(), [Occupant::Empty]);
        assert_eq!(radical.p(), [Occupant::Radical]);
        assert_eq!(anion.hybridisation(), Hybridisation::Sp3);
        assert_eq!(
            [cation.electrons(), radical.electrons(), anion.electrons()],
            [3, 4, 5]
        );
    }

    #[test]
    fn hydrogens_bonded_as_atoms_are_sigma_bonds_not_counts() {
        let mut b = MoleculeBuilder::new();
        let o = b.add_atom(Element::Oxygen);
        let h = b.add_atom(Element::Hydrogen);
        b.add_bond(o, h, BondOrder::Single).unwrap();
        let mol = b.build(Hydrogens::Infer).unwrap();
        let oxygen = mol.atom(o).valence_orbitals().unwrap();
        // One hydrogen as an atom, one inferred as a count.
        assert_eq!(oxygen.count(Occupant::Hydrogen), 1);
        let oh = mol.bond_between(o, h).unwrap().id();
        assert_eq!(oxygen.hybrids()[0].bond(), Some(oh));
        let hydrogen = mol.atom(h).valence_orbitals().unwrap();
        assert_eq!(hydrogen.hybridisation(), Hybridisation::S);
        assert_eq!(hydrogen.hybrids(), [Occupant::Sigma(oh)]);
        assert!(hydrogen.p().is_empty());
    }
}
