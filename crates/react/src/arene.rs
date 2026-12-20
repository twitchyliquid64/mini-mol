//! The substituents of aromatic rings and their effect on electrophilic
//! aromatic substitution: [`substituents`].

use mm_core::{Aromaticity, AtomId, AtomRef, BondOrder, Element, Hybridisation, Molecule};

use crate::Reactant;

/// The effect of a substituent on the rate of electrophilic aromatic
/// substitution, relative to benzene.
///
/// The variants are in order from the most activating to the most
/// deactivating. `StronglyActivating` is the least value.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum RingEffect {
    /// An amine, a hydroxy group or a phenoxide.
    StronglyActivating,
    /// An ether, the nitrogen of an amide or the oxygen of an ester.
    ModeratelyActivating,
    /// An alkyl, alkenyl or aryl group.
    WeaklyActivating,
    /// A halogen.
    WeaklyDeactivating,
    /// A C=O group, a nitrile or a sulfonyl group.
    ModeratelyDeactivating,
    /// A nitro group, an ammonium ion or a trihalomethyl group.
    StronglyDeactivating,
}

impl RingEffect {
    /// Returns `true` if the substituent makes the ring react faster than
    /// benzene.
    pub const fn is_activating(self) -> bool {
        matches!(
            self,
            RingEffect::StronglyActivating
                | RingEffect::ModeratelyActivating
                | RingEffect::WeaklyActivating
        )
    }

    /// Returns the name of the effect, for example `weakly deactivating`.
    pub const fn name(self) -> &'static str {
        match self {
            RingEffect::StronglyActivating => "strongly activating",
            RingEffect::ModeratelyActivating => "moderately activating",
            RingEffect::WeaklyActivating => "weakly activating",
            RingEffect::WeaklyDeactivating => "weakly deactivating",
            RingEffect::ModeratelyDeactivating => "moderately deactivating",
            RingEffect::StronglyDeactivating => "strongly deactivating",
        }
    }
}

/// The ring positions where a substituent directs an electrophile.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Directs {
    /// The positions next to the substituent and opposite it (2 and 4).
    OrthoPara,
    /// The positions with one carbon between them and the substituent (3).
    Meta,
}

impl Directs {
    /// Returns the name of the positions, for example `ortho, para`.
    pub const fn name(self) -> &'static str {
        match self {
            Directs::OrthoPara => "ortho, para",
            Directs::Meta => "meta",
        }
    }
}

/// The position of a ring atom relative to another atom of the same ring.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum RingPosition {
    /// One ring bond apart.
    Ortho,
    /// Two ring bonds apart.
    Meta,
    /// Three ring bonds apart.
    Para,
}

impl RingPosition {
    /// Returns the position of `b` relative to `a` in the ring with the
    /// atoms `ring`, in ring order. The number of ring bonds between them
    /// is counted the shorter way round the ring. Returns `None` if the ring
    /// does not have both atoms, if `a` is `b`, or if the atoms are more
    /// than three ring bonds apart.
    pub fn in_ring(ring: &[AtomId], a: AtomId, b: AtomId) -> Option<RingPosition> {
        let place = |atom: AtomId| ring.iter().position(|&other| other == atom);
        let apart = place(a)?.abs_diff(place(b)?);
        match apart.min(ring.len() - apart) {
            1 => Some(RingPosition::Ortho),
            2 => Some(RingPosition::Meta),
            3 => Some(RingPosition::Para),
            _ => None,
        }
    }

    /// Returns the position of `b` relative to `a` in the first ring of `a`
    /// that has both atoms ([`RingPosition::in_ring`]), or `None` if no ring
    /// has both.
    ///
    /// ```
    /// use mm_core::AtomId;
    /// use mm_react::RingPosition;
    ///
    /// // Toluene: the ring atoms are 1 to 6, and the methyl is on atom 1.
    /// let mol = mm_parse::smiles::molecule("Cc1ccccc1").unwrap();
    /// let ids: Vec<AtomId> = mol.atoms().map(|atom| atom.id()).collect();
    /// let at = |a: usize, b: usize| RingPosition::of(&mol, ids[a], ids[b]);
    /// assert_eq!(at(1, 2), Some(RingPosition::Ortho));
    /// assert_eq!(at(1, 3), Some(RingPosition::Meta));
    /// assert_eq!(at(1, 4), Some(RingPosition::Para));
    /// assert_eq!(at(1, 0), None);
    /// ```
    pub fn of(molecule: &Molecule, a: AtomId, b: AtomId) -> Option<RingPosition> {
        molecule
            .atom(a)
            .rings()
            .find(|ring| ring.atoms().contains(&b))
            .and_then(|ring| RingPosition::in_ring(ring.atoms(), a, b))
    }

    /// Returns the name of the position, for example `meta`.
    pub const fn name(self) -> &'static str {
        match self {
            RingPosition::Ortho => "ortho",
            RingPosition::Meta => "meta",
            RingPosition::Para => "para",
        }
    }
}

/// A substituent on a carbon of an aromatic ring.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Substituent {
    /// The carbon of the aromatic ring.
    pub ring_atom: AtomId,
    /// The first atom of the substituent, bonded to `ring_atom`.
    pub atom: AtomId,
    pub effect: RingEffect,
    pub directs: Directs,
}

/// Finds the substituents on the carbons of the aromatic rings of the
/// molecule of `reactant`, and gives the textbook effect of each one on
/// electrophilic aromatic substitution.
///
/// The effect and the direction come from a table by group:
///
/// | Group | Effect | Directs |
/// |---|---|---|
/// | NH₂, NHR, NR₂, OH, O⁻ | strongly activating | ortho, para |
/// | OR, NHC(=O)R, OC(=O)R | moderately activating | ortho, para |
/// | alkyl, alkenyl, aryl | weakly activating | ortho, para |
/// | F, Cl, Br, I | weakly deactivating | ortho, para |
/// | CHO, C(=O)R, CO₂H, CO₂R, C(=O)N, C(=O)Cl, C≡N, SO₂R, SO₃H | moderately deactivating | meta |
/// | NO₂, NR₃⁺, NH₃⁺, CF₃, CCl₃ | strongly deactivating | meta |
///
/// A substituent is an atom that is bonded to an aromatic carbon by a bond
/// that is not in an aromatic ring. The rings of a fused aromatic system
/// are therefore not substituents of each other, but a phenyl group on a
/// second ring is. A group that is not in the table is not listed. The
/// list is in order of ring atom, then in the order of the bonds of the
/// ring atom. Each ring atom of each substituent is listed, also if two
/// substituents are equivalent (see [`distinct`](crate::distinct)).
///
/// [`reactive_sites`](crate::reactive_sites) finds the ring positions by
/// Hückel's method, and this table gives the reason for them. The two
/// agree on the monosubstituted benzenes, with these known differences:
///
/// - Halogens are weakly deactivating, but the Hückel model makes them
///   weakly activating. Both direct ortho and para.
/// - For benzonitrile, the Hückel model puts the lowest localisation
///   energy at the ortho and para carbons. For benzamide, the ortho and
///   meta carbons have almost the same localisation energy, and the ortho
///   carbon is lower by less than 0.001 β.
///
/// ```
/// use mm_react::{Directs, Reactant, RingEffect, substituents};
///
/// // Nitrobenzene: a nitro group deactivates the ring and directs meta.
/// let mol = mm_parse::smiles::molecule("c1ccccc1[N+](=O)[O-]").unwrap();
/// let found = substituents(&Reactant::new(&mol));
/// assert_eq!(found.len(), 1);
/// assert_eq!(found[0].effect, RingEffect::StronglyDeactivating);
/// assert_eq!(found[0].directs, Directs::Meta);
/// ```
pub fn substituents(reactant: &Reactant) -> Vec<Substituent> {
    let rule = Aromaticity::default();
    reactant
        .molecule()
        .atoms()
        .filter(|ring_atom| ring_atom.is(Element::Carbon) && ring_atom.in_aromatic_ring(rule))
        .flat_map(|ring_atom| {
            ring_atom
                .bonds()
                .filter(move |(bond, _)| !bond.in_aromatic_ring(rule))
                .filter_map(move |(_, atom)| {
                    let (effect, directs) = group(atom, ring_atom)?.table();
                    Some(Substituent {
                        ring_atom: ring_atom.id(),
                        atom: atom.id(),
                        effect,
                        directs,
                    })
                })
        })
        .collect()
}

/// A group in the table of [`substituents`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Group {
    /// NH₂, NHR or NR₂, with no C=O on the nitrogen.
    Amine,
    /// OH or O⁻.
    Hydroxy,
    /// OR, with R a carbon that is not a C=O.
    Ether,
    /// The nitrogen of an amide, NHC(=O)R.
    AmideNitrogen,
    /// The oxygen of an ester, OC(=O)R.
    EsterOxygen,
    /// A carbon with single bonds to carbon and hydrogen only.
    Alkyl,
    /// A carbon of a C=C that is not in an aromatic ring.
    Alkenyl,
    /// A carbon of a second aromatic ring.
    Aryl,
    Halogen,
    /// A carbon with a double bond to oxygen.
    Carbonyl,
    Nitrile,
    /// A sulfur with two or more terminal oxygens.
    Sulfonyl,
    Nitro,
    /// A nitrogen with a positive charge and four single bonds.
    Ammonium,
    /// A carbon with three halogens.
    Trihalomethyl,
}

impl Group {
    /// Returns the effect and the direction of the group.
    const fn table(self) -> (RingEffect, Directs) {
        use Directs::{Meta, OrthoPara};
        use RingEffect::*;
        match self {
            Group::Amine | Group::Hydroxy => (StronglyActivating, OrthoPara),
            Group::Ether | Group::AmideNitrogen | Group::EsterOxygen => {
                (ModeratelyActivating, OrthoPara)
            }
            Group::Alkyl | Group::Alkenyl | Group::Aryl => (WeaklyActivating, OrthoPara),
            Group::Halogen => (WeaklyDeactivating, OrthoPara),
            Group::Carbonyl | Group::Nitrile | Group::Sulfonyl => (ModeratelyDeactivating, Meta),
            Group::Nitro | Group::Ammonium | Group::Trihalomethyl => (StronglyDeactivating, Meta),
        }
    }
}

fn is_halogen(atom: AtomRef<'_>) -> bool {
    matches!(
        atom.element(),
        Some(Element::Fluorine | Element::Chlorine | Element::Bromine | Element::Iodine)
    )
}

/// Returns `true` if `atom` has a bond of `order` to an atom of `element`.
fn has_bond(atom: AtomRef<'_>, order: BondOrder, element: Element) -> bool {
    atom.bonds()
        .any(|(bond, to)| bond.order() == order && to.is(element))
}

/// Returns `true` if `atom` has a terminal oxygen with a negative charge.
fn has_oxide(atom: AtomRef<'_>) -> bool {
    atom.neighbours()
        .any(|to| to.is(Element::Oxygen) && to.degree() == 1 && to.charge < 0)
}

/// Returns the number of terminal oxygens on `atom` that have a double
/// bond, or a single bond and a negative charge.
fn terminal_oxygens(atom: AtomRef<'_>) -> usize {
    atom.bonds()
        .filter(|(bond, to)| {
            to.is(Element::Oxygen)
                && to.degree() == 1
                && to.hydrogen_count() == 0
                && (bond.order() == BondOrder::Double || to.charge < 0)
        })
        .count()
}

/// Returns `true` if `atom` is a carbon with a double bond to oxygen.
fn is_acyl(atom: AtomRef<'_>) -> bool {
    atom.is(Element::Carbon) && has_bond(atom, BondOrder::Double, Element::Oxygen)
}

/// Returns the group that starts at `atom`, which is bonded to the
/// aromatic carbon `ring_atom`, or `None` if the group is not in the table.
fn group(atom: AtomRef<'_>, ring_atom: AtomRef<'_>) -> Option<Group> {
    let single = atom
        .bonds()
        .all(|(bond, _)| bond.order() == BondOrder::Single);
    let others = || atom.heavy_neighbours().filter(move |to| *to != ring_atom);
    match atom.element() {
        Some(Element::Nitrogen) if terminal_oxygens(atom) == 2 => Some(Group::Nitro),
        Some(Element::Nitrogen)
            if atom.charge > 0
                && single
                && atom.heavy_neighbours().count() + atom.hydrogen_count() == 4 =>
        {
            Some(Group::Ammonium)
        }
        Some(Element::Nitrogen) if atom.charge == 0 && single => {
            if others().any(is_acyl) {
                Some(Group::AmideNitrogen)
            } else if others().all(|to| to.is(Element::Carbon)) {
                Some(Group::Amine)
            } else {
                None
            }
        }
        Some(Element::Oxygen) if atom.charge < 0 && atom.degree() == 1 => Some(Group::Hydroxy),
        Some(Element::Oxygen) if atom.charge == 0 && atom.hydrogen_count() == 1 => {
            Some(Group::Hydroxy)
        }
        Some(Element::Oxygen) if atom.charge == 0 => match others().next() {
            Some(to) if is_acyl(to) => Some(Group::EsterOxygen),
            Some(to) if to.is(Element::Carbon) => Some(Group::Ether),
            _ => None,
        },
        Some(Element::Fluorine | Element::Chlorine | Element::Bromine | Element::Iodine) => {
            Some(Group::Halogen)
        }
        Some(Element::Carbon) if atom.charge != 0 => None,
        Some(Element::Carbon) if atom.in_aromatic_ring(Aromaticity::default()) => Some(Group::Aryl),
        // A carboxylate is not in the table.
        Some(Element::Carbon) if is_acyl(atom) && !has_oxide(atom) => Some(Group::Carbonyl),
        Some(Element::Carbon) if has_bond(atom, BondOrder::Triple, Element::Nitrogen) => {
            Some(Group::Nitrile)
        }
        Some(Element::Carbon) if has_bond(atom, BondOrder::Double, Element::Carbon) => {
            Some(Group::Alkenyl)
        }
        Some(Element::Carbon) if single && others().filter(|to| is_halogen(*to)).count() == 3 => {
            Some(Group::Trihalomethyl)
        }
        Some(Element::Carbon)
            if atom.hybridisation() == Some(Hybridisation::Sp3)
                && others().all(|to| to.is(Element::Carbon)) =>
        {
            Some(Group::Alkyl)
        }
        // A sulfonate anion is not in the table.
        Some(Element::Sulfur) if terminal_oxygens(atom) >= 2 && !has_oxide(atom) => {
            Some(Group::Sulfonyl)
        }
        _ => None,
    }
}
