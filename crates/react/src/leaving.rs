//! The groups that can leave from a saturated carbon: [`leaving_groups`].

use std::num::NonZeroU8;

use mm_algo::Pka;
use mm_core::{
    Aromaticity, AtomId, AtomRef, BondId, BondOrder, Element, Geometry, Hybridisation, Neighbour,
};

use crate::pi::{LARGEST_RIGID_RING, in_small_ring, substituents};
use crate::reactivity::{has_oxo, oxo_count};
use crate::{AlkeneSubstitution, BaseClass, Carbon, Reactant, carbons};

/// A group bonded to a saturated carbon that can leave with the electron
/// pair of the bond, as [`leaving_groups`] gives it.
#[derive(Debug, Clone, PartialEq)]
pub struct LeavingGroup {
    /// The bond that breaks.
    pub bond: BondId,
    /// The saturated carbon that the group leaves from.
    pub carbon: AtomId,
    /// The atom of the group that is bonded to `carbon`.
    pub atom: AtomId,
    pub kind: LeavingGroupKind,
    pub activation: Activation,
    /// The pKa of the conjugate acid of the group after it leaves. A lower
    /// value means a better leaving group. The value is the value of the
    /// kind ([`LeavingGroupKind::conjugate_acid`]).
    pub conjugate_acid: Pka,
    /// The carbons next to `carbon` that have a hydrogen, in order of atom.
    /// An elimination removes a hydrogen from one of them.
    pub beta: Vec<BetaCarbon>,
}

/// The molecule or ion that a [`LeavingGroup`] becomes when it leaves with
/// the electron pair of the bond.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum LeavingGroupKind {
    /// I⁻, from an iodoalkane.
    Iodide,
    /// Br⁻, from a bromoalkane.
    Bromide,
    /// Cl⁻, from a chloroalkane.
    Chloride,
    /// F⁻, from a fluoroalkane.
    Fluoride,
    /// CF₃SO₃⁻, from an alkyl triflate.
    Triflate,
    /// RSO₃⁻, from any other alkyl sulfonate: a tosylate, a mesylate.
    Sulfonate,
    /// ROSO₃⁻, from a dialkyl sulfate or an alkyl hydrogen sulfate.
    Sulfate,
    /// A phosphate anion, from an alkyl phosphate or diphosphate.
    Phosphate,
    /// H₂O, from the oxonium ion of an alcohol, or from an alcohol after it
    /// gains a hydrogen.
    Water,
    /// An alcohol or a phenol, from the oxonium ion of an ether, or from an
    /// ether after it gains a hydrogen.
    Alcohol,
    /// An ether or another neutral oxygen compound, from an oxonium ion
    /// with no hydrogen on the oxygen.
    Ether,
    /// A sulfide, from a sulfonium ion.
    Sulfide,
    /// An amine, from an ammonium ion, or from an amine after it gains a
    /// hydrogen.
    Amine,
}

impl LeavingGroupKind {
    /// Returns the halide ion of the halogen `element`, or `None` if
    /// `element` is not fluorine, chlorine, bromine or iodine.
    ///
    /// ```
    /// use mm_core::Element;
    /// use mm_react::LeavingGroupKind;
    ///
    /// assert_eq!(LeavingGroupKind::from_halogen(Element::Bromine), Some(LeavingGroupKind::Bromide));
    /// assert_eq!(LeavingGroupKind::from_halogen(Element::Oxygen), None);
    /// ```
    pub const fn from_halogen(element: Element) -> Option<LeavingGroupKind> {
        match element {
            Element::Fluorine => Some(LeavingGroupKind::Fluoride),
            Element::Chlorine => Some(LeavingGroupKind::Chloride),
            Element::Bromine => Some(LeavingGroupKind::Bromide),
            Element::Iodine => Some(LeavingGroupKind::Iodide),
            _ => None,
        }
    }

    /// Returns the place of a halide ion in the order of the halide ions as
    /// leaving groups: 1 for chloride, 2 for bromide and 3 for iodide. A
    /// higher place is a better leaving group. Returns `None` for fluoride,
    /// which is a poor nucleophile in the usual solvents and is not in the
    /// order, and for a group that is not a halide.
    ///
    /// ```
    /// use mm_react::LeavingGroupKind;
    ///
    /// assert!(LeavingGroupKind::Iodide.halide_rank() > LeavingGroupKind::Chloride.halide_rank());
    /// assert_eq!(LeavingGroupKind::Fluoride.halide_rank(), None);
    /// ```
    pub const fn halide_rank(self) -> Option<u8> {
        match self {
            LeavingGroupKind::Chloride => Some(1),
            LeavingGroupKind::Bromide => Some(2),
            LeavingGroupKind::Iodide => Some(3),
            _ => None,
        }
    }

    /// Returns the pKa of the conjugate acid of the group.
    ///
    /// A kind that is also a base of [`acidity`](crate::acidity) gets the
    /// value of that [`BaseClass`], so that the two tables cannot disagree.
    /// The table and the sources of the other kinds are in the source of
    /// this function.
    pub fn conjugate_acid(self) -> Pka {
        // The pKa in water of the conjugate acid of each kind that has no
        // base class. Values below 0 are extrapolated values, as the table
        // gives them.
        //
        // Source: [Evans] D. H. Ripin and D. A. Evans, "pKa's of Inorganic
        // and Oxo-Acids", ACS Organic Division, updated 4/16/2024. The water
        // column.
        // <https://organicchemistrydata.org/hansreich/resources/pka/pka_data/evans_pKa_table.pdf>
        let value = match self {
            LeavingGroupKind::Iodide => return BaseClass::Iodide.conjugate_acid(),
            LeavingGroupKind::Bromide => return BaseClass::Bromide.conjugate_acid(),
            LeavingGroupKind::Chloride => return BaseClass::Chloride.conjugate_acid(),
            LeavingGroupKind::Fluoride => return BaseClass::Fluoride.conjugate_acid(),
            // CH₃SO₃H. p-Toluenesulfonic acid has no row.
            LeavingGroupKind::Sulfonate => return BaseClass::Sulfonate.conjugate_acid(),
            LeavingGroupKind::Water => return BaseClass::Water.conjugate_acid(),
            LeavingGroupKind::Alcohol => return BaseClass::Alcohol.conjugate_acid(),
            LeavingGroupKind::Ether => return BaseClass::Ether.conjugate_acid(),
            LeavingGroupKind::Sulfide => return BaseClass::Sulfide.conjugate_acid(),
            LeavingGroupKind::Amine => return BaseClass::Amine.conjugate_acid(),
            // CF₃SO₃H [Evans].
            LeavingGroupKind::Triflate => -14.0,
            // The first pKa of H₂SO₄ [Evans], for ROSO₃H.
            LeavingGroupKind::Sulfate => -3.0,
            // The first pKa of H₃PO₄ [Evans], for (RO)₂PO₂H.
            LeavingGroupKind::Phosphate => 2.12,
        };
        Pka::new(value).expect("the table has finite values")
    }

    /// Returns a short name for the kind, for example `chloride`.
    pub const fn name(self) -> &'static str {
        match self {
            LeavingGroupKind::Iodide => "iodide",
            LeavingGroupKind::Bromide => "bromide",
            LeavingGroupKind::Chloride => "chloride",
            LeavingGroupKind::Fluoride => "fluoride",
            LeavingGroupKind::Triflate => "triflate",
            LeavingGroupKind::Sulfonate => "sulfonate",
            LeavingGroupKind::Sulfate => "sulfate",
            LeavingGroupKind::Phosphate => "phosphate",
            LeavingGroupKind::Water => "water",
            LeavingGroupKind::Alcohol => "alcohol",
            LeavingGroupKind::Ether => "ether",
            LeavingGroupKind::Sulfide => "sulfide",
            LeavingGroupKind::Amine => "amine",
        }
    }
}

/// Whether a group leaves as the molecule is written, or only after it
/// gains a hydrogen.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Activation {
    /// The group leaves as written: a halide, a sulfonate, an oxonium ion.
    AsWritten,
    /// The group leaves only after it gains a hydrogen: the OH of an
    /// alcohol, the OR of an ether, the NR₂ of an amine. An acid supplies
    /// the hydrogen.
    AfterProtonation,
}

impl Activation {
    /// Returns the name of the activation, for example `after protonation`.
    pub const fn name(self) -> &'static str {
        match self {
            Activation::AsWritten => "as written",
            Activation::AfterProtonation => "after protonation",
        }
    }
}

/// A carbon next to the carbon of a [`LeavingGroup`] that has at least one
/// hydrogen.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct BetaCarbon {
    pub atom: AtomId,
    /// The number of hydrogens on the carbon.
    pub hydrogens: NonZeroU8,
    /// The substitution of the C=C that an elimination forms between this
    /// carbon and the carbon of the leaving group. The geometry of the
    /// product is not known, so one substituent on each carbon is
    /// [`Vicinal`](AlkeneSubstitution::Vicinal), except in a ring of 7 atoms
    /// or fewer, where it is [`Cis`](AlkeneSubstitution::Cis).
    pub alkene: AlkeneSubstitution,
    /// Whether a hydrogen of this carbon can be anti-periplanar to the
    /// leaving group, as an E2 elimination needs.
    pub anti_hydrogen: AntiHydrogen,
}

/// Whether a β hydrogen can be anti-periplanar to the leaving group. See
/// [`leaving_groups`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum AntiHydrogen {
    /// A hydrogen can be anti-periplanar to the leaving group.
    Present,
    /// No hydrogen can be anti-periplanar to the leaving group.
    Absent,
    /// The stereo of the two carbons is not stated, so the answer is not
    /// known.
    Unknown,
}

impl AntiHydrogen {
    /// Returns the name of the value, for example `unknown`.
    pub const fn name(self) -> &'static str {
        match self {
            AntiHydrogen::Present => "present",
            AntiHydrogen::Absent => "absent",
            AntiHydrogen::Unknown => "unknown",
        }
    }
}

/// Returns the groups of the molecule of `reactant` that can leave from a
/// saturated carbon, in order of the carbon and then of the bond.
///
/// A [`LeavingGroup`] covers only a saturated carbon ([`Carbon::Saturated`])
/// with no charge. A group that leaves from the carbon of a C=O (an acyl
/// halide, an anhydride) or from an aromatic carbon is not a
/// `LeavingGroup`. These are the [`SiteKind`](crate::SiteKind)s
/// [`Carbonyl`](crate::SiteKind::Carbonyl) and
/// [`ElectronPoorArene`](crate::SiteKind::ElectronPoorArene) of
/// [`reactive_sites`](crate::reactive_sites).
///
/// # The groups
///
/// These groups leave as written ([`Activation::AsWritten`]): a halogen
/// with one bond, except a fluorine on a carbon with two or more
/// fluorines (CF₂, CF₃), the oxygen of a sulfonate, a sulfate or a
/// phosphate, an oxonium ion, a sulfonium ion with three carbon neighbours,
/// and an ammonium ion with only carbon neighbours (R₄N⁺, R₃NH⁺, RNH₃⁺). A
/// sulfoxide and an amine oxide are not leaving groups. These groups
/// leave only after they gain a hydrogen
/// ([`Activation::AfterProtonation`]): the OH of an alcohol, the oxygen of
/// an ether whose other neighbour is a saturated or aromatic carbon, and
/// the nitrogen of an amine whose other neighbours are saturated or
/// aromatic carbons. The oxygen of an ester, the nitrogen of an amide and
/// a nitrogen in an aromatic ring are not leaving groups.
///
/// An alkyl diazonium ion is not a `LeavingGroup`, because no table gives a
/// pKa for the conjugate acid of N₂. `reactive_sites` still scores its
/// carbon.
///
/// # The β carbons
///
/// A β carbon is a saturated carbon next to the carbon of the group, with
/// at least one hydrogen. Elimination towards a carbon that is not
/// saturated would make an allene or an aryne, and is not included.
///
/// `anti_hydrogen` is [`Present`](AntiHydrogen::Present) if the bond
/// between the two carbons is not in a ring, or if the β carbon has two
/// or more hydrogens. Otherwise the smallest ring that contains the bond
/// decides. In a ring of more than 9 atoms, the bond can turn far enough,
/// and the value is [`Present`](AntiHydrogen::Present). In a smaller ring,
/// the hydrogen can be anti-periplanar to the leaving group only if the two
/// are trans on that ring. The stated stereo of the two carbons gives cis
/// or trans. The value is [`Unknown`](AntiHydrogen::Unknown) if
/// the stereo of either carbon is not stated, or if the leaving group is
/// in that ring.
///
/// ```
/// use mm_react::{Activation, LeavingGroupKind, Reactant, leaving_groups};
///
/// // Ethanol. The OH leaves as water after it gains a hydrogen.
/// let mol = mm_parse::smiles::molecule("CCO").unwrap();
/// let found = leaving_groups(&Reactant::new(&mol));
/// assert_eq!(found.len(), 1);
/// assert_eq!(found[0].kind, LeavingGroupKind::Water);
/// assert_eq!(found[0].activation, Activation::AfterProtonation);
/// assert_eq!(found[0].beta.len(), 1);
/// ```
pub fn leaving_groups(reactant: &Reactant) -> Vec<LeavingGroup> {
    let mol = reactant.molecule();
    let carbons = carbons(reactant);
    let is_saturated = |atom: AtomRef<'_>| matches!(carbons[atom.id()], Some(Carbon::Saturated(_)));
    // An aromatic carbon or a saturated carbon. An ether or an amine with
    // such neighbours is a leaving group after it gains a hydrogen.
    let is_plain = |atom: AtomRef<'_>| {
        matches!(
            carbons[atom.id()],
            Some(Carbon::Saturated(_) | Carbon::Aryl)
        )
    };
    mol.atoms()
        .filter(|&atom| {
            is_saturated(atom)
                && atom.charge == 0
                && atom.hybridisation() == Some(Hybridisation::Sp3)
        })
        .flat_map(|carbon| {
            carbon.bonds().filter_map(move |(bond, group)| {
                let (kind, activation) = classify(group, carbon, is_plain)?;
                Some(LeavingGroup {
                    bond: bond.id(),
                    carbon: carbon.id(),
                    atom: group.id(),
                    kind,
                    activation,
                    conjugate_acid: kind.conjugate_acid(),
                    beta: {
                        // The neighbours come in the order of the bonds. Sort
                        // the β carbons into the order of the atoms.
                        let mut beta: Vec<BetaCarbon> = carbon
                            .neighbours()
                            .filter(|&to| to != group && is_saturated(to))
                            .filter_map(|beta| beta_carbon(carbon, beta, group))
                            .collect();
                        beta.sort_by_key(|beta| beta.atom);
                        beta
                    },
                })
            })
        })
        .collect()
}

/// Returns the kind and the activation of `group` as a leaving group from
/// `carbon`, or `None` if it is not a leaving group. `is_plain` tests the
/// other neighbours of an ether or an amine.
fn classify(
    group: AtomRef<'_>,
    carbon: AtomRef<'_>,
    is_plain: impl Fn(AtomRef<'_>) -> bool,
) -> Option<(LeavingGroupKind, Activation)> {
    use Activation::{AfterProtonation, AsWritten};
    let others = || group.heavy_neighbours().filter(move |to| *to != carbon);
    let halide = group.degree() == 1;
    Some(match group.element() {
        Some(Element::Iodine) if halide => (LeavingGroupKind::Iodide, AsWritten),
        Some(Element::Bromine) if halide => (LeavingGroupKind::Bromide, AsWritten),
        Some(Element::Chlorine) if halide => (LeavingGroupKind::Chloride, AsWritten),
        // A fluorine of a CF₂ or CF₃ group does not leave. Each extra
        // fluorine makes the C–F bonds shorter and stronger.
        Some(Element::Fluorine) if halide && fluorines(carbon) == 1 => {
            (LeavingGroupKind::Fluoride, AsWritten)
        }
        Some(Element::Oxygen) if group.charge > 0 => {
            let kind = match group.hydrogen_count() {
                0 => LeavingGroupKind::Ether,
                1 => LeavingGroupKind::Alcohol,
                _ => LeavingGroupKind::Water,
            };
            (kind, AsWritten)
        }
        Some(Element::Oxygen) => {
            if let Some(sulfur) = others().find(|to| to.is(Element::Sulfur) && oxo_count(*to) >= 2)
            {
                (sulfonyl_kind(sulfur, group), AsWritten)
            } else if others().any(|to| to.is(Element::Phosphorus) && has_oxo(to)) {
                (LeavingGroupKind::Phosphate, AsWritten)
            } else if group.charge < 0 {
                return None;
            } else {
                let rest: Vec<AtomRef<'_>> = others().collect();
                match (rest.as_slice(), group.hydrogen_count()) {
                    ([], 1) => (LeavingGroupKind::Water, AfterProtonation),
                    ([other], 0) if is_plain(*other) => {
                        (LeavingGroupKind::Alcohol, AfterProtonation)
                    }
                    _ => return None,
                }
            }
        }
        // A sulfonium ion has three carbon neighbours. A sulfoxide written
        // as S⁺–O⁻ is not a sulfonium ion.
        Some(Element::Sulfur)
            if group.charge > 0
                && group.degree() == 3
                && group.neighbours().all(|to| to.is(Element::Carbon)) =>
        {
            (LeavingGroupKind::Sulfide, AsWritten)
        }
        // An ammonium ion with only carbon neighbours: a tetraalkylammonium
        // ion, or an amine with a hydrogen on its nitrogen. An amine oxide
        // is not an ammonium ion.
        Some(Element::Nitrogen)
            if group.charge > 0
                && group.heavy_neighbours().count() + group.hydrogen_count() == 4
                && group.heavy_neighbours().all(|to| to.is(Element::Carbon)) =>
        {
            (LeavingGroupKind::Amine, AsWritten)
        }
        // A nitrogen in an aromatic ring, as in an N-alkyl imidazole or a
        // nucleoside, is not an amine. Its bonds are single in some Kekulé
        // forms, so test the ring.
        Some(Element::Nitrogen)
            if group.charge == 0
                && !group.in_aromatic_ring(Aromaticity::default())
                && group
                    .bonds()
                    .all(|(bond, _)| bond.order() == BondOrder::Single)
                && others().all(&is_plain) =>
        {
            (LeavingGroupKind::Amine, AfterProtonation)
        }
        _ => return None,
    })
}

/// Returns the number of fluorine neighbours of `carbon`.
fn fluorines(carbon: AtomRef<'_>) -> usize {
    carbon
        .neighbours()
        .filter(|to| to.is(Element::Fluorine))
        .count()
}

/// Returns the kind of the sulfonyl oxygen `oxygen` of `sulfur`: a
/// triflate, a sulfate or another sulfonate.
fn sulfonyl_kind(sulfur: AtomRef<'_>, oxygen: AtomRef<'_>) -> LeavingGroupKind {
    let trifluoromethyl = sulfur.neighbours().any(|to| {
        to.is(Element::Carbon) && to.neighbours().filter(|f| f.is(Element::Fluorine)).count() == 3
    });
    // A second oxygen with a single bond, which is not an oxo group written
    // as S⁺–O⁻.
    let sulfate = sulfur.bonds().any(|(bond, to)| {
        to != oxygen
            && to.is(Element::Oxygen)
            && bond.order() == BondOrder::Single
            && !(to.charge < 0 && sulfur.charge > 0)
    });
    match () {
        () if trifluoromethyl => LeavingGroupKind::Triflate,
        () if sulfate => LeavingGroupKind::Sulfate,
        () => LeavingGroupKind::Sulfonate,
    }
}

/// Returns `beta` as a β carbon of the group `group` on `carbon`, or `None`
/// if it has no hydrogen.
fn beta_carbon(carbon: AtomRef<'_>, beta: AtomRef<'_>, group: AtomRef<'_>) -> Option<BetaCarbon> {
    let hydrogens = NonZeroU8::new(u8::try_from(beta.hydrogen_count()).ok()?)?;
    let bond = carbon
        .molecule()
        .bond_between(carbon.id(), beta.id())
        .expect("beta is a neighbour of carbon");
    let on_carbon = substituents(carbon, beta).filter(|&to| to != group).count();
    let on_beta = substituents(beta, carbon).count();
    // The product has no stated geometry. In a small ring it is cis.
    let geometry = in_small_ring(bond).then_some(Geometry::Cis);
    Some(BetaCarbon {
        atom: beta.id(),
        hydrogens,
        alkene: AlkeneSubstitution::from_counts(on_carbon, on_beta, geometry),
        anti_hydrogen: anti_hydrogen(carbon, beta, group, hydrogens),
    })
}

/// Returns whether a hydrogen of `beta` can be anti-periplanar to `group`
/// on `carbon`.
fn anti_hydrogen<'m>(
    carbon: AtomRef<'m>,
    beta: AtomRef<'m>,
    group: AtomRef<'m>,
    hydrogens: NonZeroU8,
) -> AntiHydrogen {
    let mol = carbon.molecule();
    let bond = mol
        .bond_between(carbon.id(), beta.id())
        .expect("beta is a neighbour of carbon");
    // The rings are smallest first.
    let Some(ring) = bond.rings().next() else {
        return AntiHydrogen::Present;
    };
    if hydrogens.get() > 1 || ring.len() > LARGEST_RIGID_RING {
        return AntiHydrogen::Present;
    }
    if ring.contains(group.id()) {
        return AntiHydrogen::Unknown;
    }
    // The neighbour of `atom` in the ring that is not `other`.
    let in_ring = |atom: AtomRef<'m>, other: AtomRef<'m>| {
        atom.neighbours().find(|&to| {
            to != other
                && mol
                    .bond_between(atom.id(), to.id())
                    .is_some_and(|bond| ring.bonds().contains(&bond.id()))
        })
    };
    let hydrogen = if beta.hydrogens == Some(1) {
        Some(Neighbour::Hydrogen)
    } else {
        beta.neighbours()
            .find(|to| to.is(Element::Hydrogen))
            .map(|to| Neighbour::Atom(to.id()))
    };
    // The face of the ring that `substituent` of `atom` is on, as a winding.
    // The ring runs from `previous` to `atom` to `next`. Two substituents of
    // adjacent ring atoms are cis if their windings are the same.
    let face =
        |atom: AtomRef<'_>, substituent: Neighbour, previous: AtomRef<'_>, next: AtomRef<'_>| {
            let centre = atom.stereo()?;
            let named = [
                substituent,
                Neighbour::Atom(previous.id()),
                Neighbour::Atom(next.id()),
            ];
            let fourth = centre
                .neighbours()
                .into_iter()
                .find(|neighbour| !named.contains(neighbour))?;
            centre.winding_of([named[0], named[1], named[2], fourth])
        };
    let windings = (|| {
        let before = in_ring(carbon, beta)?;
        let after = in_ring(beta, carbon)?;
        Some((
            face(carbon, Neighbour::Atom(group.id()), before, beta)?,
            face(beta, hydrogen?, carbon, after)?,
        ))
    })();
    match windings {
        // The leaving group and the hydrogen are cis.
        Some((a, b)) if a == b => AntiHydrogen::Absent,
        Some(_) => AntiHydrogen::Present,
        None => AntiHydrogen::Unknown,
    }
}
