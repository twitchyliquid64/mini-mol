//! Finds the atoms of a molecule that are likely to donate or accept an
//! electron pair: [`reactive_sites`].
//!
//! The sites are found by the rules of introductory organic chemistry. A
//! lone pair or a π bond donates electrons. An empty orbital, the carbon
//! of a C=O, or a carbon with a leaving group accepts them. Each site then
//! gets a score. The score of a site in a π system comes from
//! [Hückel theory](mm_algo::pi_systems): it is the cost to the system of
//! forming the new bond at that atom. This cost measures the stability of
//! the intermediate that a chemist would draw.

use std::collections::BTreeSet;

use mm_algo::{Cost, Gives, PiAtom, PiSystem, PiSystems};
use mm_core::{
    Aromaticity, AtomId, AtomMap, AtomRef, BondOrder, Element, Hybridisation, Molecule, Occupant,
};

use crate::{Activation, LeavingGroupKind, Reactant, leaving_groups};

/// The direction of electron flow at a site.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Role {
    /// Donates an electron pair to form a bond.
    Nucleophile,
    /// Accepts an electron pair.
    Electrophile,
}

impl Role {
    pub const fn name(self) -> &'static str {
        match self {
            Role::Nucleophile => "nucleophile",
            Role::Electrophile => "electrophile",
        }
    }
}

/// The reason that an atom is a nucleophile or an electrophile.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum SiteKind {
    /// A lone pair in a hybrid orbital, available to form a bond: the
    /// nitrogen of an amine or of pyridine, the oxygen of an alcohol or of a
    /// C=O, the sulfur of a thiol, a halide ion.
    LonePair,
    /// A lone pair that is delocalised into a π system, on an atom with no
    /// other lone pair: the nitrogen of aniline or of an amide. The score
    /// decreases as the delocalisation energy of the pair increases.
    ConjugatedLonePair,
    /// A carbon of a π system that is not aromatic and whose formal charges
    /// sum to a negative value, as in an enolate or an allyl anion. Every such
    /// carbon has this kind, whichever atom the input writes the charge on.
    /// Also a lone pair on carbon.
    Carbanion,
    /// A carbon of a C=C or C≡C.
    PiBond,
    /// A carbon of a C=C that has a lone-pair donor on this carbon or on
    /// the other carbon of the bond: an enol, an enol ether, an enamine, an
    /// enolate.
    ActivatedPiBond,
    /// A carbon of an aromatic ring, as a nucleophile.
    AromaticCarbon,
    /// A carbon with a hydrogen, adjacent to a C=O, a C≡N or a nitro group.
    /// It is not a nucleophile itself, but it becomes one when a base
    /// removes the hydrogen.
    AlphaCarbon,
    /// An atom with an empty orbital: a carbocation or a borane. In a π
    /// system whose formal charges sum to a positive value, this is every
    /// carbon that is not aromatic, not bonded to a nitrogen of the system and
    /// not in a C=O, whichever atom the input writes the charge on.
    EmptyOrbital,
    /// The carbon of a C=O.
    Carbonyl,
    /// The carbon of a C=S.
    Thiocarbonyl,
    /// The carbon of a C=N, including that of an iminium ion. In a cationic
    /// π system, every carbon bonded to a nitrogen of the system, as in an
    /// amidinium ion.
    Imine,
    /// The carbon of a C≡N.
    Nitrile,
    /// A carbon that a nucleophile adds to because a group further along
    /// the π system accepts the electrons: the β carbon of an enone, an
    /// acrylamide or a vinyl sulfone.
    ConjugateAcceptor,
    /// A carbon of an electron-poor aromatic ring, as an electrophile: a
    /// carbon adjacent to the nitrogen of a pyridine, or para to a nitro
    /// group. The score is higher if the carbon has a leaving group. Every
    /// aromatic carbon of a cationic π system, as in tropylium.
    ElectronPoorArene,
    /// A carbon with four single bonds, one of them to a leaving group: a
    /// halide, a sulfonate, or an oxygen, sulfur or nitrogen with a positive
    /// charge.
    LeavingGroup,
    /// A carbon of a three-membered ring that contains an oxygen, nitrogen
    /// or sulfur: an epoxide, an aziridine.
    StrainedRing,
    /// The sulfur of a sulfonyl halide.
    Sulfonyl,
    /// A sulfur of a disulfide, which a thiolate attacks.
    Disulfide,
}

impl SiteKind {
    pub const fn role(self) -> Role {
        match self {
            SiteKind::LonePair
            | SiteKind::ConjugatedLonePair
            | SiteKind::Carbanion
            | SiteKind::PiBond
            | SiteKind::ActivatedPiBond
            | SiteKind::AromaticCarbon
            | SiteKind::AlphaCarbon => Role::Nucleophile,
            SiteKind::EmptyOrbital
            | SiteKind::Carbonyl
            | SiteKind::Thiocarbonyl
            | SiteKind::Imine
            | SiteKind::Nitrile
            | SiteKind::ConjugateAcceptor
            | SiteKind::ElectronPoorArene
            | SiteKind::LeavingGroup
            | SiteKind::StrainedRing
            | SiteKind::Sulfonyl
            | SiteKind::Disulfide => Role::Electrophile,
        }
    }

    /// Returns a short name for the reason, for example `conjugate acceptor`.
    pub const fn name(self) -> &'static str {
        match self {
            SiteKind::LonePair => "lone pair",
            SiteKind::ConjugatedLonePair => "conjugated lone pair",
            SiteKind::Carbanion => "carbanion",
            SiteKind::PiBond => "π bond",
            SiteKind::ActivatedPiBond => "π bond with a donor",
            SiteKind::AromaticCarbon => "aromatic carbon",
            SiteKind::AlphaCarbon => "acidic C–H",
            SiteKind::EmptyOrbital => "empty orbital",
            SiteKind::Carbonyl => "carbonyl carbon",
            SiteKind::Thiocarbonyl => "thiocarbonyl carbon",
            SiteKind::Imine => "imine carbon",
            SiteKind::Nitrile => "nitrile carbon",
            SiteKind::ConjugateAcceptor => "conjugate acceptor",
            SiteKind::ElectronPoorArene => "electron-poor aromatic carbon",
            SiteKind::LeavingGroup => "leaving group",
            SiteKind::StrainedRing => "strained ring",
            SiteKind::Sulfonyl => "sulfonyl",
            SiteKind::Disulfide => "disulfide",
        }
    }
}

/// The hardness of a site in the hard and soft acid–base (HSAB) model of
/// Pearson (*J. Am. Chem. Soc.* 1963, **85**, 3533).
///
/// A hard site is small, has a high charge density and is not easily
/// polarised: the oxygen of an alkoxide, the carbon of a C=O. A soft site is
/// large and easily polarised: a thiolate, an iodide ion, the β carbon of an
/// enone. Hard nucleophiles react faster with hard electrophiles, and soft
/// nucleophiles with soft electrophiles.
///
/// The order is from hard to soft.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Hardness {
    Hard,
    Borderline,
    Soft,
}

impl Hardness {
    /// Returns the name of the hardness, for example `borderline`.
    pub const fn name(self) -> &'static str {
        match self {
            Hardness::Hard => "hard",
            Hardness::Borderline => "borderline",
            Hardness::Soft => "soft",
        }
    }

    /// Returns the hardness of a site of `kind` at `atom`, from the element,
    /// the charge and the kind. The classes follow the tables of Pearson.
    fn of(atom: AtomRef<'_>, kind: SiteKind) -> Hardness {
        match kind {
            SiteKind::LonePair | SiteKind::ConjugatedLonePair => match atom.element() {
                Some(Element::Oxygen | Element::Fluorine | Element::Chlorine) => Hardness::Hard,
                // An amine or an amide ion is hard. Pyridine and aniline
                // are borderline.
                Some(Element::Nitrogen)
                    if kind == SiteKind::LonePair
                        && (atom.charge < 0
                            || atom.hybridisation() == Some(Hybridisation::Sp3)) =>
                {
                    Hardness::Hard
                }
                Some(Element::Nitrogen | Element::Bromine) => Hardness::Borderline,
                _ => Hardness::Soft,
            },
            // A carbanion, a π bond and an aromatic ring are soft. The
            // carbon of an enolate is soft, and its oxygen is hard.
            SiteKind::Carbanion
            | SiteKind::PiBond
            | SiteKind::ActivatedPiBond
            | SiteKind::AromaticCarbon
            | SiteKind::AlphaCarbon => Hardness::Soft,
            // A borane with a hydrogen (BH₃) is soft. A boron with a halogen
            // or an oxygen (BF₃) is hard. A carbocation is borderline.
            SiteKind::EmptyOrbital => match atom.element() {
                Some(Element::Boron) if atom.hydrogen_count() > 0 => Hardness::Soft,
                Some(Element::Boron) => Hardness::Hard,
                _ => Hardness::Borderline,
            },
            SiteKind::Carbonyl | SiteKind::Imine | SiteKind::Sulfonyl => Hardness::Hard,
            SiteKind::Nitrile | SiteKind::ElectronPoorArene | SiteKind::StrainedRing => {
                Hardness::Borderline
            }
            // The β carbon of an enone, a carbon of an alkyl halide, the
            // carbon of a C=S and a sulfur of a disulfide are soft.
            SiteKind::ConjugateAcceptor
            | SiteKind::LeavingGroup
            | SiteKind::Thiocarbonyl
            | SiteKind::Disulfide => Hardness::Soft,
        }
    }
}

/// One atom of a molecule that is likely to react as a nucleophile or an
/// electrophile.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReactiveSite {
    pub atom: AtomId,
    pub kind: SiteKind,
    /// The strength of the site, from 0 to 1, relative to sites of the same
    /// [`Role`]. For a nucleophile, a thiolate is near 1, an amine about 0.7
    /// and the oxygen of an ether near 0. For an electrophile, a carbocation
    /// is near 1, the carbon of an aldehyde about 0.4 and the carbon of an
    /// ester near 0.
    pub score: f64,
    /// The hardness of the site in the hard and soft acid–base model.
    pub hardness: Hardness,
}

impl ReactiveSite {
    pub const fn role(&self) -> Role {
        self.kind.role()
    }
}

/// The reactive sites of a molecule, as [`reactive_sites`] returns them.
///
/// The two roles are in separate lists because each has its own score
/// scale. The score of a nucleophile cannot be compared with the score of
/// an electrophile.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ReactiveSites {
    /// The atoms likely to donate an electron pair, in order of atom. An
    /// atom is listed at most once.
    pub nucleophiles: Vec<ReactiveSite>,
    /// The atoms likely to accept an electron pair, in order of atom. An
    /// atom can be in both lists.
    pub electrophiles: Vec<ReactiveSite>,
    /// The atoms of π systems that are too large to score (more than 256
    /// orbitals), in order of atom. Such an atom can still be listed above,
    /// for a lone pair or a leaving group, but its score does not include
    /// its π system. If such an atom is not listed, it can still be a
    /// reactive site.
    pub unscored: Vec<AtomId>,
}

impl ReactiveSites {
    /// Returns the sites of one role.
    pub fn of(&self, role: Role) -> &[ReactiveSite] {
        match role {
            Role::Nucleophile => &self.nucleophiles,
            Role::Electrophile => &self.electrophiles,
        }
    }

    /// Returns the site of `role` with the highest score, or `None` if there
    /// is no such site. If scores tie, returns the first.
    pub fn strongest(&self, role: Role) -> Option<&ReactiveSite> {
        let mut best: Option<&ReactiveSite> = None;
        for site in self.of(role) {
            if best.is_none_or(|best| site.score > best.score) {
                best = Some(site);
            }
        }
        best
    }

    /// Returns `true` if there are no sites of either role.
    pub fn is_empty(&self) -> bool {
        self.nucleophiles.is_empty() && self.electrophiles.is_empty()
    }
}

/// Finds the atoms of the molecule of `reactant` that are likely to react
/// as nucleophiles and as electrophiles.
///
/// The molecule is used as written. An amine is a nucleophile, but the
/// ammonium ion that it becomes in acid is not. Set the charges to match
/// the reaction conditions.
///
/// # The score
///
/// The score is an estimate of Mayr's nucleophilicity and electrophilicity
/// parameters (*Acc. Chem. Res.* 2003, **36**, 66), scaled to the range 0
/// to 1. It ranks the sites of one molecule, and it ranks molecules of the
/// same kind against each other. It is not a reaction rate. On the 100
/// species of the fitting set of the tests, the value that the score
/// estimates differs from N or E by 3.3 units on average. On 63 other
/// species it differs by 3.0 units.
///
/// - A lone pair starts from a value for its element and charge. The
///   value decreases with the delocalisation energy of the pair in an
///   adjacent π system. The nitrogen of an amide therefore scores far
///   below the nitrogen of an amine, and below the oxygen of the same
///   amide. The decrease is half as large for an anion.
/// - A carbon of a π system is scored by its localisation energy: the
///   energy that the system loses when the carbon leaves it to form the
///   new bond. This puts an electrophile on the less substituted carbon of
///   propene, on the 2 and 4 positions of anisole and on the 3 position of
///   indole. It puts a nucleophile on the β carbon of an enone.
/// - A carbon with a leaving group is scored by the group and by the
///   steric hindrance at the carbon.
///
/// # Resonance forms
///
/// The sites, their kinds and their scores do not depend on the resonance
/// form that the input uses for a charged π system. The two forms of an
/// enolate, `[CH2-]C(C)=O` and `C=C(C)[O-]`, give the same sites, and
/// tropylium gives seven carbons with one kind and one score, whichever
/// carbon has the charge.
///
/// - The Hückel parameters of an atom do not depend on its formal charge
///   ([`mm_algo::pi_systems`]).
/// - The kind of a site and each correction for a charge come from the sum
///   of the formal charges of the π system. A carbon of a cationic system
///   gets +20 on the scale of E (+8 if it is aromatic). A carbon of a
///   non-aromatic anionic system gets +20 on the scale of N.
/// - An atom carries the negative charge of an anionic system if it is
///   written with the charge, or if it is a nitrogen, oxygen or sulfur with
///   a π bond in that system. Such an atom gets the value of an anion.
///
/// # Leaving groups
///
/// The [`LeavingGroup`](SiteKind::LeavingGroup) sites are the groups of
/// [`leaving_groups`] that leave as written
/// ([`Activation::AsWritten`]), and the nitrogen of an alkyl diazonium
/// ion. A [`LeavingGroup`](crate::LeavingGroup) covers only a saturated
/// carbon. A group that leaves from the carbon of a C=O is part of the
/// [`Carbonyl`](SiteKind::Carbonyl) site, and a group that leaves from an
/// aromatic carbon is part of the
/// [`ElectronPoorArene`](SiteKind::ElectronPoorArene) site.
///
/// # Limitations
///
/// The score ignores the solvent, the size of the other reactant, and
/// whether that reactant is hard or soft. It also ignores acidic
/// hydrogens (which are a kind of electrophile), metals, and all
/// three-dimensional effects. An atom that is not listed can still react
/// with a sufficiently reactive partner. Each site states its
/// [`Hardness`], but the score does not use it.
/// The crate docs list the known errors.
///
/// ```
/// use mm_react::{Reactant, Role, SiteKind, reactive_sites};
///
/// // Acrylamide, C=C–C(=O)–N. A thiol adds to the β carbon.
/// let acrylamide = mm_parse::smiles::molecule("C=CC(=O)N").unwrap();
/// let sites = reactive_sites(&Reactant::new(&acrylamide));
/// let best = sites.strongest(Role::Electrophile).unwrap();
/// assert_eq!(best.atom.index(), 0);
/// assert_eq!(best.kind, SiteKind::ConjugateAcceptor);
/// // The nucleophiles are the oxygen and the nitrogen.
/// assert_eq!(sites.nucleophiles.len(), 2);
/// ```
pub fn reactive_sites(reactant: &Reactant) -> ReactiveSites {
    let mol = reactant.molecule();
    let mut found = Found {
        nucleophiles: AtomMap::new(mol, None),
        electrophiles: AtomMap::new(mol, None),
    };
    let pi = reactant.pi_systems();
    let leaving = leaving_values(reactant, pi);
    for atom in mol.atoms() {
        lone_pair(atom, pi, &mut found);
        pi_carbon(atom, pi, &mut found);
        pi_acceptor(atom, pi, &mut found);
        saturated(atom, leaving[atom.id()], &mut found);
        alpha_carbon(atom, pi, &mut found);
    }
    share_between_oxygens(mol, &mut found);

    // Converts a value on Mayr's scale to a score.
    let listed = |sites: &AtomMap<Option<(SiteKind, f64)>>, least: f64, span: f64| {
        sites
            .iter()
            .filter_map(|(atom, site)| {
                let (kind, scale) = (*site)?;
                let score = ((scale - least) / span).min(1.0);
                (score >= LEAST).then(|| ReactiveSite {
                    atom,
                    kind,
                    score,
                    hardness: Hardness::of(mol.atom(atom), kind),
                })
            })
            .collect()
    };
    let too_large = |atom: AtomId| {
        pi.of(atom).any(|(_, part)| {
            [
                part.electrophile_cost(),
                part.nucleophile_cost(),
                part.pair_delocalisation(),
            ]
            .contains(&Cost::TooLarge)
        })
    };
    ReactiveSites {
        nucleophiles: listed(&found.nucleophiles, -8.0, 30.0),
        electrophiles: listed(&found.electrophiles, -32.0, 40.0),
        unscored: mol
            .atoms()
            .map(|atom| atom.id())
            .filter(|&id| too_large(id))
            .collect(),
    }
}

/// The lowest score that is listed.
const LEAST: f64 = 0.05;

/// The penalty on a lone pair per unit of the square of its
/// delocalisation energy in a π system.
const HELD: f64 = 25.0;

/// The penalty of [`HELD`] for an atom that carries a negative charge
/// ([`carries_anion`]). It is half of [`HELD`], because the charge makes
/// the pair a strong donor even when it is delocalised.
const HELD_ANION: f64 = 12.5;

/// The value on Mayr's scale that a carbon of a non-aromatic anionic π
/// system gains, because its π energy does not include the negative charge.
/// It is the same as the correction for a cation on the scale of E.
const CARBANION: f64 = 20.0;

/// The sites found so far, each with its value on Mayr's scale: N for a
/// nucleophile and E for an electrophile.
struct Found {
    nucleophiles: AtomMap<Option<(SiteKind, f64)>>,
    electrophiles: AtomMap<Option<(SiteKind, f64)>>,
}

impl Found {
    /// Keeps the site if it is the best so far for its atom and role.
    fn add(&mut self, atom: AtomRef<'_>, kind: SiteKind, scale: f64) {
        let slot = match kind.role() {
            Role::Nucleophile => &mut self.nucleophiles[atom.id()],
            Role::Electrophile => &mut self.electrophiles[atom.id()],
        };
        if slot.is_none_or(|(_, best)| scale > best) {
            *slot = Some((kind, scale));
        }
    }
}

/// Returns the lowest cost of donating a pair at `atom`, from a π bond or
/// from a lone pair delocalised into a π system, together with the
/// [`PiAtom`] that has that cost.
fn giving(pi: &PiSystems, atom: AtomRef<'_>) -> Option<(PiAtom, f64)> {
    pi.of(atom.id())
        .filter_map(|(_, part)| {
            let cost = match part.gives {
                Gives::Pair { delocalisation } => delocalisation,
                Gives::Nothing { .. } | Gives::One { .. } => part.electrophile_cost(),
            };
            Some((*part, cost.energy()?))
        })
        .min_by(|(_, a), (_, b)| a.total_cmp(b))
}

/// Returns the lowest cost of accepting a pair at `atom`, together with
/// the [`PiAtom`] that has that cost and its system.
fn taking<'a>(pi: &'a PiSystems, atom: AtomRef<'_>) -> Option<(&'a PiSystem, PiAtom, f64)> {
    pi.of(atom.id())
        .filter_map(|(system, part)| Some((system, *part, part.nucleophile_cost().energy()?)))
        .min_by(|(.., a), (.., b)| a.total_cmp(b))
}

/// Returns `true` if the atom contributes a lone pair to a π system.
fn gives_pair(pi: &PiSystems, atom: AtomRef<'_>) -> bool {
    pi.of(atom.id())
        .any(|(_, part)| matches!(part.gives, Gives::Pair { .. }))
}

/// Returns the sum of the formal charges of the atoms of `system`. The sum
/// is the same in every resonance form of the system.
fn net_charge(system: &PiSystem, mol: &Molecule) -> i32 {
    system
        .atoms
        .iter()
        .map(|part| i32::from(mol.atom(part.atom).charge))
        .sum()
}

/// Returns `true` if the formal charges of the atoms of `system` sum to a
/// positive value.
fn is_cation(system: &PiSystem, mol: &Molecule) -> bool {
    net_charge(system, mol) > 0
}

/// Returns `true` if `atom` is in a π system whose formal charges sum to a
/// negative value.
fn in_anion(pi: &PiSystems, atom: AtomRef<'_>) -> bool {
    pi.of(atom.id())
        .any(|(system, _)| net_charge(system, atom.molecule()) < 0)
}

/// Returns `true` if `atom` gives a lone pair to a π system whose formal
/// charges sum to a positive value. One resonance form puts the positive
/// charge on the atom, as on the nitrogen of an iminium ion.
fn gives_pair_to_cation(pi: &PiSystems, atom: AtomRef<'_>) -> bool {
    pi.of(atom.id()).any(|(system, part)| {
        matches!(part.gives, Gives::Pair { .. }) && is_cation(system, atom.molecule())
    })
}

/// Returns `true` if `atom` carries a negative charge in one resonance form
/// of the molecule:
///
/// - an atom written with a negative charge;
/// - a nitrogen, oxygen or sulfur with a π bond in an anionic π system, such
///   as the oxygen of an enolate written as `[CH2-]C(C)=O`;
/// - the sulfur of a sulfite or a sulfinate, whose terminal O⁻ can move its
///   charge to the sulfur;
/// - the terminal sulfur of a thiosulfate written with S=S.
fn carries_anion(pi: &PiSystems, atom: AtomRef<'_>) -> bool {
    let has_oxo_anion = |centre: AtomRef<'_>| {
        has_oxo(centre)
            && centre.charge <= 0
            && centre
                .neighbours()
                .any(|o| is(o, Element::Oxygen) && o.degree() == 1 && o.charge < 0)
    };
    let pi_bonded = atom
        .bonds()
        .any(|(bond, _)| bond.order() != BondOrder::Single);
    atom.charge < 0
        || (atom.charge == 0
            && matches!(
                atom.element(),
                Some(Element::Nitrogen | Element::Oxygen | Element::Sulfur)
            )
            && pi_bonded
            && in_anion(pi, atom))
        || has_oxo_anion(atom)
        || (matches!(atom.element(), Some(Element::Sulfur | Element::Selenium))
            && atom.degree() == 1
            && atom
                .bonds()
                .any(|(bond, to)| bond.order() == BondOrder::Double && has_oxo_anion(to)))
}

fn is(atom: AtomRef<'_>, element: Element) -> bool {
    atom.is(element)
}

/// Returns `true` for a sulfur or phosphorus with a terminal oxygen,
/// written with a double bond or as S⁺–O⁻.
pub(crate) fn has_oxo(atom: AtomRef<'_>) -> bool {
    oxo_count(atom) > 0
}

/// Returns the number of terminal oxygens of a sulfur or phosphorus, as
/// [`has_oxo`] defines them.
pub(crate) fn oxo_count(atom: AtomRef<'_>) -> usize {
    if !matches!(atom.element(), Some(Element::Sulfur | Element::Phosphorus)) {
        return 0;
    }
    atom.bonds()
        .filter(|(bond, to)| {
            is(*to, Element::Oxygen)
                && to.degree() == 1
                && (bond.order() == BondOrder::Double || (to.charge < 0 && atom.charge > 0))
        })
        .count()
}

fn is_halogen(atom: AtomRef<'_>) -> bool {
    matches!(
        atom.element(),
        Some(Element::Fluorine | Element::Chlorine | Element::Bromine | Element::Iodine)
    )
}

/// The value on Mayr's scale of the carbon of the cyanide ion.
const CYANIDE: f64 = 16.3;

/// Returns `true` if `atom` is the carbon of the cyanide ion: a carbon
/// with a negative charge and one neighbour, a neutral nitrogen with a
/// triple bond to it. The carbon of an isocyanide has a positive nitrogen
/// and is not matched.
fn is_cyanide_carbon(atom: AtomRef<'_>) -> bool {
    is(atom, Element::Carbon)
        && atom.charge < 0
        && atom.degree() == 1
        && atom.bonds().all(|(bond, to)| {
            bond.order() == BondOrder::Triple && is(to, Element::Nitrogen) && to.charge == 0
        })
}

/// Adds `atom` as a nucleophile if it has a lone pair.
fn lone_pair(atom: AtomRef<'_>, pi: &PiSystems, found: &mut Found) {
    let Some(orbitals) = atom.valence_orbitals() else {
        return;
    };
    if orbitals.count(Occupant::LonePair) == 0 || atom.charge > 0 || gives_pair_to_cation(pi, atom)
    {
        return;
    }
    let free = orbitals.hybrids().contains(&Occupant::LonePair);
    let anion = carries_anion(pi, atom);
    let around: Vec<AtomRef<'_>> = atom.heavy_neighbours().collect();
    // A lone pair on an atom bonded to a cation is part of a
    // charge-separated bond, as in a nitro group or a sulfoxide.
    let beside_cation = around.iter().any(|to| to.charge > 0);
    let on_oxo = around.iter().any(|to| has_oxo(*to));
    // The oxygen of an S=O or a P=O is not a nucleophile.
    let oxo = is(atom, Element::Oxygen) && around.len() == 1 && on_oxo && !anion;
    // The oxygens of a nitro group are not nucleophiles.
    let nitro = is(atom, Element::Oxygen)
        && around.iter().any(|to| {
            is(*to, Element::Nitrogen)
                && to
                    .neighbours()
                    .filter(|o| is(*o, Element::Oxygen) && o.degree() == 1)
                    .count()
                    > 1
        });
    // A neutral sulfur with two oxo groups, as in SO₂, is an electrophile.
    let dioxo = matches!(atom.element(), Some(Element::Sulfur | Element::Selenium))
        && oxo_count(atom) >= 2
        && !anion;
    if oxo || nitro || dioxo {
        return;
    }
    // The carbon of the cyanide ion. Its pair is in a hybrid orbital, in
    // line with the triple bond, so the π system does not hold it. The
    // value is Mayr's N of the cyanide ion in acetonitrile, 16.27 (Tishkov
    // and Mayr, *Angew. Chem. Int. Ed.* 2005, **44**, 142). The score of the
    // π system does not list this carbon, because the carbon of a C≡N
    // accepts a pair more easily than it gives one.
    if is_cyanide_carbon(atom) {
        found.add(atom, SiteKind::Carbanion, CYANIDE);
        return;
    }
    let (kind, mut scale) = match atom.element() {
        Some(Element::Carbon) => (SiteKind::Carbanion, 30.0),
        Some(Element::Nitrogen) if anion => (SiteKind::LonePair, 20.0),
        Some(Element::Nitrogen) => match orbitals.hybridisation() {
            Hybridisation::Sp => (SiteKind::LonePair, 1.0),
            Hybridisation::Sp2 if free => (SiteKind::LonePair, pyridine(atom)),
            Hybridisation::Sp3 if free && around.iter().all(|to| is(*to, Element::Carbon)) => {
                (SiteKind::LonePair, amine(atom))
            }
            _ => (SiteKind::LonePair, 14.0),
        },
        Some(Element::Phosphorus) => (SiteKind::LonePair, phosphorus(atom)),
        // An N-oxide.
        Some(Element::Oxygen) if anion && beside_cation => (SiteKind::LonePair, 8.0),
        Some(Element::Oxygen) if anion => (SiteKind::LonePair, 17.0),
        // The oxygen of a C=O. It is more nucleophilic when the carbon has
        // a donor, as in an amide.
        Some(Element::Oxygen) if around.len() == 1 && atom.hydrogen_count() == 0 => {
            let cost = pi.electrophile_cost(atom.id()).energy().unwrap_or(1.1);
            (SiteKind::LonePair, 2.0 + 12.0 * (1.1 - cost))
        }
        Some(Element::Oxygen) if atom.hydrogen_count() > 0 => (SiteKind::LonePair, 6.0),
        Some(Element::Oxygen) => (SiteKind::LonePair, 4.0),
        Some(Element::Sulfur | Element::Selenium) if anion => (SiteKind::LonePair, 22.0),
        Some(Element::Sulfur | Element::Selenium) => {
            let double = atom
                .bonds()
                .any(|(bond, _)| bond.order() != BondOrder::Single);
            let disulfide = around
                .iter()
                .any(|to| matches!(to.element(), Some(Element::Sulfur | Element::Selenium)));
            let scale = match () {
                // A thioamide or a thiourea.
                () if double => 12.0,
                () if disulfide => 5.0,
                () if atom.hydrogen_count() > 0 => 9.0,
                () => 11.0,
            };
            (SiteKind::LonePair, scale)
        }
        // A halide ion. A halogen on carbon holds its pairs too tightly.
        Some(Element::Iodine) if atom.degree() == 0 => (SiteKind::LonePair, 14.0),
        Some(Element::Bromine) if atom.degree() == 0 => (SiteKind::LonePair, 12.0),
        Some(Element::Chlorine) if atom.degree() == 0 => (SiteKind::LonePair, 10.0),
        Some(Element::Fluorine) if atom.degree() == 0 => (SiteKind::LonePair, 5.0),
        _ => return,
    };
    // The terminal atom of an isocyanate or an isothiocyanate holds its
    // pair in line with the next double bond.
    let cumulated = !is(atom, Element::Oxygen)
        && atom.bonds().any(|(bond, to)| {
            bond.order() == BondOrder::Double && to.hybridisation() == Some(Hybridisation::Sp)
        });
    if cumulated {
        scale -= 8.0;
    }
    // A carbon that gives its pair to a π system gets its score as part of
    // that system.
    if is(atom, Element::Carbon) && gives_pair(pi, atom) {
        return;
    }
    let kind = if free || kind != SiteKind::LonePair {
        kind
    } else {
        SiteKind::ConjugatedLonePair
    };
    // The delocalisation of the pair. An atom that carries the charge of an
    // anionic π system in another resonance form has the same value as its
    // electrophile cost ([`Gives::Pair`]). An anion in an aromatic ring with
    // a lone pair in a hybrid orbital reacts with that pair, which is at
    // right angles to the π system, as in the imidazolide ion.
    let orthogonal = free && anion && atom.in_aromatic_ring(Aromaticity::default());
    let gained = if orthogonal {
        None
    } else if gives_pair(pi, atom) {
        pi.pair_delocalisation(atom.id()).energy()
    } else if anion && in_anion(pi, atom) {
        pi.electrophile_cost(atom.id()).energy()
    } else {
        None
    };
    if let Some(gained) = gained {
        scale -= if anion { HELD_ANION } else { HELD } * gained * gained;
    }
    // The nitrogen of a sulfonamide, or the oxygen of a sulfonate or a
    // phosphate.
    if on_oxo {
        let sulfur = around.iter().any(|to| is(*to, Element::Sulfur));
        scale -= if sulfur { 12.0 } else { 7.0 };
    }
    found.add(atom, kind, scale);
}

/// Returns the value on Mayr's scale of the lone pair of an amine
/// nitrogen whose heavy neighbours are all carbon.
///
/// - Each of the first two carbons raises the value: ammonia 9.5, a
///   primary amine 13.5, a secondary amine 17. A third carbon adds
///   nothing, because it hinders the approach of the electrophile.
/// - A nitrogen in a ring holds its substituents back: +1 in one ring, as
///   in piperidine, and +3.5 in two or more rings, as in quinuclidine.
/// - Each nitrogen, oxygen or halogen three bonds away withdraws electrons:
///   −1.5, as for the oxygen of morpholine.
fn amine(atom: AtomRef<'_>) -> f64 {
    let carbons = atom.heavy_neighbours().count();
    let substituted = match carbons {
        0 => 9.5,
        1 => 13.5,
        _ => 17.0,
    };
    let tied_back = match atom.rings().count() {
        0 => 0.0,
        1 => 1.0,
        _ => 3.5,
    };
    let withdrawing = at_distance(atom, 3)
        .into_iter()
        .filter(|to| {
            to.charge == 0
                && (is_halogen(*to)
                    || matches!(to.element(), Some(Element::Nitrogen | Element::Oxygen)))
        })
        .count();
    substituted + tied_back - 1.5 * count_f64(withdrawing)
}

/// Returns the value on Mayr's scale of the lone pair of the nitrogen of a
/// pyridine or of another aromatic or C=N nitrogen with a free pair.
///
/// - The value of pyridine is 12.
/// - Each ring neighbour of the nitrogen with a substituent outside the
///   ring hinders the approach of the electrophile: −1.5, as in
///   2,6-lutidine.
/// - An amino group on a ring carbon two or four bonds away, in position 2
///   or 4, gives its pair to the ring and to the nitrogen: +3, as in
///   4-(dimethylamino)pyridine.
fn pyridine<'m>(atom: AtomRef<'m>) -> f64 {
    let Some(ring) = atom.rings().find(|ring| ring.len() == 6) else {
        return 12.0;
    };
    let outside = |carbon: AtomRef<'m>| {
        carbon
            .heavy_neighbours()
            .filter(|to| !ring.contains(to.id()))
            .collect::<Vec<_>>()
    };
    let ortho: Vec<AtomRef<'m>> = atom
        .heavy_neighbours()
        .filter(|to| ring.contains(to.id()))
        .collect();
    let hindered = ortho
        .iter()
        .filter(|carbon| !outside(**carbon).is_empty())
        .count();
    let para = at_distance(atom, 3)
        .into_iter()
        .filter(|to| ring.contains(to.id()));
    let amino = ortho.iter().copied().chain(para).any(|carbon| {
        outside(carbon).iter().any(|to| {
            is(*to, Element::Nitrogen)
                && to.charge == 0
                && to.heavy_neighbours().all(|n| is(n, Element::Carbon))
        })
    });
    12.0 - 1.5 * count_f64(hindered) + if amino { 3.0 } else { 0.0 }
}

/// Returns the value on Mayr's scale of the lone pair of a phosphorus.
/// The value of a phosphine is 15. Each oxygen on the phosphorus withdraws
/// electrons: −3, so that a phosphite is 6.
fn phosphorus(atom: AtomRef<'_>) -> f64 {
    let oxygens = atom
        .heavy_neighbours()
        .filter(|to| is(*to, Element::Oxygen))
        .count();
    15.0 - 3.0 * count_f64(oxygens)
}

/// Returns the atoms whose shortest path from `atom` has `distance` bonds.
fn at_distance(atom: AtomRef<'_>, distance: usize) -> Vec<AtomRef<'_>> {
    let mol = atom.molecule();
    let start = (BTreeSet::from([atom.id()]), BTreeSet::from([atom.id()]));
    let (_, shell) = (0..distance).fold(start, |(seen, shell), _| {
        let next: BTreeSet<AtomId> = shell
            .iter()
            .flat_map(|&id| mol.atom(id).heavy_neighbours().map(|to| to.id()))
            .filter(|id| !seen.contains(id))
            .collect();
        (seen.union(&next).copied().collect(), next)
    });
    shell.into_iter().map(|id| mol.atom(id)).collect()
}

/// Converts a small count to `f64`.
fn count_f64(count: usize) -> f64 {
    f64::from(u32::try_from(count).expect("a count of atoms fits in u32"))
}

/// Adds `atom` if it is a carbon that donates electrons from a π system.
fn pi_carbon(atom: AtomRef<'_>, pi: &PiSystems, found: &mut Found) {
    if !is(atom, Element::Carbon) {
        return;
    }
    let Some((part, cost)) = giving(pi, atom) else {
        return;
    };
    let anion = in_anion(pi, atom);
    // Skip the carbon if it accepts a pair more easily than it gives one. A
    // carbon of an anionic system does not accept a pair.
    if !anion
        && part
            .nucleophile_cost()
            .energy()
            .is_some_and(|taking| taking + 0.1 < cost)
    {
        return;
    }
    let aromatic = atom.in_aromatic_ring(Aromaticity::default());
    // Whether a lone pair pushes electrons into the bond, from a neighbour
    // of this carbon or of the other end.
    let pushed = |carbon: AtomRef<'_>| {
        carbon
            .neighbours()
            .any(|to| !is(to, Element::Carbon) && gives_pair(pi, to))
    };
    let donor = pushed(atom)
        || atom
            .bonds()
            .any(|(bond, to)| bond.order() != BondOrder::Single && pushed(to));
    // The kind does not depend on the resonance form: every carbon of a
    // non-aromatic anionic system is a carbanion.
    let kind = match () {
        () if aromatic => SiteKind::AromaticCarbon,
        () if anion => SiteKind::Carbanion,
        () if donor => SiteKind::ActivatedPiBond,
        () => SiteKind::PiBond,
    };
    // The model makes aromatic carbons too unreactive compared with chain
    // carbons, and triple-bond carbons too reactive. Correct for this.
    let cost = cost
        + match atom.hybridisation() {
            _ if aromatic => -0.5,
            Some(Hybridisation::Sp) => 0.15,
            _ => 0.0,
        };
    let charged = if kind == SiteKind::Carbanion {
        CARBANION
    } else {
        0.0
    };
    found.add(atom, kind, 22.0 * (1.72 - cost) + charged);
}

/// Adds `atom` if it is a carbon or boron that accepts electrons into a
/// π system or an empty orbital.
fn pi_acceptor(atom: AtomRef<'_>, pi: &PiSystems, found: &mut Found) {
    if !matches!(atom.element(), Some(Element::Carbon | Element::Boron)) {
        return;
    }
    // An anion does not accept a pair.
    if in_anion(pi, atom) {
        return;
    }
    let Some((system, part, cost)) = taking(pi, atom) else {
        return;
    };
    let aromatic = atom.in_aromatic_ring(Aromaticity::default());
    let cation = is_cation(system, atom.molecule());
    // A system with acceptors at both ends, as in a maleimide or a
    // quinone, has a lower LUMO than its addition cost shows.
    let low = system.lumo.map_or(0.0, |lumo| (lumo + 0.3).max(0.0));
    // The atoms that it has a π bond to.
    let partners: Vec<(BondOrder, AtomRef<'_>)> = atom
        .bonds()
        .filter(|(bond, _)| bond.order() != BondOrder::Single)
        .map(|(bond, to)| (bond.order(), to))
        .collect();
    let to = |element| partners.iter().any(|(_, to)| is(*to, element));
    // In a cationic system, the kind does not depend on the atom that the
    // input writes the charge on. A carbon bonded to a nitrogen of the
    // system is an imine carbon, as in an iminium or an amidinium ion. A
    // carbon of an aromatic ring is an electron-poor aromatic carbon, as in
    // tropylium. Any other carbon that has no C=O is an empty orbital.
    let in_system = |other: AtomRef<'_>| system.atoms.iter().any(|part| part.atom == other.id());
    let to_neutral_oxygen = partners
        .iter()
        .any(|(_, to)| is(*to, Element::Oxygen) && to.charge == 0);
    let kind = match () {
        () if cation && aromatic => SiteKind::ElectronPoorArene,
        () if cation
            && atom
                .neighbours()
                .any(|to| is(to, Element::Nitrogen) && in_system(to)) =>
        {
            SiteKind::Imine
        }
        () if cation && !to_neutral_oxygen => SiteKind::EmptyOrbital,
        () if matches!(part.gives, Gives::Nothing { .. }) => SiteKind::EmptyOrbital,
        () if aromatic => SiteKind::ElectronPoorArene,
        () if to(Element::Oxygen) => SiteKind::Carbonyl,
        () if partners
            .iter()
            .any(|(order, to)| *order == BondOrder::Triple && is(*to, Element::Nitrogen)) =>
        {
            SiteKind::Nitrile
        }
        () if to(Element::Nitrogen) => SiteKind::Imine,
        () if to(Element::Sulfur) => SiteKind::Thiocarbonyl,
        () => SiteKind::ConjugateAcceptor,
    };
    // A carbon in an all-carbon π system accepts a pair only if an
    // acceptor group further along the system withdraws electrons. In that
    // case, the carbon accepts a pair more easily than it donates one.
    let pulled = part
        .electrophile_cost()
        .energy()
        .is_none_or(|giving| cost + 0.1 < giving);
    if matches!(
        kind,
        SiteKind::ConjugateAcceptor | SiteKind::ElectronPoorArene
    ) && !pulled
    {
        return;
    }
    let leaving: Vec<AtomRef<'_>> = atom
        .bonds()
        .filter(|(bond, _)| bond.order() == BondOrder::Single)
        .map(|(_, to)| to)
        .collect();
    let alkyne = partners
        .iter()
        .any(|(order, to)| *order == BondOrder::Triple && is(*to, Element::Carbon));
    let mut scale = -14.0
        - 25.0
            * (cost - 1.17 - 0.6 * low
                + match atom.hybridisation() {
                    // The model makes an aromatic carbon too unreactive. The
                    // correction is larger in a cation, whose ring carbons
                    // share the charge.
                    _ if aromatic && cation => -0.5,
                    _ if aromatic => -0.2,
                    // A carbon of a C≡C gets no correction. With the
                    // correction, the β carbon of an ynone was 12 units below
                    // the E of butynone and hex-3-yn-2-one.
                    _ if alkyne => 0.0,
                    // The model makes the carbon of a C≡N, or the central
                    // carbon of C=C=O, too reactive.
                    Some(Hybridisation::Sp) => 0.5,
                    _ => 0.0,
                });
    // A cation accepts a pair much more easily than its π energy shows,
    // because no charges separate. The effect is large on the charged
    // atom, and smaller on aromatic ring carbons that share the charge.
    if cation {
        scale += if aromatic { 8.0 } else { 20.0 };
    }
    match kind {
        // A group that leaves from the carbon after the nucleophile adds,
        // as in an acyl halide or an anhydride.
        SiteKind::Carbonyl | SiteKind::Thiocarbonyl | SiteKind::Imine => {
            if leaving.iter().any(|to| is_halogen(*to)) {
                scale += 6.0;
            } else if leaving.iter().any(|to| is_acyl_oxygen(*to, atom)) {
                scale += 3.0;
            }
            // The ring of a β-lactam is strained, and it holds the nitrogen
            // out of line with the C=O.
            let lactam = atom.rings().any(|ring| {
                ring.len() == 4
                    && leaving
                        .iter()
                        .any(|to| is(*to, Element::Nitrogen) && ring.contains(to.id()))
            });
            if lactam {
                scale += 8.0;
            }
        }
        // A halogen on the ring carbon. It leaves after the nucleophile
        // adds.
        SiteKind::ElectronPoorArene if leaving.iter().any(|to| is_halogen(*to)) => scale += 5.0,
        _ => {}
    }
    found.add(atom, kind, scale);
}

/// Returns `true` if `oxygen`, which is bonded to `carbon`, is also bonded
/// to the carbon of a second C=O. This is the central oxygen of an
/// anhydride.
fn is_acyl_oxygen(oxygen: AtomRef<'_>, carbon: AtomRef<'_>) -> bool {
    is(oxygen, Element::Oxygen)
        && oxygen.heavy_neighbours().any(|to| {
            to != carbon
                && is(to, Element::Carbon)
                && to
                    .bonds()
                    .any(|(bond, o)| bond.order() == BondOrder::Double && is(o, Element::Oxygen))
        })
}

/// Adds the electrophiles that have single bonds only: a carbon with a
/// leaving group or in a strained ring, and the sulfur of a sulfonyl
/// halide or a disulfide. `leaving` is the value of the best leaving group
/// on the atom ([`leaving_values`]).
fn saturated(atom: AtomRef<'_>, leaving: Option<f64>, found: &mut Found) {
    let around: Vec<AtomRef<'_>> = atom.heavy_neighbours().collect();
    if is(atom, Element::Sulfur) {
        if oxo_count(atom) >= 2 {
            let halide = around
                .iter()
                .filter_map(|to| match to.element() {
                    Some(Element::Chlorine | Element::Bromine) => Some(-4.0),
                    Some(Element::Fluorine) => Some(-14.0),
                    _ => None,
                })
                .reduce(f64::max);
            if let Some(scale) = halide {
                found.add(atom, SiteKind::Sulfonyl, scale);
            }
        } else if atom.charge == 0
            && around.len() == 2
            && around
                .iter()
                .any(|to| is(*to, Element::Sulfur) && to.charge == 0)
        {
            found.add(atom, SiteKind::Disulfide, -20.0);
        }
        return;
    }
    if !is(atom, Element::Carbon)
        || atom.charge != 0
        || atom.hybridisation() != Some(Hybridisation::Sp3)
    {
        return;
    }
    // How accessible the carbon is to backside attack, and whether an
    // adjacent π system helps the bond break.
    let carbons = around.iter().filter(|to| is(**to, Element::Carbon)).count();
    let crowding = match carbons {
        0 => 0.0,
        1 => -2.0,
        2 => -8.0,
        _ => -12.0,
    };
    let beside_pi = around.iter().any(|to| {
        is(*to, Element::Carbon) && matches!(to.hybridisation(), Some(Hybridisation::Sp2))
    });
    let helped = if beside_pi { 3.0 } else { 0.0 };

    let diazonium = around
        .iter()
        .any(|to| is_diazonium(*to))
        .then_some(DIAZONIUM);
    let leaving = leaving.into_iter().chain(diazonium).reduce(f64::max);
    if let Some(scale) = leaving {
        found.add(atom, SiteKind::LeavingGroup, scale + crowding + helped);
    }
    let strained = atom
        .rings()
        .filter(|ring| ring.len() == 3)
        .flat_map(|ring| ring.atoms())
        .filter_map(|&id| {
            let other = atom.molecule().atom(id);
            Some(match other.element() {
                Some(Element::Oxygen) if other.charge > 0 => -2.0,
                Some(Element::Nitrogen) if other.charge > 0 => -6.0,
                Some(Element::Oxygen) => -16.0,
                Some(Element::Sulfur) => -18.0,
                Some(Element::Nitrogen) => -24.0,
                _ => return None,
            })
        })
        .reduce(f64::max);
    if let Some(scale) = strained {
        found.add(
            atom,
            SiteKind::StrainedRing,
            scale + crowding / 2.0 + helped,
        );
    }
}

/// Returns, for each atom, the leaving-group ability of the best group that
/// leaves from it as written ([`leaving_groups`]). The value is the value
/// on Mayr's scale of a methyl group that has the leaving group.
///
/// A group that leaves only after it gains a hydrogen is not included,
/// because the molecule is used as written. A group whose atom is in a
/// cationic π system is not included either. The charge of that system is
/// on the atom in only some of its resonance forms, as in the oxygen of
/// `C[O+]=CC`, which is also `CO[CH+]C`.
fn leaving_values(reactant: &Reactant, pi: &PiSystems) -> AtomMap<Option<f64>> {
    let mol = reactant.molecule();
    let mut values = AtomMap::new(mol, None);
    leaving_groups(reactant)
        .iter()
        .filter(|group| group.activation == Activation::AsWritten)
        .filter(|group| !pi.of(group.atom).any(|(system, _)| is_cation(system, mol)))
        .for_each(|group| {
            let value = match group.kind {
                LeavingGroupKind::Iodide => -7.0,
                LeavingGroupKind::Bromide => -10.0,
                LeavingGroupKind::Chloride => -15.0,
                LeavingGroupKind::Fluoride => -29.5,
                // Water, an alcohol or an ether leaving from an oxonium ion.
                LeavingGroupKind::Water | LeavingGroupKind::Alcohol | LeavingGroupKind::Ether => {
                    -4.0
                }
                // A sulfonate (such as a tosylate or a mesylate) or a sulfate.
                LeavingGroupKind::Triflate
                | LeavingGroupKind::Sulfonate
                | LeavingGroupKind::Sulfate => -9.0,
                // A phosphate leaves less easily.
                LeavingGroupKind::Phosphate => -22.0,
                // A sulfide leaving from a sulfonium ion.
                LeavingGroupKind::Sulfide => -12.0,
                // An amine leaves from an ammonium ion only with difficulty.
                LeavingGroupKind::Amine => -27.0,
            };
            let slot: &mut Option<f64> = &mut values[group.carbon];
            *slot = Some(slot.map_or(value, |best| best.max(value)));
        });
    values
}

/// The leaving-group ability of nitrogen from an alkyl diazonium ion, on
/// the scale of [`leaving_values`]. A diazonium ion is not a
/// [`LeavingGroup`](crate::LeavingGroup), because no table gives the pKa of
/// the conjugate acid of N₂.
const DIAZONIUM: f64 = 6.0;

/// Returns `true` if `atom` is the charged nitrogen of a diazonium ion.
fn is_diazonium(atom: AtomRef<'_>) -> bool {
    is(atom, Element::Nitrogen)
        && atom.charge > 0
        && atom
            .bonds()
            .any(|(bond, to)| bond.order() != BondOrder::Single && is(to, Element::Nitrogen))
}

/// Adds `atom` if it is a carbon with a hydrogen that a base can remove
/// to give an enolate or a similar anion.
fn alpha_carbon(atom: AtomRef<'_>, pi: &PiSystems, found: &mut Found) {
    if !is(atom, Element::Carbon)
        || atom.charge != 0
        || atom.hybridisation() != Some(Hybridisation::Sp3)
        || atom.hydrogen_count() == 0
    {
        return;
    }
    // How much each neighbouring group stabilises the anion.
    let steadied: f64 = atom
        .heavy_neighbours()
        .map(|to| {
            // A group that is already part of an anion does not stabilise a
            // second negative charge. Its C=O is not written in every
            // resonance form.
            if in_anion(pi, to) {
                return 0.0;
            }
            let double = |element| {
                to.bonds()
                    .any(|(bond, x)| bond.order() == BondOrder::Double && is(x, element))
            };
            let single = |element| {
                to.bonds()
                    .any(|(bond, x)| bond.order() == BondOrder::Single && is(x, element))
            };
            match to.element() {
                // An aldehyde or a ketone. An ester stabilises less. An
                // amide or an acid does not stabilise the anion.
                Some(Element::Carbon) if double(Element::Oxygen) => {
                    if single(Element::Nitrogen) {
                        0.0
                    } else if single(Element::Oxygen) {
                        if to.heavy_neighbours().any(|o| {
                            is(o, Element::Oxygen) && o.degree() == 1 && o.bonds().len() == 1 && {
                                let (bond, _) = o.bonds().next().expect("one bond");
                                bond.order() == BondOrder::Single
                            }
                        }) {
                            0.0
                        } else {
                            0.6
                        }
                    } else {
                        1.0
                    }
                }
                Some(Element::Carbon)
                    if to.bonds().any(|(bond, x)| {
                        bond.order() == BondOrder::Triple && is(x, Element::Nitrogen)
                    }) =>
                {
                    0.6
                }
                Some(Element::Nitrogen)
                    if to
                        .neighbours()
                        .filter(|o| is(*o, Element::Oxygen) && o.degree() == 1)
                        .count()
                        == 2 =>
                {
                    1.4
                }
                Some(Element::Sulfur) if oxo_count(to) >= 2 => 0.6,
                _ => 0.0,
            }
        })
        .sum();
    if steadied > 0.0 {
        found.add(atom, SiteKind::AlphaCarbon, -9.0 + 5.0 * steadied);
    }
}

/// Gives each oxygen of a carboxylate, a phosphate or a sulfonate the
/// best score among them. These oxygens are equivalent, although the
/// input writes one with the charge and the others with double bonds.
fn share_between_oxygens(mol: &Molecule, found: &mut Found) {
    for centre in mol.atoms() {
        let ends: Vec<AtomRef<'_>> = centre
            .neighbours()
            .filter(|to| is(*to, Element::Oxygen) && to.degree() == 1 && to.hydrogen_count() == 0)
            .collect();
        if ends.len() < 2 || !ends.iter().any(|o| o.charge < 0) || centre.charge > 0 {
            continue;
        }
        let best = ends
            .iter()
            .filter_map(|o| found.nucleophiles[o.id()])
            .max_by(|(_, a), (_, b)| a.total_cmp(b));
        if let Some(best) = best {
            for o in &ends {
                found.nucleophiles[o.id()] = Some(best);
            }
        }
    }
}
