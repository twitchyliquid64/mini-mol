//! Where a molecule is likely to give electrons and where to take them:
//! [`reactive_sites`].
//!
//! The sites are found by the rules of a first course in organic chemistry:
//! a lone pair or a π bond gives electrons; an empty orbital, the carbon of
//! a C=O, or a carbon with a leaving group takes them. Each is then scored,
//! and the score of a site in a π system comes from
//! [Hückel's method](crate::pi_systems): what it costs the system to make
//! the new bond there, which is the stability of the intermediate that a
//! chemist would draw.

use mm_core::{
    AtomId, AtomMap, AtomRef, BondOrder, Element, Huckel, Hybridisation, Molecule, Occupant,
    UnknownHydrogens,
};

use crate::huckel::systems_of;
use crate::{Cost, Gives, PiAtom, PiSystem, PiSystems};

/// Which way the electrons go.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Role {
    /// Gives a pair of electrons to make a bond.
    Nucleophile,
    /// Takes a pair.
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

/// Why an atom is a nucleophile or an electrophile.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum SiteKind {
    /// A lone pair in a hybrid orbital, free to make a bond: the nitrogen
    /// of an amine or of pyridine, the oxygen of an alcohol or of a C=O,
    /// the sulfur of a thiol, a halide ion.
    LonePair,
    /// A lone pair given to a π system, with no other on the atom: the
    /// nitrogen of aniline or of an amide. The more the system holds it,
    /// the lower the score.
    ConjugatedLonePair,
    /// A lone pair on carbon.
    Carbanion,
    /// A carbon of a C=C or C≡C.
    PiBond,
    /// A carbon of a C=C with a lone pair pushing into it, beside this
    /// carbon or at the far end: an enol, an enol ether, an enamine, an
    /// enolate.
    ActivatedPiBond,
    /// A carbon of an aromatic ring, as a nucleophile.
    AromaticCarbon,
    /// A carbon with a hydrogen, beside a C=O, a C≡N or a nitro group: no
    /// nucleophile as it stands, but one once a base takes the hydrogen.
    AlphaCarbon,
    /// An atom with an empty orbital: a carbocation, a borane.
    EmptyOrbital,
    /// The carbon of a C=O.
    Carbonyl,
    /// The carbon of a C=S.
    Thiocarbonyl,
    /// The carbon of a C=N, an iminium ion's included.
    Imine,
    /// The carbon of a C≡N.
    Nitrile,
    /// A carbon that a nucleophile adds to because a group further along
    /// the π system takes the electrons: the far carbon of an enone, an
    /// acrylamide or a vinyl sulfone.
    ConjugateAcceptor,
    /// A carbon of an aromatic ring poor in electrons, as an electrophile:
    /// one beside the nitrogen of a pyridine, or across from a nitro group.
    /// Scored higher where it has a group that can leave.
    ElectronPoorArene,
    /// A carbon with four single bonds, one to a group that can leave with
    /// the pair: a halide, a sulfonate, an oxygen, sulfur or nitrogen with
    /// a positive charge.
    LeavingGroup,
    /// A carbon of a ring of three with an oxygen, nitrogen or sulfur: an
    /// epoxide, an aziridine.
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

    /// The reason in a few words: `conjugate acceptor`.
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

/// One atom of a molecule that is likely to react as a nucleophile or an
/// electrophile.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReactiveSite {
    pub atom: AtomId,
    pub kind: SiteKind,
    /// How strong, from 0 to 1, among sites of the same [`Role`]. For a
    /// nucleophile, a thiolate is near 1, an amine about 0.7 and the
    /// oxygen of an ether near 0. For an electrophile, a carbocation is
    /// near 1, an aldehyde's carbon about 0.4 and an ester's near 0.
    pub score: f64,
}

impl ReactiveSite {
    pub const fn role(&self) -> Role {
        self.kind.role()
    }
}

/// The reactive sites of a molecule, as [`reactive_sites`] finds them.
///
/// The two roles are kept apart because their scores are on scales of
/// their own: a nucleophile's 0.5 says nothing against an electrophile's.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ReactiveSites {
    /// The atoms likely to give a pair of electrons, in order of atom. An
    /// atom is listed at most once.
    pub nucleophiles: Vec<ReactiveSite>,
    /// The atoms likely to take a pair, in order of atom. An atom may be
    /// in both lists.
    pub electrophiles: Vec<ReactiveSite>,
    /// The atoms of π systems too large to score, at more than 256
    /// orbitals, in order of atom. One of these may be listed above all
    /// the same, for a lone pair or a leaving group, but is not scored as
    /// part of its π system, and one that is not listed might have been.
    pub unscored: Vec<AtomId>,
}

impl ReactiveSites {
    /// The sites of one role.
    pub fn of(&self, role: Role) -> &[ReactiveSite] {
        match role {
            Role::Nucleophile => &self.nucleophiles,
            Role::Electrophile => &self.electrophiles,
        }
    }

    /// The site of `role` with the highest score, the first of those that
    /// tie.
    pub fn strongest(&self, role: Role) -> Option<&ReactiveSite> {
        let mut best: Option<&ReactiveSite> = None;
        for site in self.of(role) {
            if best.is_none_or(|best| site.score > best.score) {
                best = Some(site);
            }
        }
        best
    }

    /// Whether there are no sites of either role.
    pub fn is_empty(&self) -> bool {
        self.nucleophiles.is_empty() && self.electrophiles.is_empty()
    }
}

/// The atoms of `mol` likely to react as nucleophiles and as electrophiles.
///
/// The molecule is taken as written: an amine is a nucleophile and the
/// ammonium ion it becomes in acid is not, so the charges should be those
/// of the conditions in mind. `Err` if any atom's hydrogen count is not
/// known ([`Molecule::check_hydrogens`]): an alcohol's oxygen is told from
/// an alkoxide's by it.
///
/// # What the score is
///
/// A guess at Mayr's scales of nucleophilicity and electrophilicity
/// (*Acc. Chem. Res.* 2003, **36**, 66), squeezed between 0 and 1. It puts
/// the sites of one molecule in order, and molecules of one kind in order
/// with each other. It is no rate.
///
/// - A lone pair starts from a number for its element and charge, and
///   loses by what the pair gains from a π system beside it, so that the
///   nitrogen of an amide comes far below that of an amine, and below the
///   amide's own oxygen.
/// - A carbon of a π system is scored by its localisation energy: what the
///   system loses when the carbon leaves it to make the new bond. That is
///   what puts an electrophile on the less substituted carbon of propene,
///   on the 2 and 4 positions of anisole and the 3 position of indole, and
///   a nucleophile on the far carbon of an enone.
/// - A carbon with a leaving group is scored by the group and by how
///   crowded the carbon is.
///
/// # What it leaves out
///
/// The solvent, the size of the other reactant, and whether it is hard or
/// soft; acidic hydrogens, which are electrophiles of a kind; metals; and
/// anything that takes three dimensions to see. An atom that is not listed
/// may still react, given a strong enough partner.
///
/// ```
/// use mm_algo::{Role, SiteKind, reactive_sites};
///
/// // Acrylamide, C=C–C(=O)–N: the far carbon is where a thiol adds.
/// let acrylamide = mm_parse::smiles::parse("C=CC(=O)N").unwrap().into_molecule();
/// let sites = reactive_sites(&acrylamide).unwrap();
/// let best = sites.strongest(Role::Electrophile).unwrap();
/// assert_eq!(best.atom.index(), 0);
/// assert_eq!(best.kind, SiteKind::ConjugateAcceptor);
/// // The oxygen and the nitrogen.
/// assert_eq!(sites.nucleophiles.len(), 2);
/// ```
pub fn reactive_sites(mol: &Molecule) -> Result<ReactiveSites, UnknownHydrogens> {
    mol.check_hydrogens()?;
    Ok(sites_of(mol))
}

/// [`reactive_sites`], on a molecule whose hydrogen counts are known.
fn sites_of(mol: &Molecule) -> ReactiveSites {
    let mut found = Found {
        nucleophiles: AtomMap::new(mol, None),
        electrophiles: AtomMap::new(mol, None),
    };
    let pi = systems_of(mol);
    for atom in mol.atoms() {
        lone_pair(atom, &pi, &mut found);
        pi_carbon(atom, &pi, &mut found);
        pi_acceptor(atom, &pi, &mut found);
        saturated(atom, &mut found);
        alpha_carbon(atom, &mut found);
    }
    share_between_oxygens(mol, &mut found);

    // From a place on Mayr's scale to a score.
    let listed = |sites: &AtomMap<Option<(SiteKind, f64)>>, least: f64, span: f64| {
        sites
            .iter()
            .filter_map(|(atom, site)| {
                let (kind, scale) = (*site)?;
                let score = ((scale - least) / span).min(1.0);
                (score >= LEAST).then_some(ReactiveSite { atom, kind, score })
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

/// What a lone pair loses for the square of what it gains from a π system.
const HELD: f64 = 25.0;

/// The sites found so far, each with its place on Mayr's scale: N for a
/// nucleophile and E for an electrophile.
struct Found {
    nucleophiles: AtomMap<Option<(SiteKind, f64)>>,
    electrophiles: AtomMap<Option<(SiteKind, f64)>>,
}

impl Found {
    /// Keeps the site if it is the best yet for its atom and role.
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

/// What it costs to give a pair at `atom`, from a π bond or as a lone pair
/// spread over a π system, with the part of the atom's that costs least.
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

/// What it costs to take a pair at `atom`, with the part of the atom's
/// that costs least and its system.
fn taking<'a>(pi: &'a PiSystems, atom: AtomRef<'_>) -> Option<(&'a PiSystem, PiAtom, f64)> {
    pi.of(atom.id())
        .filter_map(|(system, part)| Some((system, *part, part.nucleophile_cost().energy()?)))
        .min_by(|(.., a), (.., b)| a.total_cmp(b))
}

/// Whether the atom gives a lone pair to a π system.
fn gives_pair(pi: &PiSystems, atom: AtomRef<'_>) -> bool {
    pi.of(atom.id())
        .any(|(_, part)| matches!(part.gives, Gives::Pair { .. }))
}

/// Whether the atoms of `system` have a positive charge between them.
fn is_cation(system: &PiSystem, mol: &Molecule) -> bool {
    let charge: i32 = system
        .atoms
        .iter()
        .map(|part| i32::from(mol.atom(part.atom).charge))
        .sum();
    charge > 0
}

fn is(atom: AtomRef<'_>, element: Element) -> bool {
    atom.element == element
}

fn in_aromatic_ring(atom: AtomRef<'_>) -> bool {
    atom.rings()
        .any(|ring| ring.is_stated_aromatic() || ring.huckel() == Huckel::Aromatic)
}

/// A sulfur or phosphorus with an oxygen on it by a double bond, or by a
/// single one with the charges apart.
fn has_oxo(atom: AtomRef<'_>) -> bool {
    oxo_count(atom) > 0
}

fn oxo_count(atom: AtomRef<'_>) -> usize {
    if !matches!(atom.element, Element::Sulfur | Element::Phosphorus) {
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
        atom.element,
        Element::Fluorine | Element::Chlorine | Element::Bromine | Element::Iodine
    )
}

/// A nucleophile by a lone pair.
fn lone_pair(atom: AtomRef<'_>, pi: &PiSystems, found: &mut Found) {
    let Some(orbitals) = atom.valence_orbitals() else {
        return;
    };
    if orbitals.count(Occupant::LonePair) == 0 || atom.charge > 0 {
        return;
    }
    let free = orbitals.hybrids().contains(&Occupant::LonePair);
    let anion = atom.charge < 0;
    let around: Vec<AtomRef<'_>> = atom.heavy_neighbours().collect();
    // A pair on an atom bonded to a cation is half of a bond written with
    // its charges apart, as in a nitro group or a sulfoxide.
    let beside_cation = around.iter().any(|to| to.charge > 0);
    let on_oxo = around.iter().any(|to| has_oxo(*to));
    // The oxygen of an S=O or a P=O itself.
    let oxo = is(atom, Element::Oxygen) && around.len() == 1 && on_oxo && !anion;
    // Nor are the oxygens of a nitro group nucleophiles.
    let nitro = is(atom, Element::Oxygen)
        && around.iter().any(|to| {
            is(*to, Element::Nitrogen)
                && to
                    .neighbours()
                    .filter(|o| is(*o, Element::Oxygen) && o.degree() == 1)
                    .count()
                    > 1
        });
    if oxo || nitro {
        return;
    }
    let (kind, mut scale) = match atom.element {
        Element::Carbon => (SiteKind::Carbanion, 30.0),
        Element::Nitrogen if anion => (SiteKind::LonePair, 20.0),
        Element::Nitrogen => match orbitals.hybridisation() {
            Hybridisation::Sp => (SiteKind::LonePair, 1.0),
            Hybridisation::Sp2 if free => (SiteKind::LonePair, 12.0),
            _ => (SiteKind::LonePair, 14.0),
        },
        Element::Phosphorus => (SiteKind::LonePair, 15.0),
        // An N-oxide.
        Element::Oxygen if anion && beside_cation => (SiteKind::LonePair, 8.0),
        Element::Oxygen if anion => (SiteKind::LonePair, 17.0),
        // The oxygen of a C=O, more willing where the carbon has a donor,
        // as an amide's does.
        Element::Oxygen if around.len() == 1 && atom.hydrogen_count() == 0 => {
            let cost = pi.electrophile_cost(atom.id()).energy().unwrap_or(1.1);
            (SiteKind::LonePair, 2.0 + 12.0 * (1.1 - cost))
        }
        Element::Oxygen if atom.hydrogen_count() > 0 => (SiteKind::LonePair, 6.0),
        Element::Oxygen => (SiteKind::LonePair, 4.0),
        Element::Sulfur | Element::Selenium if anion => (SiteKind::LonePair, 22.0),
        Element::Sulfur | Element::Selenium => {
            let double = atom
                .bonds()
                .any(|(bond, _)| bond.order() != BondOrder::Single);
            let disulfide = around
                .iter()
                .any(|to| matches!(to.element, Element::Sulfur | Element::Selenium));
            let scale = match () {
                // A thioamide or a thiourea.
                () if double => 12.0,
                () if disulfide => 5.0,
                () if atom.hydrogen_count() > 0 => 9.0,
                () => 11.0,
            };
            (SiteKind::LonePair, scale)
        }
        // A halide ion. One bonded to carbon holds its pairs too tightly.
        Element::Iodine if atom.degree() == 0 => (SiteKind::LonePair, 14.0),
        Element::Bromine if atom.degree() == 0 => (SiteKind::LonePair, 12.0),
        Element::Chlorine if atom.degree() == 0 => (SiteKind::LonePair, 10.0),
        Element::Fluorine if atom.degree() == 0 => (SiteKind::LonePair, 5.0),
        _ => return,
    };
    // The end of an isocyanate or an isothiocyanate holds its pair in line
    // with the next double bond.
    let cumulated = !is(atom, Element::Oxygen)
        && atom.bonds().any(|(bond, to)| {
            bond.order() == BondOrder::Double && to.hybridisation() == Some(Hybridisation::Sp)
        });
    if cumulated {
        scale -= 8.0;
    }
    // A carbon giving its pair to a π system is scored as part of it.
    if is(atom, Element::Carbon) && gives_pair(pi, atom) {
        return;
    }
    let kind = if free || kind != SiteKind::LonePair {
        kind
    } else {
        SiteKind::ConjugatedLonePair
    };
    if gives_pair(pi, atom) {
        let gained = pi.pair_delocalisation(atom.id()).energy().unwrap_or(0.0);
        scale -= HELD * gained * gained;
    }
    // A sulfonamide's nitrogen, a sulfonate's or a phosphate's oxygen.
    if on_oxo {
        let sulfur = around.iter().any(|to| is(*to, Element::Sulfur));
        scale -= if sulfur { 12.0 } else { 7.0 };
    }
    found.add(atom, kind, scale);
}

/// A carbon that gives electrons from a π system.
fn pi_carbon(atom: AtomRef<'_>, pi: &PiSystems, found: &mut Found) {
    if !is(atom, Element::Carbon) {
        return;
    }
    let Some((part, cost)) = giving(pi, atom) else {
        return;
    };
    // No nucleophile if it would sooner take a pair than give one.
    if part
        .nucleophile_cost()
        .energy()
        .is_some_and(|taking| taking + 0.1 < cost)
    {
        return;
    }
    let aromatic = in_aromatic_ring(atom);
    // Whether a lone pair pushes into the bond, from beside this carbon or
    // from the far end.
    let pushed = |carbon: AtomRef<'_>| {
        carbon
            .neighbours()
            .any(|to| !is(to, Element::Carbon) && gives_pair(pi, to))
    };
    let donor = pushed(atom)
        || atom
            .bonds()
            .any(|(bond, to)| bond.order() != BondOrder::Single && pushed(to));
    let kind = match () {
        () if matches!(part.gives, Gives::Pair { .. }) => SiteKind::Carbanion,
        () if aromatic => SiteKind::AromaticCarbon,
        () if donor => SiteKind::ActivatedPiBond,
        () => SiteKind::PiBond,
    };
    // A ring's carbons come out too unwilling beside a chain's, and those
    // of a triple bond too willing.
    let cost = cost
        + match atom.hybridisation() {
            _ if aromatic => -0.5,
            Some(Hybridisation::Sp) => 0.15,
            _ => 0.0,
        };
    found.add(atom, kind, 22.0 * (1.72 - cost));
}

/// A carbon or boron that takes electrons into a π system or an empty
/// orbital.
fn pi_acceptor(atom: AtomRef<'_>, pi: &PiSystems, found: &mut Found) {
    if !matches!(atom.element, Element::Carbon | Element::Boron) {
        return;
    }
    let Some((system, part, cost)) = taking(pi, atom) else {
        return;
    };
    let aromatic = in_aromatic_ring(atom);
    // A system pulled from both ends, as a maleimide's or a quinone's is,
    // has an empty orbital lower than the cost of adding to it lets on.
    let low = system.lumo.map_or(0.0, |lumo| (lumo + 0.3).max(0.0));
    // The atoms it has a π bond to.
    let partners: Vec<(BondOrder, AtomRef<'_>)> = atom
        .bonds()
        .filter(|(bond, _)| bond.order() != BondOrder::Single)
        .map(|(bond, to)| (bond.order(), to))
        .collect();
    let to = |element| partners.iter().any(|(_, to)| is(*to, element));
    let kind = match () {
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
    // A carbon with nothing but carbons along its π system takes a pair
    // only if the system is pulled towards something further on, which
    // shows as its being readier to take than to give.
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
    let mut scale = -14.0
        - 25.0
            * (cost - 1.17 - 0.6 * low
                + match atom.hybridisation() {
                    _ if aromatic => -0.5,
                    // A triple bond's carbon, or the middle one of C=C=O,
                    // comes out too willing.
                    Some(Hybridisation::Sp) => 0.5,
                    _ => 0.0,
                });
    // A cation takes a pair far more readily than its π energy says, there
    // being no charges to pull apart: most where the charge is drawn, and
    // on the carbons of a ring that share it, less.
    if is_cation(system, atom.molecule()) {
        scale += if aromatic { 8.0 } else { 20.0 };
    }
    match kind {
        // What can leave from the carbon once the nucleophile is on it: an
        // acyl halide, an anhydride.
        SiteKind::Carbonyl | SiteKind::Thiocarbonyl | SiteKind::Imine => {
            if leaving.iter().any(|to| is_halogen(*to)) {
                scale += 6.0;
            } else if leaving.iter().any(|to| is_acyl_oxygen(*to, atom)) {
                scale += 3.0;
            }
            // A β-lactam's ring is strained, and its nitrogen held out of
            // line with the C=O.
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
        // A halide on the ring's carbon, which leaves after the nucleophile
        // adds.
        SiteKind::ElectronPoorArene if leaving.iter().any(|to| is_halogen(*to)) => scale += 5.0,
        _ => {}
    }
    found.add(atom, kind, scale);
}

/// Whether `oxygen`, on `carbon`, goes on to another C=O: the middle of an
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

/// The electrophiles with single bonds only: a carbon with a leaving group
/// or in a strained ring, and the sulfur of a sulfonyl halide or a
/// disulfide.
fn saturated(atom: AtomRef<'_>, found: &mut Found) {
    let around: Vec<AtomRef<'_>> = atom.heavy_neighbours().collect();
    if is(atom, Element::Sulfur) {
        if oxo_count(atom) >= 2 {
            let halide = around
                .iter()
                .filter_map(|to| match to.element {
                    Element::Chlorine | Element::Bromine => Some(-4.0),
                    Element::Fluorine => Some(-14.0),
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
    // How open the carbon is to a nucleophile coming in from behind, and
    // whether a π system beside it helps the bond break.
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

    let leaving = around
        .iter()
        .filter_map(|to| leaving_group(*to, atom))
        .reduce(f64::max);
    if let Some(scale) = leaving {
        found.add(atom, SiteKind::LeavingGroup, scale + crowding + helped);
    }
    let strained = atom
        .rings()
        .filter(|ring| ring.len() == 3)
        .flat_map(|ring| ring.atoms())
        .filter_map(|&id| {
            let other = atom.molecule().atom(id);
            Some(match other.element {
                Element::Oxygen if other.charge > 0 => -2.0,
                Element::Nitrogen if other.charge > 0 => -6.0,
                Element::Oxygen => -16.0,
                Element::Sulfur => -18.0,
                Element::Nitrogen => -24.0,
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

/// How good a leaving group `group` is from `carbon`, as the place on
/// Mayr's scale of a methyl with it on, or `None` if it does not leave.
fn leaving_group(group: AtomRef<'_>, carbon: AtomRef<'_>) -> Option<f64> {
    let single = group
        .bonds()
        .all(|(bond, to)| to != carbon || bond.order() == BondOrder::Single);
    if !single {
        return None;
    }
    let others = || group.heavy_neighbours().filter(move |to| *to != carbon);
    Some(match group.element {
        Element::Iodine if group.degree() == 1 => -7.0,
        Element::Bromine if group.degree() == 1 => -10.0,
        Element::Chlorine if group.degree() == 1 => -15.0,
        Element::Fluorine if group.degree() == 1 => -29.5,
        // Water or an alcohol leaving from an oxonium ion.
        Element::Oxygen if group.charge > 0 => -4.0,
        // A sulfonate, as a tosylate or a mesylate, and less readily a
        // sulfate or a phosphate.
        Element::Oxygen if others().any(|to| is(to, Element::Sulfur) && oxo_count(to) >= 2) => -9.0,
        Element::Oxygen if others().any(|to| is(to, Element::Phosphorus) && has_oxo(to)) => -22.0,
        // A sulfide leaving from a sulfonium ion.
        Element::Sulfur if group.charge > 0 && group.degree() == 3 => -12.0,
        // Nitrogen leaving from a diazonium ion, and an amine from an
        // ammonium ion, which hardly does.
        Element::Nitrogen
            if group.charge > 0
                && group.bonds().any(|(bond, to)| {
                    bond.order() != BondOrder::Single && is(to, Element::Nitrogen)
                }) =>
        {
            6.0
        }
        Element::Nitrogen if group.charge > 0 && group.degree() == 4 => -27.0,
        _ => return None,
    })
}

/// A carbon whose hydrogen a base can take, leaving an enolate or the
/// like.
fn alpha_carbon(atom: AtomRef<'_>, found: &mut Found) {
    if !is(atom, Element::Carbon)
        || atom.charge != 0
        || atom.hybridisation() != Some(Hybridisation::Sp3)
        || atom.hydrogen_count() == 0
    {
        return;
    }
    // How much each group beside it steadies the anion.
    let steadied: f64 = atom
        .heavy_neighbours()
        .map(|to| {
            let double = |element| {
                to.bonds()
                    .any(|(bond, x)| bond.order() == BondOrder::Double && is(x, element))
            };
            let single = |element| {
                to.bonds()
                    .any(|(bond, x)| bond.order() == BondOrder::Single && is(x, element))
            };
            match to.element {
                // An aldehyde or a ketone, and less an ester. Not an amide
                // or an acid.
                Element::Carbon if double(Element::Oxygen) => {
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
                Element::Carbon
                    if to.bonds().any(|(bond, x)| {
                        bond.order() == BondOrder::Triple && is(x, Element::Nitrogen)
                    }) =>
                {
                    0.6
                }
                Element::Nitrogen
                    if to
                        .neighbours()
                        .filter(|o| is(*o, Element::Oxygen) && o.degree() == 1)
                        .count()
                        == 2 =>
                {
                    1.4
                }
                Element::Sulfur if oxo_count(to) >= 2 => 0.6,
                _ => 0.0,
            }
        })
        .sum();
    if steadied > 0.0 {
        found.add(atom, SiteKind::AlphaCarbon, -9.0 + 5.0 * steadied);
    }
}

/// The oxygens of a carboxylate, a phosphate or a sulfonate are alike,
/// though one is written with the charge and the others with double bonds:
/// each is given the best score among them.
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
