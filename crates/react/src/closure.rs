//! The rings that a nucleophile and an electrophile of one molecule can
//! close, classified by Baldwin's rules: [`ring_closures`].

use std::collections::VecDeque;
use std::fmt;

use mm_algo::{PiSystem, PiSystems};
use mm_core::{Aromaticity, AtomId, AtomMap, AtomRef, BondId, BondOrder, Element, Molecule};

use crate::{Reactant, ReactiveSite, ReactiveSites, SiteKind, leaving_groups};

/// The smallest ring that [`ring_closures`] lists.
const SMALLEST: usize = 3;

/// The largest ring that [`ring_closures`] lists.
const LARGEST: usize = 7;

/// The position of the bond that breaks, relative to the ring that forms.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BreakingBond {
    /// The bond that breaks is outside the ring.
    Exo,
    /// The bond that breaks is inside the ring.
    Endo,
}

/// The geometry of the electrophile that the nucleophile attacks.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ElectrophileGeometry {
    /// A tetrahedral carbon: a carbon with a leaving group, or a carbon of
    /// an epoxide.
    Tet,
    /// A trigonal carbon: the carbon of a C=O or a C=N, or the β carbon of
    /// an enone.
    Trig,
    /// A digonal carbon: a carbon of a C≡C or a C≡N.
    Dig,
}

/// The class of a ring closure by Baldwin's rules (*J. Chem. Soc., Chem.
/// Commun.* 1976, 734), without the size of the ring.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Baldwin {
    pub bond: BreakingBond,
    pub geometry: ElectrophileGeometry,
}

impl Baldwin {
    /// Returns `true` if Baldwin's rules state that a ring of `size` atoms
    /// with this class is favoured.
    ///
    /// - Tet: 3- to 7-exo is favoured. Endo is disfavoured.
    /// - Trig: 3- to 7-exo is favoured. 3- to 5-endo is disfavoured, and
    ///   6- and 7-endo are favoured.
    /// - Dig: 3- and 4-exo are disfavoured, and 5- to 7-exo are favoured.
    ///   3- to 7-endo is favoured.
    ///
    /// Baldwin's rules state no result for 3-, 4- and 7-endo-tet. The
    /// geometry of these closures is the same as for 5- and 6-endo-tet, so
    /// this function returns `false` for them too.
    pub const fn is_favoured(self, size: u8) -> bool {
        use BreakingBond::{Endo, Exo};
        use ElectrophileGeometry::{Dig, Tet, Trig};
        match (self.bond, self.geometry) {
            (Exo, Tet | Trig) => true,
            (Endo, Tet) => false,
            (Endo, Trig) => size >= 6,
            (Exo, Dig) => size >= 5,
            (Endo, Dig) => true,
        }
    }

    /// Returns the name of the class, for example `exo-tet`.
    pub const fn name(self) -> &'static str {
        use BreakingBond::{Endo, Exo};
        use ElectrophileGeometry::{Dig, Tet, Trig};
        match (self.bond, self.geometry) {
            (Exo, Tet) => "exo-tet",
            (Exo, Trig) => "exo-trig",
            (Exo, Dig) => "exo-dig",
            (Endo, Tet) => "endo-tet",
            (Endo, Trig) => "endo-trig",
            (Endo, Dig) => "endo-dig",
        }
    }
}

/// A ring that a nucleophile can close by a bond to an electrophile of the
/// same molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct RingClosure {
    pub nucleophile: AtomId,
    pub electrophile: AtomId,
    /// The size of the ring that forms, from 3 to 7.
    pub size: u8,
    pub mode: Baldwin,
    /// Whether Baldwin's rules state that the closure is favoured
    /// ([`Baldwin::is_favoured`]).
    pub favoured: bool,
}

impl fmt::Display for RingClosure {
    /// Writes the name of the closure, for example `5-exo-tet`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}-{}", self.size, self.mode.name())
    }
}

/// Finds the rings of 3 to 7 atoms that a nucleophile of `sites` can close
/// by a bond to an electrophile of `sites`, in the molecule of `reactant`.
///
/// `sites` are the reactive sites of the same molecule
/// ([`reactive_sites`](crate::reactive_sites)). The function takes each
/// pair of a nucleophile and an electrophile on two different atoms.
///
/// - **The size** of the ring is the number of atoms on the shortest path
///   between the two atoms, both included.
/// - **The geometry** comes from the electrophile. A carbon with a leaving
///   group and a carbon of a strained three-membered ring are Tet. The
///   carbon of a C=O, a C=S or a C=N and a conjugate acceptor are Trig if
///   their π bond is a double bond, and Dig if it is a triple bond. A
///   nitrile is Dig.
/// - **Exo or endo** depends on the bond that breaks. For Trig and Dig,
///   this is the π bond of the electrophile. For a carbon with a leaving
///   group, it is the bond to the leaving group
///   ([`leaving_groups`](crate::leaving_groups)). An alkyl diazonium ion
///   has no [`LeavingGroup`](crate::LeavingGroup). For it, the bond to the
///   nitrogen counts.
///   The closure is endo if every shortest path passes through the other
///   atom of that bond, so that the bond is in the ring. It is exo if not.
///   For a carbon of a three-membered ring, the bond to the other carbon of
///   the ring counts, as in the usual names of epoxide openings (5-exo and
///   6-endo). This is also true for a leaving group that is in a
///   three-membered ring with the carbon, as in an episulfonium ion.
///
/// The list is in order of nucleophile, then of electrophile. Each pair of
/// atoms is listed, also if two pairs are equivalent (see
/// [`distinct`](crate::distinct)).
///
/// Other electrophiles are not listed: a carbocation, a carbon of an
/// aromatic ring, and the sulfur of a sulfonyl halide or a disulfide.
/// The function does not apply the rules for enolates (Baldwin and Lusch,
/// *Tetrahedron* 1982, **38**, 2939). For an enolate carbon, `favoured`
/// comes from the electrophile only. The function does not include the
/// strain of the ring or of the transition state, other than by Baldwin's
/// rules and the rules below.
///
/// # Pairs that are not listed
///
/// Baldwin's rules classify the geometry of a closure. They do not say
/// whether the ring can form at all. The function does not list a pair if
/// one of these rules applies:
///
/// 1. **A π bond in a ring of 3 or 4 atoms.** Every shortest path has a
///    double bond, a triple bond or an aromatic bond, other than the bond
///    that breaks, or the nucleophile and the electrophile are in one π
///    system. An α carbon is in the π systems of its neighbours, because
///    the enolate that a base gives is in them. The atoms of a π system
///    need bond angles near 120°, so the nucleophile cannot reach the
///    electrophile, and the ring would be a cyclopropene, a cyclobutene or
///    an oxete. This removes the oxygen of an enone and its own β carbon
///    (4-endo-trig), the two oxygens of a carboxylic acid and its α
///    carbon, an aromatic carbon and the carbonyl carbon of its own ester,
///    and the 1,3-dipoles.
/// 2. **A ring of 3 atoms at a trigonal carbon.** The ring would contain
///    the tetrahedral carbon of the former π bond: an α-lactone, an
///    α-lactam, or an epoxide from an α-hydroxy carbonyl compound. The
///    strain makes the ring much less stable than the open chain, so the
///    adduct opens again. A carbanion is the exception: an unstabilised
///    carbanion and a C=O can give a cyclopropoxide.
/// 3. **An ether oxygen or a thioether sulfur onto a trigonal or digonal
///    carbon.** An oxygen or a sulfur with no charge, no hydrogen and two
///    single bonds gives an oxonium or a sulfonium ion that cannot lose a
///    proton, so the adduct of a C=O or a C=C opens again. Onto a
///    tetrahedral carbon, the ion is the intermediate of neighbouring-group
///    participation. The function lists it only if both neighbours of the
///    atom are saturated carbons: the lone pairs of the oxygen of an
///    ester, a phosphate or an aryl ether, and of furan or thiophene, are
///    delocalised. An ether oxygen closes only a ring of 5 or 6 atoms. A
///    neighbouring methoxy group assists the loss of a leaving group only
///    through a ring of these sizes (Winstein *et al.*, *Tetrahedron*
///    1958, **3**, 1). A thioether closes rings of all sizes, as in the
///    episulfonium ion of a sulfur mustard.
/// 4. **Endo-tet of 3 or 4 atoms at a carbon with a leaving group.** The
///    nucleophile is then an atom of the leaving group itself, or bonded to
///    its atom: the oxygen of an N-oxide, or another oxygen of a sulfonate
///    or a phosphate. The reaction moves the carbon from one atom of the
///    group to another, and no ring forms. Baldwin's rules give no result
///    for these sizes.
/// 5. **Two fused rings of 3 or 4 atoms.** The nucleophile and the
///    electrophile are in one ring of the molecule, and the new bond
///    splits it into two rings of 3 or 4 atoms each, as a bond between C3
///    and C6 of cyclohex-2-enone does (bicyclo\[2.2.0\]hexane). The strain
///    of these bicyclic rings is too large.
/// 6. **An amide carbon.** The electrophile is the carbon of an amide, a
///    urea or a carbamate. The leaving group would be an amide anion, which
///    is too poor a leaving group. The adduct opens again.
/// 7. **A weak nucleophile onto an acyl carbon that is not activated.**
///    The nucleophile is the nitrogen or the oxygen of an amide, or an
///    aromatic carbon. The electrophile is the carbon of a carboxylic acid
///    or of an alkyl ester. These closures need an activated carbonyl: an
///    acyl halide, an anhydride, an aryl ester, an ester of an N–O
///    compound such as an N-hydroxysuccinimide ester, a thioester or an
///    acyl azole. An example is the oxazolone (azlactone) that an N-acyl
///    amino acid forms when a coupling reagent activates its carboxy
///    group.
///
/// ```
/// use mm_react::{BreakingBond, ElectrophileGeometry, Reactant, reactive_sites, ring_closures};
///
/// // 4-Chlorobutan-1-olate closes tetrahydrofuran: 5-exo-tet.
/// let mol = mm_parse::smiles::molecule("[O-]CCCCCl").unwrap();
/// let reactant = Reactant::new(&mol);
/// let closures = ring_closures(&reactant, &reactive_sites(&reactant));
/// assert_eq!(closures.len(), 1);
/// assert_eq!(closures[0].to_string(), "5-exo-tet");
/// assert!(closures[0].favoured);
/// ```
pub fn ring_closures(reactant: &Reactant, sites: &ReactiveSites) -> Vec<RingClosure> {
    let mol = reactant.molecule();
    let leaving = leaving_groups(reactant).into_iter().fold(
        AtomMap::new(mol, Vec::new()),
        |mut leaving, group| {
            leaving[group.carbon].push(group.atom);
            leaving
        },
    );
    let leaving = &leaving;
    let pi = reactant.pi_systems();
    sites
        .nucleophiles
        .iter()
        .flat_map(|nucleophile| {
            let distance = distances(mol, nucleophile.atom);
            sites.electrophiles.iter().filter_map(move |electrophile| {
                closure(mol, pi, nucleophile, electrophile, &distance, leaving)
            })
        })
        .collect()
}

/// Returns the ring closure from `nucleophile` to `electrophile`, or `None`
/// if the ring is too small or too large, if the kind of the electrophile
/// has no Baldwin class, or if a rule of [`ring_closures`] excludes the
/// pair. `leaving` gives the atoms of the leaving groups of each carbon.
fn closure(
    mol: &Molecule,
    pi: &PiSystems,
    nucleophile: &ReactiveSite,
    electrophile: &ReactiveSite,
    distance: &AtomMap<Option<usize>>,
    leaving: &AtomMap<Vec<AtomId>>,
) -> Option<RingClosure> {
    let steps = distance[electrophile.atom]?;
    let size = steps + 1;
    if !(SMALLEST..=LARGEST).contains(&size) {
        return None;
    }
    let atom = mol.atom(electrophile.atom);
    let (geometry, breaking) = breaking_bonds(atom, electrophile.kind, &leaving[atom.id()])?;
    if breaking.is_empty() {
        return None;
    }
    // The neighbours of the electrophile that are on a shortest path from
    // the nucleophile.
    let before: Vec<AtomRef<'_>> = atom
        .neighbours()
        .filter(|to| distance[to.id()] == Some(steps - 1))
        .collect();
    // A bond to `to` is in the ring if every shortest path passes
    // through `to`.
    let in_ring = |to: &AtomRef<'_>| before.iter().all(|other| other == to);
    let bond = if breaking.iter().all(in_ring) {
        BreakingBond::Endo
    } else {
        BreakingBond::Exo
    };
    let mode = Baldwin { bond, geometry };
    // The bonds that break, as bond ids.
    let broken: Vec<BondId> = atom
        .bonds()
        .filter(|(_, to)| breaking.contains(to))
        .map(|(bond, _)| bond.id())
        .collect();
    let from = mol.atom(nucleophile.atom);
    // The rules of `ring_closures` that exclude a pair, in their order.
    let rules = [
        size <= 4
            && (!has_path_without_pi(atom, distance, &broken)
                || conjugated(pi, from, nucleophile.kind, atom)),
        size == 3
            && geometry == ElectrophileGeometry::Trig
            && nucleophile.kind != SiteKind::Carbanion,
        is_onium_former(from) && !is_neighbouring_group(from, size, geometry),
        size <= 4 && electrophile.kind == SiteKind::LeavingGroup && bond == BreakingBond::Endo,
        splits_ring(atom, nucleophile.atom, size),
        acyl(atom) == Some(Acyl::Amide),
        is_weak_nucleophile(from, nucleophile.kind)
            && matches!(acyl(atom), Some(Acyl::Acid | Acyl::Ester)),
    ];
    if rules.contains(&true) {
        return None;
    }
    let size = u8::try_from(size).expect("the size is at most LARGEST");
    Some(RingClosure {
        nucleophile: nucleophile.atom,
        electrophile: electrophile.atom,
        size,
        mode,
        favoured: mode.is_favoured(size),
    })
}

/// Returns `true` if the oxygen or sulfur `atom`, which
/// [`is_onium_former`] accepts, can close a ring of `size` atoms onto an
/// electrophile of `geometry` as a neighbouring group: the electrophile is
/// tetrahedral, both neighbours of `atom` are saturated carbons, and an
/// oxygen closes a ring of 5 or 6 atoms.
fn is_neighbouring_group(atom: AtomRef<'_>, size: usize, geometry: ElectrophileGeometry) -> bool {
    geometry == ElectrophileGeometry::Tet
        && atom.neighbours().all(is_saturated_carbon)
        && (atom.is(Element::Sulfur) || (5..=6).contains(&size))
}

/// Returns `true` for an oxygen or a sulfur with no charge, no hydrogen and
/// two single bonds: the oxygen of an ether or of an ester, a thioether,
/// furan or thiophene. A bond from such an atom gives an oxonium or a
/// sulfonium ion that cannot lose a proton.
fn is_onium_former(atom: AtomRef<'_>) -> bool {
    matches!(atom.element(), Some(Element::Oxygen | Element::Sulfur))
        && atom.charge == 0
        && atom.hydrogen_count() == 0
        && atom.degree() == 2
        && atom
            .bonds()
            .all(|(bond, _)| bond.order() == BondOrder::Single)
}

/// The kind of an acyl carbon: a carbon with a C=O and a single bond to a
/// heteroatom.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Acyl {
    /// An acyl halide, an anhydride, an aryl ester, an ester of an N–O
    /// compound, a thioester or an acyl azole.
    Activated,
    /// An amide, a urea or a carbamate: a carbon with a nitrogen and no
    /// activating group.
    Amide,
    /// A carboxylic acid or a carboxylate.
    Acid,
    /// An ester of an alkyl alcohol, or a carbonate.
    Ester,
}

/// Returns the kind of the acyl carbon `atom`, or `None` if `atom` is not
/// a carbon with a C=O and a single bond to a nitrogen, an oxygen, a sulfur
/// or a halogen.
fn acyl(atom: AtomRef<'_>) -> Option<Acyl> {
    let oxo = atom
        .bonds()
        .any(|(bond, to)| bond.order() == BondOrder::Double && to.is(Element::Oxygen));
    if !atom.is(Element::Carbon) || !oxo {
        return None;
    }
    let groups: Vec<AtomRef<'_>> = atom
        .bonds()
        .filter(|(bond, _)| bond.order() == BondOrder::Single)
        .map(|(_, to)| to)
        // A wildcard is not a heteroatom. It has no effect on the kind of the
        // acyl carbon.
        .filter(
            |to| matches!(to.element(), Some(e) if e != Element::Carbon && e != Element::Hydrogen),
        )
        .collect();
    let kinds: Vec<Acyl> = groups.iter().map(|to| acyl_group(atom, *to)).collect();
    [Acyl::Activated, Acyl::Amide, Acyl::Ester, Acyl::Acid]
        .into_iter()
        .find(|kind| kinds.contains(kind))
}

/// Returns the kind that the heteroatom `group` gives to the acyl carbon
/// `carbon`.
fn acyl_group(carbon: AtomRef<'_>, group: AtomRef<'_>) -> Acyl {
    let others = || group.heavy_neighbours().filter(move |to| *to != carbon);
    let aromatic = |to: AtomRef<'_>| to.in_aromatic_ring(Aromaticity::default());
    match group.element() {
        // An acyl azole. A lactam in an aromatic ring, as in uracil, is an
        // amide.
        Some(Element::Nitrogen) if aromatic(group) && !aromatic(carbon) => Acyl::Activated,
        Some(Element::Nitrogen) => Acyl::Amide,
        Some(Element::Oxygen) if group.charge < 0 || group.hydrogen_count() > 0 => Acyl::Acid,
        Some(Element::Oxygen)
            if others().any(|to| {
                aromatic(to)
                    || matches!(to.element(), Some(Element::Nitrogen | Element::Oxygen))
                    || is_oxo_centre(to)
            }) =>
        {
            Acyl::Activated
        }
        Some(Element::Oxygen) => Acyl::Ester,
        _ => Acyl::Activated,
    }
}

/// Returns `true` for an atom with a double bond to an oxygen: the carbon
/// of a C=O, or a sulfur or a phosphorus with an oxo group.
fn is_oxo_centre(atom: AtomRef<'_>) -> bool {
    atom.bonds()
        .any(|(bond, to)| bond.order() == BondOrder::Double && to.is(Element::Oxygen))
}

/// Returns `true` for a nucleophile that closes a ring only onto an
/// activated acyl carbon: an aromatic carbon, or the nitrogen or the
/// oxygen of an amide.
fn is_weak_nucleophile(atom: AtomRef<'_>, kind: SiteKind) -> bool {
    let amide = |to: AtomRef<'_>| acyl(to) == Some(Acyl::Amide);
    let of_amide = match atom.element() {
        Some(Element::Oxygen) => atom
            .bonds()
            .any(|(bond, to)| bond.order() == BondOrder::Double && amide(to)),
        Some(Element::Nitrogen) => atom.charge == 0 && atom.neighbours().any(amide),
        _ => false,
    };
    kind == SiteKind::AromaticCarbon || of_amide
}

/// Returns `true` for a carbon with only single bonds.
fn is_saturated_carbon(atom: AtomRef<'_>) -> bool {
    atom.is(Element::Carbon)
        && atom
            .bonds()
            .all(|(bond, _)| bond.order() == BondOrder::Single)
}

/// Returns `true` if the nucleophile `atom` of `kind` and the electrophile
/// `to` are in one π system. An α carbon is in the π systems of its
/// neighbours, because the enolate that a base gives is in them.
fn conjugated(pi: &PiSystems, atom: AtomRef<'_>, kind: SiteKind, to: AtomRef<'_>) -> bool {
    let systems = |atom: AtomRef<'_>| pi.of(atom.id()).map(|(system, _)| system);
    let near: Vec<&PiSystem> = if kind == SiteKind::AlphaCarbon {
        atom.neighbours().flat_map(systems).collect()
    } else {
        systems(atom).collect()
    };
    systems(to).any(|system| near.iter().any(|other| std::ptr::eq(*other, system)))
}

/// Returns `true` if the new bond from `nucleophile` to `atom` splits a
/// ring of the molecule into two rings of 3 or 4 atoms each. The first of
/// these rings has `size` atoms.
fn splits_ring(atom: AtomRef<'_>, nucleophile: AtomId, size: usize) -> bool {
    size <= 4
        && atom
            .rings()
            .filter(|ring| ring.contains(nucleophile))
            .any(|ring| ring.len() + 2 - size <= 4)
}

/// Returns `true` if a shortest path from the nucleophile to `atom` has no
/// π bond, other than a bond of `broken`. A π bond is a double or a triple
/// bond, or a bond of an aromatic ring. `distance` gives the number of
/// bonds from the nucleophile to each atom.
fn has_path_without_pi(
    atom: AtomRef<'_>,
    distance: &AtomMap<Option<usize>>,
    broken: &[BondId],
) -> bool {
    match distance[atom.id()] {
        None => false,
        Some(0) => true,
        Some(steps) => atom.bonds().any(|(bond, to)| {
            let pi =
                bond.order() != BondOrder::Single || bond.in_aromatic_ring(Aromaticity::default());
            distance[to.id()] == Some(steps - 1)
                && (!pi || broken.contains(&bond.id()))
                && has_path_without_pi(to, distance, broken)
        }),
    }
}

/// Returns the geometry of the electrophile `atom` and the atoms at the
/// other end of the bonds that can break when a nucleophile attacks it, or
/// `None` if the kind of site has no Baldwin class. `leaving` are the atoms
/// of the leaving groups of `atom`.
fn breaking_bonds<'m>(
    atom: AtomRef<'m>,
    kind: SiteKind,
    leaving: &[AtomId],
) -> Option<(ElectrophileGeometry, Vec<AtomRef<'m>>)> {
    if !atom.is(Element::Carbon) {
        return None;
    }
    match kind {
        // An alkyl diazonium ion has no `LeavingGroup`. Its nitrogen is the
        // neighbour that is not carbon. A wildcard is not a leaving group.
        SiteKind::LeavingGroup if leaving.is_empty() => Some((
            ElectrophileGeometry::Tet,
            atom.heavy_neighbours()
                .filter(|to| to.element().is_some_and(|e| e != Element::Carbon))
                .collect(),
        )),
        // A leaving group in a three-membered ring with the carbon, as in an
        // episulfonium ion, opens the ring. Its closures have the names of
        // the closures of an epoxide.
        SiteKind::LeavingGroup if leaving.iter().any(|&id| in_three_ring(atom, id)) => Some((
            ElectrophileGeometry::Tet,
            three_ring_carbons(atom, |ring| leaving.iter().any(|id| ring.contains(id))),
        )),
        SiteKind::LeavingGroup => Some((
            ElectrophileGeometry::Tet,
            leaving.iter().map(|&id| atom.molecule().atom(id)).collect(),
        )),
        SiteKind::StrainedRing => Some((
            ElectrophileGeometry::Tet,
            three_ring_carbons(atom, |_| true),
        )),
        SiteKind::Carbonyl
        | SiteKind::Thiocarbonyl
        | SiteKind::Imine
        | SiteKind::Nitrile
        | SiteKind::ConjugateAcceptor => {
            let pi: Vec<(BondOrder, AtomRef<'_>)> = atom
                .bonds()
                .filter(|(bond, _)| bond.order() != BondOrder::Single)
                .map(|(bond, to)| (bond.order(), to))
                .collect();
            let geometry = if pi.iter().any(|(order, _)| *order == BondOrder::Triple) {
                ElectrophileGeometry::Dig
            } else {
                ElectrophileGeometry::Trig
            };
            Some((geometry, pi.into_iter().map(|(_, to)| to).collect()))
        }
        _ => None,
    }
}

/// Returns `true` if `atom` and the atom `other` are in one three-membered
/// ring.
fn in_three_ring(atom: AtomRef<'_>, other: AtomId) -> bool {
    atom.rings()
        .any(|ring| ring.len() == 3 && ring.atoms().contains(&other))
}

/// Returns the other carbons of the three-membered rings of `atom` that
/// `keep` accepts. `keep` takes the atoms of the ring.
fn three_ring_carbons<'m>(atom: AtomRef<'m>, keep: impl Fn(&[AtomId]) -> bool) -> Vec<AtomRef<'m>> {
    atom.rings()
        .filter(|ring| ring.len() == 3 && keep(ring.atoms()))
        .flat_map(|ring| ring.atoms())
        .map(|&id| atom.molecule().atom(id))
        .filter(|to| *to != atom && to.is(Element::Carbon))
        .collect()
}

/// Returns the number of bonds on the shortest path from `start` to each
/// atom, up to `LARGEST - 1` bonds. Atoms further away are `None`.
fn distances(mol: &Molecule, start: AtomId) -> AtomMap<Option<usize>> {
    let mut distance = AtomMap::new(mol, None);
    distance[start] = Some(0);
    let mut queue = VecDeque::from([(start, 0)]);
    while let Some((atom, steps)) = queue.pop_front() {
        if steps + 1 >= LARGEST {
            continue;
        }
        for to in mol.atom(atom).neighbours() {
            if distance[to.id()].is_none() {
                distance[to.id()] = Some(steps + 1);
                queue.push_back((to.id(), steps + 1));
            }
        }
    }
    distance
}
