//! The C=C bonds and the conjugated dienes of a molecule: [`alkenes`] and
//! [`dienes`].

use mm_core::{Aromaticity, AtomId, AtomRef, BondId, BondOrder, BondRef, Element, Geometry};

use crate::Reactant;

/// One C=C bond that is not in an aromatic ring, as [`alkenes`] gives it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Alkene {
    pub bond: BondId,
    /// The number and the positions of the substituents on the two carbons.
    pub substitution: AlkeneSubstitution,
    /// Whether the groups conjugated with the bond make it rich or poor in
    /// electrons.
    pub polarity: Polarity,
}

/// The number and the positions of the substituents on the two carbons of
/// a C=C. A substituent is a neighbour that is not hydrogen.
///
/// The type does not derive `Ord`, because [`Vicinal`](Self::Vicinal) is
/// either [`Cis`](Self::Cis) or [`Trans`](Self::Trans). Use
/// [`count`](Self::count) to compare the substitution of two alkenes, as
/// Zaitsev's rule does.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum AlkeneSubstitution {
    /// No substituents: ethene.
    Unsubstituted,
    /// One substituent.
    Mono,
    /// Two substituents on the same carbon.
    Geminal,
    /// Two substituents, one on each carbon, on the same side.
    Cis,
    /// Two substituents, one on each carbon, on opposite sides.
    Trans,
    /// Three substituents.
    Tri,
    /// Four substituents.
    Tetra,
    /// Two substituents, one on each carbon, with no stated geometry.
    Vicinal,
}

impl AlkeneSubstitution {
    /// Returns the substitution for `first` substituents on one carbon and
    /// `second` on the other, with `geometry` the relation of the two
    /// substituents when each carbon has one.
    ///
    /// A count above 2 counts as 2.
    pub(crate) fn from_counts(first: usize, second: usize, geometry: Option<Geometry>) -> Self {
        match (first.min(2), second.min(2)) {
            (0, 0) => AlkeneSubstitution::Unsubstituted,
            (0, 1) | (1, 0) => AlkeneSubstitution::Mono,
            (0, 2) | (2, 0) => AlkeneSubstitution::Geminal,
            (1, 1) => match geometry {
                Some(Geometry::Cis) => AlkeneSubstitution::Cis,
                Some(Geometry::Trans) => AlkeneSubstitution::Trans,
                None => AlkeneSubstitution::Vicinal,
            },
            (1, 2) | (2, 1) => AlkeneSubstitution::Tri,
            _ => AlkeneSubstitution::Tetra,
        }
    }

    /// Returns the number of substituents, from 0 to 4.
    pub const fn count(self) -> u8 {
        match self {
            AlkeneSubstitution::Unsubstituted => 0,
            AlkeneSubstitution::Mono => 1,
            AlkeneSubstitution::Geminal
            | AlkeneSubstitution::Cis
            | AlkeneSubstitution::Trans
            | AlkeneSubstitution::Vicinal => 2,
            AlkeneSubstitution::Tri => 3,
            AlkeneSubstitution::Tetra => 4,
        }
    }

    /// Returns the name of the substitution, for example `trisubstituted`.
    pub const fn name(self) -> &'static str {
        match self {
            AlkeneSubstitution::Unsubstituted => "unsubstituted",
            AlkeneSubstitution::Mono => "monosubstituted",
            AlkeneSubstitution::Geminal => "geminal",
            AlkeneSubstitution::Cis => "cis",
            AlkeneSubstitution::Trans => "trans",
            AlkeneSubstitution::Tri => "trisubstituted",
            AlkeneSubstitution::Tetra => "tetrasubstituted",
            AlkeneSubstitution::Vicinal => "vicinal",
        }
    }
}

/// The effect on a C=C of the donor and acceptor groups conjugated with it.
///
/// The order is the order of electron density: `ElectronPoor` is the
/// lowest.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Polarity {
    /// An acceptor group withdraws electrons from the bond: an enone, an
    /// acrylate, acrylonitrile. The bond reacts with nucleophiles and is a
    /// good dienophile.
    ElectronPoor,
    /// No group has a large effect: ethene, propene, tetramethylethylene,
    /// butadiene, styrene, vinyl chloride.
    Neutral,
    /// A donor group pushes electrons into the bond: an enol ether, an
    /// enamine, a silyl enol ether. Alkyl groups alone do not make a bond
    /// electron-rich: tetramethylethylene is neutral.
    ElectronRich,
}

impl Polarity {
    /// Returns the name of the polarity, for example `electron-poor`.
    pub const fn name(self) -> &'static str {
        match self {
            Polarity::ElectronPoor => "electron-poor",
            Polarity::Neutral => "neutral",
            Polarity::ElectronRich => "electron-rich",
        }
    }
}

/// One pair of C=C bonds joined by a single bond between carbons, as
/// [`dienes`] gives it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Diene {
    /// The four carbons, in order along the chain. The second and the third
    /// are bonded by the single bond.
    pub atoms: [AtomId; 4],
    /// Whether the diene can take the s-cis conformation that the
    /// Diels–Alder reaction needs.
    pub s_cis: SCis,
}

/// Whether a diene can take the s-cis conformation, in which the two double
/// bonds are on the same side of the single bond.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SCis {
    /// A ring holds the diene s-cis: cyclopentadiene, cyclohexa-1,3-diene,
    /// 1,2-dimethylenecyclohexane.
    Locked,
    /// The single bond is not in a ring, or only in rings of more than 9
    /// atoms, so the diene can turn to s-cis.
    Reachable,
    /// A ring holds the diene s-trans: a diene with one double bond in a
    /// ring and the other outside that ring, as in 3-methylenecyclohexene,
    /// or a diene across two rings (a heteroannular diene).
    Impossible,
}

impl SCis {
    /// Returns the name of the value, for example `locked s-cis`.
    pub const fn name(self) -> &'static str {
        match self {
            SCis::Locked => "locked s-cis",
            SCis::Reachable => "can turn to s-cis",
            SCis::Impossible => "held s-trans",
        }
    }
}

/// The largest ring in which a double bond is always cis. A ring of eight
/// atoms can hold a trans double bond (trans-cyclooctene).
const LARGEST_CIS_RING: usize = 7;

/// The largest ring that holds the bonds of its atoms in place. In a ring
/// of 10 or more atoms, a bond of the ring can turn far enough that a diene
/// becomes s-cis or s-trans, and that a hydrogen on one ring atom becomes
/// anti-periplanar to a group on the next ring atom. MMFF94 conformers show
/// this for 1,3-cyclododecadiene, 3-methylenecyclododecene and
/// trans-2-methylcyclodecyl bromide.
pub(crate) const LARGEST_RIGID_RING: usize = 9;

/// The limits of [`Polarity`], in units of β. See [`alkenes`].
///
/// The limits come from a comparison with 135 alkenes in
/// `tests/polarity.rs`. One, two or more alkyl groups give at most 0.72,
/// and an ether oxygen or an amine nitrogen gives at least 0.77. Among the
/// acceptors, methacrylonitrile has the highest value (−0.30), and among
/// the alkenes with no acceptor, tetrachloroethylene has the lowest
/// (−0.23).
const RICH: f64 = 0.75;
const POOR: f64 = -0.25;

/// Returns the C=C bonds of the molecule of `reactant` that are not in an
/// aromatic ring, in order of bond.
///
/// Each double bond of an allene is a separate alkene.
///
/// # Substitution
///
/// A substituent is a neighbour of either carbon that is not hydrogen and
/// is not the other carbon. With one substituent on each carbon, the
/// geometry comes from the stated stereo of the bond. In a ring of 7 atoms
/// or fewer, the two substituents are the ring atoms, and they are always
/// cis. Otherwise the substitution is
/// [`Vicinal`](AlkeneSubstitution::Vicinal).
///
/// # Polarity
///
/// The polarity comes from the Hückel calculation of
/// [`Reactant::pi_systems`]. For each carbon of the bond, the calculation
/// gives the cost of the bond to an electrophile at that carbon and the
/// cost of the bond to a nucleophile ([`mm_algo::PiAtom`]). The method
/// takes the lowest cost of each kind over the two carbons, and subtracts
/// the electrophile cost from the nucleophile cost. A donor group lowers
/// the electrophile cost, and an acceptor group lowers the nucleophile
/// cost. The difference is 0 for ethene, butadiene and styrene, 0.4 for
/// propene, 0.7 for isobutylene and tetramethylethylene, 0.8 for methyl
/// vinyl ether, 1.3 for an enamine, −0.5 for acrylonitrile and −0.9 for
/// methyl vinyl ketone. A difference above 0.75 is
/// [`ElectronRich`](Polarity::ElectronRich), and a difference below −0.25
/// is [`ElectronPoor`](Polarity::ElectronPoor). The bond is
/// [`Neutral`](Polarity::Neutral) if the π system is too large for the
/// calculation.
///
/// A sulfur, the oxygen of an aryl ether and the nitrogen of a carbazole
/// give less than 0.75, so a vinyl sulfide, phenyl vinyl ether and
/// N-vinylcarbazole are neutral.
///
/// ```
/// use mm_react::{AlkeneSubstitution, Polarity, Reactant, alkenes};
///
/// // Methyl vinyl ketone.
/// let mol = mm_parse::smiles::molecule("C=CC(C)=O").unwrap();
/// let found = alkenes(&Reactant::new(&mol));
/// assert_eq!(found.len(), 1);
/// assert_eq!(found[0].substitution, AlkeneSubstitution::Mono);
/// assert_eq!(found[0].polarity, Polarity::ElectronPoor);
/// ```
pub fn alkenes(reactant: &Reactant) -> Vec<Alkene> {
    reactant
        .molecule()
        .bonds()
        .filter(|&bond| is_alkene(bond))
        .map(|bond| {
            let (a, b) = bond.ends();
            let first: Vec<AtomRef<'_>> = substituents(a, b).collect();
            let second: Vec<AtomRef<'_>> = substituents(b, a).collect();
            let geometry = match (first.as_slice(), second.as_slice()) {
                ([x], [y]) => bond
                    .geometry(x.id(), y.id())
                    .or_else(|| in_small_ring(bond).then_some(Geometry::Cis)),
                _ => None,
            };
            Alkene {
                bond: bond.id(),
                substitution: AlkeneSubstitution::from_counts(first.len(), second.len(), geometry),
                polarity: polarity(reactant, a.id(), b.id()),
            }
        })
        .collect()
}

/// Returns the conjugated dienes of the molecule of `reactant`: each pair
/// of C=C bonds, not in an aromatic ring, that a single bond between two
/// carbons joins. The dienes are in order of the single bond.
///
/// A triene has two dienes. A cross-conjugated triene, such as
/// 3-methylenepenta-1,4-diene, has a diene for each pair of conjugated
/// double bonds.
///
/// # s-cis
///
/// If the single bond is not in a ring, the diene is
/// [`Reachable`](SCis::Reachable). Otherwise the smallest ring that
/// contains the single bond decides. If that ring has more than 9 atoms,
/// the single bond can turn, and the diene is
/// [`Reachable`](SCis::Reachable). In a smaller ring, the two double bonds
/// are on the same side of the single bond if both of them are in that
/// ring, or if neither is: the diene is [`Locked`](SCis::Locked). If only
/// one of them is in that ring, the ring holds the diene s-trans: it is
/// [`Impossible`](SCis::Impossible).
///
/// ```
/// use mm_react::{Reactant, SCis, dienes};
///
/// // Cyclopentadiene.
/// let mol = mm_parse::smiles::molecule("C1=CCC=C1").unwrap();
/// let found = dienes(&Reactant::new(&mol));
/// assert_eq!(found.len(), 1);
/// assert_eq!(found[0].s_cis, SCis::Locked);
/// ```
pub fn dienes(reactant: &Reactant) -> Vec<Diene> {
    reactant
        .molecule()
        .bonds()
        .filter(|bond| {
            let (b, c) = bond.ends();
            bond.order() == BondOrder::Single && b.is(Element::Carbon) && c.is(Element::Carbon)
        })
        .flat_map(|single| {
            let (b, c) = single.ends();
            alkene_partners(b)
                .flat_map(move |first| alkene_partners(c).map(move |second| (first, second)))
                .map(move |((first, a), (second, d))| Diene {
                    atoms: [a.id(), b.id(), c.id(), d.id()],
                    s_cis: s_cis(single, first.id(), second.id()),
                })
        })
        .collect()
}

/// Returns `true` if `bond` is a C=C that is not in an aromatic ring.
fn is_alkene(bond: BondRef<'_>) -> bool {
    let (a, b) = bond.ends();
    bond.order() == BondOrder::Double
        && a.is(Element::Carbon)
        && b.is(Element::Carbon)
        && !bond.in_aromatic_ring(Aromaticity::default())
}

/// Returns the number of heavy atoms bonded to `atom` by a single bond. For
/// a carbon of a C=C, the other carbon of the C=C is not counted, because
/// its bond is double.
///
/// ```
/// use mm_react::single_bonded_substituents;
///
/// // 2-Methylbut-2-ene: C2 has two methyl groups, C3 has one.
/// let mol = mm_parse::smiles::molecule("CC(C)=CC").unwrap();
/// let atoms: Vec<_> = mol.atoms().collect();
/// assert_eq!(single_bonded_substituents(atoms[1]), 2);
/// assert_eq!(single_bonded_substituents(atoms[3]), 1);
/// ```
pub fn single_bonded_substituents(atom: AtomRef<'_>) -> u8 {
    let count = atom
        .bonds()
        .filter(|(bond, to)| bond.order() == BondOrder::Single && !to.is(Element::Hydrogen))
        .count();
    u8::try_from(count).expect("an atom has few neighbours")
}

/// Iterates over the C=C bonds of `atom` that are not in an aromatic ring,
/// each with the atom at its other end.
fn alkene_partners(atom: AtomRef<'_>) -> impl Iterator<Item = (BondRef<'_>, AtomRef<'_>)> {
    atom.bonds().filter(|&(bond, _)| is_alkene(bond))
}

/// Iterates over the neighbours of `atom` that are not hydrogen and are not
/// `other`.
pub(crate) fn substituents<'m>(
    atom: AtomRef<'m>,
    other: AtomRef<'m>,
) -> impl Iterator<Item = AtomRef<'m>> {
    atom.heavy_neighbours().filter(move |to| *to != other)
}

/// Returns `true` if `bond` is in a ring in which a double bond is always
/// cis.
pub(crate) fn in_small_ring(bond: BondRef<'_>) -> bool {
    bond.rings().any(|ring| ring.len() <= LARGEST_CIS_RING)
}

/// Returns the polarity of the C=C between `a` and `b`.
fn polarity(reactant: &Reactant, a: AtomId, b: AtomId) -> Polarity {
    let pi = reactant.pi_systems();
    let lowest = |cost: fn(&mm_algo::PiSystems, AtomId) -> mm_algo::Cost| {
        [a, b]
            .into_iter()
            .filter_map(|atom| cost(pi, atom).energy())
            .reduce(f64::min)
    };
    let giving = lowest(mm_algo::PiSystems::electrophile_cost);
    let taking = lowest(mm_algo::PiSystems::nucleophile_cost);
    match giving.zip(taking).map(|(giving, taking)| taking - giving) {
        Some(difference) if difference > RICH => Polarity::ElectronRich,
        Some(difference) if difference < POOR => Polarity::ElectronPoor,
        Some(_) | None => Polarity::Neutral,
    }
}

/// Returns whether a diene can be s-cis, where `single` is its single bond
/// and `first` and `second` are its double bonds.
fn s_cis(single: BondRef<'_>, first: BondId, second: BondId) -> SCis {
    // The rings are smallest first.
    match single.rings().next() {
        None => SCis::Reachable,
        Some(ring) if ring.len() > LARGEST_RIGID_RING => SCis::Reachable,
        Some(ring) if ring.bonds().contains(&first) == ring.bonds().contains(&second) => {
            SCis::Locked
        }
        Some(_) => SCis::Impossible,
    }
}
