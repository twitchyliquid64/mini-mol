//! The rings of a molecule, calculated from its bonds when it is built.
//!
//! The module gives two views of the rings. The second is derived from the
//! first:
//!
//! - **Ring systems.** A ring system is a biconnected component of the
//!   molecular graph: a block that stays connected when any one atom is
//!   removed. A component with only one bond is not a ring and is
//!   excluded. Each bond is in at most one ring system. The skeleton of
//!   naphthalene is one system, and so is the skeleton of norbornane. A
//!   spiro atom joins two systems. The ring systems are determined by the
//!   bonds only, with no arbitrary choice.
//! - **Rings.** The rings are the *relevant cycles*: every cycle that is not
//!   the sum of shorter cycles. The sum of two cycles is the symmetric
//!   difference of their bond sets, so a bond in both cycles cancels. The
//!   relevant cycles are the union of all smallest sets of smallest rings
//!   (SSSR). Where an SSSR must make an arbitrary choice between equivalent
//!   rings, the relevant cycles include all of them. For example, cubane
//!   has 6 square faces, but an SSSR contains only 5. The number of rings
//!   is at least the cycle rank (the number of bonds, minus the number of
//!   atoms, plus the number of connected components) and is sometimes
//!   larger. For example, bicyclo[2.2.2]octane has a cycle rank of 2 but 3
//!   equivalent six-membered rings. The algorithm is that of Vismara
//!   (1997).
//!
//! A ring and a ring system each have their own id type, as an atom and a
//! bond do: [`RingId`] and [`RingSystemId`]. A ring refers to its system by
//! id ([`Ring::system`]), a system lists its rings by id
//! ([`RingSystem::rings`]), and the molecule returns the ring or system for
//! an id ([`Molecule::ring`], [`Molecule::ring_system`]). The two id types
//! are distinct from each other and from integers. A molecule usually has
//! fewer systems than rings, so the index of a ring is not related to the
//! index of a system. To store a value for each ring or each system, use a
//! [`RingMap`] or a [`RingSystemMap`].
//!
//! Each ring and ring system also has two aromaticity results: the
//! aromaticity that the source specified, from
//! [`Bond::is_stated_aromatic`](crate::Bond::is_stated_aromatic), and the result of
//! Hückel's rule, which this module calculates ([`Huckel`]).

use std::collections::HashSet;

use crate::{
    AtomId, AtomMap, BondId, BondMap, BondOrder, Element, Molecule, RingMap, RingSystemMap,
    molecule::AtomRef,
};

/// The identifier of one ring of a [`Molecule`].
///
/// Like an [`AtomId`], a `RingId` is created only by the molecule and is
/// valid only for the molecule that created it. [`Molecule::ring`] returns
/// the ring.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct RingId(pub(crate) u32);

impl RingId {
    /// Returns the index of the ring in [`Molecule::rings`], starting at 0.
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// The identifier of one ring system of a [`Molecule`], as a [`RingId`]
/// is for a ring. [`Molecule::ring_system`] returns the system.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct RingSystemId(pub(crate) u32);

impl RingSystemId {
    /// Returns the index of the system in [`Molecule::ring_systems`],
    /// starting at 0.
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// One ring of a molecule.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Ring {
    id: RingId,
    atoms: Vec<AtomId>,
    bonds: Vec<BondId>,
    system: RingSystemId,
    stated_aromatic: bool,
    huckel: Huckel,
    pi_electrons: Option<u32>,
}

impl Ring {
    /// Returns the id of this ring in its molecule.
    pub fn id(&self) -> RingId {
        self.id
    }

    /// Returns the atoms in order around the ring. The first atom has the
    /// lowest id. The second is the one of its two ring neighbours with the
    /// lower id.
    pub fn atoms(&self) -> &[AtomId] {
        &self.atoms
    }

    /// Returns the bonds in order around the ring. Bond `i` joins atoms `i`
    /// and `i + 1` of [`atoms`](Self::atoms), and the last bond joins the
    /// last atom to the first.
    pub fn bonds(&self) -> &[BondId] {
        &self.bonds
    }

    /// Returns the number of atoms, which is also the number of bonds.
    pub fn len(&self) -> usize {
        self.atoms.len()
    }

    /// Returns `false` always, because a ring has at least three atoms.
    /// The method exists to satisfy the Clippy `len_without_is_empty` lint.
    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }

    pub fn contains(&self, atom: AtomId) -> bool {
        self.atoms.contains(&atom)
    }

    /// Returns the id of the ring system that contains this ring.
    /// [`Molecule::ring_system`] returns the system for the id.
    pub fn system(&self) -> RingSystemId {
        self.system
    }

    /// Returns whether the source marked every bond of this ring as
    /// aromatic.
    pub fn is_stated_aromatic(&self) -> bool {
        self.stated_aromatic
    }

    /// Returns whether the ring is aromatic by Hückel's rule.
    ///
    /// The ring is aromatic if the rule holds for the ring alone, for the
    /// ring together with a ring that shares a bond with it, or for its
    /// complete ring system. Some rings are aromatic only in combination.
    /// The two rings of azulene have 5 and 7 π electrons separately and 10
    /// together. In indolizine, the six-membered ring shares the lone pair
    /// of the bridgehead nitrogen with the five-membered ring, so it has 7
    /// π electrons alone and the pair has 10.
    pub fn huckel(&self) -> Huckel {
        self.huckel
    }

    /// Returns whether the ring is aromatic by `rule`.
    ///
    /// A ring with an unknown result of Hückel's rule ([`Huckel::Unknown`])
    /// is aromatic only if `rule` accepts the aromaticity of the source and
    /// the source marked the ring as aromatic.
    pub fn is_aromatic(&self, rule: Aromaticity) -> bool {
        let huckel = self.huckel == Huckel::Aromatic;
        match rule {
            Aromaticity::Huckel => huckel,
            Aromaticity::StatedOrHuckel => huckel || self.stated_aromatic,
        }
    }

    /// Returns a description of the aromaticity of the ring, from the source
    /// and from Hückel's rule, for a report to the user. If the two
    /// disagree, the description says so. An example is `aromatic by
    /// Hückel's rule, though not written so`.
    pub fn aromaticity_description(&self) -> &'static str {
        match (self.stated_aromatic, self.huckel) {
            (true, Huckel::Aromatic) => "aromatic",
            (false, Huckel::NotAromatic) => "not aromatic",
            (false, Huckel::Aromatic) => "aromatic by Hückel's rule, though not written so",
            (true, Huckel::NotAromatic) => "written aromatic, though not by Hückel's rule",
            (true, Huckel::Unknown) => "written aromatic; Hückel's rule undecided",
            (false, Huckel::Unknown) => "not written aromatic; Hückel's rule undecided",
        }
    }

    /// Returns the number of π electrons of the atoms of this ring alone,
    /// counted by the rules on [`Huckel`].
    ///
    /// Examples are 6 for benzene and pyrrole, 4 for cyclobutadiene, and 5
    /// and 7 for the two rings of azulene. An atom with a double bond to an
    /// atom of a fused ring still contributes 1, so each ring of naphthalene
    /// has 6.
    ///
    /// Returns `None` if an atom has no p orbital to contribute, as for a
    /// CH₂. Also returns `None` if an atom with only single bonds has an
    /// unknown hydrogen count ([`Molecule::infer_hydrogens`]).
    ///
    /// # Examples
    ///
    /// ```
    /// use mm_core::{BondOrder, Element, Huckel, Hydrogens, MoleculeBuilder};
    ///
    /// // Benzene, in one of its Kekulé forms.
    /// let mut b = MoleculeBuilder::new();
    /// let atoms: Vec<_> = (0..6).map(|_| b.add_atom(Element::Carbon)).collect();
    /// for i in 0..6 {
    ///     let order = if i % 2 == 0 { BondOrder::Double } else { BondOrder::Single };
    ///     b.add_bond(atoms[i], atoms[(i + 1) % 6], order)?;
    /// }
    /// let benzene = b.build(Hydrogens::Infer)?;
    /// let ring = &benzene.rings()[0];
    /// assert_eq!(ring.pi_electrons(), Some(6));
    /// assert_eq!(ring.huckel(), Huckel::Aromatic);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn pi_electrons(&self) -> Option<u32> {
        self.pi_electrons
    }
}

/// A ring system: a single ring, or a set of fused or bridged rings that
/// share bonds.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RingSystem {
    id: RingSystemId,
    atoms: Vec<AtomId>,
    bonds: Vec<BondId>,
    rings: Vec<RingId>,
    huckel: Huckel,
    pi_electrons: Option<u32>,
}

impl RingSystem {
    /// Returns the id of this system in its molecule.
    pub fn id(&self) -> RingSystemId {
        self.id
    }

    /// Returns the atoms of the system, sorted by id.
    pub fn atoms(&self) -> &[AtomId] {
        &self.atoms
    }

    /// Returns the bonds of the system, sorted by id. Every bond is in a
    /// ring.
    pub fn bonds(&self) -> &[BondId] {
        &self.bonds
    }

    /// Returns the ids of the rings of this system, smallest ring first.
    /// [`Molecule::rings_of`] returns the rings.
    pub fn rings(&self) -> &[RingId] {
        &self.rings
    }

    /// Returns the result of Hückel's rule for the complete system, with
    /// all its atoms counted together.
    pub fn huckel(&self) -> Huckel {
        self.huckel
    }

    /// Returns the number of π electrons of the complete system, with each
    /// atom counted once. Examples are 10 for naphthalene and for azulene.
    /// Returns `None` in the same cases as [`Ring::pi_electrons`].
    pub fn pi_electrons(&self) -> Option<u32> {
        self.pi_electrons
    }
}

impl RingSystem {
    /// Returns every isomorphism from a skeleton graph to this ring system.
    ///
    /// An isomorphism maps each skeleton atom to one atom of the system and
    /// each skeleton bond to one bond. Elements and bond orders are ignored.
    ///
    /// `skeleton` lists the bonds of the skeleton as pairs of atom numbers,
    /// which start at 0. Each returned mapping is a vector in which entry
    /// `t` is the image of skeleton atom `t`, as an index into
    /// [`atoms`](RingSystem::atoms).
    ///
    /// The result is empty if the skeleton does not have the same number of
    /// atoms and bonds as this system, if no isomorphism exists, or if the
    /// skeleton is not connected. A symmetric skeleton has more than one
    /// isomorphism. The result contains all of them, up to a maximum of
    /// `limit`.
    pub fn skeleton_mappings(
        &self,
        mol: &Molecule,
        skeleton: &[(usize, usize)],
        limit: usize,
    ) -> Vec<Vec<usize>> {
        let n = self.atoms.len();
        let size = skeleton
            .iter()
            .map(|&(a, b)| a.max(b) + 1)
            .max()
            .unwrap_or(0);
        if size != n || skeleton.len() != self.bonds.len() {
            return Vec::new();
        }
        let mut adjacent = vec![vec![false; n]; n];
        for &id in &self.bonds {
            let (a, b) = mol.bond(id).atoms();
            let index = |atom| {
                self.atoms
                    .binary_search(&atom)
                    .expect("an atom of the system")
            };
            let (a, b) = (index(a), index(b));
            adjacent[a][b] = true;
            adjacent[b][a] = true;
        }
        let mut linked = vec![vec![false; n]; n];
        for &(a, b) in skeleton {
            linked[a][b] = true;
            linked[b][a] = true;
        }
        let degree = |rows: &[Vec<bool>], i: usize| rows[i].iter().filter(|&&b| b).count();
        let wanted: Vec<usize> = (0..n).map(|i| degree(&linked, i)).collect();
        let have: Vec<usize> = (0..n).map(|i| degree(&adjacent, i)).collect();
        let mut sorted_wanted = wanted.clone();
        let mut sorted_have = have.clone();
        sorted_wanted.sort_unstable();
        sorted_have.sort_unstable();
        if sorted_wanted != sorted_have {
            return Vec::new();
        }

        // Order the skeleton atoms by a search outwards from atom 0. Each atom
        // after the first then has a neighbour that is mapped before it.
        let mut order = vec![0];
        let mut seen = vec![false; n];
        seen[0] = true;
        let mut next = 0;
        while next < order.len() {
            for j in 0..n {
                if linked[order[next]][j] && !seen[j] {
                    seen[j] = true;
                    order.push(j);
                }
            }
            next += 1;
        }
        if order.len() != n {
            return Vec::new();
        }

        let mut search = SkeletonSearch {
            order: &order,
            linked: &linked,
            adjacent: &adjacent,
            wanted: &wanted,
            have: &have,
            limit,
            image: vec![usize::MAX; n],
            used: vec![false; n],
            found: Vec::new(),
        };
        search.extend(0);
        search.found
    }
}

/// The backtracking search that implements
/// [`RingSystem::skeleton_mappings`].
struct SkeletonSearch<'a> {
    order: &'a [usize],
    linked: &'a [Vec<bool>],
    adjacent: &'a [Vec<bool>],
    wanted: &'a [usize],
    have: &'a [usize],
    limit: usize,
    /// The image of each skeleton atom that is mapped so far.
    image: Vec<usize>,
    /// Whether each system atom is already the image of a skeleton atom.
    used: Vec<bool>,
    found: Vec<Vec<usize>>,
}

impl SkeletonSearch<'_> {
    /// Maps `order[k..]` in every way that is consistent with the atoms
    /// already mapped.
    fn extend(&mut self, k: usize) {
        if self.found.len() >= self.limit {
            return;
        }
        let Some(&t) = self.order.get(k) else {
            self.found.push(self.image.clone());
            return;
        };
        for s in 0..self.adjacent.len() {
            if self.used[s] || self.have[s] != self.wanted[t] {
                continue;
            }
            let fits = self.order[..k]
                .iter()
                .all(|&u| self.linked[t][u] == self.adjacent[s][self.image[u]]);
            if !fits {
                continue;
            }
            self.image[t] = s;
            self.used[s] = true;
            self.extend(k + 1);
            self.used[s] = false;
            self.image[t] = usize::MAX;
        }
    }
}

/// The result of Hückel's rule for a set of atoms.
///
/// The rule requires a planar, closed loop in which every atom contributes
/// a p orbital and which has 4n + 2 π electrons (2, 6, 10, ...).
///
/// Planarity is assumed, because the molecule has no coordinates to check.
/// The π electrons are counted from the graph, by the usual rules:
///
/// - An atom with a double or triple bond to an atom of the same ring
///   system contributes 1.
/// - A carbon with a double bond only to an atom outside the ring system,
///   as in a C=O, contributes 0. The outside atom draws the π electrons
///   away from the ring. A carbon with a double bond to an outside carbon
///   is the exception: it interrupts the loop, as in `C=C1NC=CN1`.
/// - An atom of another element with a double or triple bond only to atoms
///   outside the ring system interrupts the loop. Examples are the sulfur
///   of a sulfone or a sulfoxide and the phosphorus of a P=O. Such an atom
///   is not planar and has no p orbital for the ring.
/// - An atom with only single bonds contributes its lone pair, 2, if it is
///   a neutral group 15 atom with three bonds (N, P), a neutral group 16
///   atom with two bonds (O, S), as in pyrrole, furan and thiophene, or a
///   group 14 anion with three bonds (C⁻). It contributes 0, an empty p
///   orbital, if it is a neutral group 13 atom with three bonds (B) or a
///   group 14 cation with three bonds (C⁺). The bond counts include
///   hydrogens but not bonds to a metal. A heme nitrogen is an N⁻ that
///   donates one lone pair to the ring and the other to the iron. It is
///   often drawn neutral, and it contributes 2 in both cases.
/// - Any other atom, such as a CH₂, interrupts the loop, and the ring is
///   not aromatic.
///
/// This is one of several models of aromaticity. Toolkits differ in the
/// edge cases (exocyclic double bonds, large rings, unusual atoms), so the
/// result can disagree with the aromaticity that a source specifies.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Huckel {
    Aromatic,
    NotAromatic,
    /// The result depends on an atom with an unknown hydrogen count. A
    /// ring atom with only single bonds is a CH₂ or has a lone pair,
    /// depending on its hydrogens. [`Molecule::infer_hydrogens`] makes the
    /// counts known.
    Unknown,
}

/// The rule that decides whether a ring is aromatic.
///
/// The functional groups, the reactive sites, the substructure search and
/// the hybridisation all use [`Aromaticity::default`], so that they agree
/// about every ring.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Aromaticity {
    /// The ring is aromatic if it is aromatic by Hückel's rule
    /// ([`Ring::huckel`]). The aromaticity of the source is not used. The
    /// result therefore does not depend on how the molecule was written:
    /// a Kekulé form and an aromatic form of the same molecule give the
    /// same result. This is the default.
    #[default]
    Huckel,
    /// The ring is aromatic if the source marked it as aromatic
    /// ([`Ring::is_stated_aromatic`]) or if it is aromatic by Hückel's rule.
    /// Use this rule to accept the aromaticity of a trusted source, such as
    /// the CCD, for a ring where Hückel's rule fails or is undecided.
    StatedOrHuckel,
}

/// All ring data of a molecule, stored in its [`Molecule`].
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct Rings {
    pub(crate) rings: RingMap<Ring>,
    pub(crate) systems: RingSystemMap<RingSystem>,
    /// For each atom, the rings that contain it.
    pub(crate) by_atom: AtomMap<Vec<RingId>>,
    /// For each atom, the ring systems that contain it. A spiro atom has
    /// two.
    pub(crate) systems_by_atom: AtomMap<Vec<RingSystemId>>,
    /// For each bond, its ring system.
    pub(crate) by_bond: BondMap<Option<RingSystemId>>,
}

impl Rings {
    /// Finds the rings of `mol`. The `rings` field of `mol` is not yet set
    /// and is not read.
    pub(crate) fn find(mol: &Molecule) -> Rings {
        let mut systems: Vec<RingSystem> = ring_systems(mol)
            .into_iter()
            .map(|mut bonds| {
                bonds.sort_unstable();
                let mut atoms: Vec<AtomId> = bonds
                    .iter()
                    .flat_map(|&b| {
                        let (x, y) = mol.bonds[b].atoms();
                        [x, y]
                    })
                    .collect();
                atoms.sort_unstable();
                atoms.dedup();
                RingSystem {
                    // Set after the systems are sorted.
                    id: RingSystemId(0),
                    atoms,
                    bonds: bonds.into_iter().map(|b| BondId(b as u32)).collect(),
                    rings: Vec::new(),
                    huckel: Huckel::Unknown,
                    pi_electrons: None,
                }
            })
            .collect();
        systems.sort_by_key(|s| s.atoms[0]);

        let mut rings = Vec::new();
        for (index, system) in systems.iter_mut().enumerate() {
            system.id = RingSystemId(index as u32);
            for atoms in relevant_cycles(mol, system) {
                rings.push(ring(mol, atoms, system.id));
            }
        }
        rings.sort_by(|a, b| (a.len(), &a.atoms).cmp(&(b.len(), &b.atoms)));

        let mut by_atom = AtomMap::new(mol, Vec::new());
        for (index, ring) in rings.iter_mut().enumerate() {
            ring.id = RingId(index as u32);
            systems[ring.system.index()].rings.push(ring.id);
            for atom in &ring.atoms {
                by_atom[*atom].push(ring.id);
            }
        }
        let mut by_bond = BondMap::new(mol, None);
        let mut systems_by_atom = AtomMap::new(mol, Vec::new());
        for system in &systems {
            for bond in &system.bonds {
                by_bond[*bond] = Some(system.id);
            }
            for atom in &system.atoms {
                systems_by_atom[*atom].push(system.id);
            }
        }

        let mut found = Rings {
            rings: rings.into(),
            systems: systems.into(),
            by_atom,
            systems_by_atom,
            by_bond,
        };
        found.assess(mol);
        found
    }

    /// Applies Hückel's rule to every ring and ring system. `mol` must be
    /// the molecule that these rings belong to.
    pub(crate) fn assess(&mut self, mol: &Molecule) {
        let mut in_system = AtomMap::new(mol, false);
        for system in self.systems.values_mut() {
            for atom in &system.atoms {
                in_system[*atom] = true;
            }
            let count = pi_count(mol, &system.atoms, &in_system);
            system.pi_electrons = count.ok();
            system.huckel = huckel(count);
            for &ring in &system.rings {
                let count = pi_count(mol, &self.rings[ring].atoms, &in_system);
                let ring = &mut self.rings[ring];
                ring.pi_electrons = count.ok();
                ring.huckel = either(huckel(count), system.huckel);
            }

            // Check each pair of rings that share a bond as one unit.
            let mut pairs = HashSet::new();
            for (i, &a) in system.rings.iter().enumerate() {
                for &b in &system.rings[i + 1..] {
                    let (ra, rb) = (&self.rings[a], &self.rings[b]);
                    if ra.bonds.iter().any(|bond| rb.bonds.contains(bond)) {
                        pairs.insert((a, b));
                    }
                }
            }
            for (a, b) in pairs {
                let mut atoms = self.rings[a].atoms.clone();
                atoms.extend(&self.rings[b].atoms);
                atoms.sort_unstable();
                atoms.dedup();
                let pair = huckel(pi_count(mol, &atoms, &in_system));
                for ring in [a, b] {
                    self.rings[ring].huckel = either(self.rings[ring].huckel, pair);
                }
            }
            for atom in &system.atoms {
                in_system[*atom] = false;
            }
        }
    }
}

/// Combines two results. Returns `Aromatic` if either is aromatic,
/// `NotAromatic` if both are not aromatic, and `Unknown` otherwise.
fn either(a: Huckel, b: Huckel) -> Huckel {
    match (a, b) {
        (Huckel::Aromatic, _) | (_, Huckel::Aromatic) => Huckel::Aromatic,
        (Huckel::NotAromatic, Huckel::NotAromatic) => Huckel::NotAromatic,
        _ => Huckel::Unknown,
    }
}

/// Creates a ring from its atoms in cycle order. Rotates and, if necessary,
/// reverses the atoms so that the lowest id is first and the lower of its
/// two neighbours is second.
fn ring(mol: &Molecule, mut atoms: Vec<AtomId>, system: RingSystemId) -> Ring {
    let start = (0..atoms.len()).min_by_key(|&i| atoms[i]).unwrap_or(0);
    atoms.rotate_left(start);
    if atoms.len() > 2 && atoms[atoms.len() - 1] < atoms[1] {
        atoms[1..].reverse();
    }
    let bonds: Vec<BondId> = (0..atoms.len())
        .map(|i| {
            mol.bond_between(atoms[i], atoms[(i + 1) % atoms.len()])
                .expect("consecutive ring atoms are bonded")
                .id()
        })
        .collect();
    let stated_aromatic = bonds.iter().all(|&b| mol.bond(b).is_stated_aromatic());
    Ring {
        // Set after the rings are sorted.
        id: RingId(0),
        atoms,
        bonds,
        system,
        stated_aromatic,
        huckel: Huckel::Unknown,
        pi_electrons: None,
    }
}

/// Returns the bond indices of each ring system.
///
/// Uses Tarjan's algorithm for biconnected components. A depth-first search
/// pushes bonds on a stack. It pops one component when the subtree of a
/// child has no bond back to an atom found before the parent. The parent is
/// then an articulation point.
fn ring_systems(mol: &Molecule) -> Vec<Vec<usize>> {
    const UNSEEN: u32 = u32::MAX;
    let n = mol.atoms.len();
    let mut found = vec![UNSEEN; n];
    let mut low = vec![0; n];
    let mut clock = 0;
    let mut bond_stack = Vec::new();
    let mut systems = Vec::new();

    for root in 0..n {
        if found[root] != UNSEEN {
            continue;
        }
        found[root] = clock;
        low[root] = clock;
        clock += 1;
        // (atom, the bond it was reached by, the next of its bonds to try)
        let mut stack = vec![(root, usize::MAX, 0)];
        while let Some(&(atom, via, next)) = stack.last() {
            if let Some(&bond) = mol.adjacency[atom].get(next) {
                stack.last_mut().expect("just read").2 += 1;
                if bond == via {
                    continue;
                }
                let other = mol.bonds[bond]
                    .other(AtomId(atom as u32))
                    .expect("adjacency lists the atom's own bonds")
                    .index();
                if found[other] == UNSEEN {
                    found[other] = clock;
                    low[other] = clock;
                    clock += 1;
                    bond_stack.push(bond);
                    stack.push((other, bond, 0));
                } else if found[other] < found[atom] {
                    // A bond back to an ancestor closes a ring.
                    bond_stack.push(bond);
                    low[atom] = low[atom].min(found[other]);
                }
            } else {
                stack.pop();
                let Some(&(parent, _, _)) = stack.last() else {
                    continue;
                };
                low[parent] = low[parent].min(low[atom]);
                if low[atom] >= found[parent] {
                    let mut block = Vec::new();
                    while let Some(bond) = bond_stack.pop() {
                        block.push(bond);
                        if bond == via {
                            break;
                        }
                    }
                    // A component with only one bond is not a ring. Skip it.
                    if block.len() > 1 {
                        systems.push(block);
                    }
                }
            }
        }
    }
    systems
}

/// Returns the relevant cycles of one ring system. Each cycle is a list of
/// its atoms in order around the cycle.
///
/// The algorithm is that of Vismara. The atoms of the system are ranked.
/// Each cycle is generated from its highest-ranked atom `r`, by a
/// breadth-first search from `r` through lower-ranked atoms only. A cycle of
/// odd length consists of two shortest paths from `r` whose end atoms `y`
/// and `z` are bonded. A cycle of even length consists of two shortest paths
/// from `r` to atoms `p` and `q` that are both bonded to an atom `y`. One
/// cycle for each (r, y, z) or (r, p, y, q), the *prototype*, is tested. If
/// the prototype is not a sum of shorter cycles, it is relevant, and so is
/// every other cycle built from other shortest paths between the same atoms
/// (its *family*).
fn relevant_cycles(mol: &Molecule, system: &RingSystem) -> Vec<Vec<AtomId>> {
    let atoms = &system.atoms;
    let local = |id: AtomId| atoms.binary_search(&id).ok();
    let edges = system.bonds.len();
    // For each local atom, the (local bond, local atom) pairs of its bonds.
    let mut neighbours: Vec<Vec<(usize, usize)>> = vec![Vec::new(); atoms.len()];
    for (e, &bond) in system.bonds.iter().enumerate() {
        let (x, y) = mol.bond(bond).atoms();
        let (x, y) = (local(x).expect("in system"), local(y).expect("in system"));
        neighbours[x].push((e, y));
        neighbours[y].push((e, x));
    }

    struct Prototype {
        root: usize,
        /// For an odd cycle, the bonded end atoms `[y, z]`. For an even
        /// cycle, `[p, q]`, the two atoms bonded to `meet`, the atom
        /// opposite `root`.
        ends: [usize; 2],
        meet: Option<usize>,
        len: usize,
        edges: Vec<u64>,
    }

    let mut predecessors: Vec<Vec<Vec<usize>>> = Vec::with_capacity(atoms.len());
    let mut prototypes = Vec::new();
    for root in 0..atoms.len() {
        // Search breadth-first from `root` through atoms ranked below it.
        let mut distance = vec![u32::MAX; atoms.len()];
        let mut before: Vec<Vec<usize>> = vec![Vec::new(); atoms.len()];
        let mut order = vec![root];
        distance[root] = 0;
        let mut i = 0;
        while i < order.len() {
            let atom = order[i];
            for &(_, next) in &neighbours[atom] {
                if next > root {
                    continue;
                }
                if distance[next] == u32::MAX {
                    distance[next] = distance[atom] + 1;
                    order.push(next);
                }
                if distance[next] == distance[atom] + 1 {
                    before[next].push(atom);
                }
            }
            i += 1;
        }

        let path = |mut atom: usize| {
            let mut path = vec![atom];
            while atom != root {
                atom = before[atom][0];
                path.push(atom);
            }
            path.reverse();
            path
        };
        let disjoint = |a: &[usize], b: &[usize]| a[1..].iter().all(|x| !b[1..].contains(x));

        for &y in &order[1..] {
            let mut previous = Vec::new();
            for &(_, z) in &neighbours[y] {
                if z > root || distance[z] == u32::MAX {
                    continue;
                }
                if distance[z] + 1 == distance[y] {
                    previous.push(z);
                } else if distance[z] == distance[y] && z < y {
                    let (py, pz) = (path(y), path(z));
                    if disjoint(&py, &pz) {
                        let cycle = join(&py, &pz);
                        prototypes.push(Prototype {
                            root,
                            ends: [y, z],
                            meet: None,
                            len: cycle.len(),
                            edges: edge_set(&cycle, &neighbours, edges),
                        });
                    }
                }
            }
            for (i, &p) in previous.iter().enumerate() {
                for &q in &previous[i + 1..] {
                    let (pp, pq) = (path(p), path(q));
                    if disjoint(&pp, &pq) {
                        let mut through = pp;
                        through.push(y);
                        let cycle = join(&through, &pq);
                        prototypes.push(Prototype {
                            root,
                            ends: [p, q],
                            meet: Some(y),
                            len: cycle.len(),
                            edges: edge_set(&cycle, &neighbours, edges),
                        });
                    }
                }
            }
        }
        predecessors.push(before);
    }

    // Keep the prototypes that are not sums of strictly shorter cycles. The
    // prototypes of each length are tested against all shorter ones, and
    // only then added to the basis.
    prototypes.sort_by_key(|p| p.len);
    let mut basis: Vec<Option<Vec<u64>>> = vec![None; edges];
    let mut relevant = Vec::new();
    let mut start = 0;
    while start < prototypes.len() {
        let len = prototypes[start].len;
        let end = start + prototypes[start..].partition_point(|p| p.len == len);
        for prototype in &prototypes[start..end] {
            if reduce(&basis, prototype.edges.clone()).is_some() {
                relevant.push(prototype);
            }
        }
        for prototype in &prototypes[start..end] {
            if let Some((pivot, row)) = reduce(&basis, prototype.edges.clone()) {
                basis[pivot] = Some(row);
            }
        }
        start = end;
    }

    // Collect each cycle in the family of each relevant prototype once.
    let mut seen = HashSet::new();
    let mut cycles = Vec::new();
    for prototype in relevant {
        let before = &predecessors[prototype.root];
        let [a, b] = prototype.ends;
        for pa in all_paths(prototype.root, a, before) {
            for pb in all_paths(prototype.root, b, before) {
                if !pa[1..].iter().all(|x| !pb[1..].contains(x)) {
                    continue;
                }
                let mut first = pa.clone();
                if let Some(meet) = prototype.meet {
                    first.push(meet);
                }
                let cycle = join(&first, &pb);
                if seen.insert(edge_set(&cycle, &neighbours, edges)) {
                    cycles.push(cycle.into_iter().map(|i| atoms[i]).collect());
                }
            }
        }
    }
    cycles
}

/// Returns the cycle that follows `out` from the root and then follows
/// `back` in reverse to the root. Both paths start at the root.
fn join(out: &[usize], back: &[usize]) -> Vec<usize> {
    let mut cycle = out.to_vec();
    cycle.extend(back[1..].iter().rev());
    cycle
}

/// Returns every shortest path from `root` to `atom`. `before` gives the
/// predecessors of each atom on such paths.
fn all_paths(root: usize, atom: usize, before: &[Vec<usize>]) -> Vec<Vec<usize>> {
    if atom == root {
        return vec![vec![root]];
    }
    let mut paths = Vec::new();
    for &previous in &before[atom] {
        for mut path in all_paths(root, previous, before) {
            path.push(atom);
            paths.push(path);
        }
    }
    paths
}

/// Returns the bonds of a cycle as a bit set over the bonds of the system.
fn edge_set(cycle: &[usize], neighbours: &[Vec<(usize, usize)>], edges: usize) -> Vec<u64> {
    let mut bits = vec![0; edges.div_ceil(64)];
    for i in 0..cycle.len() {
        let (x, y) = (cycle[i], cycle[(i + 1) % cycle.len()]);
        let (edge, _) = neighbours[x]
            .iter()
            .find(|&&(_, other)| other == y)
            .expect("consecutive cycle atoms are bonded");
        bits[edge / 64] |= 1 << (edge % 64);
    }
    bits
}

/// Reduces `bits` against `basis` by Gaussian elimination over GF(2). The
/// rows of `basis` are indexed by their highest set bit.
///
/// Returns `None` if `bits` reduces to zero, which means that it is a sum
/// of basis rows. Otherwise returns the highest set bit of the remainder
/// and the remainder, which can then be added to the basis.
fn reduce(basis: &[Option<Vec<u64>>], mut bits: Vec<u64>) -> Option<(usize, Vec<u64>)> {
    loop {
        let word = bits.iter().rposition(|&w| w != 0)?;
        let pivot = word * 64 + 63 - bits[word].leading_zeros() as usize;
        match &basis[pivot] {
            Some(row) => bits.iter_mut().zip(row).for_each(|(b, r)| *b ^= r),
            None => return Some((pivot, bits)),
        }
    }
}

/// Returns the number of π electrons of `atoms`, which are a ring or a
/// complete ring system. `in_system` marks the atoms of the ring system.
///
/// The error is the Hückel result for a set with an atom that has no count:
/// `NotAromatic` or `Unknown`. `NotAromatic` has priority, because no
/// hydrogen count can change it.
fn pi_count(mol: &Molecule, atoms: &[AtomId], in_system: &AtomMap<bool>) -> Result<u32, Huckel> {
    let mut electrons = 0;
    let mut unknown = false;
    for &id in atoms {
        match pi_electrons(mol.atom(id), in_system) {
            Ok(n) => electrons += n,
            Err(Huckel::NotAromatic) => return Err(Huckel::NotAromatic),
            Err(_) => unknown = true,
        }
    }
    if unknown {
        Err(Huckel::Unknown)
    } else {
        Ok(electrons)
    }
}

/// Applies Hückel's rule to a π electron count: 4n + 2 is aromatic.
fn huckel(count: Result<u32, Huckel>) -> Huckel {
    match count {
        Ok(electrons) if electrons % 4 == 2 => Huckel::Aromatic,
        Ok(_) => Huckel::NotAromatic,
        Err(huckel) => huckel,
    }
}

/// Returns the number of π electrons that one atom contributes to a ring,
/// by the rules on [`Huckel`].
fn pi_electrons(atom: AtomRef<'_>, in_system: &AtomMap<bool>) -> Result<u32, Huckel> {
    let mut multiple_in = false;
    let mut multiple_out = false;
    let mut carbon_to_carbon_out = false;
    for (bond, other) in atom.bonds() {
        if bond.order() != BondOrder::Single {
            if in_system[other.id()] {
                multiple_in = true;
            } else {
                multiple_out = true;
                carbon_to_carbon_out |= atom.is(Element::Carbon) && other.is(Element::Carbon);
            }
        }
    }
    if multiple_in {
        return Ok(1);
    }
    // The π electrons of a C=C bond to an outside carbon are not drawn
    // away from the ring atom, so its p orbital is not empty.
    if carbon_to_carbon_out {
        return Err(Huckel::NotAromatic);
    }
    if multiple_out {
        // Only a carbon has an empty p orbital here. An atom such as the
        // sulfur of a sulfone has no p orbital for the ring.
        return if atom.is(Element::Carbon) {
            Ok(0)
        } else {
            Err(Huckel::NotAromatic)
        };
    }
    let hydrogens = atom.hydrogens.ok_or(Huckel::Unknown)?;
    let mut on_metal = false;
    let mut total = hydrogens;
    for (bond, other) in atom.bonds() {
        if is_metal(&other) {
            on_metal = true;
        } else {
            total = total.saturating_add(bond.order().valence());
        }
    }
    // A ring with a wildcard is not aromatic.
    let Some(element) = atom.element() else {
        return Err(Huckel::NotAromatic);
    };
    match (element.group().number(), atom.charge, total) {
        (15, 0, 3) | (16, 0, 2) | (14, -1, 3) | (15, -1, 2) => Ok(2),
        // A neutral N bound to a metal. The CCD often draws heme N like this.
        (15, 0, 2) if on_metal => Ok(2),
        (13, 0, 3) | (14, 1, 3) => Ok(0),
        _ => Err(Huckel::NotAromatic),
    }
}

/// Returns whether `atom` is an atom of a metal ([`Element::is_metal`]):
/// the s- and d-blocks without hydrogen and helium, and the p-block
/// metals. A wildcard is not a metal. A bond from a ring atom to a metal
/// is treated as a dative bond from a lone pair and is not counted in the
/// valence of the ring atom.
pub(crate) fn is_metal(atom: &crate::Atom) -> bool {
    atom.element().is_some_and(Element::is_metal)
}
