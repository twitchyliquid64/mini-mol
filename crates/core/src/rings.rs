//! The rings of a molecule, found from its bonds when it is built.
//!
//! Two views, the first underlying the second:
//!
//! - **Ring systems.** Each bond is on at most one: the blocks of the graph
//!   that stay connected when any one atom is removed (its biconnected
//!   components), less the lone bonds that are on no ring at all.
//!   Naphthalene's frame is one system, as is norbornane's; a spiro atom
//!   joins two. They follow from the bonds alone, with no choices made.
//! - **Rings.** The *relevant cycles*: every cycle that is not the sum of
//!   shorter ones, adding bond sets as sets of edges where a bond on both
//!   cancels. They are every ring found in any smallest set of smallest
//!   rings (SSSR), so where the SSSR has to break a tie this keeps all of
//!   it: cubane has 6 square faces, where any SSSR keeps only 5. There are
//!   at least as many rings as the ring count (bonds less atoms, plus one per
//!   connected part) and occasionally more: bicyclo[2.2.2]octane has 2 by
//!   that count but 3 six-membered rings, all alike. Found by Vismara's
//!   method (1997).
//!
//! A ring and a ring system are each named by an id of their own kind, as
//! an atom and a bond are: a [`RingId`] and a [`RingSystemId`]. A ring says
//! which system it is in by that system's id ([`Ring::system`]), a system
//! lists its rings by theirs ([`RingSystem::rings`]), and the molecule
//! gives back the ring or system an id names ([`Molecule::ring`],
//! [`Molecule::ring_system`]). The two kinds cannot be taken for each
//! other, or for a number: there are usually fewer systems than rings, so
//! a ring's place among the rings says nothing of a system's among the
//! systems. To keep something for each ring or each system, there is a
//! [`RingMap`] and a [`RingSystemMap`].
//!
//! Each ring and ring system also says whether it is aromatic, two ways:
//! as the source stated, from [`Bond::is_aromatic`](crate::Bond::is_aromatic), and by Hückel's rule,
//! as checked here ([`Huckel`]).

use std::collections::HashSet;

use crate::{
    AtomId, AtomMap, Block, BondId, BondMap, BondOrder, Element, Molecule, RingMap, RingSystemMap,
    molecule::AtomRef,
};

/// Names one ring of a [`Molecule`], the way [`AtomId`] names an atom:
/// only the molecule hands them out, and one is meaningful only for the
/// molecule it came from. [`Molecule::ring`] gives the ring.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct RingId(pub(crate) u32);

impl RingId {
    /// The ring's position in [`Molecule::rings`], counting from 0.
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// Names one ring system of a [`Molecule`], as [`RingId`] names a ring.
/// [`Molecule::ring_system`] gives the system.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct RingSystemId(pub(crate) u32);

impl RingSystemId {
    /// The system's position in [`Molecule::ring_systems`], counting from 0.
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
    /// The id that names this ring in its molecule.
    pub fn id(&self) -> RingId {
        self.id
    }

    /// The atoms in order around the ring, starting from the lowest id and
    /// heading towards the lower of its two ring neighbours.
    pub fn atoms(&self) -> &[AtomId] {
        &self.atoms
    }

    /// The bonds in order around the ring: bond `i` joins atoms `i` and
    /// `i + 1`, and the last closes the ring back to the first atom.
    pub fn bonds(&self) -> &[BondId] {
        &self.bonds
    }

    /// The number of atoms, which is also the number of bonds.
    pub fn len(&self) -> usize {
        self.atoms.len()
    }

    /// Always false: a ring has at least three atoms. Here for the lint.
    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }

    pub fn contains(&self, atom: AtomId) -> bool {
        self.atoms.contains(&atom)
    }

    /// The ring system this ring belongs to, as an index into
    /// [`Molecule::ring_systems`].
    pub fn system(&self) -> RingSystemId {
        self.system
    }

    /// Whether the source called every bond of this ring aromatic.
    pub fn is_stated_aromatic(&self) -> bool {
        self.stated_aromatic
    }

    /// Whether the ring is aromatic by Hückel's rule: on its own, together
    /// with a ring it shares a bond with, or as part of its whole ring
    /// system. Some rings only pass together: azulene's have 5 and 7 π
    /// electrons apart and 10 together, and in indolizine the six-membered
    /// ring shares its bridgehead nitrogen's lone pair with the five,
    /// making 7 alone and 10 as a pair.
    pub fn huckel(&self) -> Huckel {
        self.huckel
    }

    /// The π electrons the ring's atoms hold, counted on their own by the
    /// rules on [`Huckel`]: 6 for benzene and pyrrole, 4 for
    /// cyclobutadiene, 5 and 7 for azulene's two rings. An atom double
    /// bonded into a fused neighbour ring still counts 1 here, so each of
    /// naphthalene's rings counts 6.
    ///
    /// `None` if an atom offers no p orbital, as a CH₂ does, or one with
    /// single bonds only has hydrogens not yet known
    /// ([`Molecule::infer_hydrogens`]).
    ///
    /// ```
    /// use mm_core::{BondOrder, Element, Huckel, Hydrogens, MoleculeBuilder};
    ///
    /// // Benzene, drawn in one of its Kekulé forms.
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

/// A block of fused, bridged or single rings that share bonds.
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
    /// The id that names this system in its molecule.
    pub fn id(&self) -> RingSystemId {
        self.id
    }

    /// The system's atoms, by id.
    pub fn atoms(&self) -> &[AtomId] {
        &self.atoms
    }

    /// The system's bonds, by id. Every one is on a ring.
    pub fn bonds(&self) -> &[BondId] {
        &self.bonds
    }

    /// The rings of this system, by id, smallest first.
    /// [`Molecule::rings_of`] gives the rings themselves.
    pub fn rings(&self) -> &[RingId] {
        &self.rings
    }

    /// Whether the system as a whole, every atom of it counted together,
    /// passes Hückel's rule.
    pub fn huckel(&self) -> Huckel {
        self.huckel
    }

    /// The π electrons of the whole system, every atom counted once: 10
    /// for naphthalene and for azulene. `None` as for
    /// [`Ring::pi_electrons`].
    pub fn pi_electrons(&self) -> Option<u32> {
        self.pi_electrons
    }
}

impl RingSystem {
    /// Every way to lay a skeleton over this system, atom on atom and bond
    /// on bond, whatever the elements and bond orders: `skeleton` is the
    /// skeleton's bonds, between its atoms numbered from 0, and entry `t`
    /// of a mapping is where skeleton atom `t` goes, as an index into
    /// [`atoms`](RingSystem::atoms).
    ///
    /// Empty unless the skeleton has just this system's atoms and bonds.
    /// A skeleton with symmetry maps more than one way, and every way is
    /// given, up to `limit` of them. The skeleton must be in one piece.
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

        // Skeleton atoms in the order a search outwards from atom 0 meets
        // them, so each after the first has a neighbour mapped before it.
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

/// The search behind [`RingSystem::skeleton_mappings`].
struct SkeletonSearch<'a> {
    order: &'a [usize],
    linked: &'a [Vec<bool>],
    adjacent: &'a [Vec<bool>],
    wanted: &'a [usize],
    have: &'a [usize],
    limit: usize,
    /// Where each skeleton atom mapped so far goes.
    image: Vec<usize>,
    /// Which system atoms are taken.
    used: Vec<bool>,
    found: Vec<Vec<usize>>,
}

impl SkeletonSearch<'_> {
    /// Maps `order[k..]` in every way that agrees with what is mapped
    /// already.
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

/// Whether atoms pass Hückel's rule: a flat, closed loop in which every
/// atom offers a p orbital, holding 4n + 2 π electrons (2, 6, 10, ...).
///
/// Flatness is taken on trust, there being no coordinates to check, and the
/// count follows the usual rules for a graph:
///
/// - an atom double or triple bonded within the ring's system gives 1;
/// - one double bonded out of the system, as the carbon of a C=O, gives 0;
/// - one with single bonds only gives its lone pair, 2, if it is a neutral
///   N, P, O or S, as in pyrrole, furan and thiophene, or a C⁻; it gives 0,
///   an empty orbital, if it is a neutral B or a C⁺. Bonds to a metal are
///   not counted here: a heme nitrogen is an N⁻ that gives one lone pair to
///   the ring and the other to the iron. It is often drawn neutral, and
///   counts the same either way;
/// - anything else, such as a CH₂, breaks the loop and the ring is not
///   aromatic.
///
/// This is one model of aromaticity among several. Toolkits differ on the
/// edges (exocyclic double bonds, large rings, unusual atoms), so it can
/// disagree with what a source states.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Huckel {
    Aromatic,
    NotAromatic,
    /// It turns on an atom whose hydrogen count is not yet known: a ring
    /// atom with single bonds only is a CH₂ or a lone pair depending on its
    /// hydrogens. [`Molecule::infer_hydrogens`] settles it.
    Unknown,
}

/// Everything about a molecule's rings, kept in its [`Molecule`].
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct Rings {
    pub(crate) rings: RingMap<Ring>,
    pub(crate) systems: RingSystemMap<RingSystem>,
    /// For each atom, the rings it is on.
    pub(crate) by_atom: AtomMap<Vec<RingId>>,
    /// For each atom, the ring systems it is in: two for a spiro atom.
    pub(crate) systems_by_atom: AtomMap<Vec<RingSystemId>>,
    /// For each bond, its ring system.
    pub(crate) by_bond: BondMap<Option<RingSystemId>>,
}

impl Rings {
    /// Finds the rings of `mol`, whose own rings are not yet set.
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
                    // Set once the systems are in order.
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

    /// Runs Hückel's rule over every ring and ring system of `mol`, which
    /// these are the rings of.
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

            // Each pair of rings sharing a bond, checked as one.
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

/// Aromatic if either check says so; not aromatic only if both say not.
fn either(a: Huckel, b: Huckel) -> Huckel {
    match (a, b) {
        (Huckel::Aromatic, _) | (_, Huckel::Aromatic) => Huckel::Aromatic,
        (Huckel::NotAromatic, Huckel::NotAromatic) => Huckel::NotAromatic,
        _ => Huckel::Unknown,
    }
}

/// A ring from its atoms in cycle order, turned to start at the lowest id
/// and head towards the lower of its two neighbours.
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
    let stated_aromatic = bonds.iter().all(|&b| mol.bond(b).is_aromatic());
    Ring {
        // Set once the rings are in order.
        id: RingId(0),
        atoms,
        bonds,
        system,
        stated_aromatic,
        huckel: Huckel::Unknown,
        pi_electrons: None,
    }
}

/// The bonds of each ring system, by index, found with Tarjan's
/// biconnected components: a depth-first search that stacks up bonds and
/// cuts a block off at each atom the rest of its subtree cannot climb past.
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
                    // A bond back up to an ancestor: it closes a ring.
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
                    // A block of one bond is a bond on no ring.
                    if block.len() > 1 {
                        systems.push(block);
                    }
                }
            }
        }
    }
    systems
}

/// The relevant cycles of one ring system, each as its atoms in order
/// around it.
///
/// Following Vismara: with the system's atoms ranked, each cycle is
/// generated from its highest-ranked atom `r`, by breadth-first search from
/// `r` through lower-ranked atoms only. A cycle of odd length is two
/// shortest paths from `r` whose far ends `y` and `z` are bonded; one of
/// even length is two shortest paths from `r` that meet at a far atom `y`.
/// One such cycle per (r, y, z) or (r, p, y, q), its *prototype*, is tested:
/// if it is not a sum of shorter cycles, it and every other cycle built from
/// other shortest paths between the same atoms (its *family*) are relevant.
fn relevant_cycles(mol: &Molecule, system: &RingSystem) -> Vec<Vec<AtomId>> {
    let atoms = &system.atoms;
    let local = |id: AtomId| atoms.binary_search(&id).ok();
    let edges = system.bonds.len();
    // For each local atom, (local bond, local atom) along the system's bonds.
    let mut neighbours: Vec<Vec<(usize, usize)>> = vec![Vec::new(); atoms.len()];
    for (e, &bond) in system.bonds.iter().enumerate() {
        let (x, y) = mol.bond(bond).atoms();
        let (x, y) = (local(x).expect("in system"), local(y).expect("in system"));
        neighbours[x].push((e, y));
        neighbours[y].push((e, x));
    }

    struct Prototype {
        root: usize,
        /// Odd: the bonded far ends `[y, z]`. Even: `[p, q]`, the two atoms
        /// before the far atom, which is `meet`.
        ends: [usize; 2],
        meet: Option<usize>,
        len: usize,
        edges: Vec<u64>,
    }

    let mut predecessors: Vec<Vec<Vec<usize>>> = Vec::with_capacity(atoms.len());
    let mut prototypes = Vec::new();
    for root in 0..atoms.len() {
        // Breadth-first from `root` through atoms ranked below it.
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

    // Every cycle of each relevant prototype's family, once each.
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

/// The cycle that runs out along `out`, from the root, and back along
/// `back`, which also starts at the root.
fn join(out: &[usize], back: &[usize]) -> Vec<usize> {
    let mut cycle = out.to_vec();
    cycle.extend(back[1..].iter().rev());
    cycle
}

/// Every shortest path from `root` to `atom`, given each atom's
/// predecessors on such paths.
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

/// A cycle's bonds as a bit set over the system's bonds.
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

/// Reduces `bits` against `basis`, rows keyed by their highest bit. `None`
/// if it reduces to nothing, a sum of the basis; otherwise the remainder
/// and its highest bit, ready to join the basis.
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

/// The π electrons of `atoms`, a ring or a whole ring system, where
/// `in_system` marks the atoms of its system. The error is what Hückel's
/// rule makes of an atom that gives no count: not aromatic, or unknown.
/// Not aromatic wins, as no hydrogen count could make up for it.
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

/// Hückel's rule on a π count: 4n + 2 is aromatic.
fn huckel(count: Result<u32, Huckel>) -> Huckel {
    match count {
        Ok(electrons) if electrons % 4 == 2 => Huckel::Aromatic,
        Ok(_) => Huckel::NotAromatic,
        Err(huckel) => huckel,
    }
}

/// The π electrons one atom gives a ring, by the rules on [`Huckel`].
fn pi_electrons(atom: AtomRef<'_>, in_system: &AtomMap<bool>) -> Result<u32, Huckel> {
    let mut multiple_in = false;
    let mut multiple_out = false;
    for (bond, other) in atom.bonds() {
        if bond.order() != BondOrder::Single {
            if in_system[other.id()] {
                multiple_in = true;
            } else {
                multiple_out = true;
            }
        }
    }
    if multiple_in {
        return Ok(1);
    }
    if multiple_out {
        return Ok(0);
    }
    let hydrogens = atom.hydrogens.ok_or(Huckel::Unknown)?;
    let mut on_metal = false;
    let mut total = hydrogens;
    for (bond, other) in atom.bonds() {
        if is_metal(other.element) {
            on_metal = true;
        } else {
            total = total.saturating_add(bond.order().valence());
        }
    }
    match (atom.element.group().number(), atom.charge, total) {
        (15, 0, 3) | (16, 0, 2) | (14, -1, 3) | (15, -1, 2) => Ok(2),
        // A metal-bound N drawn neutral, as the CCD often draws a heme's.
        (15, 0, 2) if on_metal => Ok(2),
        (13, 0, 3) | (14, 1, 3) => Ok(0),
        _ => Err(Huckel::NotAromatic),
    }
}

/// The metals: the elements whose bonds to a ring atom are a lone pair
/// given, not one of the atom's own bonds. The s- and d-blocks, less
/// hydrogen and helium, and the p-block metals.
pub(crate) fn is_metal(element: Element) -> bool {
    use Element::*;
    match element.block() {
        Block::S => !matches!(element, Hydrogen | Helium),
        Block::D => true,
        _ => matches!(
            element,
            Aluminium | Gallium | Indium | Tin | Thallium | Lead | Bismuth
        ),
    }
}
