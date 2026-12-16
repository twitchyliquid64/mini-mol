//! The hierarchical digraph of the CIP rules: a tree of the paths from one
//! atom (the root) through the molecule.
//!
//! Each node is an atom on a path from the root. A path does not visit an
//! atom twice. Where a path returns to an atom on it (a ring closure), the
//! tree gets a duplicate atom with no children. Each double or triple bond
//! adds one or two duplicate atoms at each end. An implicit hydrogen is a
//! node with no children.
//!
//! The tree is built from the root when it is needed: a node gets its
//! children the first time that a rule asks for them. The root changes by
//! the reversal of the edges on the path from the new root to the old root.
//! The nodes keep their distances from the first root. The structure and its
//! details follow `Digraph.cpp` and `Node.cpp` in the CIP labeler of RDKit,
//! because the labels must agree with those of RDKit.

use mm_core::{AtomId, AtomKind, AtomMap, BondId, BondOrder, Element, Molecule};

use super::mancude::{self, Fraction};
use super::{Descriptor, Fail};

/// The index of a node in its [`Digraph`].
pub(super) type NodeId = usize;

/// The index of an edge in its [`Digraph`].
pub(super) type EdgeId = usize;

/// The node of the first root.
pub(super) const ORIGIN: NodeId = 0;

/// The maximum number of nodes of a digraph. A molecule that needs more
/// nodes gets no label. The value is that of RDKit.
const MAX_NODES: usize = 100_000;

/// The maximum number of recursive comparisons for the label of one
/// configuration. A configuration that needs more gets no label.
const MAX_COMPARISONS: u32 = 1_000_000;

/// A molecule with the data that each digraph of the molecule uses.
pub(super) struct Prepared<'m> {
    pub(super) molecule: &'m Molecule,
    /// The atomic number of the duplicate atoms of each atom.
    fractions: AtomMap<Fraction>,
}

impl<'m> Prepared<'m> {
    /// Returns the prepared form of `molecule`. The hydrogen counts of
    /// `molecule` must be known.
    pub(super) fn new(molecule: &'m Molecule) -> Prepared<'m> {
        Prepared {
            molecule,
            fractions: mancude::fractions(molecule),
        }
    }
}

/// The kind of a node.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Kind {
    /// An atom on a path from the root.
    Atom,
    /// A duplicate atom at a ring closure.
    RingDuplicate,
    /// A duplicate atom of a double or triple bond.
    BondDuplicate,
    /// An implicit hydrogen.
    ImplicitHydrogen,
}

/// A node of a digraph.
#[derive(Debug)]
pub(super) struct Node {
    /// The atom of the node, or `None` for an implicit hydrogen.
    pub(super) atom: Option<AtomId>,
    pub(super) kind: Kind,
    /// The node from which this node was made, for an atom node that is not
    /// the root. The path through the parents is the path from the first
    /// root.
    parent: Option<NodeId>,
    /// The number of nodes on the path from the first root, with the root
    /// at 1. A duplicate atom has the distance of the atom that it
    /// duplicates on the path, or 0.
    pub(super) distance: i32,
    /// The atomic number, or a mean of atomic numbers (rule 1a).
    pub(super) atomic_number: Fraction,
    /// The mass number of a specified isotope, or 0 (rule 2).
    pub(super) mass_number: u16,
    /// The atomic mass (rule 2). A duplicate atom has the mass 0.
    pub(super) mass: f64,
    /// The label of a configuration at this node, from the other
    /// configurations of the molecule (rules 3 to 5).
    pub(super) aux: Descriptor,
    edges: Vec<EdgeId>,
    expanded: bool,
}

impl Node {
    pub(super) fn is_duplicate(&self) -> bool {
        matches!(self.kind, Kind::RingDuplicate | Kind::BondDuplicate)
    }
}

/// An edge of a digraph, from `beg` to `end`. The direction changes when
/// the root changes.
#[derive(Debug, Clone, Copy)]
pub(super) struct Edge {
    pub(super) beg: NodeId,
    pub(super) end: NodeId,
    /// The bond of the edge, or `None` for an implicit hydrogen.
    bond: Option<BondId>,
}

impl Edge {
    /// Returns the node at the other end of the edge from `node`.
    pub(super) fn other(self, node: NodeId) -> NodeId {
        if self.beg == node { self.end } else { self.beg }
    }
}

/// A hierarchical digraph.
pub(super) struct Digraph<'p> {
    prepared: &'p Prepared<'p>,
    nodes: Vec<Node>,
    edges: Vec<Edge>,
    root: NodeId,
    /// The reference atom of rule 6, while rule 6 is used.
    pub(super) rule6_reference: Option<AtomId>,
    comparisons_left: u32,
}

/// Returns the bond order as a number.
fn order(order: BondOrder) -> u32 {
    match order {
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
    }
}

impl<'p> Digraph<'p> {
    /// Returns the digraph with the root at `focus`.
    pub(super) fn new(prepared: &'p Prepared<'p>, focus: AtomId) -> Digraph<'p> {
        let atom = prepared.molecule.atom(focus);
        let root = Node {
            atom: Some(focus),
            kind: Kind::Atom,
            parent: None,
            distance: 1,
            atomic_number: Fraction::whole(atom.atomic_number()),
            mass_number: atom.isotope.unwrap_or(0),
            mass: atom_mass(atom.kind, atom.isotope),
            aux: Descriptor::None,
            edges: Vec::new(),
            expanded: false,
        };
        Digraph {
            prepared,
            nodes: vec![root],
            edges: Vec::new(),
            root: ORIGIN,
            rule6_reference: None,
            comparisons_left: MAX_COMPARISONS,
        }
    }

    /// Counts one recursive comparison.
    ///
    /// # Errors
    ///
    /// Returns [`Fail::TooManyComparisons`] if the budget is spent.
    pub(super) fn count_comparison(&mut self) -> Result<(), Fail> {
        self.comparisons_left = self
            .comparisons_left
            .checked_sub(1)
            .ok_or(Fail::TooManyComparisons)?;
        Ok(())
    }

    pub(super) fn root(&self) -> NodeId {
        self.root
    }

    pub(super) fn node(&self, id: NodeId) -> &Node {
        &self.nodes[id]
    }

    pub(super) fn set_aux(&mut self, id: NodeId, aux: Descriptor) {
        self.nodes[id].aux = aux;
    }

    pub(super) fn edge(&self, id: EdgeId) -> Edge {
        self.edges[id]
    }

    /// Returns the node at the end of edge `id`.
    pub(super) fn end(&self, id: EdgeId) -> &Node {
        &self.nodes[self.edges[id].end]
    }

    /// Returns whether `node` has no children: it is a duplicate atom or an
    /// implicit hydrogen, or an expanded atom with only the edge to its
    /// parent.
    pub(super) fn is_terminal(&self, node: NodeId) -> bool {
        let node = &self.nodes[node];
        node.kind != Kind::Atom || (node.expanded && node.edges.len() == 1)
    }

    /// Returns whether a node of the digraph has the atom `atom`.
    pub(super) fn has_seen(&self, atom: AtomId) -> bool {
        self.nodes.iter().any(|node| node.atom == Some(atom))
    }

    /// Returns the edges of `node`, in both directions. Makes the children
    /// of the node if it has none yet.
    ///
    /// # Errors
    ///
    /// Returns [`Fail::TooManyNodes`] if the digraph becomes too large.
    pub(super) fn edges_of(&mut self, node: NodeId) -> Result<Vec<EdgeId>, Fail> {
        if !self.nodes[node].expanded {
            self.nodes[node].expanded = true;
            self.expand(node)?;
        }
        Ok(self.nodes[node].edges.clone())
    }

    /// Returns the edges of `node` to or from a node of `atom` that is not
    /// a duplicate atom.
    pub(super) fn edges_to(&mut self, node: NodeId, atom: AtomId) -> Result<Vec<EdgeId>, Fail> {
        Ok(self
            .edges_of(node)?
            .into_iter()
            .filter(|&e| {
                let edge = self.edges[e];
                !self.nodes[edge.end].is_duplicate()
                    && (self.nodes[edge.beg].atom == Some(atom)
                        || self.nodes[edge.end].atom == Some(atom))
            })
            .collect())
    }

    /// Returns the edges from `node` to a child that is not terminal.
    pub(super) fn non_terminal_out_edges(&mut self, node: NodeId) -> Result<Vec<EdgeId>, Fail> {
        Ok(self
            .edges_of(node)?
            .into_iter()
            .filter(|&e| self.edges[e].beg == node && !self.is_terminal(self.edges[e].end))
            .collect())
    }

    /// Returns the nodes of `atom` that the current root reaches, which is
    /// every node. Makes every node of the digraph.
    pub(super) fn nodes_of(&mut self, atom: AtomId) -> Result<Vec<NodeId>, Fail> {
        let mut queue = vec![self.root];
        let mut at = 0;
        while let Some(&node) = queue.get(at) {
            at += 1;
            for e in self.edges_of(node)? {
                if self.edges[e].beg == node {
                    queue.push(self.edges[e].end);
                }
            }
        }
        Ok(queue
            .into_iter()
            .filter(|&node| self.nodes[node].atom == Some(atom))
            .collect())
    }

    /// Makes `new_root` the root: reverses each edge on the path from
    /// `new_root` to the current root.
    pub(super) fn change_root(&mut self, new_root: NodeId) -> Result<(), Fail> {
        let mut flip = Vec::new();
        let mut queue = vec![new_root];
        let mut at = 0;
        while let Some(&node) = queue.get(at) {
            at += 1;
            for e in self.edges_of(node)? {
                if self.edges[e].end == node {
                    flip.push(e);
                    queue.push(self.edges[e].beg);
                }
            }
        }
        for e in flip {
            let edge = &mut self.edges[e];
            std::mem::swap(&mut edge.beg, &mut edge.end);
        }
        self.root = new_root;
        Ok(())
    }

    /// Returns the distance of the node of `atom` on the path from the first
    /// root to `node`, or `None` if the path does not visit `atom`.
    fn visited(&self, node: NodeId, atom: AtomId) -> Option<i32> {
        std::iter::successors(Some(node), |&n| self.nodes[n].parent)
            .map(|n| &self.nodes[n])
            .find(|n| n.atom == Some(atom))
            .map(|n| n.distance)
    }

    /// Adds `node` and returns its id.
    fn add_node(&mut self, node: Node) -> Result<NodeId, Fail> {
        if self.nodes.len() >= MAX_NODES {
            return Err(Fail::TooManyNodes);
        }
        self.nodes.push(node);
        Ok(self.nodes.len() - 1)
    }

    fn add_edge(&mut self, beg: NodeId, bond: Option<BondId>, end: NodeId) {
        self.edges.push(Edge { beg, end, bond });
        let id = self.edges.len() - 1;
        self.nodes[beg].edges.push(id);
        self.nodes[end].edges.push(id);
    }

    /// Adds a child of `beg` for the atom `atom`, which is not on the path
    /// to `beg`.
    fn add_child(&mut self, beg: NodeId, atom: AtomId, bond: BondId) -> Result<(), Fail> {
        let data = self.prepared.molecule.atom(atom);
        let end = self.add_node(Node {
            atom: Some(atom),
            kind: Kind::Atom,
            parent: Some(beg),
            distance: self.nodes[beg].distance + 1,
            atomic_number: Fraction::whole(data.atomic_number()),
            mass_number: data.isotope.unwrap_or(0),
            mass: atom_mass(data.kind, data.isotope),
            aux: Descriptor::None,
            edges: Vec::new(),
            expanded: false,
        })?;
        self.add_edge(beg, Some(bond), end);
        Ok(())
    }

    /// Adds a terminal child of `beg`: a duplicate atom of `atom`, or an
    /// implicit hydrogen if `atom` is `None`.
    fn add_terminal(
        &mut self,
        beg: NodeId,
        atom: Option<AtomId>,
        bond: Option<BondId>,
        kind: Kind,
    ) -> Result<(), Fail> {
        let parent = &self.nodes[beg];
        let atomic_number = atom.map_or(Element::Hydrogen.atomic_number(), |a| {
            self.prepared.molecule.atom(a).atomic_number()
        });
        let duplicate = matches!(kind, Kind::RingDuplicate | Kind::BondDuplicate);
        let distance = match atom {
            Some(a) if duplicate => self.visited(beg, a).unwrap_or(0),
            _ => parent.distance + 1,
        };
        let averaged = parent
            .atom
            .map(|a| self.prepared.fractions[a])
            .filter(|f| kind == Kind::BondDuplicate && f.is_averaged());
        let end = self.add_node(Node {
            atom,
            kind,
            parent: None,
            distance,
            atomic_number: averaged.unwrap_or(Fraction::whole(atomic_number)),
            mass_number: 0,
            mass: if duplicate {
                0.0
            } else {
                Element::Hydrogen.atomic_weight()
            },
            aux: Descriptor::None,
            edges: Vec::new(),
            expanded: true,
        })?;
        self.add_edge(beg, bond, end);
        Ok(())
    }

    /// Adds `count` duplicate atoms of `atom` as children of `beg`.
    fn add_duplicates(
        &mut self,
        beg: NodeId,
        atom: AtomId,
        bond: BondId,
        count: u32,
    ) -> Result<(), Fail> {
        (0..count)
            .try_for_each(|_| self.add_terminal(beg, Some(atom), Some(bond), Kind::BondDuplicate))
    }

    /// Makes the children of `beg`, as `Digraph::expand` of RDKit does.
    fn expand(&mut self, beg: NodeId) -> Result<(), Fail> {
        let molecule = self.prepared.molecule;
        let id = self.nodes[beg]
            .atom
            .expect("only an atom node is expanded, and it has an atom");
        let atom = molecule.atom(id);
        // The bond to the parent, if the edge to the parent still points to
        // this node. After a change of root it may not.
        let previous = self.nodes[beg]
            .edges
            .first()
            .map(|&e| self.edges[e])
            .filter(|edge| edge.beg != beg)
            .and_then(|edge| edge.bond);
        let anion = atom.charge < 0 && self.prepared.fractions[id].is_averaged();
        let origin_atom = self.nodes[ORIGIN].atom;
        for (bond, neighbour) in atom.bonds() {
            let next = neighbour.id();
            let extra = order(bond.order()) - 1;
            // A negative atom of a mancude ring has one duplicate atom for
            // each bond, because its charge moves around the ring.
            let duplicates = if anion { 1 } else { extra };
            if self.visited(beg, next).is_none() {
                self.add_child(beg, next, bond.id())?;
                // The root has no duplicate atoms for its own double bonds,
                // as for the S=O of a sulfoxide.
                if beg != ORIGIN {
                    self.add_duplicates(beg, next, bond.id(), duplicates)?;
                }
            } else if Some(bond.id()) == previous {
                // The duplicate atoms of the bond to the parent.
                if origin_atom != Some(next) {
                    self.add_duplicates(beg, next, bond.id(), extra)?;
                }
            } else {
                self.add_terminal(beg, Some(next), Some(bond.id()), Kind::RingDuplicate)?;
                self.add_duplicates(beg, next, bond.id(), duplicates)?;
            }
        }
        let hydrogens = atom
            .hydrogens
            .expect("the hydrogen counts are checked before labelling");
        (0..hydrogens).try_for_each(|_| self.add_terminal(beg, None, None, Kind::ImplicitHydrogen))
    }
}

/// Returns the atomic mass of an atom for rule 2: the mass of its isotope,
/// or the standard atomic weight of its element if no isotope is specified.
/// A wildcard has the mass 0, so it has the lowest priority. Its isotope is
/// a label, not a mass.
fn atom_mass(kind: AtomKind, isotope: Option<u16>) -> f64 {
    match (kind.element(), isotope) {
        (None, _) => 0.0,
        (Some(element), None) => element.atomic_weight(),
        (Some(element), Some(mass_number)) => element
            .isotope_mass(mass_number)
            .unwrap_or(f64::from(mass_number)),
    }
}
