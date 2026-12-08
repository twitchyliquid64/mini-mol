//! The canonical order of the atoms of a molecule: see
//! [`Molecule::canonical_ranking`].
//!
//! The order is found by individualisation and refinement with an exact
//! search, on the normalised form that [`Molecule::is_same_molecule`] also
//! uses (see the [`matching`](crate::matching) module docs):
//!
//! 1. Each atom gets an initial colour from its own properties and the
//!    kinds of its bonds. The colours are then refined by the colours of
//!    the neighbours until no colour class splits.
//! 2. If each class has one atom, the colours give a total order. If not,
//!    the search takes the first smallest class with more than one atom.
//!    For each atom of that class, it gives the atom a colour of its own,
//!    refines again, and continues from there.
//! 3. Each total order is a leaf of the search. The certificate of a leaf
//!    is the molecule written in that order: its bonds and its stereo
//!    configurations, with each atom replaced by its position.
//! 4. The canonical order is the leaf with the smallest certificate.
//! 5. Two leaves with equal certificates give an automorphism of the
//!    molecule. The orbits of the automorphisms are the symmetry classes.
//!    At each node, the search tries only one atom of each orbit of the
//!    automorphisms that fix the atoms already given a colour of their
//!    own. The subtrees of the other atoms of the orbit have the same
//!    certificates. Without this pruning, a molecule such as C60 has too
//!    many leaves to visit.
//!
//! The colours depend only on the structure of the molecule and not on the
//! atom ids. The set of certificates is therefore the same for every atom
//! order of the same molecule, and so is its smallest member.
//!
//! The refinement does not use stereo. Stereo is only in the certificate.
//! The result is therefore exact for meso compounds and for a configuration
//! on an atom that is not a true stereocentre: the search tries both orders
//! of two equivalent neighbours and keeps the smaller certificate.

use crate::molecule::UnknownHydrogens;
use crate::view::{Across, Label, Link, View};
use crate::{AtomId, AtomMap, Geometry, Molecule, Neighbour, StereoMatching, Tetrahedral};
use crate::Winding;

impl Molecule {
    /// Calculates the canonical order of the atoms of this molecule.
    ///
    /// The order is the same for every atom order of the same molecule. Two
    /// molecules that are the same by
    /// [`is_same_molecule`](Self::is_same_molecule) therefore get the same
    /// order, up to the symmetry of the molecule. A plain explicit hydrogen
    /// atom ([`AtomRef::is_plain_hydrogen`](crate::AtomRef::is_plain_hydrogen))
    /// is ranked after every other atom, in the order of the rank of its
    /// neighbour.
    ///
    /// The search is exact. It is fast for typical molecules. For a large
    /// molecule with many equivalent atoms that carry a configuration that
    /// the symmetry makes meaningless, as in `C[C@H](C)O`, the number of
    /// orders to compare doubles with each such atom.
    ///
    /// # Errors
    ///
    /// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an
    /// atom is not known.
    pub fn canonical_ranking(&self) -> Result<CanonicalRanking, UnknownHydrogens> {
        self.check_hydrogens()?;
        Ok(ranking(self, StereoMatching::Exact))
    }
}

/// The canonical order of the atoms of a molecule and their symmetry
/// classes, from [`Molecule::canonical_ranking`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CanonicalRanking {
    rank: AtomMap<u32>,
    class: AtomMap<u32>,
}

impl CanonicalRanking {
    /// Returns the position of `atom` in the canonical order, from 0.
    ///
    /// # Panics
    ///
    /// Panics if `atom` is out of range for the molecule.
    pub fn rank(&self, atom: AtomId) -> u32 {
        self.rank[atom]
    }

    /// Returns the rank of each atom. The ranks are a permutation of
    /// `0..len`.
    pub fn ranks(&self) -> &AtomMap<u32> {
        &self.rank
    }

    /// Returns the symmetry class of `atom`.
    ///
    /// Two atoms have the same class if and only if an automorphism of the
    /// molecule maps one to the other. An automorphism keeps every atom
    /// property, bond and stereo configuration that
    /// [`Molecule::is_same_molecule`] compares. The class is the lowest
    /// rank of the atoms in the class.
    ///
    /// # Panics
    ///
    /// Panics if `atom` is out of range for the molecule.
    pub fn class(&self, atom: AtomId) -> u32 {
        self.class[atom]
    }

    /// Returns the symmetry class of each atom. See
    /// [`class`](Self::class).
    pub fn classes(&self) -> &AtomMap<u32> {
        &self.class
    }

    /// Iterates over the atoms in canonical order.
    pub fn order(&self) -> impl ExactSizeIterator<Item = AtomId> + use<> {
        let mut order: Vec<AtomId> = self.rank.ids().collect();
        order.sort_by_key(|&atom| self.rank[atom]);
        order.into_iter()
    }
}

/// Calculates the ranking of `mol`, with stereo compared as `stereo`
/// states. Every hydrogen count must be known.
pub(crate) fn ranking(mol: &Molecule, stereo: StereoMatching) -> CanonicalRanking {
    let view = View::new(mol, stereo);
    let graph = Graph::new(&view);
    let mut search = Search {
        graph: &graph,
        first: None,
        best: None,
        automorphisms: Vec::new(),
        orbits: Orbits::new(graph.atoms.len()),
    };
    search.visit(graph.initial_colours(), &mut Vec::new());
    let best = search.best.map_or_else(Vec::new, |leaf| leaf.rank);
    let mut orbits = search.orbits;

    // The class of an atom is the lowest rank in its orbit.
    let mut lowest = vec![u32::MAX; graph.atoms.len()];
    for (atom, &r) in best.iter().enumerate() {
        let root = orbits.find(atom);
        lowest[root] = lowest[root].min(r);
    }

    // Rank the hydrogens that are treated as implicit after the other
    // atoms, by the rank of their neighbour and then by id.
    let mut hydrogens: Vec<(u32, usize, usize)> = view
        .labels
        .iter()
        .enumerate()
        .filter(|(_, label)| label.is_none())
        .map(|(i, _)| {
            let neighbour = mol
                .atom(AtomId(i as u32))
                .neighbours()
                .next()
                .expect("a plain hydrogen has one neighbour");
            let neighbour = graph.index[neighbour.id().index()]
                .expect("the neighbour of a plain hydrogen is not a plain hydrogen");
            (best[neighbour], i, neighbour)
        })
        .collect();
    hydrogens.sort_unstable();

    let mut rank = vec![0; mol.len()];
    let mut class = vec![0; mol.len()];
    for (atom, &view_index) in graph.atoms.iter().enumerate() {
        rank[view_index] = best[atom];
        class[view_index] = lowest[orbits.find(atom)];
    }
    // A hydrogen is in the class of the hydrogens whose neighbours are in
    // the orbit of its own neighbour.
    let mut lowest_hydrogen = vec![u32::MAX; graph.atoms.len()];
    for (position, &(_, view_index, neighbour)) in hydrogens.iter().enumerate() {
        let r = (graph.atoms.len() + position) as u32;
        let root = orbits.find(neighbour);
        lowest_hydrogen[root] = lowest_hydrogen[root].min(r);
        rank[view_index] = r;
        class[view_index] = lowest_hydrogen[root];
    }
    CanonicalRanking {
        rank: rank.into(),
        class: class.into(),
    }
}

/// The atoms of a [`View`] that are not hydrogens treated as implicit,
/// numbered from 0, with their bonds and stereo.
struct Graph {
    /// The view index of each atom.
    atoms: Vec<usize>,
    /// The graph index of each view index, or `None` for a hydrogen that is
    /// treated as implicit.
    index: Vec<Option<usize>>,
    labels: Vec<Label>,
    /// For each atom, its neighbours and the [`Link`] of the bond to each.
    neighbours: Vec<Vec<(usize, Link)>>,
    /// The tetrahedral centres: the atom, its four neighbours (an atom
    /// neighbour holds a graph index), and the winding.
    centres: Vec<(usize, [Neighbour; 4], Winding)>,
    /// The double bonds with a configuration, with graph indices.
    doubles: Vec<Across>,
}

impl Graph {
    fn new(view: &View) -> Graph {
        let atoms: Vec<usize> = (0..view.len())
            .filter(|&i| view.labels[i].is_some())
            .collect();
        let mut index = vec![None; view.len()];
        for (graph, &atom) in atoms.iter().enumerate() {
            index[atom] = Some(graph);
        }
        let at = |i: usize| index[i].expect("only atoms that are not plain hydrogens");
        let labels = atoms
            .iter()
            .map(|&i| view.labels[i].expect("filtered above"))
            .collect();
        let neighbours = atoms
            .iter()
            .map(|&i| {
                view.neighbours[i]
                    .iter()
                    .map(|&(to, _, link)| (at(to), link))
                    .collect()
            })
            .collect();
        let centres = atoms
            .iter()
            .filter_map(|&i| {
                let (neighbours, winding) = view.centres[i]?;
                let neighbours = neighbours.map(|n| match n {
                    Neighbour::Atom(id) => Neighbour::Atom(AtomId(at(id.index()) as u32)),
                    other => other,
                });
                Some((at(i), neighbours, winding))
            })
            .collect();
        let doubles = view
            .geometries
            .iter()
            .flatten()
            .map(|across| Across {
                ends: (at(across.ends.0), at(across.ends.1)),
                beside: (at(across.beside.0), at(across.beside.1)),
                geometry: across.geometry,
            })
            .collect();
        Graph {
            atoms,
            index,
            labels,
            neighbours,
            centres,
            doubles,
        }
    }

    /// Returns the colours from the label of each atom and the kinds of its
    /// bonds.
    fn initial_colours(&self) -> Vec<u32> {
        let keys: Vec<(Label, Vec<Link>)> = self
            .labels
            .iter()
            .zip(&self.neighbours)
            .map(|(&label, neighbours)| {
                let mut links: Vec<Link> = neighbours.iter().map(|&(_, link)| link).collect();
                links.sort_unstable();
                (label, links)
            })
            .collect();
        colours_of(&keys).0
    }

    /// Splits the colour classes by the colours of the neighbours, until no
    /// class splits.
    fn refine(&self, colours: &mut Vec<u32>) {
        let mut cells = count_cells(colours);
        loop {
            let keys: Vec<(u32, Vec<(Link, u32)>)> = self
                .neighbours
                .iter()
                .zip(colours.iter())
                .map(|(neighbours, &colour)| {
                    let mut around: Vec<(Link, u32)> = neighbours
                        .iter()
                        .map(|&(to, link)| (link, colours[to]))
                        .collect();
                    around.sort_unstable();
                    (colour, around)
                })
                .collect();
            let (next, count) = colours_of(&keys);
            if count == cells {
                return;
            }
            cells = count;
            *colours = next;
        }
    }

    /// Returns the certificate of the total order `rank`, which gives the
    /// position of each atom.
    fn certificate(&self, rank: &[u32]) -> Certificate {
        let mut bonds: Vec<(u32, u32, Link)> = self
            .neighbours
            .iter()
            .enumerate()
            .flat_map(|(x, neighbours)| {
                neighbours
                    .iter()
                    .filter(move |&&(y, _)| x < y)
                    .map(move |&(y, link)| {
                        let (x, y) = (rank[x], rank[y]);
                        (x.min(y), x.max(y), link)
                    })
            })
            .collect();
        bonds.sort_unstable();

        let mut centres: Vec<(u32, [Neighbour; 4], bool)> = self
            .centres
            .iter()
            .map(|&(centre, neighbours, winding)| {
                let neighbours = neighbours.map(|n| match n {
                    Neighbour::Atom(id) => Neighbour::Atom(AtomId(rank[id.index()])),
                    other => other,
                });
                let ranked = Tetrahedral::new(AtomId(rank[centre]), neighbours, winding);
                (
                    rank[centre],
                    ranked.neighbours(),
                    ranked.winding() == Winding::Clockwise,
                )
            })
            .collect();
        centres.sort_unstable();

        let mut doubles: Vec<(u32, u32, bool)> = self
            .doubles
            .iter()
            .map(|across| {
                let ((a, b), (beside_a, beside_b)) = (across.ends, across.beside);
                // Express the geometry relative to the neighbour with the
                // lowest rank at each end. The other neighbour of an end is
                // on the opposite side.
                let lowest = |end: usize, other: usize| {
                    self.neighbours[end]
                        .iter()
                        .map(|&(to, _)| to)
                        .filter(|&to| to != other)
                        .min_by_key(|&to| rank[to])
                        .expect("an end with a configuration has a neighbour")
                };
                let same = (lowest(a, b) == beside_a) == (lowest(b, a) == beside_b);
                let geometry = if same {
                    across.geometry
                } else {
                    across.geometry.reversed()
                };
                let (a, b) = (rank[a], rank[b]);
                (a.min(b), a.max(b), geometry == Geometry::Cis)
            })
            .collect();
        doubles.sort_unstable();

        Certificate {
            bonds,
            centres,
            doubles,
        }
    }
}

/// Returns a colour for each key, and the number of distinct colours.
///
/// The colour of a key is the number of keys that are strictly smaller.
/// Equal keys get equal colours, and the colours of a class of `n` equal
/// keys leave room for `n` positions.
fn colours_of<K: Ord>(keys: &[K]) -> (Vec<u32>, usize) {
    let mut order: Vec<usize> = (0..keys.len()).collect();
    order.sort_by(|&x, &y| keys[x].cmp(&keys[y]));
    let mut colours = vec![0; keys.len()];
    let mut cells = 0;
    let mut start = 0;
    for (position, pair) in order.iter().enumerate() {
        if position == 0 || keys[order[position - 1]] != keys[*pair] {
            start = position as u32;
            cells += 1;
        }
        colours[*pair] = start;
    }
    (colours, cells)
}

/// Returns the number of distinct colours.
fn count_cells(colours: &[u32]) -> usize {
    let mut seen = vec![false; colours.len()];
    colours
        .iter()
        .filter(|&&colour| !std::mem::replace(&mut seen[colour as usize], true))
        .count()
}

/// Returns the first smallest colour class with more than one atom: its
/// colour and its atoms, in order of index. Returns `None` if every class
/// has one atom.
fn target_cell(colours: &[u32]) -> Option<(u32, Vec<usize>)> {
    let mut sizes = vec![0usize; colours.len()];
    for &colour in colours {
        sizes[colour as usize] += 1;
    }
    let (colour, _) = sizes
        .iter()
        .enumerate()
        .filter(|&(_, &size)| size > 1)
        .min_by_key(|&(colour, &size)| (size, colour))?;
    let colour = colour as u32;
    let atoms = (0..colours.len())
        .filter(|&atom| colours[atom] == colour)
        .collect();
    Some((colour, atoms))
}

/// Gives `atom`, of the class with colour `colour`, a class of its own. The
/// atom keeps the colour. The other atoms of the class get the next colour.
fn individualise(colours: &mut [u32], colour: u32, atom: usize) {
    for (other, c) in colours.iter_mut().enumerate() {
        if *c == colour && other != atom {
            *c = colour + 1;
        }
    }
}

/// The molecule written in one total order of its atoms. Two orders with
/// equal certificates differ by an automorphism of the molecule.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct Certificate {
    /// Each bond as the two ranks, the lower first, and its link.
    bonds: Vec<(u32, u32, Link)>,
    /// Each centre as its rank, its neighbours sorted by rank (an atom
    /// neighbour holds the rank), and whether the winding is clockwise.
    centres: Vec<(u32, [Neighbour; 4], bool)>,
    /// Each double bond with a configuration as its two ranks, and whether
    /// the neighbours with the lowest rank at each end are cis.
    doubles: Vec<(u32, u32, bool)>,
}

/// A total order of the atoms, with its certificate.
#[derive(Clone)]
struct Leaf {
    rank: Vec<u32>,
    certificate: Certificate,
}

/// The search over the orders of the atoms.
struct Search<'g> {
    graph: &'g Graph,
    /// The first leaf found.
    first: Option<Leaf>,
    /// The leaf with the smallest certificate so far.
    best: Option<Leaf>,
    /// The automorphisms found so far. Each maps an atom to its image.
    automorphisms: Vec<Vec<usize>>,
    /// The orbits of the group that the automorphisms generate.
    orbits: Orbits,
}

impl Search<'_> {
    /// Refines `colours` and searches the orders below them. `fixed` holds
    /// the atoms that were given a colour of their own on the way to this
    /// node, in order.
    ///
    /// An automorphism that fixes each atom of `fixed` maps the subtree of
    /// one atom of the target class onto the subtree of its image, with
    /// the same certificates. The search therefore tries only one atom of
    /// each orbit of these automorphisms.
    fn visit(&mut self, mut colours: Vec<u32>, fixed: &mut Vec<usize>) {
        self.graph.refine(&mut colours);
        let Some((colour, atoms)) = target_cell(&colours) else {
            self.leaf(colours);
            return;
        };
        let mut tried: Vec<usize> = Vec::new();
        // The orbits of the automorphisms that fix `fixed`, and the number
        // of automorphisms that they were calculated from.
        let mut local: Option<(usize, Orbits)> = None;
        for atom in atoms {
            if !tried.is_empty() {
                if local
                    .as_ref()
                    .is_none_or(|(count, _)| *count != self.automorphisms.len())
                {
                    local = Some((self.automorphisms.len(), self.orbits_fixing(fixed)));
                }
                let (_, orbits) = local.as_mut().expect("set above");
                let root = orbits.find(atom);
                if tried.iter().any(|&other| orbits.find(other) == root) {
                    continue;
                }
            }
            tried.push(atom);
            let mut next = colours.clone();
            individualise(&mut next, colour, atom);
            fixed.push(atom);
            self.visit(next, fixed);
            fixed.pop();
        }
    }

    /// Returns the orbits of the automorphisms found so far that fix each
    /// atom of `fixed`.
    fn orbits_fixing(&self, fixed: &[usize]) -> Orbits {
        let mut orbits = Orbits::new(self.graph.atoms.len());
        self.automorphisms
            .iter()
            .filter(|map| fixed.iter().all(|&atom| map[atom] == atom))
            .for_each(|map| orbits.join(map));
        orbits
    }

    fn leaf(&mut self, rank: Vec<u32>) {
        let leaf = Leaf {
            certificate: self.graph.certificate(&rank),
            rank,
        };
        let Some(first) = &self.first else {
            self.first = Some(leaf.clone());
            self.best = Some(leaf);
            return;
        };
        let best = self.best.as_ref().expect("set with the first leaf");
        let found = if leaf.certificate == first.certificate {
            Some(automorphism(first, &leaf))
        } else if leaf.certificate == best.certificate {
            Some(automorphism(best, &leaf))
        } else {
            None
        };
        if let Some(map) = found {
            self.orbits.join(&map);
            self.automorphisms.push(map);
        } else if leaf.certificate < best.certificate {
            self.best = Some(leaf);
        }
    }
}

/// Returns the automorphism that maps each atom of `to` to the atom with
/// the same rank in `from`. The two leaves must have equal certificates.
fn automorphism(from: &Leaf, to: &Leaf) -> Vec<usize> {
    let mut at_rank = vec![0; from.rank.len()];
    for (atom, &r) in from.rank.iter().enumerate() {
        at_rank[r as usize] = atom;
    }
    to.rank.iter().map(|&r| at_rank[r as usize]).collect()
}

/// A partition of the atoms into orbits, as a union-find structure.
struct Orbits {
    parent: Vec<usize>,
}

impl Orbits {
    fn new(len: usize) -> Orbits {
        Orbits {
            parent: (0..len).collect(),
        }
    }

    /// Returns the representative of the orbit of `atom`.
    fn find(&mut self, atom: usize) -> usize {
        let mut root = atom;
        while self.parent[root] != root {
            root = self.parent[root];
        }
        // Point each atom on the path directly at the root.
        let mut at = atom;
        while self.parent[at] != root {
            at = std::mem::replace(&mut self.parent[at], root);
        }
        root
    }

    /// Joins the orbit of each atom with the orbit of its image under
    /// `map`.
    fn join(&mut self, map: &[usize]) {
        for (atom, &image) in map.iter().enumerate() {
            let (a, b) = (self.find(atom), self.find(image));
            if a != b {
                self.parent[a.max(b)] = a.min(b);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Atom, BondOrder, Element, Hydrogens, MoleculeBuilder};

    /// A chain of carbons with the bond orders `orders`, built in the order
    /// of `atoms` (a permutation of the chain positions).
    fn chain(orders: &[BondOrder], atoms: &[usize]) -> Molecule {
        let mut b = MoleculeBuilder::new();
        let mut ids = vec![None; atoms.len()];
        for &position in atoms {
            ids[position] = Some(b.add_atom(Element::Carbon));
        }
        for (position, &order) in orders.iter().enumerate() {
            let (x, y) = (ids[position].unwrap(), ids[position + 1].unwrap());
            b.add_bond(x, y, order).unwrap();
        }
        b.build(Hydrogens::Infer).unwrap()
    }

    /// Returns the canonical positions of the chain positions of `chain`.
    fn ranked(mol: &Molecule, atoms: &[usize]) -> Vec<u32> {
        let ranking = mol.canonical_ranking().unwrap();
        let mut by_position = vec![0; atoms.len()];
        for (id, &position) in atoms.iter().enumerate() {
            by_position[position] = ranking.rank(AtomId(id as u32));
        }
        by_position
    }

    #[test]
    fn the_ranks_do_not_depend_on_the_atom_order() {
        use BondOrder::{Double, Single};
        // But-1-ene: C=C-C-C. Each atom is different.
        let orders = [Double, Single, Single];
        let a = [0, 1, 2, 3];
        let b = [3, 1, 0, 2];
        let first = ranked(&chain(&orders, &a), &a);
        assert_eq!(first, ranked(&chain(&orders, &b), &b));
        let mut sorted = first.clone();
        sorted.sort_unstable();
        assert_eq!(sorted, [0, 1, 2, 3]);
    }

    #[test]
    fn plain_hydrogens_rank_last() {
        let mut b = MoleculeBuilder::new();
        let h = b.add_atom(Element::Hydrogen);
        let o = b.add_atom(Element::Oxygen);
        b.add_bond(h, o, BondOrder::Single).unwrap();
        let water = b.build(Hydrogens::Infer).unwrap();
        let ranking = water.canonical_ranking().unwrap();
        assert_eq!((ranking.rank(o), ranking.rank(h)), (0, 1));
        assert_eq!(ranking.order().collect::<Vec<_>>(), [o, h]);
    }

    #[test]
    fn unknown_hydrogens_are_an_error() {
        let mut b = MoleculeBuilder::new();
        b.add_atom(Atom::new(Element::Carbon));
        let mol = b.build(Hydrogens::AsStated).unwrap();
        assert!(mol.canonical_ranking().is_err());
    }
}
