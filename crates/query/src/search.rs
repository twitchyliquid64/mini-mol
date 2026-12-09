//! The matcher: finds the places where a [`Query`] occurs in a [`Target`].
//!
//! The search finds subgraph monomorphisms: maps from the query atoms to
//! distinct target atoms, such that each query atom and each query bond
//! is satisfied by its image. The target can have bonds between mapped
//! atoms that the query does not have.
//!
//! 1. For each query atom, the matcher finds its candidates: the target
//!    atoms that satisfy its expression.
//! 2. It orders the query atoms. Each connected part of the query starts at
//!    the atom with the fewest candidates. The next atom is the unmapped
//!    atom with the most mapped neighbours. If two atoms have the same
//!    number of mapped neighbours, the atom with fewer candidates is next.
//! 3. It maps the atoms in that order and backtracks when no candidate
//!    fits. An atom with a mapped neighbour can map only to a neighbour of
//!    the image of that atom.
//!
//! The search uses an explicit stack and not recursion. It stops after each
//! complete map and continues from there on the next call.

use std::collections::{HashMap, HashSet};
use std::num::NonZeroUsize;
use std::ops::Index;
use std::sync::Arc;

use mm_core::{AtomId, AtomMap, BondId, Neighbour};

use crate::{AtomPrimitive, Query, QueryAtomId, QueryBondId, QueryNeighbour, Target};

/// One occurrence of a query in a target: the target atom for each query
/// atom, and the target bond for each query bond.
///
/// Index a match with a query atom: `m[atom]`.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Match {
    atoms: Vec<AtomId>,
    bonds: Vec<BondId>,
}

impl Match {
    /// Returns the target atom of each query atom, in the order of the query
    /// atoms.
    pub fn atoms(&self) -> &[AtomId] {
        &self.atoms
    }

    /// Returns the target bond of each query bond, in the order of the query
    /// bonds.
    pub fn bonds(&self) -> &[BondId] {
        &self.bonds
    }

    /// Returns the target bond of query bond `id`.
    ///
    /// # Panics
    ///
    /// Panics if `id` is not a bond of the query.
    pub fn bond(&self, id: QueryBondId) -> BondId {
        self.bonds[id.index()]
    }
}

impl Index<QueryAtomId> for Match {
    type Output = AtomId;

    fn index(&self, id: QueryAtomId) -> &AtomId {
        &self.atoms[id.index()]
    }
}

/// Which matches [`Query::matches`] returns when two matches cover the same
/// atoms.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Uniqueness {
    /// One match for each set of target atoms. This is the default, as in
    /// RDKit (`uniquify=True`). `c1ccccc1` has one match in benzene.
    #[default]
    AtomSet,
    /// Every distinct map from query atoms to target atoms. `c1ccccc1` has
    /// 12 matches in benzene: 6 rotations, each in 2 directions.
    Mapping,
}

/// Whether [`Query::matches`] tests the stereo that the query specifies.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Stereo {
    /// The stereo of the query is not tested. This is the default, as in
    /// RDKit (`useChirality=False`).
    #[default]
    Ignored,
    /// Each centre and double bond configuration of the query must agree
    /// with the target. A target centre or double bond with no specified
    /// configuration does not match one that the query specifies. A query
    /// configuration on an atom or bond whose target has no such
    /// configuration does not match either, for example a query centre that
    /// maps to a target atom with only three neighbours.
    Checked,
}

/// The options of [`Query::matches`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct MatchOptions {
    pub uniqueness: Uniqueness,
    pub stereo: Stereo,
    /// The maximum number of matches. `None` means no maximum. The matches
    /// are an iterator, so a caller can also stop early with `take`.
    pub limit: Option<NonZeroUsize>,
}

impl Query {
    /// Returns whether the query occurs at least once in `target`, with the
    /// default options.
    pub fn has_match(&self, target: &Target<'_>) -> bool {
        self.first_match(target).is_some()
    }

    /// Returns one occurrence of the query in `target`, with the default
    /// options, or `None` if there is none.
    pub fn first_match(&self, target: &Target<'_>) -> Option<Match> {
        self.matches(target, MatchOptions::default()).next()
    }

    /// Returns the occurrences of the query in `target`.
    ///
    /// The matches are found one at a time, as the iterator advances. Their
    /// order depends on the search and is not specified. An empty query has
    /// no matches. A query in more than one connected part matches each
    /// part independently: two parts can map to the same connected part of
    /// the target, as in RDKit.
    pub fn matches<'a>(&'a self, target: &'a Target<'a>, options: MatchOptions) -> Matches<'a> {
        let mut cache = Recursions::default();
        Matches {
            search: Search::new(self, target, None, &mut cache),
            options,
            seen: HashSet::new(),
            found: 0,
        }
    }
}

/// The iterator that [`Query::matches`] returns.
#[derive(Debug)]
pub struct Matches<'a> {
    search: Search<'a>,
    options: MatchOptions,
    /// The sorted target atoms of each match returned so far, for
    /// [`Uniqueness::AtomSet`].
    seen: HashSet<Vec<AtomId>>,
    found: usize,
}

impl Iterator for Matches<'_> {
    type Item = Match;

    fn next(&mut self) -> Option<Match> {
        if self
            .options
            .limit
            .is_some_and(|limit| self.found >= limit.get())
        {
            return None;
        }
        loop {
            let atoms = self.search.next_map()?;
            if self.options.stereo == Stereo::Checked && !self.search.stereo_agrees(&atoms) {
                continue;
            }
            if self.options.uniqueness == Uniqueness::AtomSet {
                let mut set = atoms.clone();
                set.sort_unstable();
                if !self.seen.insert(set) {
                    continue;
                }
            }
            self.found += 1;
            let bonds = self.search.bonds_of(&atoms);
            return Some(Match { atoms, bonds });
        }
    }
}

/// The target atoms at which each recursive query has its first atom in a
/// match. The key is the address of the query in its [`Arc`], which stays
/// valid while the outer query holds the `Arc`.
type Recursions = HashMap<usize, AtomMap<bool>>;

/// The state of one search for maps from a query into a target.
#[derive(Debug)]
struct Search<'a> {
    query: &'a Query,
    target: &'a Target<'a>,
    /// For each query atom, whether each target atom satisfies its
    /// expression.
    allowed: Vec<AtomMap<bool>>,
    /// The query atoms in the order in which they are mapped, each with a
    /// query atom earlier in the order that it is bonded to, if there is
    /// one.
    order: Vec<(QueryAtomId, Option<QueryAtomId>)>,
    /// The image of each query atom at this point in the search.
    image: Vec<Option<AtomId>>,
    /// Whether each target atom is the image of a query atom.
    taken: AtomMap<bool>,
    /// For each query atom that is mapped or being mapped, in order: its
    /// candidates, and the number of candidates already tried.
    stack: Vec<(Vec<AtomId>, usize)>,
    /// Whether the search has tried every candidate.
    done: bool,
}

impl<'a> Search<'a> {
    /// Prepares a search. With an `anchor`, the first query atom can map
    /// only to the anchor.
    fn new(
        query: &'a Query,
        target: &'a Target<'a>,
        anchor: Option<AtomId>,
        cache: &mut Recursions,
    ) -> Search<'a> {
        let molecule = target.molecule();
        let allowed: Vec<AtomMap<bool>> = query
            .atoms()
            .map(|q| {
                AtomMap::from_fn(molecule, |t| {
                    let anchored = q.index() != 0 || anchor.is_none_or(|a| a == t);
                    anchored
                        && query
                            .atom_expr(q)
                            .evaluate(&mut |p| atom_satisfies(target, p, t, cache))
                })
            })
            .collect();
        let counts: Vec<usize> = allowed
            .iter()
            .map(|a| a.values().iter().filter(|&&ok| ok).count())
            .collect();
        let order = order(query, &counts);
        let done = query.is_empty() || query.len() > molecule.len() || counts.contains(&0);
        let mut search = Search {
            query,
            target,
            allowed,
            order,
            image: vec![None; query.len()],
            taken: AtomMap::new(molecule, false),
            stack: Vec::new(),
            done,
        };
        if !search.done {
            let first = search.candidates(search.order[0]);
            search.stack.push((first, 0));
        }
        search
    }

    /// Returns the next complete map, as the image of each query atom, or
    /// `None` if there are no more.
    fn next_map(&mut self) -> Option<Vec<AtomId>> {
        while !self.done {
            let Some(depth) = self.stack.len().checked_sub(1) else {
                self.done = true;
                break;
            };
            let (atom, _) = self.order[depth];
            if let Some(was) = self.image[atom.index()].take() {
                self.taken[was] = false;
            }
            let placed = loop {
                let (candidates, next) = self.stack.last_mut().expect("depth exists");
                let Some(&to) = candidates.get(*next) else {
                    break false;
                };
                *next += 1;
                if self.fits(atom, to) {
                    self.image[atom.index()] = Some(to);
                    self.taken[to] = true;
                    break true;
                }
            };
            if !placed {
                self.stack.pop();
            } else if self.stack.len() == self.order.len() {
                return Some(
                    self.image
                        .iter()
                        .map(|to| to.expect("every query atom is mapped"))
                        .collect(),
                );
            } else {
                let next = self.candidates(self.order[self.stack.len()]);
                self.stack.push((next, 0));
            }
        }
        None
    }

    /// Returns the target atoms that `atom` can map to: the neighbours of
    /// the image of `from`, or every atom if `atom` starts a connected part
    /// of the query. [`fits`](Self::fits) tests each of them.
    fn candidates(&self, (atom, from): (QueryAtomId, Option<QueryAtomId>)) -> Vec<AtomId> {
        let allowed = &self.allowed[atom.index()];
        let molecule = self.target.molecule();
        match from.and_then(|from| self.image[from.index()]) {
            Some(image) => molecule
                .atom(image)
                .neighbours()
                .map(|n| n.id())
                .filter(|&n| allowed[n])
                .collect(),
            None => molecule
                .atoms()
                .map(|a| a.id())
                .filter(|&a| allowed[a])
                .collect(),
        }
    }

    /// Returns whether `atom` can map to `to`: `to` is free, satisfies the
    /// expression of `atom`, and has a bond that satisfies each query bond
    /// to a mapped atom.
    fn fits(&self, atom: QueryAtomId, to: AtomId) -> bool {
        let molecule = self.target.molecule();
        !self.taken[to]
            && self.allowed[atom.index()][to]
            && self.query.neighbours(atom).all(|(n, bond)| {
                self.image[n.index()].is_none_or(|n| {
                    molecule.bond_between(to, n).is_some()
                        && self
                            .query
                            .bond_expr(bond)
                            .evaluate(&mut |&p| self.target.bond_test(p, to, n))
                })
            })
    }

    /// Returns the target bond of each query bond for the map `atoms`.
    fn bonds_of(&self, atoms: &[AtomId]) -> Vec<BondId> {
        let molecule = self.target.molecule();
        self.query
            .bonds()
            .map(|bond| {
                let (a, b) = self.query.bond_atoms(bond);
                molecule
                    .bond_between(atoms[a.index()], atoms[b.index()])
                    .expect("a match maps each query bond to a bond")
                    .id()
            })
            .collect()
    }

    /// Returns whether each centre and double bond configuration of the
    /// query agrees with the target under the map `atoms`.
    fn stereo_agrees(&self, atoms: &[AtomId]) -> bool {
        let molecule = self.target.molecule();
        let centres_agree = self.query.centres().iter().all(|centre| {
            let image = atoms[centre.centre().index()];
            let Some(stated) = molecule.atom(image).stereo() else {
                return false;
            };
            let mapped: Vec<Neighbour> = centre
                .neighbours()
                .iter()
                .filter_map(|n| match n {
                    QueryNeighbour::Atom(q) => Some(Neighbour::Atom(atoms[q.index()])),
                    QueryNeighbour::Other => None,
                })
                .collect();
            // The query neighbour that is not an atom maps to the one
            // neighbour of the target centre that no query atom maps to.
            let mut unmapped = stated
                .neighbours()
                .into_iter()
                .filter(|n| !mapped.contains(n));
            let order = centre.neighbours().map(|n| match n {
                QueryNeighbour::Atom(q) => Some(Neighbour::Atom(atoms[q.index()])),
                QueryNeighbour::Other => unmapped.next(),
            });
            let order: Option<Vec<Neighbour>> = order.into_iter().collect();
            order
                .and_then(|order| <[Neighbour; 4]>::try_from(order).ok())
                .and_then(|order| stated.winding_of(order))
                == Some(centre.winding())
        });
        centres_agree
            && self.query.double_bonds().iter().all(|double| {
                let (a, b) = self.query.bond_atoms(double.bond());
                let (beside_a, beside_b) = double.references();
                molecule
                    .bond_between(atoms[a.index()], atoms[b.index()])
                    .and_then(|bond| {
                        bond.geometry(atoms[beside_a.index()], atoms[beside_b.index()])
                    })
                    == Some(double.geometry())
            })
    }
}

/// Returns whether target atom `t` satisfies the atom primitive `p`. For a
/// recursive query, the first call calculates the result for every target
/// atom and stores it in `cache`.
fn atom_satisfies(
    target: &Target<'_>,
    p: &AtomPrimitive,
    t: AtomId,
    cache: &mut Recursions,
) -> bool {
    if let Some(value) = target.atom_test(p, t) {
        return value;
    }
    let AtomPrimitive::Recursive(inner) = p else {
        unreachable!("atom_test gives a value for every other primitive")
    };
    let key = Arc::as_ptr(inner) as usize;
    if let Some(at) = cache.get(&key) {
        return at[t];
    }
    let at = AtomMap::from_fn(target.molecule(), |anchor| {
        Search::new(inner, target, Some(anchor), cache)
            .next_map()
            .is_some()
    });
    let value = at[t];
    cache.insert(key, at);
    value
}

/// Returns the order in which to map the query atoms, each with an
/// earlier atom bonded to it, if there is one. `counts` is the number of
/// candidates of each query atom.
fn order(query: &Query, counts: &[usize]) -> Vec<(QueryAtomId, Option<QueryAtomId>)> {
    let mut placed = vec![false; query.len()];
    let mut order = Vec::with_capacity(query.len());
    while order.len() < query.len() {
        let unplaced = query.atoms().filter(|a| !placed[a.index()]);
        let mapped_neighbours = |a: QueryAtomId| {
            query
                .neighbours(a)
                .filter(|(n, _)| placed[n.index()])
                .count()
        };
        // Select an atom that is bonded to an atom already in the order, if
        // there is one. Of those, select the atom with the most bonds to
        // atoms in the order. If two atoms have the same number, select the
        // atom with fewer candidates.
        let next = unplaced
            .max_by_key(|&a| {
                let bonded = mapped_neighbours(a);
                (
                    bonded > 0,
                    bonded,
                    std::cmp::Reverse(counts[a.index()]),
                    std::cmp::Reverse(a),
                )
            })
            .expect("an unplaced atom remains");
        let from = order
            .iter()
            .map(|&(a, _)| a)
            .find(|&a: &QueryAtomId| query.bond_between(a, next).is_some());
        placed[next.index()] = true;
        order.push((next, from));
    }
    order
}
