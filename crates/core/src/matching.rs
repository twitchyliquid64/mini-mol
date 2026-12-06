//! Molecule identity: tests whether two molecules are the same molecule,
//! independently of the order in which their atoms and bonds were added.
//! The entry points are [`Molecule::is_same_molecule`] and
//! [`Molecule::map_onto`].
//!
//! `==` on a [`Molecule`] is stricter, because it also requires the same
//! atom ids.
//!
//! The test is a graph isomorphism search. Before the search, three
//! properties are normalised, so that two representations of one molecule
//! compare equal:
//!
//! - **Hydrogens.** An ordinary explicit hydrogen atom bonded to one other
//!   atom is converted to an implicit hydrogen of that atom, as
//!   [`Atom::hydrogens`](crate::Atom::hydrogens) records it.
//! - **Kekulé forms.** A double bond is *movable* if each of its two atoms
//!   has exactly one double bond. A single or double bond between two atoms
//!   of movable double bonds is matched as *alternating*, whatever its
//!   order. The movable double bonds form a perfect matching of those
//!   atoms. Two perfect matchings of the same atoms differ only by the
//!   exchange of single and double bonds around rings of alternating bonds,
//!   which is the difference between the Kekulé forms of benzene. A bond
//!   that is not in such a ring has the same order in every matching, so
//!   the bonds of butadiene cannot move.
//! - **Stereo.** Each configuration is expressed again without the explicit
//!   hydrogens that became implicit.
//!
//! The atoms of both molecules are then partitioned into classes, first by
//! their own properties and then, iteratively, by the classes of their
//! neighbours. If the two molecules do not have the same number of atoms in
//! each class, they are different. Otherwise a backtracking search maps
//! each atom of one molecule to an atom of the same class in the other. It
//! proceeds outwards along bonds, and backtracks when a bond or a stereo
//! configuration does not agree.

use std::collections::{HashMap, VecDeque};

use crate::molecule::{AtomRef, BondRef};
use crate::stereo::Tetrahedral;
use crate::{AtomId, AtomMap, BondOrder, Element, Geometry, Molecule, Neighbour, Winding};

impl Molecule {
    /// Returns whether `other` is the same molecule as this one,
    /// independently of the order of its atoms and bonds.
    ///
    /// Two molecules are the same if they have the same atoms, connected in
    /// the same way:
    ///
    /// - **Atoms** must agree in element, charge, isotope and number of
    ///   hydrogens. An explicit hydrogen atom and an implicit hydrogen
    ///   ([`Atom::hydrogens`](crate::Atom::hydrogens)) are equivalent. An
    ///   unknown count matches only another unknown count, so build a
    ///   molecule that is constructed in code with
    ///   [`Hydrogens::Infer`](crate::Hydrogens::Infer).
    /// - **Bonds** must agree in order. The exception is a ring of
    ///   alternating single and double bonds, which matches with the orders
    ///   exchanged: the two Kekulé forms of a benzene ring are the same
    ///   molecule. The aromatic flag from the source
    ///   ([`Bond::is_aromatic`](crate::Bond::is_aromatic)) is not compared.
    /// - **Stereo** must agree. The same centres and double bonds must have
    ///   a specified configuration, with the same chirality and geometry. A
    ///   molecule and its mirror image are different. A molecule with a
    ///   specified centre and the same molecule without it are different.
    ///   A centre specified on an atom that is not a true stereocentre, as
    ///   in `C[C@H](C)O`, matches the same molecule written with either
    ///   configuration.
    ///
    /// The following are treated as different molecules: tautomers, and
    /// resonance forms that put a charge on a different atom or that differ
    /// in the use of charges, as for a nitro group. The following are
    /// treated as the same, although they can be distinct: the two
    /// arrangements of the double bonds in a ring that alternates but is
    /// not aromatic, as in a substituted cyclooctatetraene.
    ///
    /// The comparison is fast for typical molecules. As for any exact graph
    /// isomorphism search, it can be slow for large, highly symmetric
    /// graphs that almost match.
    pub fn is_same_molecule(&self, other: &Molecule) -> bool {
        self.map_onto(other).is_some()
    }

    /// Returns whether `other` is the same molecule as this one, as
    /// [`is_same_molecule`](Self::is_same_molecule) does, with the
    /// comparison options in `matching`.
    pub fn is_same_molecule_with(&self, other: &Molecule, matching: Matching) -> bool {
        self.map_onto_with(other, matching).is_some()
    }

    /// Returns a map from each atom of this molecule to the corresponding
    /// atom of `other`, or `None` if the two are not the same molecule by
    /// the definition of [`is_same_molecule`](Self::is_same_molecule).
    ///
    /// Index the map with an atom of this molecule: `map[atom]`.
    ///
    /// A symmetric molecule has more than one such map, and this method
    /// returns one of them. An explicit hydrogen atom that was treated as an
    /// implicit hydrogen of its neighbour maps to `None`, because `other`
    /// can have that hydrogen only as an implicit hydrogen.
    pub fn map_onto(&self, other: &Molecule) -> Option<AtomMap<Option<AtomId>>> {
        self.map_onto_with(other, Matching::default())
    }

    /// Returns the atom map, as [`map_onto`](Self::map_onto) does, with the
    /// comparison options in `matching`.
    pub fn map_onto_with(
        &self,
        other: &Molecule,
        matching: Matching,
    ) -> Option<AtomMap<Option<AtomId>>> {
        let (a, b) = (
            View::new(self, matching.stereo),
            View::new(other, matching.stereo),
        );
        let classes = classes(&a, &b)?;
        let lenient = matching.stereo == StereoMatching::WhereStated;
        let image = Search::new(&a, &b, &classes, lenient).run()?;
        Some(
            image
                .into_iter()
                .map(|to| to.map(|i| AtomId(i as u32)))
                .collect(),
        )
    }
}

/// The comparison options for [`Molecule::is_same_molecule_with`] and
/// [`Molecule::map_onto_with`]. [`Molecule::is_same_molecule`] uses the
/// default.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Matching {
    pub stereo: StereoMatching,
}

/// The degree to which stereo configurations must agree for two molecules
/// to be the same.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum StereoMatching {
    /// The same centres and double bonds must have a specified
    /// configuration, and the configurations must be equal.
    #[default]
    Exact,
    /// Configurations are compared only where both molecules specify
    /// them. A molecule with no specified configuration matches each of its
    /// stereoisomers.
    WhereStated,
    /// Configurations are not compared. Stereoisomers are the same
    /// molecule.
    Ignored,
}

/// The properties of an atom that are compared, without its bonds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct Label {
    element: Element,
    charge: i8,
    isotope: Option<u16>,
    /// The implicit hydrogen count of the atom plus the number of its
    /// explicit hydrogens that are treated as implicit. `None` if the
    /// implicit count is unknown.
    hydrogens: Option<u8>,
    /// The number of those explicit hydrogens, if the implicit count is
    /// unknown. Otherwise 0.
    hydrogen_atoms: u8,
    /// Whether the chirality of the atom is specified. Always `false`
    /// unless the comparison is [`StereoMatching::Exact`].
    centre: bool,
}

/// The properties of a bond that are compared.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct Link {
    kind: Kind,
    /// Whether the cis/trans configuration of the bond is specified. Always
    /// `false` unless the comparison is [`StereoMatching::Exact`].
    stereo: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
enum Kind {
    Single,
    Double,
    Triple,
    /// A single or double bond between two atoms of movable double bonds
    /// (see the [module docs](self)).
    Alternating,
}

/// The configuration of a double bond, relative to neighbours that are not
/// hydrogens treated as implicit.
#[derive(Debug, Clone, Copy)]
struct Across {
    ends: (usize, usize),
    /// A neighbour of each end.
    beside: (usize, usize),
    geometry: Geometry,
}

/// The normalised form of a molecule that the search compares. Atoms are
/// identified by index. Explicit hydrogens that are treated as implicit are
/// removed.
struct View {
    /// `None` for an explicit hydrogen that is treated as implicit.
    labels: Vec<Option<Label>>,
    /// For each atom, its neighbours that are not hydrogens treated as
    /// implicit: the neighbour, the index of the bond, and the [`Link`] of
    /// the bond.
    neighbours: Vec<Vec<(usize, usize, Link)>>,
    /// For each atom, its chirality if specified: its four neighbours, and
    /// the winding of the last three viewed from the first.
    centres: Vec<Option<([Neighbour; 4], Winding)>>,
    /// For each bond, its configuration if specified.
    geometries: Vec<Option<Across>>,
}

impl View {
    fn new(mol: &Molecule, stereo: StereoMatching) -> View {
        let counted: AtomMap<bool> = mol.atoms().map(is_counted_hydrogen).collect();
        let is_counted = |id: AtomId| counted[id];

        // Mark atoms with exactly one double bond to another such atom.
        let doubles: AtomMap<usize> = mol
            .atoms()
            .map(|atom| {
                atom.bonds()
                    .filter(|(bond, _)| bond.order() == BondOrder::Double)
                    .count()
            })
            .collect();
        let mut paired = AtomMap::new(mol, false);
        for bond in mol.bonds() {
            let (x, y) = bond.atoms();
            if bond.order() == BondOrder::Double && doubles[x] == 1 && doubles[y] == 1 {
                paired[x] = true;
                paired[y] = true;
            }
        }

        let geometries: Vec<Option<Across>> = mol
            .bonds()
            .map(|bond| match stereo {
                StereoMatching::Ignored => None,
                _ => across(mol, bond, &counted),
            })
            .collect();
        // True if stated stereo makes an atom or bond different.
        let stated_differs = stereo == StereoMatching::Exact;

        let centres: Vec<Option<([Neighbour; 4], Winding)>> = mol
            .atoms()
            .map(|atom| {
                let stated = atom
                    .stereo()
                    .filter(|_| stereo != StereoMatching::Ignored)?;
                let neighbours = stated.neighbours().map(|n| match n {
                    Neighbour::Atom(id) if is_counted(id) => Neighbour::Hydrogen,
                    other => other,
                });
                let hydrogens = neighbours
                    .iter()
                    .filter(|&&n| n == Neighbour::Hydrogen)
                    .count();
                // A centre with two hydrogens is not chiral.
                (hydrogens <= 1).then_some((neighbours, stated.winding()))
            })
            .collect();

        let labels = mol
            .atoms()
            .map(|atom| {
                if is_counted(atom.id()) {
                    return None;
                }
                let hydrogen_atoms = atom
                    .neighbours()
                    .filter(|to| is_counted(to.id()))
                    .count()
                    .min(usize::from(u8::MAX)) as u8;
                Some(Label {
                    element: atom.element,
                    charge: atom.charge,
                    isotope: atom.isotope,
                    hydrogens: atom.hydrogens.map(|h| h.saturating_add(hydrogen_atoms)),
                    hydrogen_atoms: if atom.hydrogens.is_some() {
                        0
                    } else {
                        hydrogen_atoms
                    },
                    centre: stated_differs && centres[atom.id().index()].is_some(),
                })
            })
            .collect();

        let mut neighbours = vec![Vec::new(); mol.len()];
        for (i, bond) in mol.bonds().enumerate() {
            let (x, y) = bond.atoms();
            if is_counted(x) || is_counted(y) {
                continue;
            }
            let kind = match bond.order() {
                BondOrder::Triple => Kind::Triple,
                _ if paired[x] && paired[y] => Kind::Alternating,
                BondOrder::Single => Kind::Single,
                BondOrder::Double => Kind::Double,
            };
            let (x, y) = (x.index(), y.index());
            let link = Link {
                kind,
                stereo: stated_differs && geometries[i].is_some(),
            };
            neighbours[x].push((y, i, link));
            neighbours[y].push((x, i, link));
        }

        View {
            labels,
            neighbours,
            centres,
            geometries,
        }
    }

    fn len(&self) -> usize {
        self.labels.len()
    }

    /// Returns the index of the bond between `x` and `y`.
    fn bond_between(&self, x: usize, y: usize) -> Option<usize> {
        self.neighbours[x]
            .iter()
            .find(|&&(to, _, _)| to == y)
            .map(|&(_, bond, _)| bond)
    }
}

/// Returns whether `atom` is an explicit hydrogen that is equivalent to an
/// implicit hydrogen of its neighbour.
///
/// Such an atom is a neutral hydrogen with no specific isotope and no
/// implicit hydrogens of its own, with exactly one bond, which is a single
/// bond to an atom that is not hydrogen. Deuterium, H⁺, the atoms of H₂ and
/// a bridging hydrogen stay as atoms.
fn is_counted_hydrogen(atom: AtomRef<'_>) -> bool {
    let plain = atom.element == Element::Hydrogen
        && atom.charge == 0
        && atom.isotope.is_none()
        && atom.hydrogens.unwrap_or(0) == 0;
    let mut bonds = atom.bonds();
    plain
        && matches!(
            (bonds.next(), bonds.next()),
            (Some((bond, to)), None)
                if bond.order() == BondOrder::Single && to.element != Element::Hydrogen
        )
}

/// Returns the specified configuration of `bond`, relative to neighbours
/// that are not hydrogens treated as implicit.
///
/// Returns `None` if the configuration is not specified, or if an end has
/// no such neighbour, in which case there are no cis and trans forms to
/// distinguish.
fn across(mol: &Molecule, bond: BondRef<'_>, counted: &AtomMap<bool>) -> Option<Across> {
    let stereo = bond.stereo()?;
    let (a, b) = bond.atoms();
    let (beside_a, beside_b) = stereo.references();
    let mut geometry = stereo.geometry();
    // Replace a counted hydrogen with the other neighbour of the end.
    // That neighbour is on the opposite side, so reverse the geometry.
    let mut kept = |end: AtomId, other: AtomId, beside: AtomId| {
        if !counted[beside] {
            return Some(beside);
        }
        geometry = geometry.reversed();
        mol.atom(end)
            .neighbours()
            .map(|to| to.id())
            .find(|&to| to != other && !counted[to])
    };
    let beside_a = kept(a, b, beside_a)?;
    let beside_b = kept(b, a, beside_b)?;
    Some(Across {
        ends: (a.index(), b.index()),
        beside: (beside_a.index(), beside_b.index()),
        geometry,
    })
}

/// The class of an explicit hydrogen that is treated as implicit. Such an
/// atom has no bonds in the [`View`], and the search does not visit it.
const NO_CLASS: u32 = u32::MAX;

/// Partitions the atoms of both molecules into classes by iterative
/// refinement.
///
/// Two atoms are in the same class if they have the same label and their
/// neighbours have the same classes, refined until the partition is stable.
/// Atoms that correspond in an isomorphism are always in the same class.
///
/// Returns `None` if the two molecules do not have the same number of atoms
/// in every class. In that case they cannot be the same molecule.
fn classes(a: &View, b: &View) -> Option<[Vec<u32>; 2]> {
    let mut by_label: HashMap<Label, u32> = HashMap::new();
    let mut classes = [a, b].map(|view| {
        view.labels
            .iter()
            .map(|label| match label {
                Some(label) => {
                    let next = by_label.len() as u32;
                    *by_label.entry(*label).or_insert(next)
                }
                None => NO_CLASS,
            })
            .collect::<Vec<u32>>()
    });
    let mut count = by_label.len();

    // Split each class by the classes of its neighbours. Stop when no
    // class splits.
    loop {
        let mut by_surroundings: HashMap<(u32, Vec<(Link, u32)>), u32> = HashMap::new();
        let mut split = |view: &View, classes: &[u32]| -> Vec<u32> {
            (0..view.len())
                .map(|i| {
                    if classes[i] == NO_CLASS {
                        return NO_CLASS;
                    }
                    let mut around: Vec<(Link, u32)> = view.neighbours[i]
                        .iter()
                        .map(|&(to, _, link)| (link, classes[to]))
                        .collect();
                    around.sort_unstable();
                    let next = by_surroundings.len() as u32;
                    *by_surroundings.entry((classes[i], around)).or_insert(next)
                })
                .collect()
        };
        let next = [split(a, &classes[0]), split(b, &classes[1])];
        let split_into = by_surroundings.len();
        classes = next;
        if split_into == count {
            break;
        }
        count = split_into;
    }

    let sorted = |classes: &[u32]| {
        let mut sorted: Vec<u32> = classes
            .iter()
            .copied()
            .filter(|&class| class != NO_CLASS)
            .collect();
        sorted.sort_unstable();
        sorted
    };
    (sorted(&classes[0]) == sorted(&classes[1])).then_some(classes)
}

/// The backtracking search for a map from the atoms of `a` to the atoms of
/// `b`.
struct Search<'v> {
    a: &'v View,
    b: &'v View,
    classes: &'v [Vec<u32>; 2],
    /// For each atom of `a`, the atom of `b` that it is mapped to at this
    /// point in the search.
    image: Vec<Option<usize>>,
    /// Whether each atom of `b` is the image of an atom of `a` at this
    /// point in the search.
    taken: Vec<bool>,
    /// Whether a configuration that `a` specifies matches a centre or bond
    /// for which `b` specifies none.
    lenient: bool,
}

impl<'v> Search<'v> {
    fn new(a: &'v View, b: &'v View, classes: &'v [Vec<u32>; 2], lenient: bool) -> Search<'v> {
        Search {
            lenient,
            a,
            b,
            classes,
            image: vec![None; a.len()],
            taken: vec![false; b.len()],
        }
    }

    /// Maps the atoms one at a time in a fixed order. Tries each candidate
    /// in sequence and backtracks to the previous atom when no candidate
    /// remains. Returns the complete map, or `None` if there is none.
    fn run(mut self) -> Option<Vec<Option<usize>>> {
        let order = self.order();
        if order.is_empty() {
            return Some(self.image);
        }
        // For each atom that is mapped or being mapped: its candidates, and
        // the number of candidates already tried.
        let mut tried: Vec<(Vec<usize>, usize)> = vec![(self.candidates(order[0]), 0)];
        while !tried.is_empty() {
            let (atom, _) = order[tried.len() - 1];
            let (candidates, next) = tried.last_mut().expect("checked not empty");
            if let Some(was) = self.image[atom].take() {
                self.taken[was] = false;
            }
            let mut placed = false;
            while let Some(&to) = candidates.get(*next) {
                *next += 1;
                if self.fits(atom, to) {
                    placed = true;
                    break;
                }
            }
            if !placed {
                tried.pop();
            } else if tried.len() == order.len() {
                return Some(self.image);
            } else {
                tried.push((self.candidates(order[tried.len()]), 0));
            }
        }
        None
    }

    /// Returns the order in which to map the atoms of `a`. Each atom is
    /// paired with an earlier atom in the order that it is bonded to, if
    /// there is one.
    ///
    /// Each connected component is traversed breadth-first from an atom of
    /// its smallest class, which gives the fewest candidates for the first
    /// atom.
    fn order(&self) -> Vec<(usize, Option<usize>)> {
        let classes = &self.classes[0];
        let mut size: HashMap<u32, usize> = HashMap::new();
        for &class in classes {
            *size.entry(class).or_default() += 1;
        }
        let mut starts: Vec<usize> = (0..self.a.len())
            .filter(|&i| classes[i] != NO_CLASS)
            .collect();
        starts.sort_by_key(|&i| (size[&classes[i]], i));

        let mut order = Vec::with_capacity(starts.len());
        let mut seen = vec![false; self.a.len()];
        let mut queue = VecDeque::new();
        for start in starts {
            if seen[start] {
                continue;
            }
            seen[start] = true;
            queue.push_back((start, None));
            while let Some((atom, from)) = queue.pop_front() {
                order.push((atom, from));
                for &(to, _, _) in &self.a.neighbours[atom] {
                    if !seen[to] {
                        seen[to] = true;
                        queue.push_back((to, Some(atom)));
                    }
                }
            }
        }
        order
    }

    /// Returns the atoms of `b` that `atom` can map to: the atoms of its
    /// class that are bonded to the image of the atom it was reached from.
    /// If `atom` starts a component, returns all atoms of its class.
    fn candidates(&self, (atom, from): (usize, Option<usize>)) -> Vec<usize> {
        let class = self.classes[0][atom];
        let in_class = |&to: &usize| self.classes[1][to] == class;
        match from.and_then(|from| self.image[from]) {
            Some(from) => self.b.neighbours[from]
                .iter()
                .map(|&(to, _, _)| to)
                .filter(in_class)
                .collect(),
            None => (0..self.b.len()).filter(in_class).collect(),
        }
    }

    /// Maps `atom` to `to` if every bond and stereo configuration that the
    /// mapping completes agrees between `a` and `b`. Returns whether the
    /// atom was mapped.
    ///
    /// It is sufficient to check the bonds in one direction, from `a` to
    /// `b`. Atoms of one class have the same number and kinds of bonds, so
    /// `to` has no additional bonds.
    fn fits(&mut self, atom: usize, to: usize) -> bool {
        if self.taken[to] {
            return false;
        }
        let bonds_carry = self.a.neighbours[atom].iter().all(|&(n, _, link)| {
            self.image[n].is_none_or(|n| {
                self.b.neighbours[to]
                    .iter()
                    .any(|&(other, _, other_link)| other == n && other_link == link)
            })
        });
        if !bonds_carry {
            return false;
        }
        self.image[atom] = Some(to);
        // `atom` can be a centre or a neighbour of a centre. It can also be
        // the end of a double bond or a neighbour of an end.
        let stereo_carries = std::iter::once(atom)
            .chain(self.a.neighbours[atom].iter().map(|&(n, _, _)| n))
            .all(|near| {
                self.centre_carries(near)
                    && self.a.neighbours[near]
                        .iter()
                        .all(|&(_, bond, _)| self.geometry_carries(bond))
            });
        if !stereo_carries {
            self.image[atom] = None;
            return false;
        }
        self.taken[to] = true;
        true
    }

    /// Returns whether the chirality of `centre` agrees with that of its
    /// image. Returns `true` if `centre` or one of its neighbour atoms is
    /// not yet mapped.
    fn centre_carries(&self, centre: usize) -> bool {
        let (Some((neighbours, winding)), Some(image)) =
            (self.a.centres[centre], self.image[centre])
        else {
            return true;
        };
        let mut mapped = neighbours;
        for neighbour in &mut mapped {
            if let Neighbour::Atom(id) = *neighbour {
                match self.image[id.index()] {
                    Some(to) => *neighbour = Neighbour::Atom(AtomId(to as u32)),
                    None => return true,
                }
            }
        }
        let Some((other_neighbours, other_winding)) = self.b.centres[image] else {
            return self.lenient;
        };
        // `Tetrahedral::new` sorts the neighbours. Equal values have the same
        // chirality.
        let id = AtomId(image as u32);
        Tetrahedral::new(id, mapped, winding)
            == Tetrahedral::new(id, other_neighbours, other_winding)
    }

    /// Returns whether the configuration of `bond` agrees with that of its
    /// image. Returns `true` if one of the four atoms that define it is not
    /// yet mapped.
    fn geometry_carries(&self, bond: usize) -> bool {
        let Some(stated) = self.a.geometries[bond] else {
            return true;
        };
        let image = |atom: usize| self.image[atom];
        let (Some(a), Some(b), Some(beside_a), Some(beside_b)) = (
            image(stated.ends.0),
            image(stated.ends.1),
            image(stated.beside.0),
            image(stated.beside.1),
        ) else {
            return true;
        };
        let Some(other) = self
            .b
            .bond_between(a, b)
            .and_then(|bond| self.b.geometries[bond])
        else {
            return self.lenient;
        };
        let other_beside = if other.ends.0 == a {
            other.beside
        } else {
            (other.beside.1, other.beside.0)
        };
        // If a reference neighbour differs from the one in `other`, it is
        // the other neighbour of the end, on the opposite side.
        let same_sides = (beside_a == other_beside.0) == (beside_b == other_beside.1);
        stated.geometry
            == if same_sides {
                other.geometry
            } else {
                other.geometry.reversed()
            }
    }
}
