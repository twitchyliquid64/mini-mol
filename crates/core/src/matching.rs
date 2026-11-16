//! Telling whether two molecules are the same molecule, whatever order their
//! atoms and bonds were added in: [`Molecule::is_same_molecule`] and
//! [`Molecule::map_onto`].
//!
//! `==` on a [`Molecule`] is stricter: it also wants the same atom ids.
//!
//! The work is matching one graph onto the other. Three things are settled
//! first, so that two ways of holding one molecule look alike:
//!
//! - **Hydrogens.** A plain hydrogen atom bonded to one other atom is
//!   counted on that atom instead, as [`Atom::hydrogens`](crate::Atom::hydrogens)
//!   would hold it.
//! - **Kekulé forms.** A bond between two atoms that each have one double
//!   bond, to an atom that also has just one, is matched as *alternating*
//!   whether it is the single or the double. The double bonds among such
//!   atoms pair them all off, and any two ways of pairing off the same atoms
//!   differ only by going round rings of alternating bonds and swapping
//!   single for double, which is exactly the freedom in drawing benzene. A
//!   bond that is not on such a ring is the same in every pairing, so
//!   butadiene's bonds cannot move.
//! - **Stereo** is re-expressed without the hydrogens that were counted.
//!
//! Atoms are then sorted into classes by what they are and, repeatedly, by
//! the classes of their neighbours, both molecules together. If the two do
//! not have the same classes in the same numbers they differ. Otherwise a
//! search maps atoms of one onto atoms of the other of the same class,
//! working outwards along bonds and going back on a choice when a bond or a
//! stereo arrangement does not carry over.

use std::collections::{HashMap, VecDeque};

use crate::molecule::AtomRef;
use crate::stereo::Tetrahedral;
use crate::{AtomId, Bond, BondOrder, Element, Geometry, Molecule, Neighbour, Winding};

impl Molecule {
    /// Whether `other` is the same molecule as this one, however its atoms
    /// and bonds are ordered.
    ///
    /// The same molecule has the same atoms joined the same way:
    ///
    /// - **Atoms** agree in element, charge, isotope and number of
    ///   hydrogens. Hydrogens count the same as atoms of their own or as a
    ///   count on their neighbour ([`Atom::hydrogens`](crate::Atom::hydrogens)).
    ///   A count not yet known matches only another not known, so call
    ///   [`infer_hydrogens`](Molecule::infer_hydrogens) first on a molecule
    ///   built by hand.
    /// - **Bonds** agree in order, except that rings of alternating single
    ///   and double bonds may have them either way round: the two Kekulé
    ///   forms of a benzene ring are the same molecule. Whether the source
    ///   called a bond aromatic ([`Bond::is_aromatic`]) is not compared.
    /// - **Stereo** agrees: the same centres and double bonds have it
    ///   stated, and with the same handedness and geometry. A molecule and
    ///   its mirror image differ, and so do one with a centre stated and
    ///   one without. A centre stated where there is nothing to tell apart,
    ///   as in `C[C@H](C)O`, matches itself written with either hand.
    ///
    /// Not seen as the same: tautomers, and resonance forms that put a
    /// charge on a different atom or are drawn with and without charges, as
    /// a nitro group can be. Seen as the same though arguably not: the two
    /// ways of placing the double bonds in a ring that alternates without
    /// being aromatic, as in a substituted cyclooctatetraene.
    ///
    /// Quick for molecules as they come. Like any exact graph matching it
    /// can take long on large, highly symmetric graphs that almost match.
    pub fn is_same_molecule(&self, other: &Molecule) -> bool {
        self.map_onto(other).is_some()
    }

    /// [`is_same_molecule`](Self::is_same_molecule), compared as `matching`
    /// says.
    pub fn is_same_molecule_with(&self, other: &Molecule, matching: Matching) -> bool {
        self.map_onto_with(other, matching).is_some()
    }

    /// The atom of `other` each atom of this molecule corresponds to, if
    /// they are the same molecule as [`is_same_molecule`](Self::is_same_molecule)
    /// has it: entry `i` is for the atom with [`AtomId::index`] `i`.
    ///
    /// Where the molecule has symmetry there are several ways to map it and
    /// this is one of them. A hydrogen atom that was counted on its
    /// neighbour has no entry (`None`), since `other` may hold it only as a
    /// count.
    pub fn map_onto(&self, other: &Molecule) -> Option<Vec<Option<AtomId>>> {
        self.map_onto_with(other, Matching::default())
    }

    /// [`map_onto`](Self::map_onto), compared as `matching` says.
    pub fn map_onto_with(
        &self,
        other: &Molecule,
        matching: Matching,
    ) -> Option<Vec<Option<AtomId>>> {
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

/// How two molecules are compared by
/// [`Molecule::is_same_molecule_with`]. The default is what
/// [`Molecule::is_same_molecule`] does.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Matching {
    pub stereo: StereoMatching,
}

/// How far stereo has to agree for two molecules to be the same.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum StereoMatching {
    /// The same centres and double bonds have it stated, the same way.
    #[default]
    Exact,
    /// Compared only where both molecules state it: one with nothing
    /// stated matches any of its stereoisomers.
    WhereStated,
    /// Not compared: stereoisomers are the same molecule.
    Ignored,
}

/// What an atom is, apart from its bonds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct Label {
    element: Element,
    charge: i8,
    isotope: Option<u16>,
    /// The atom's hydrogen count, with its hydrogen atoms added in.
    hydrogens: Option<u8>,
    /// Its hydrogen atoms, where the count is not known.
    hydrogen_atoms: u8,
    /// Whether its handedness is stated.
    centre: bool,
}

/// What a bond is, as far as matching goes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct Link {
    kind: Kind,
    /// Whether its geometry is stated.
    stereo: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
enum Kind {
    Single,
    Double,
    Triple,
    /// Single or double, between atoms whose double bonds can be drawn
    /// more than one way round.
    Alternating,
}

/// The geometry of a double bond, against neighbours that are not counted
/// hydrogens.
#[derive(Debug, Clone, Copy)]
struct Across {
    ends: (usize, usize),
    /// A neighbour of each end.
    beside: (usize, usize),
    geometry: Geometry,
}

/// A molecule as it is matched: atoms by index, its counted hydrogens gone.
struct View {
    /// `None` for a hydrogen counted on its neighbour.
    labels: Vec<Option<Label>>,
    /// For each atom, its neighbours that are not counted hydrogens: the
    /// atom, the bond's index, and what the bond is.
    neighbours: Vec<Vec<(usize, usize, Link)>>,
    /// For each atom, its handedness if stated: its four neighbours, and
    /// the way the last three run seen from the first.
    centres: Vec<Option<([Neighbour; 4], Winding)>>,
    /// For each bond, its geometry if stated.
    geometries: Vec<Option<Across>>,
}

impl View {
    fn new(mol: &Molecule, stereo: StereoMatching) -> View {
        let counted: Vec<bool> = mol.atoms().map(is_counted_hydrogen).collect();
        let is_counted = |id: AtomId| counted[id.index()];

        // Atoms with exactly one double bond, to another such atom.
        let doubles: Vec<usize> = mol
            .atoms()
            .map(|atom| {
                atom.neighbours()
                    .filter(|(_, bond)| bond.order() == BondOrder::Double)
                    .count()
            })
            .collect();
        let mut paired = vec![false; mol.len()];
        for bond in mol.bonds() {
            let (x, y) = bond.atoms();
            if bond.order() == BondOrder::Double
                && doubles[x.index()] == 1
                && doubles[y.index()] == 1
            {
                paired[x.index()] = true;
                paired[y.index()] = true;
            }
        }

        let geometries: Vec<Option<Across>> = mol
            .bonds()
            .iter()
            .map(|bond| match stereo {
                StereoMatching::Ignored => None,
                _ => across(mol, bond, &counted),
            })
            .collect();
        // Whether having stereo stated sets an atom or bond apart.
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
                // Two hydrogens leave nothing to be handed.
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
                    .filter(|(to, _)| is_counted(to.id()))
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
        for (i, bond) in mol.bonds().iter().enumerate() {
            let (x, y) = bond.atoms();
            if is_counted(x) || is_counted(y) {
                continue;
            }
            let (x, y) = (x.index(), y.index());
            let kind = match bond.order() {
                BondOrder::Triple => Kind::Triple,
                _ if paired[x] && paired[y] => Kind::Alternating,
                BondOrder::Single => Kind::Single,
                BondOrder::Double => Kind::Double,
            };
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

    /// The bond joining `x` and `y`, as an index.
    fn bond_between(&self, x: usize, y: usize) -> Option<usize> {
        self.neighbours[x]
            .iter()
            .find(|&&(to, _, _)| to == y)
            .map(|&(_, bond, _)| bond)
    }
}

/// Whether `atom` is a hydrogen that could as well be a count on its
/// neighbour: an ordinary hydrogen with one single bond, to an atom that is
/// not hydrogen. Deuterium, H⁺, the atoms of H₂ and a bridging hydrogen
/// stay atoms.
fn is_counted_hydrogen(atom: AtomRef<'_>) -> bool {
    let plain = atom.element == Element::Hydrogen
        && atom.charge == 0
        && atom.isotope.is_none()
        && atom.hydrogens.unwrap_or(0) == 0;
    let mut bonds = atom.neighbours();
    plain
        && matches!(
            (bonds.next(), bonds.next()),
            (Some((to, bond)), None)
                if bond.order() == BondOrder::Single && to.element != Element::Hydrogen
        )
}

/// The stated geometry of `bond`, told by neighbours that are not counted
/// hydrogens. `None` if not stated, or if an end has no such neighbour and
/// so nothing to tell apart.
fn across(mol: &Molecule, bond: &Bond, counted: &[bool]) -> Option<Across> {
    let stereo = bond.stereo()?;
    let (a, b) = bond.atoms();
    let (beside_a, beside_b) = stereo.references();
    let mut geometry = stereo.geometry();
    // A counted hydrogen gives way to the end's other neighbour, which is
    // on the other side.
    let mut kept = |end: AtomId, other: AtomId, beside: AtomId| {
        if !counted[beside.index()] {
            return Some(beside);
        }
        geometry = geometry.reversed();
        mol.atom(end)
            .neighbours()
            .map(|(to, _)| to.id())
            .find(|&to| to != other && !counted[to.index()])
    };
    let beside_a = kept(a, b, beside_a)?;
    let beside_b = kept(b, a, beside_b)?;
    Some(Across {
        ends: (a.index(), b.index()),
        beside: (beside_a.index(), beside_b.index()),
        geometry,
    })
}

/// The class of a counted hydrogen, which is on no bond and never looked at.
const NO_CLASS: u32 = u32::MAX;

/// Sorts the atoms of both molecules into classes: atoms are in the same
/// class if they have the same label and, as far out as it makes any
/// difference, their neighbours do. Atoms that correspond are always in the
/// same class. `None` if the two molecules do not have the same number of
/// atoms in every class, and so cannot be the same.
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

    // Split each class by the classes around its atoms, until none splits.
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

/// The search for a way to map the atoms of `a` onto those of `b`.
struct Search<'v> {
    a: &'v View,
    b: &'v View,
    classes: &'v [Vec<u32>; 2],
    /// For each atom of `a`, the atom of `b` it is mapped to so far.
    image: Vec<Option<usize>>,
    /// The atoms of `b` mapped to so far.
    taken: Vec<bool>,
    /// Whether stereo stated in `a` carries over to where `b` states none.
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

    /// Maps the atoms one at a time in a fixed order, trying each candidate
    /// in turn and going back to the atom before when none is left.
    fn run(mut self) -> Option<Vec<Option<usize>>> {
        let order = self.order();
        if order.is_empty() {
            return Some(self.image);
        }
        // For each atom mapped or being mapped: its candidates, and how
        // many of them have been tried.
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

    /// The order to map the atoms of `a` in, each with an atom earlier in
    /// the order that it is bonded to, if there is one. Each connected part
    /// is walked outwards from an atom of its rarest class, where there are
    /// fewest ways to start.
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

    /// The atoms of `b` that `atom` might map to: those of its class, and
    /// bonded to the image of the atom it was reached from.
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

    /// Maps `atom` to `to` if every bond and stereo arrangement that this
    /// completes carries over, and says whether it did.
    ///
    /// Carrying bonds over one way is enough: atoms of a class have the
    /// same bonds in number and kind, so `to` has none left over.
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
        // `atom` can be a centre or one of a centre's neighbours, and the
        // end of a double bond or beside one.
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

    /// Whether the handedness of `centre` is that of its image. True while
    /// any of the atoms involved is still to be mapped.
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
        // Sorted the same way, the same neighbours run the same way round.
        let id = AtomId(image as u32);
        Tetrahedral::new(id, mapped, winding)
            == Tetrahedral::new(id, other_neighbours, other_winding)
    }

    /// Whether the geometry of `bond` is that of its image. True while any
    /// of the atoms involved is still to be mapped.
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
        // A neighbour that is not the one `other` goes by is the end's
        // other neighbour, across from it.
        let same_sides = (beside_a == other_beside.0) == (beside_b == other_beside.1);
        stated.geometry
            == if same_sides {
                other.geometry
            } else {
                other.geometry.reversed()
            }
    }
}
