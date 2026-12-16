//! The atoms and double bonds that can have a stereo configuration: see
//! [`Molecule::possible_stereo`].

use crate::canon::{ranking, ranking_of};
use crate::molecule::{AtomRef, BondRef, UnknownHydrogens};
use crate::view::View;
use crate::{
    AtomId, AtomMap, BondId, BondMap, BondOrder, CheckedMolecule, Element, Molecule, RingSystem,
    RingSystemId, StereoMatching,
};

/// The smallest ring in which a double bond can have a configuration. A
/// double bond in a smaller ring is always cis. RDKit and InChI use the
/// same limit.
const SMALLEST_RING_WITH_TRANS: usize = 8;

impl Molecule {
    /// Returns the atoms and double bonds that can have a stereo
    /// configuration, whether or not the molecule states one.
    ///
    /// An atom is a possible centre if it can hold a
    /// [`Tetrahedral`](crate::Tetrahedral) and its neighbours can be told
    /// apart:
    ///
    /// - The atom has four neighbours, or three and one hydrogen, or three
    ///   and a lone pair. A plain explicit hydrogen counts as a hydrogen,
    ///   not as a neighbour. With a lone pair, the element must be in the
    ///   nitrogen or sulfur group, but not oxygen. A nitrogen with a lone
    ///   pair inverts quickly. It is a possible centre only if it has no
    ///   multiple bond and no neighbour with a multiple bond, and it is in a
    ///   three-membered ring or is a bridgehead, as in RDKit.
    /// - No two neighbours are in the same symmetry class, with one
    ///   exception (see below).
    ///
    /// A double bond can have a configuration if:
    ///
    /// - each end has one or two neighbours other than the other end, at
    ///   most one hydrogen, and no other double or triple bond;
    /// - the bond is not in a ring of fewer than eight atoms;
    /// - the two neighbours of an end are not in the same symmetry class,
    ///   with the same exception.
    ///
    /// The symmetry classes come from the molecule with its stereo
    /// ignored. Two neighbours in the same class are still different if the
    /// part of the molecule behind each of them has another possible centre
    /// or double bond. A configuration there can make the two neighbours
    /// different:
    ///
    /// - If the two neighbours are in a ring with the atom, this gives the
    ///   cis and trans forms of 1,4-dimethylcyclohexane. The other centre
    ///   must be in the same ring system, or be an end of a double bond
    ///   with an end in it. A centre in a chain on the ring does not count:
    ///   the C4 of a 1-substituted piperidine is not a possible centre,
    ///   even if the substituent has a centre.
    /// - If they are in separate branches, this gives the pseudo-asymmetric
    ///   centre of 2,3,4-trihydroxyglutaric acid. Here the stated stereo
    ///   counts. The classes are calculated again with all stated stereo
    ///   except that of the atom or bond itself, and only a possible centre
    ///   or double bond with no stated configuration can break a tie that
    ///   remains. In (2R,4R)-2,3,4-trihydroxyglutaric acid the two branches
    ///   are equal, so the centre between them is not a possible centre.
    ///
    /// When the method removes a candidate centre or double bond, another
    /// candidate can lose the only possible centre or double bond behind
    /// its tied neighbours. The method therefore applies the rules again
    /// until it removes no candidate.
    ///
    /// # Errors
    ///
    /// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an
    /// atom is not known.
    pub fn possible_stereo(&self) -> Result<PossibleStereo, UnknownHydrogens> {
        Ok(self.as_checked()?.possible_stereo())
    }

    /// Returns the stated centres and double bonds whose configuration
    /// gives a different stereoisomer. Only stated configurations can make
    /// two neighbours in the same symmetry class different.
    ///
    /// The rules are those of [`possible_stereo`](Self::possible_stereo),
    /// with three changes:
    ///
    /// - Only an atom or double bond with a stated configuration is a
    ///   candidate.
    /// - A tie is broken only by a stated configuration behind the tied
    ///   neighbours. A possible centre with no stated configuration does
    ///   not break it. For example, if a 4-methylcyclohexylidene acetic
    ///   acid states the geometry of its double bond but not the
    ///   configuration of the ring carbon, the geometry gives no
    ///   stereoisomer.
    /// - A centre with three neighbours in one symmetry class gives no
    ///   stereoisomer, as at the two bridgeheads of quinuclidine. In such a
    ///   cage, the inversion of one bridgehead is not possible in 3D.
    ///
    /// Use this method for stereo that a source states at every possible
    /// centre and double bond, as a reader of 3D coordinates does. It removes the
    /// configurations that RDKit removes when it assigns stereo from
    /// coordinates.
    ///
    /// # Errors
    ///
    /// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an
    /// atom is not known.
    pub fn effective_stereo(&self) -> Result<PossibleStereo, UnknownHydrogens> {
        Ok(self.as_checked()?.effective_stereo())
    }
}

impl CheckedMolecule {
    /// Returns the atoms and double bonds that can have a configuration.
    /// See [`Molecule::possible_stereo`].
    pub fn possible_stereo(&self) -> PossibleStereo {
        self.find_stereo(Mode::Possible)
    }

    /// Returns the stated centres and double bonds whose configuration
    /// gives a different stereoisomer. See [`Molecule::effective_stereo`].
    pub fn effective_stereo(&self) -> PossibleStereo {
        self.find_stereo(Mode::Effective)
    }

    fn find_stereo(&self, mode: Mode) -> PossibleStereo {
        let classes = ranking(self, StereoMatching::Ignored);
        let counted: AtomMap<bool> = self.atoms().map(AtomRef::is_plain_hydrogen).collect();
        let heavy = |atom: AtomRef<'_>| -> Vec<AtomId> {
            atom.neighbours()
                .map(AtomRef::id)
                .filter(|&to| !counted[to])
                .collect()
        };
        let hydrogens = |atom: AtomRef<'_>| {
            let atoms = atom.neighbours().filter(|to| counted[to.id()]).count();
            usize::from(atom.hydrogens.unwrap_or(0)) + atoms
        };

        // Stated stereo elsewhere in the molecule can split a tie between
        // two separate branches. Rank the atoms again with all stated stereo
        // except that of the candidate itself, and keep only the ties that
        // remain. A tie through a ring is kept: see `ties_through_ring`.
        let stated =
            !self.stereocentres().is_empty() || self.bonds().any(|bond| bond.stereo().is_some());
        let ties = |from: AtomId, groups: Vec<Vec<AtomId>>, forget: &dyn Fn(&mut View)| {
            let (ring, branches): (Vec<_>, Vec<_>) = groups
                .into_iter()
                .partition(|group| self.ties_through_ring(from, group));
            let branches = if branches.is_empty() || !stated {
                branches
            } else {
                let mut view = View::new(self, StereoMatching::Exact);
                forget(&mut view);
                let exact = ranking_of(self, &view);
                branches
                    .iter()
                    .flat_map(|group| tied(group, exact.classes()))
                    .collect()
            };
            let tie = |through_ring| {
                move |group| Tie {
                    from,
                    group,
                    through_ring,
                }
            };
            ring.into_iter()
                .map(tie(true))
                .chain(branches.into_iter().map(tie(false)))
                .collect::<Vec<Tie>>()
        };

        let mut centres: Vec<Candidate<AtomId>> = self
            .atoms()
            .filter(|atom| !counted[atom.id()] && self.can_hold_centre(*atom, heavy, hydrogens))
            .filter(|atom| mode == Mode::Possible || atom.stereo().is_some())
            .map(|atom| (atom, tied(&heavy(atom), classes.classes())))
            .filter(|(_, groups)| {
                mode == Mode::Possible || groups.iter().all(|group| group.len() < 3)
            })
            .map(|(atom, groups)| {
                let forget = |view: &mut View| view.forget_centre(atom.id().index());
                Candidate {
                    id: atom.id(),
                    ties: ties(atom.id(), groups, &forget),
                }
            })
            .collect();
        let mut bonds: Vec<Candidate<BondId>> = self
            .bonds()
            .filter(|bond| self.can_hold_geometry(bond.id(), heavy, hydrogens))
            .filter(|bond| mode == Mode::Possible || bond.stereo().is_some())
            .map(|bond| {
                let (a, b) = bond.atoms();
                let id = bond.id().index();
                let forget = |view: &mut View| view.forget_geometry(id);
                let ties = [(a, b), (b, a)]
                    .into_iter()
                    .flat_map(|(end, other)| {
                        let off: Vec<AtomId> = heavy(self.atom(end))
                            .into_iter()
                            .filter(|&n| n != other)
                            .collect();
                        ties(end, tied(&off, classes.classes()), &forget)
                    })
                    .collect();
                Candidate {
                    id: bond.id(),
                    ties,
                }
            })
            .collect();

        // A tie through a ring can be broken by any possible centre or
        // double bond behind it. A tie between branches that remains can be
        // broken only by one with no stated configuration.
        loop {
            let mut atoms = AtomMap::new(self, Possible::No);
            for centre in &centres {
                atoms[centre.id] = Possible::from_stated(self.atom(centre.id).stereo().is_some());
            }
            let mut doubles = BondMap::new(self, Possible::No);
            for bond in &bonds {
                doubles[bond.id] = Possible::from_stated(self.bond(bond.id).stereo().is_some());
            }
            let untied = |ties: &[Tie]| {
                ties.iter().all(|tie| {
                    let counts = |possible: Possible| match (possible, mode) {
                        (Possible::No, _) => false,
                        (Possible::Stated, _) => tie.through_ring,
                        (Possible::Unstated, Mode::Possible) => true,
                        (Possible::Unstated, Mode::Effective) => false,
                    };
                    tie.group.iter().all(|&n| {
                        let within = tie
                            .through_ring
                            .then(|| self.bond_between(tie.from, n))
                            .flatten()
                            .and_then(|bond| bond.ring_system())
                            .map(RingSystem::id);
                        self.has_stereo_behind(
                            Behind {
                                from: tie.from,
                                start: n,
                                within,
                            },
                            |atom| counts(atoms[atom]),
                            |bond| counts(doubles[bond]),
                            &counted,
                        )
                    })
                })
            };
            let before = centres.len() + bonds.len();
            centres.retain(|centre| untied(&centre.ties));
            bonds.retain(|bond| untied(&bond.ties));
            if centres.len() + bonds.len() == before {
                break;
            }
        }
        PossibleStereo {
            centres: centres.into_iter().map(|centre| centre.id).collect(),
            bonds: bonds.into_iter().map(|bond| bond.id).collect(),
        }
    }

    /// Returns whether `atom` has the neighbours, hydrogens and lone pair
    /// to hold a tetrahedral configuration. See
    /// [`possible_stereo`](Self::possible_stereo).
    fn can_hold_centre(
        &self,
        atom: AtomRef<'_>,
        heavy: impl Fn(AtomRef<'_>) -> Vec<AtomId>,
        hydrogens: impl Fn(AtomRef<'_>) -> usize,
    ) -> bool {
        match (heavy(atom).len(), hydrogens(atom)) {
            (4, 0) | (3, 1) => true,
            (3, 0) => {
                // A wildcard has no lone pair, so it holds no centre here.
                let Some(element) = atom.element() else {
                    return false;
                };
                let group = element.group().number();
                let lone_pair = atom.lone_pairs() == Some(1);
                match element {
                    _ if !lone_pair || !matches!(group, 15 | 16) => false,
                    Element::Oxygen => false,
                    Element::Nitrogen => self.nitrogen_can_hold_centre(atom),
                    _ => true,
                }
            }
            _ => false,
        }
    }

    /// Returns whether a nitrogen with three neighbours and a lone pair
    /// keeps its configuration: it is not conjugated, and it is in a
    /// three-membered ring or is a bridgehead.
    fn nitrogen_can_hold_centre(&self, atom: AtomRef<'_>) -> bool {
        let multiple = |a: AtomRef<'_>| a.bonds().any(|(b, _)| b.order() != BondOrder::Single);
        let conjugated = multiple(atom) || atom.neighbours().any(multiple);
        let small_ring = atom.rings().any(|ring| ring.len() == 3);
        !conjugated && (small_ring || is_bridgehead(atom))
    }

    /// Returns whether double bond `id` has the neighbours to hold a cis or
    /// trans configuration, and is not in a ring that is too small. See
    /// [`possible_stereo`](Self::possible_stereo).
    fn can_hold_geometry(
        &self,
        id: BondId,
        heavy: impl Fn(AtomRef<'_>) -> Vec<AtomId>,
        hydrogens: impl Fn(AtomRef<'_>) -> usize,
    ) -> bool {
        let bond = self.bond(id);
        if bond.order() != BondOrder::Double {
            return false;
        }
        let (a, b) = bond.ends();
        let end_fits = |end: AtomRef<'_>, other: AtomId| {
            let off = heavy(end).iter().filter(|&&n| n != other).count();
            let h = hydrogens(end);
            let other_multiple = end.bonds().any(|(other_bond, _)| {
                other_bond.id() != id && other_bond.order() != BondOrder::Single
            });
            (1..=2).contains(&off) && off + h <= 2 && !other_multiple
        };
        let small_ring = self
            .rings()
            .iter()
            .any(|ring| ring.len() < SMALLEST_RING_WITH_TRANS && ring.bonds().contains(&id));
        end_fits(a, b.id()) && end_fits(b, a.id()) && !small_ring
    }

    /// Returns whether the neighbours in `group` of atom `from` are joined
    /// to it by ring bonds.
    ///
    /// The configuration of each centre in such a ring is relative to the
    /// others, as in 1,3,5-trimethylcyclohexane. An inversion of one centre
    /// can give the same molecule, but each centre is still needed to state
    /// which stereoisomer the molecule is. A stated configuration elsewhere
    /// therefore does not remove such a centre.
    fn ties_through_ring(&self, from: AtomId, group: &[AtomId]) -> bool {
        group.iter().all(|&n| {
            self.bond_between(from, n)
                .is_some_and(|bond| bond.is_in_ring())
        })
    }

    /// Returns whether the part of the molecule behind a tied neighbour
    /// has a centre for which `atoms` is true, or a double bond for which
    /// `doubles` is true. See [`Behind`] for the part that is searched. A
    /// double bond counts if one of its ends is in that part, even if the
    /// bond is not in the ring system.
    fn has_stereo_behind(
        &self,
        behind: Behind,
        atoms: impl Fn(AtomId) -> bool,
        doubles: impl Fn(BondId) -> bool,
        counted: &AtomMap<bool>,
    ) -> bool {
        let Behind {
            from,
            start,
            within,
        } = behind;
        let follows = |bond: BondRef<'_>| {
            within.is_none_or(|system| bond.ring_system().map(RingSystem::id) == Some(system))
        };
        let mut seen = AtomMap::new(self, false);
        seen[from] = true;
        seen[start] = true;
        let mut stack = vec![start];
        while let Some(atom) = stack.pop() {
            if atoms(atom) {
                return true;
            }
            for (bond, to) in self.atom(atom).bonds() {
                if doubles(bond.id()) && to.id() != from {
                    return true;
                }
                if follows(bond)
                    && !counted[to.id()]
                    && !std::mem::replace(&mut seen[to.id()], true)
                {
                    stack.push(to.id());
                }
            }
        }
        false
    }
}

/// The part of the molecule behind one tied neighbour of an atom.
#[derive(Debug, Clone, Copy)]
struct Behind {
    /// The atom with the tied neighbours. The search does not pass it.
    from: AtomId,
    /// The tied neighbour where the search starts.
    start: AtomId,
    /// For a tie through a ring, the ring system of the bond from `from`
    /// to `start`. The search then follows only the bonds of this ring
    /// system. A stereo element outside the ring system cannot make the
    /// two ring paths different, because an exchange of the two paths
    /// does not move it. For a tie between separate branches, `None`: the
    /// search follows every bond.
    within: Option<RingSystemId>,
}

/// The question that [`Molecule::find_stereo`] answers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Mode {
    /// [`Molecule::possible_stereo`].
    Possible,
    /// [`Molecule::effective_stereo`].
    Effective,
}

/// An atom or bond that can have a configuration if its ties can be
/// broken.
struct Candidate<I> {
    id: I,
    ties: Vec<Tie>,
}

/// A group of neighbours of one atom that are in the same symmetry class.
struct Tie {
    /// The atom that the neighbours are bonded to: the centre, or an end of
    /// the double bond.
    from: AtomId,
    group: Vec<AtomId>,
    /// Whether the neighbours are joined to `from` by ring bonds.
    through_ring: bool,
}

/// Whether an atom or bond is a possible stereo element in the current
/// round, and whether the molecule states its configuration.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Possible {
    No,
    Stated,
    Unstated,
}

impl Possible {
    fn from_stated(stated: bool) -> Possible {
        if stated {
            Possible::Stated
        } else {
            Possible::Unstated
        }
    }
}

/// Returns the groups of `neighbours` that share a symmetry class, each
/// group with at least two atoms.
fn tied(neighbours: &[AtomId], classes: &AtomMap<u32>) -> Vec<Vec<AtomId>> {
    let mut sorted: Vec<AtomId> = neighbours.to_vec();
    sorted.sort_by_key(|&n| classes[n]);
    sorted
        .chunk_by(|&x, &y| classes[x] == classes[y])
        .filter(|group| group.len() > 1)
        .map(<[AtomId]>::to_vec)
        .collect()
}

/// Returns whether `atom` is a bridgehead: it has at least three ring
/// bonds, and two rings through it share at least two bonds. This follows
/// RDKit's `queryIsAtomBridgehead`.
fn is_bridgehead(atom: AtomRef<'_>) -> bool {
    let ring_bonds = atom.bonds().filter(|(bond, _)| bond.is_in_ring()).count();
    let rings: Vec<_> = atom.rings().collect();
    let shared = |x: usize, y: usize| {
        rings[x]
            .bonds()
            .iter()
            .filter(|bond| rings[y].bonds().contains(bond))
            .count()
    };
    ring_bonds >= 3 && (0..rings.len()).any(|x| (x + 1..rings.len()).any(|y| shared(x, y) >= 2))
}

/// The atoms and double bonds that can have a stereo configuration, from
/// [`Molecule::possible_stereo`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PossibleStereo {
    centres: Vec<AtomId>,
    bonds: Vec<BondId>,
}

impl PossibleStereo {
    /// Returns the atoms that can be tetrahedral centres, in order of id.
    pub fn centres(&self) -> &[AtomId] {
        &self.centres
    }

    /// Returns the double bonds that can have a cis or trans
    /// configuration, in order of id.
    pub fn bonds(&self) -> &[BondId] {
        &self.bonds
    }
}
