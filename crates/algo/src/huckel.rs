//! The π electrons of a molecule by Hückel's method: [`pi_systems`].
//!
//! Each atom of a π system brings one p orbital, and the method mixes them
//! into molecular orbitals knowing only which atoms are bonded. An orbital's
//! energy is `α + xβ`, where α is the energy of an electron in a carbon's p
//! orbital and β, which is negative, that of the bond between two: so the
//! larger `x`, the lower the orbital. Energies here are given as `x`.
//!
//! An atom other than carbon holds its electrons at `α + hβ`, and bonds with
//! `kβ`. The values of `h` and `k` start from the usual ones, after
//! Streitwieser and Van-Catledge (*J. Org. Chem.* 1980, **45**, 4801), with
//! the overlap of a lone pair raised until the method puts the groups that
//! steady a cation in the order they are found in: an amine's nitrogen over
//! an ether's oxygen, over a phenyl or a vinyl group, over a methyl. A
//! hydrocarbon comes out as the plain method has it. Three things are added
//! to it:
//!
//! - an alkyl group on a carbon of the system counts as a weak donor of two
//!   electrons, which is hyperconjugation, and what tells propene's two
//!   carbons apart;
//! - a carbon's `h` rises with the positive [σ charge](crate::partial_charges)
//!   its neighbours leave on it, so that the carbon of an acyl chloride
//!   holds electrons more tightly than that of a ketone;
//! - a sulfonyl or phosphoryl group on a carbon of the system counts as a
//!   weak acceptor, an empty orbital, which is what makes a vinyl sulfone
//!   take a nucleophile.

use mm_core::{
    AtomId, AtomMap, AtomRef, BondId, BondOrder, Element, Hybridisation, Molecule, UnknownHydrogens,
};

use crate::charges::is_nitro_past_octet;
use crate::partial_charges;

/// How far a unit of σ charge on an atom moves its `h`.
const INDUCTION: f64 = 1.5;

/// The `h` and `k` of an alkyl group taken as a donor of two electrons.
const ALKYL: (f64, f64) = (2.0, 0.65);

/// The `h` and `k` of a sulfonyl or phosphoryl group taken as an empty
/// orbital.
const ACCEPTOR: (f64, f64) = (-0.5, 0.6);

/// The most orbitals a system can have and still have each atom's
/// localisation energies worked out, which takes time as the fourth power
/// of their number.
const MOST_LOCALISED: usize = 256;

/// One π system of a molecule: atoms whose p orbitals overlap, each with
/// the next, and the electrons in them.
#[derive(Debug, Clone, PartialEq)]
pub struct PiSystem {
    /// The system's atoms, in order of id. An atom with two p orbitals, as
    /// each carbon of a triple bond has, is in two systems.
    pub atoms: Vec<PiAtom>,
    /// The electrons the atoms give between them.
    pub electrons: u32,
    /// The energy of the highest orbital holding an electron, as `x` in
    /// `α + xβ`: 1 for ethene and for benzene, less for anything that gives
    /// its electrons up more easily. `None` for a system with no electrons.
    pub homo: Option<f64>,
    /// The energy of the lowest orbital with room for an electron: −1 for
    /// ethene, nearer 0 for anything that takes electrons more easily.
    /// `None` for a system that is full, as a lone pair on its own is.
    pub lumo: Option<f64>,
}

/// One atom's part in a [`PiSystem`].
///
/// Its costs are energies in units of β, and the less a cost, the readier
/// the atom. Which of them it has turns on what it [`gives`](Self::gives):
/// an atom giving a pair has what the pair gains from the system, and any
/// other what it costs to give or take a pair at the atom.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PiAtom {
    pub atom: AtomId,
    pub gives: Gives,
}

/// What an atom gives a π system, and with it what a bond at the atom
/// costs.
///
/// Two costs are kept for an atom giving one electron or none:
///
/// - `electrophile_cost`: what it costs the system to give two electrons
///   at this atom to a bond with an electrophile: Wheland's localisation
///   energy, the π energy lost when the atom and two electrons are taken
///   out. 2 for a carbon of ethene, 2.54 for one of benzene, and 1.2 for
///   the far carbon of an enamine. [`NotPossible`](Cost::NotPossible)
///   where the system has not two electrons to give.
/// - `nucleophile_cost`: what it costs the system to take a nucleophile's
///   pair at this atom: the π energy lost when the atom is taken out and
///   its electrons stay. 2 for a carbon of ethene, 1.5 for that of a
///   ketone and nothing for a carbocation with no neighbours to help it.
///   Less by one and a half times what a carbon's σ charge adds to its
///   `h`, the new bond being the stronger for it.
///   [`NotPossible`](Cost::NotPossible) where the rest of the system has
///   no room.
///
/// An atom giving a pair has no room for a nucleophile's, and gives its
/// own as a lone pair, so it has neither: it has its `delocalisation`
/// instead.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Gives {
    /// An empty orbital: a carbocation's or a borane's.
    Nothing {
        electrophile_cost: Cost,
        nucleophile_cost: Cost,
    },
    /// One electron: an end of a π bond, or a radical's.
    One {
        electrophile_cost: Cost,
        nucleophile_cost: Cost,
    },
    /// A pair: a lone pair beside a π bond, as an amide's nitrogen gives.
    Pair {
        /// What the pair gains by being spread over the system, and so
        /// loses on being used to make a bond: 0.8 for the nitrogen of an
        /// amide, 0.45 for that of aniline, and next to nothing for a
        /// chlorine on a benzene ring. It is a localisation energy as an
        /// electrophile cost is, but counted from the pair on its own atom,
        /// so one is to be set against the other only for carbon.
        delocalisation: Cost,
    },
}

impl Gives {
    /// The electrons given: none, one or two.
    pub const fn electrons(self) -> u8 {
        match self {
            Gives::Nothing { .. } => 0,
            Gives::One { .. } => 1,
            Gives::Pair { .. } => 2,
        }
    }
}

impl PiAtom {
    /// The electrons the atom gives the system: one from each end of a π
    /// bond, two for a lone pair, none for an empty orbital.
    pub const fn electrons(&self) -> u8 {
        self.gives.electrons()
    }

    /// What it costs to give a pair at this atom to an electrophile
    /// ([`Gives`]). [`NotPossible`](Cost::NotPossible) for an atom giving
    /// a pair, which has its [`pair_delocalisation`](Self::pair_delocalisation)
    /// in its place.
    pub const fn electrophile_cost(&self) -> Cost {
        match self.gives {
            Gives::Nothing {
                electrophile_cost, ..
            }
            | Gives::One {
                electrophile_cost, ..
            } => electrophile_cost,
            Gives::Pair { .. } => Cost::NotPossible,
        }
    }

    /// What it costs to take a nucleophile's pair at this atom
    /// ([`Gives`]). [`NotPossible`](Cost::NotPossible) for an atom giving
    /// a pair, which has no room.
    pub const fn nucleophile_cost(&self) -> Cost {
        match self.gives {
            Gives::Nothing {
                nucleophile_cost, ..
            }
            | Gives::One {
                nucleophile_cost, ..
            } => nucleophile_cost,
            Gives::Pair { .. } => Cost::NotPossible,
        }
    }

    /// What the atom's pair gains from the system
    /// ([`Gives::Pair`]). [`NotPossible`](Cost::NotPossible) for an atom
    /// giving one electron or none.
    pub const fn pair_delocalisation(&self) -> Cost {
        match self.gives {
            Gives::Pair { delocalisation } => delocalisation,
            Gives::Nothing { .. } | Gives::One { .. } => Cost::NotPossible,
        }
    }
}

/// What a bond at one atom costs its π system, or why there is no saying.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Cost {
    /// An energy in units of β. The less, the readier.
    Energy(f64),
    /// No such bond can be made at this atom: it has no pair to give or no
    /// room to take one, or the system has not the electrons or the room.
    NotPossible,
    /// The system is too large to work through atom by atom, at more than
    /// 256 orbitals. The bond may well be possible.
    TooLarge,
}

impl Cost {
    /// The energy, if there is one.
    pub const fn energy(self) -> Option<f64> {
        match self {
            Cost::Energy(energy) => Some(energy),
            Cost::NotPossible | Cost::TooLarge => None,
        }
    }

    fn map(self, with: impl FnOnce(f64) -> f64) -> Cost {
        match self {
            Cost::Energy(energy) => Cost::Energy(with(energy)),
            other => other,
        }
    }

    /// The lesser of two: the lower energy, and failing an energy, that
    /// there might have been one.
    fn least(self, other: Cost) -> Cost {
        match (self, other) {
            (Cost::Energy(a), Cost::Energy(b)) => Cost::Energy(a.min(b)),
            (Cost::Energy(a), _) | (_, Cost::Energy(a)) => Cost::Energy(a),
            (Cost::TooLarge, _) | (_, Cost::TooLarge) => Cost::TooLarge,
            (Cost::NotPossible, Cost::NotPossible) => Cost::NotPossible,
        }
    }
}

/// The π systems of a molecule, as [`pi_systems`] finds them: a slice of
/// [`PiSystem`], in order of the first atom of each, that can also be asked
/// about one atom.
#[derive(Debug, Clone, PartialEq)]
pub struct PiSystems {
    systems: Vec<PiSystem>,
    /// For each atom, the systems it is in and its place in each.
    of_atom: AtomMap<Vec<(usize, usize)>>,
}

impl PiSystems {
    /// The systems, in order of the first atom of each.
    pub fn systems(&self) -> &[PiSystem] {
        &self.systems
    }

    /// The parts `atom` has in π systems, each with its system: none for an
    /// atom with no p orbital in one, and two for a carbon of a triple
    /// bond.
    pub fn of(&self, atom: AtomId) -> impl Iterator<Item = (&PiSystem, &PiAtom)> {
        let places = self.of_atom.get(atom).map_or(&[][..], Vec::as_slice);
        places.iter().map(|&(system, part)| {
            let system = &self.systems[system];
            (system, &system.atoms[part])
        })
    }

    /// Whether `atom` is in a π system.
    pub fn contains(&self, atom: AtomId) -> bool {
        self.of(atom).next().is_some()
    }

    /// The least [`electrophile_cost`](PiAtom::electrophile_cost) of `atom`
    /// across the systems it is in. [`NotPossible`](Cost::NotPossible) for
    /// an atom in none.
    pub fn electrophile_cost(&self, atom: AtomId) -> Cost {
        self.least(atom, PiAtom::electrophile_cost)
    }

    /// The least [`nucleophile_cost`](PiAtom::nucleophile_cost) of `atom`
    /// across the systems it is in.
    pub fn nucleophile_cost(&self, atom: AtomId) -> Cost {
        self.least(atom, PiAtom::nucleophile_cost)
    }

    /// The [`pair_delocalisation`](PiAtom::pair_delocalisation) of `atom`.
    pub fn pair_delocalisation(&self, atom: AtomId) -> Cost {
        self.least(atom, PiAtom::pair_delocalisation)
    }

    fn least(&self, atom: AtomId, cost: impl Fn(&PiAtom) -> Cost) -> Cost {
        self.of(atom)
            .map(|(_, part)| cost(part))
            .fold(Cost::NotPossible, Cost::least)
    }
}

impl std::ops::Deref for PiSystems {
    type Target = [PiSystem];

    fn deref(&self) -> &[PiSystem] {
        &self.systems
    }
}

impl<'a> IntoIterator for &'a PiSystems {
    type Item = &'a PiSystem;
    type IntoIter = std::slice::Iter<'a, PiSystem>;

    fn into_iter(self) -> Self::IntoIter {
        self.systems.iter()
    }
}

/// The π systems of `mol`, in order of the first atom of each.
///
/// An atom is in one by a double or triple bond, by a lone pair beside one
/// (the nitrogen of an amide, the oxygen of an ester, a halogen on a
/// benzene ring), or by an empty orbital, which is a system of its own if
/// nothing is beside it. The two π bonds of a triple bond are two systems,
/// as are the two double bonds of an allene, which are at right angles.
///
/// A double bond past an octet is left out: the S=O of a sulfone and the
/// P=O of a phosphate are not π bonds as a C=O is. A nitro group is taken
/// the same however it is written.
///
/// `Err` if any atom's hydrogen count is not known
/// ([`Molecule::check_hydrogens`]): a lone pair is told from a C–H by it.
///
/// ```
/// use mm_algo::pi_systems;
///
/// // Acrolein, C=C–C=O. A nucleophile adds to the carbonyl carbon or the
/// // far end of the double bond, and not to the carbon between.
/// let acrolein = mm_parse::smiles::parse("C=CC=O").unwrap().into_molecule();
/// let pi = pi_systems(&acrolein).unwrap();
/// assert_eq!((pi.len(), pi[0].electrons), (1, 4));
/// let ids: Vec<_> = acrolein.atoms().map(|atom| atom.id()).collect();
/// let cost = |atom: usize| pi.nucleophile_cost(ids[atom]).energy().unwrap();
/// let (far, between, carbonyl) = (cost(0), cost(1), cost(2));
/// assert!(far < between && carbonyl < between);
/// ```
pub fn pi_systems(mol: &Molecule) -> Result<PiSystems, UnknownHydrogens> {
    mol.check_hydrogens()?;
    Ok(systems_of(mol))
}

/// [`pi_systems`], on a molecule whose hydrogen counts are known.
pub(crate) fn systems_of(mol: &Molecule) -> PiSystems {
    let basis = Basis::of(mol);
    let mut seen = vec![false; basis.orbitals.len()];
    let mut systems = Vec::new();
    for start in 0..basis.orbitals.len() {
        if seen[start] || basis.orbitals[start].kind != Kind::Atom {
            continue;
        }
        // The orbitals that can be reached from this one.
        let mut members = vec![start];
        seen[start] = true;
        let mut next = 0;
        while next < members.len() {
            for &(to, _) in &basis.joined[members[next]] {
                if !seen[to] {
                    seen[to] = true;
                    members.push(to);
                }
            }
            next += 1;
        }
        members.sort_unstable();
        systems.push(basis.solve(&members));
    }
    systems.sort_by_key(|system| system.atoms[0].atom);
    let mut of_atom = AtomMap::new(mol, Vec::new());
    for (index, system) in systems.iter().enumerate() {
        for (place, part) in system.atoms.iter().enumerate() {
            of_atom[part.atom].push((index, place));
        }
    }
    PiSystems { systems, of_atom }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    /// A p orbital of an atom.
    Atom,
    /// An alkyl group's bonds, standing in as a donor, or a sulfonyl
    /// group's, standing in as an acceptor.
    Group,
    /// One end of a π bond whose other end is not here, as the oxygen of a
    /// sulfone. Left out.
    Dangling,
}

struct Orbital {
    atom: AtomId,
    kind: Kind,
    electrons: u8,
    h: f64,
    /// What its σ charge adds to `h`.
    induced: f64,
    k: f64,
}

struct Basis {
    orbitals: Vec<Orbital>,
    /// For each orbital, those it overlaps and the `k` of each overlap.
    joined: Vec<Vec<(usize, f64)>>,
}

impl Basis {
    fn of(mol: &Molecule) -> Basis {
        let mut orbitals: Vec<Orbital> = Vec::new();
        // Each atom's p orbitals, with the π bond each is an end of.
        let mut of_atom: AtomMap<Vec<(usize, Option<BondId>)>> = AtomMap::new(mol, Vec::new());
        for atom in mol.atoms() {
            let held: Vec<(u8, Option<BondId>)> = match atom.valence_orbitals() {
                Some(valence) => valence
                    .p()
                    .iter()
                    .map(|occupant| match occupant.bond() {
                        Some(bond) if is_second_nitro_oxygen(atom, bond) => (2, Some(bond)),
                        bond => (occupant.electrons(), bond),
                    })
                    .collect(),
                // Taken as it is with its charges apart: one electron, and
                // a pair on the second of its oxygens.
                None if is_nitro_past_octet(atom) => vec![(1, None)],
                None => Vec::new(),
            };
            for (electrons, bond) in held {
                let (h, k) = parameters(atom, electrons, bond.is_some());
                of_atom[atom.id()].push((orbitals.len(), bond));
                orbitals.push(Orbital {
                    atom: atom.id(),
                    kind: Kind::Atom,
                    electrons,
                    h,
                    induced: 0.0,
                    k,
                });
            }
        }

        let mut pairs: Vec<(usize, usize)> = Vec::new();
        for bond in mol.bonds() {
            let (a, b) = bond.atoms();
            if bond.order() == BondOrder::Single {
                // Side by side, the first p orbital of each and then the
                // second.
                pairs.extend(
                    of_atom[a]
                        .iter()
                        .zip(&of_atom[b])
                        .map(|(&(x, _), &(y, _))| (x, y)),
                );
                continue;
            }
            let ends = |atom: AtomId| -> Vec<usize> {
                let own: Vec<usize> = of_atom[atom]
                    .iter()
                    .filter(|(_, of)| *of == Some(bond.id()))
                    .map(|&(orbital, _)| orbital)
                    .collect();
                match of_atom[atom][..] {
                    // The nitrogen of a nitro group, above.
                    [(only, None)] if own.is_empty() => vec![only],
                    _ => own,
                }
            };
            pairs.extend(ends(a).into_iter().zip(ends(b)));
        }

        // An atom of the third period or a halogen keeps its lone pairs in
        // its hybrids, but one of them still overlaps a π system beside it.
        for atom in mol.atoms() {
            let donor = matches!(
                atom.element,
                Element::Sulfur
                    | Element::Selenium
                    | Element::Fluorine
                    | Element::Chlorine
                    | Element::Bromine
                    | Element::Iodine
            ) && of_atom[atom.id()].is_empty()
                && atom.hybridisation() == Some(Hybridisation::Sp3)
                && atom.lone_pairs().is_some_and(|pairs| pairs > 0);
            let beside: Vec<usize> = atom
                .neighbours()
                .filter_map(|to| of_atom[to.id()].first().map(|&(orbital, _)| orbital))
                .collect();
            if !donor || beside.is_empty() {
                continue;
            }
            let (h, k) = parameters(atom, 2, false);
            pairs.extend(beside.into_iter().map(|to| (orbitals.len(), to)));
            of_atom[atom.id()].push((orbitals.len(), None));
            orbitals.push(Orbital {
                atom: atom.id(),
                kind: Kind::Atom,
                electrons: 2,
                h,
                induced: 0.0,
                k,
            });
        }

        let charges = partial_charges(mol);
        for orbital in &mut orbitals {
            let atom = mol.atom(orbital.atom);
            if atom.element == Element::Carbon && atom.charge == 0 {
                orbital.induced = INDUCTION * charges[orbital.atom].max(0.0);
            }
        }

        // One for each alkyl group on each carbon, so that a CH₂ between
        // two systems does not make them one.
        for atom in mol.atoms().filter(|atom| atom.element == Element::Carbon) {
            let Some(&(carbon, _)) = of_atom[atom.id()].first() else {
                continue;
            };
            for group in atom.neighbours() {
                let (electrons, (h, k)) = if is_alkyl(group) {
                    (2, ALKYL)
                } else if is_past_octet_acceptor(group) {
                    (0, ACCEPTOR)
                } else {
                    continue;
                };
                if !of_atom[group.id()].is_empty() {
                    continue;
                }
                pairs.push((orbitals.len(), carbon));
                orbitals.push(Orbital {
                    atom: group.id(),
                    kind: Kind::Group,
                    electrons,
                    h,
                    induced: 0.0,
                    k,
                });
            }
        }

        let mut joined = vec![Vec::new(); orbitals.len()];
        for (x, y) in pairs {
            let k = orbitals[x].k * orbitals[y].k;
            joined[x].push((y, k));
            joined[y].push((x, k));
        }
        // An end of a π bond whose other end has no orbital for it.
        for &(orbital, bond) in of_atom.values().iter().flatten() {
            if bond.is_some() && joined[orbital].is_empty() {
                orbitals[orbital].kind = Kind::Dangling;
            }
        }
        Basis { orbitals, joined }
    }

    /// The orbitals of one system, `members`, mixed and filled.
    fn solve(&self, members: &[usize]) -> PiSystem {
        let n = members.len();
        let place = |orbital: usize| members.binary_search(&orbital).expect("in the system");
        let mut matrix = vec![0.0; n * n];
        for (row, &orbital) in members.iter().enumerate() {
            matrix[row * n + row] = self.orbitals[orbital].h + self.orbitals[orbital].induced;
            for &(to, k) in &self.joined[orbital] {
                matrix[row * n + place(to)] = k;
            }
        }
        let own = |orbital: usize| self.orbitals[orbital].kind == Kind::Atom;
        let held = |orbital: usize| u32::from(self.orbitals[orbital].electrons);
        let electrons: u32 = members.iter().map(|&o| held(o)).sum();
        let energies = eigenvalues(matrix.clone(), n);
        let whole = filled_energy(&energies, electrons).expect("room for its own electrons");
        // Lowest first: the orbitals holding electrons, then the rest.
        let full = (electrons / 2) as usize;
        let homo = match electrons {
            0 => None,
            _ => Some(energies[(electrons as usize - 1) / 2]),
        };
        let lumo = energies.get(full).copied();

        // What the system loses without one atom, the rest holding `left`
        // electrons.
        let without = |row: usize, left: Option<u32>| -> Cost {
            let Some(left) = left else {
                return Cost::NotPossible;
            };
            if n > MOST_LOCALISED {
                return Cost::TooLarge;
            }
            let mut rest = Vec::with_capacity((n - 1) * (n - 1));
            for i in (0..n).filter(|&i| i != row) {
                rest.extend((0..n).filter(|&j| j != row).map(|j| matrix[i * n + j]));
            }
            match filled_energy(&eigenvalues(rest, n - 1), left) {
                Some(rest) => Cost::Energy(whole - rest),
                None => Cost::NotPossible,
            }
        };
        let atoms = members
            .iter()
            .enumerate()
            .filter(|&(_, &orbital)| own(orbital))
            .map(|(row, &orbital)| {
                let Orbital {
                    atom,
                    electrons: given,
                    h,
                    induced,
                    ..
                } = self.orbitals[orbital];
                // The two electrons end on the atom, which holds them at
                // its own energy.
                let giving = without(row, electrons.checked_sub(2)).map(|lost| lost - 2.0 * h);
                // The new bond is the stronger for the pull of the atom's
                // neighbours.
                let taking = || without(row, Some(electrons)).map(|lost| lost - 1.5 * induced);
                let gives = match given {
                    0 => Gives::Nothing {
                        electrophile_cost: giving,
                        nucleophile_cost: taking(),
                    },
                    1 => Gives::One {
                        electrophile_cost: giving,
                        nucleophile_cost: taking(),
                    },
                    2 => Gives::Pair {
                        delocalisation: giving,
                    },
                    _ => unreachable!("a p orbital holds at most two electrons"),
                };
                PiAtom { atom, gives }
            })
            .collect();
        // The level of a group standing in as a donor is not the system's.
        let own_electrons: u32 = members.iter().filter(|&&o| own(o)).map(|&o| held(o)).sum();
        PiSystem {
            atoms,
            electrons: own_electrons,
            homo: homo.filter(|_| own_electrons > 0),
            lumo,
        }
    }
}

/// The energy of `electrons` in orbitals of `energies`, lowest first, two
/// to each. `None` if there are more than the orbitals hold.
fn filled_energy(energies: &[f64], electrons: u32) -> Option<f64> {
    let electrons = electrons as usize;
    if electrons > 2 * energies.len() {
        return None;
    }
    let pairs: f64 = energies[..electrons / 2].iter().sum();
    let odd = if electrons % 2 == 1 {
        energies[electrons / 2]
    } else {
        0.0
    };
    Some(2.0 * pairs + odd)
}

/// A sulfur or phosphorus with a double bond to oxygen, however written:
/// a sulfone, a sulfoxide, a sulfonate, a phosphonate.
fn is_past_octet_acceptor(atom: AtomRef<'_>) -> bool {
    matches!(atom.element, Element::Sulfur | Element::Phosphorus)
        && atom.bonds().any(|(bond, to)| {
            to.element == Element::Oxygen
                && to.degree() == 1
                && (bond.order() == BondOrder::Double || (to.charge < 0 && atom.charge > 0))
        })
}

/// The nitrogen of a nitro group, however written.
fn is_nitro(atom: AtomRef<'_>) -> bool {
    is_nitro_past_octet(atom)
        || (atom.element == Element::Nitrogen
            && atom.charge > 0
            && atom
                .neighbours()
                .any(|to| to.element == Element::Oxygen && to.degree() == 1))
}

/// Whether `atom` is the later of the two oxygens of a nitrogen written
/// with two N=O, by way of `bond`.
fn is_second_nitro_oxygen(atom: AtomRef<'_>, bond: BondId) -> bool {
    atom.element == Element::Oxygen
        && atom.bonds().any(|(to_nitrogen, nitrogen)| {
            to_nitrogen.id() == bond
                && is_nitro_past_octet(nitrogen)
                && nitrogen.bonds().any(|(other, oxygen)| {
                    other.order() == BondOrder::Double
                        && oxygen.element == Element::Oxygen
                        && oxygen.id() < atom.id()
                })
        })
}

/// A carbon with single bonds to carbons and hydrogens only.
fn is_alkyl(atom: AtomRef<'_>) -> bool {
    atom.element == Element::Carbon
        && atom.charge == 0
        && atom.hybridisation() == Some(Hybridisation::Sp3)
        && atom
            .neighbours()
            .all(|to| matches!(to.element, Element::Carbon | Element::Hydrogen))
}

/// The `h` and `k` of a p orbital of `atom` holding `electrons` of its own,
/// which is an end of a π bond if `in_pi_bond`.
fn parameters(atom: AtomRef<'_>, electrons: u8, in_pi_bond: bool) -> (f64, f64) {
    let cation = atom.charge > 0;
    // An anion's pair is held less tightly.
    let anion = if atom.charge < 0 { 1.0 } else { 0.0 };
    let pair = electrons == 2 && !in_pi_bond;
    match atom.element {
        Element::Carbon => (0.0, 1.0),
        Element::Boron => (-0.5, 0.7),
        // The nitrogen of a nitro group.
        Element::Nitrogen if is_nitro(atom) => (2.0, 1.0),
        // An iminium ion is a carbocation beside an amine's lone pair,
        // written another way, and is given the same numbers.
        Element::Nitrogen if pair || cation => (0.9 - anion, 1.0),
        Element::Nitrogen => (0.5, 1.0),
        // The O⁻ of a nitro group or an N-oxide with its charges apart,
        // which is the O of the same thing written with a double bond.
        Element::Oxygen if pair && atom.neighbours().any(|to| to.charge > 0) => (1.0, 1.0),
        Element::Oxygen if pair || cation => (1.5 - anion, 1.0),
        Element::Oxygen => (1.0, 1.0),
        Element::Fluorine => (3.0, 0.7),
        Element::Chlorine => (2.0, 0.5),
        Element::Bromine => (1.5, 0.4),
        Element::Iodine => (1.3, 0.35),
        Element::Sulfur | Element::Selenium if pair => (1.3 - anion, 0.75),
        Element::Sulfur | Element::Selenium => (0.5, 0.8),
        Element::Phosphorus if pair => (0.75, 0.75),
        Element::Phosphorus => (0.2, 0.8),
        // By how much more electronegative than carbon it is.
        other => {
            let pull = other.electronegativity().unwrap_or(2.55) - 2.55;
            if pair { (pull + 1.0, 0.6) } else { (pull, 0.8) }
        }
    }
}

/// The eigenvalues of the symmetric `n` by `n` `matrix`, largest first:
/// Householder's reduction to a tridiagonal matrix, and then the QL method
/// with implicit shifts.
fn eigenvalues(mut a: Vec<f64>, n: usize) -> Vec<f64> {
    if n == 0 {
        return Vec::new();
    }
    let mut d = vec![0.0; n];
    let mut e = vec![0.0; n];
    // The reduction, a row at a time from the last, in the lower triangle.
    for i in (1..n).rev() {
        let l = i - 1;
        let scale: f64 = (0..=l).map(|k| a[i * n + k].abs()).sum();
        if l == 0 || scale == 0.0 {
            e[i] = a[i * n + l];
            continue;
        }
        let mut h = 0.0;
        for k in 0..=l {
            a[i * n + k] /= scale;
            h += a[i * n + k] * a[i * n + k];
        }
        let f = a[i * n + l];
        let g = if f >= 0.0 { -h.sqrt() } else { h.sqrt() };
        e[i] = scale * g;
        h -= f * g;
        a[i * n + l] = f - g;
        let mut f = 0.0;
        for j in 0..=l {
            let mut g = 0.0;
            for k in 0..=j {
                g += a[j * n + k] * a[i * n + k];
            }
            for k in j + 1..=l {
                g += a[k * n + j] * a[i * n + k];
            }
            e[j] = g / h;
            f += e[j] * a[i * n + j];
        }
        let hh = f / (h + h);
        for j in 0..=l {
            let f = a[i * n + j];
            let g = e[j] - hh * f;
            e[j] = g;
            for k in 0..=j {
                a[j * n + k] -= f * e[k] + g * a[i * n + k];
            }
        }
    }
    for i in 0..n {
        d[i] = a[i * n + i];
    }
    // `d` is now the diagonal, and `e` the elements beside it.
    e.rotate_left(1);
    e[n - 1] = 0.0;
    for l in 0..n {
        for _ in 0..64 {
            // The first place at or after `l` where the matrix splits.
            let mut m = l;
            while m + 1 < n {
                let size = d[m].abs() + d[m + 1].abs();
                if e[m].abs() <= f64::EPSILON * size {
                    break;
                }
                m += 1;
            }
            if m == l {
                break;
            }
            let mut g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            let r = g.hypot(1.0);
            g = d[m] - d[l] + e[l] / (g + r.copysign(g));
            let (mut s, mut c, mut p) = (1.0, 1.0, 0.0);
            let mut split = false;
            for i in (l..m).rev() {
                let f = s * e[i];
                let b = c * e[i];
                let r = f.hypot(g);
                e[i + 1] = r;
                if r == 0.0 {
                    d[i + 1] -= p;
                    e[m] = 0.0;
                    split = true;
                    break;
                }
                s = f / r;
                c = g / r;
                g = d[i + 1] - p;
                let r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
            }
            if split {
                continue;
            }
            d[l] -= p;
            e[l] = g;
            e[m] = 0.0;
        }
    }
    d.sort_by(|x, y| y.total_cmp(x));
    d
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(found: &[f64], expected: &[f64]) {
        assert_eq!(found.len(), expected.len());
        for (found, expected) in found.iter().zip(expected) {
            assert!((found - expected).abs() < 1e-10, "{found} {expected}");
        }
    }

    /// A ring of `n` carbons, or a chain if not `closed`.
    fn carbons(n: usize, closed: bool) -> Vec<f64> {
        let mut matrix = vec![0.0; n * n];
        for i in 0..n - usize::from(!closed) {
            let j = (i + 1) % n;
            matrix[i * n + j] = 1.0;
            matrix[j * n + i] = 1.0;
        }
        matrix
    }

    #[test]
    fn eigenvalues_of_rings_and_chains() {
        close(&eigenvalues(carbons(2, false), 2), &[1.0, -1.0]);
        close(
            &eigenvalues(carbons(6, true), 6),
            &[2.0, 1.0, 1.0, -1.0, -1.0, -2.0],
        );
        // A chain of n: 2 cos(kπ / (n + 1)).
        for n in [1, 3, 4, 9, 30] {
            let expected: Vec<f64> = (1..=n)
                .map(|k| 2.0 * (k as f64 * std::f64::consts::PI / (n as f64 + 1.0)).cos())
                .collect();
            close(&eigenvalues(carbons(n, false), n), &expected);
        }
        // A ring of n: 2 cos(2kπ / n).
        for n in [3, 5, 10, 18, 60] {
            let mut expected: Vec<f64> = (0..n)
                .map(|k| 2.0 * (2.0 * k as f64 * std::f64::consts::PI / n as f64).cos())
                .collect();
            expected.sort_by(|x, y| y.total_cmp(x));
            close(&eigenvalues(carbons(n, true), n), &expected);
        }
    }

    #[test]
    fn eigenvalues_of_a_full_matrix() {
        // The trace and the sum of squares are kept, whatever the matrix.
        let n = 12;
        let mut matrix = vec![0.0; n * n];
        let mut seed = 7_u64;
        for i in 0..n {
            for j in 0..=i {
                seed = seed
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                let value = (seed >> 33) as f64 / f64::from(1_u32 << 31) - 0.5;
                matrix[i * n + j] = value;
                matrix[j * n + i] = value;
            }
        }
        let trace: f64 = (0..n).map(|i| matrix[i * n + i]).sum();
        let squares: f64 = matrix.iter().map(|x| x * x).sum();
        let found = eigenvalues(matrix, n);
        assert!((found.iter().sum::<f64>() - trace).abs() < 1e-10);
        assert!((found.iter().map(|x| x * x).sum::<f64>() - squares).abs() < 1e-10);
    }
}
