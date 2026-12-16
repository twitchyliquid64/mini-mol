//! Hückel molecular orbital theory for the π electrons of a molecule:
//! [`pi_systems`].
//!
//! Each atom of a π system contributes one p orbital. The method combines
//! them into molecular orbitals from the connectivity alone. The energy of
//! an orbital is `α + xβ`. α is the energy of an electron in a carbon p
//! orbital. β is the energy of the interaction between two bonded carbon p
//! orbitals, and is negative. A larger `x` therefore means a lower
//! orbital. This module gives energies as `x`.
//!
//! An atom other than carbon has the Coulomb integral `α + hβ` and the
//! resonance integral `kβ`. The values of `h` and `k` start from the usual
//! ones, after Streitwieser and Van-Catledge (*J. Org. Chem.* 1980,
//! **45**, 4801). The `k` of a lone pair is then increased until the
//! method ranks the groups that stabilise a cation in the observed order:
//! the nitrogen of an amine, then the oxygen of an ether, then a phenyl or
//! a vinyl group, then a methyl group. The parameters of a hydrocarbon are
//! those of the simple method. This module adds three corrections:
//!
//! - An alkyl group on a carbon of the system is a weak donor of two
//!   electrons. This models hyperconjugation, and it distinguishes the two
//!   alkene carbons of propene. A CH₂ bonded to a silicon, as in an
//!   allylsilane, is also an alkyl group.
//! - The `h` of a carbon increases with the positive
//!   [σ charge](crate::partial_charges) that its neighbours induce on it.
//!   The carbon of an acyl chloride therefore holds electrons more tightly
//!   than the carbon of a ketone. The σ charges do not include the net
//!   charge of a charged π system.
//!
//! No parameter depends on the atom that the input writes the charge of a
//! π system on. Each resonance form of a system therefore gives the same
//! Hückel matrix and the same costs.
//! - A sulfonyl or phosphoryl group on a carbon of the system is a weak
//!   acceptor, modelled as an empty orbital. This makes a vinyl sulfone
//!   react with a nucleophile.

use mm_core::{
    AtomId, AtomMap, AtomRef, BondId, BondOrder, Element, Hybridisation, Molecule, UnknownHydrogens,
};

use crate::charges::{is_nitro_past_octet, partial_charges_from};

/// The change in the `h` of an atom per unit of σ charge on it.
const INDUCTION: f64 = 1.5;

/// The `h` and `k` of an alkyl group modelled as a donor of two electrons.
const ALKYL: (f64, f64) = (2.0, 0.65);

/// The `h` and `k` of a sulfonyl or phosphoryl group modelled as an empty
/// orbital.
const ACCEPTOR: (f64, f64) = (-0.5, 0.6);

/// The maximum number of orbitals in a system for which the localisation
/// energies of each atom are calculated. The calculation takes time
/// proportional to the fourth power of the number of orbitals.
const MOST_LOCALISED: usize = 256;

/// One π system of a molecule: a connected set of atoms with overlapping
/// p orbitals, and the electrons in those orbitals.
#[derive(Debug, Clone, PartialEq)]
pub struct PiSystem {
    /// The atoms of the system, in order of id. An atom with two p orbitals,
    /// such as each carbon of a triple bond, is in two systems.
    pub atoms: Vec<PiAtom>,
    /// The total number of electrons that the atoms contribute.
    pub electrons: u32,
    /// The energy of the highest occupied orbital, as `x` in `α + xβ`. The
    /// value is 1 for ethene and for benzene, and lower for a system that
    /// donates its electrons more easily. `None` for a system with no
    /// electrons.
    pub homo: Option<f64>,
    /// The energy of the lowest orbital that can accept an electron, as `x`
    /// in `α + xβ`. The value is −1 for ethene, and nearer 0 for a system
    /// that accepts electrons more easily. `None` for a system whose
    /// orbitals are all full, such as an isolated lone pair.
    pub lumo: Option<f64>,
}

/// The contribution of one atom to a [`PiSystem`].
///
/// Its costs are energies in units of β. A lower cost means a more
/// reactive atom. The costs that an atom has depend on what it contributes
/// ([`gives`](Self::gives)). An atom that contributes a pair has the
/// delocalisation energy of the pair. Any other atom has the costs of
/// donating and of accepting a pair at the atom.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PiAtom {
    pub atom: AtomId,
    pub gives: Gives,
}

/// The electrons that an atom contributes to a π system, with the costs
/// of forming a bond at the atom.
///
/// An atom that contributes one electron or none has two costs:
///
/// - `electrophile_cost`: the cost to the system of donating two electrons
///   at this atom to a bond with an electrophile. This is Wheland's
///   localisation energy: the π energy lost when the atom and two
///   electrons are removed from the system. It is 2 for a carbon of
///   ethene, 2.54 for a carbon of benzene, and 1.2 for the carbon of an
///   enamine that is not bonded to the nitrogen. It is
///   [`NotPossible`](Cost::NotPossible) if the system has fewer than two
///   electrons.
/// - `nucleophile_cost`: the cost to the system of accepting the electron
///   pair of a nucleophile at this atom. This is the π energy lost when
///   the atom is removed and its electrons stay in the system. It is 2 for
///   a carbon of ethene, 1.5 for the carbon of a ketone, and 0 for a
///   carbocation with no conjugated neighbours. The cost is reduced by 1.5
///   times the amount that the σ charge of a carbon adds to its `h`,
///   because that charge makes the new bond stronger. It is
///   [`NotPossible`](Cost::NotPossible) if the rest of the system cannot
///   hold the electrons.
///
/// An atom that contributes a pair cannot accept the pair of a
/// nucleophile, and it donates its own pair as a lone pair. It has neither
/// cost. It has a `delocalisation` energy instead.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Gives {
    /// An empty orbital, such as that of a carbocation or a borane.
    Nothing {
        electrophile_cost: Cost,
        nucleophile_cost: Cost,
    },
    /// One electron: one end of a π bond, or a radical centre.
    One {
        electrophile_cost: Cost,
        nucleophile_cost: Cost,
    },
    /// An electron pair: a lone pair adjacent to a π bond, such as that of
    /// the nitrogen of an amide.
    Pair {
        /// The energy that the pair gains by delocalisation over the system.
        /// The pair loses this energy when it forms a bond. The value is 0.8
        /// for the nitrogen of an amide, 0.45 for the nitrogen of aniline, and
        /// almost zero for a chlorine on a benzene ring. It is a localisation
        /// energy, like an electrophile cost, but it is measured from the pair
        /// localised on its own atom. The two values are therefore comparable
        /// only for carbon.
        delocalisation: Cost,
    },
}

impl Gives {
    /// Returns the number of electrons contributed: 0, 1 or 2.
    pub const fn electrons(self) -> u8 {
        match self {
            Gives::Nothing { .. } => 0,
            Gives::One { .. } => 1,
            Gives::Pair { .. } => 2,
        }
    }
}

impl PiAtom {
    /// Returns the number of electrons that the atom contributes to the
    /// system: one for an end of a π bond, two for a lone pair, none for an
    /// empty orbital.
    pub const fn electrons(&self) -> u8 {
        self.gives.electrons()
    }

    /// Returns the cost of donating a pair at this atom to an electrophile
    /// ([`Gives`]). Returns [`NotPossible`](Cost::NotPossible) for an atom
    /// that contributes a pair. Such an atom has a
    /// [`pair_delocalisation`](Self::pair_delocalisation) instead.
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

    /// Returns the cost of accepting the pair of a nucleophile at this atom
    /// ([`Gives`]). Returns [`NotPossible`](Cost::NotPossible) for an atom
    /// that contributes a pair, because its orbital is full.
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

    /// Returns the delocalisation energy of the pair of this atom
    /// ([`Gives::Pair`]). Returns [`NotPossible`](Cost::NotPossible) for an
    /// atom that contributes one electron or none.
    pub const fn pair_delocalisation(&self) -> Cost {
        match self.gives {
            Gives::Pair { delocalisation } => delocalisation,
            Gives::Nothing { .. } | Gives::One { .. } => Cost::NotPossible,
        }
    }
}

/// The cost to a π system of a bond at one atom, or the reason that no
/// cost is available.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Cost {
    /// An energy in units of β. A lower energy means a more reactive atom.
    Energy(f64),
    /// No such bond can form at this atom. The atom has no pair to donate or
    /// no empty orbital to accept one, or the system has too few electrons
    /// or no room for more.
    NotPossible,
    /// The system has more than 256 orbitals, which is too many for the
    /// calculation for each atom. The bond can still be possible.
    TooLarge,
}

impl Cost {
    /// Returns the energy, or `None` if the cost is not an energy.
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

    /// Returns the lower of two costs. An energy takes precedence over
    /// [`TooLarge`](Cost::TooLarge), and `TooLarge` over
    /// [`NotPossible`](Cost::NotPossible).
    fn least(self, other: Cost) -> Cost {
        match (self, other) {
            (Cost::Energy(a), Cost::Energy(b)) => Cost::Energy(a.min(b)),
            (Cost::Energy(a), _) | (_, Cost::Energy(a)) => Cost::Energy(a),
            (Cost::TooLarge, _) | (_, Cost::TooLarge) => Cost::TooLarge,
            (Cost::NotPossible, Cost::NotPossible) => Cost::NotPossible,
        }
    }
}

/// The π systems of a molecule, as [`pi_systems`] returns them.
///
/// Dereferences to a slice of [`PiSystem`], in order of the first atom of
/// each system. It also supports lookup by atom.
#[derive(Debug, Clone, PartialEq)]
pub struct PiSystems {
    systems: Vec<PiSystem>,
    /// For each atom, the index of each system that it is in and its index
    /// in the atoms of that system.
    of_atom: AtomMap<Vec<(usize, usize)>>,
}

impl PiSystems {
    /// Returns the systems, in order of the first atom of each.
    pub fn systems(&self) -> &[PiSystem] {
        &self.systems
    }

    /// Returns each [`PiAtom`] of `atom`, together with its system. The
    /// iterator is empty for an atom with no p orbital in a system. It has
    /// two items for a carbon of a triple bond.
    pub fn of(&self, atom: AtomId) -> impl Iterator<Item = (&PiSystem, &PiAtom)> {
        let places = self.of_atom.get(atom).map_or(&[][..], Vec::as_slice);
        places.iter().map(|&(system, part)| {
            let system = &self.systems[system];
            (system, &system.atoms[part])
        })
    }

    /// Returns `true` if `atom` is in a π system.
    pub fn contains(&self, atom: AtomId) -> bool {
        self.of(atom).next().is_some()
    }

    /// Returns the lowest [`electrophile_cost`](PiAtom::electrophile_cost)
    /// of `atom` over the systems it is in. Returns
    /// [`NotPossible`](Cost::NotPossible) for an atom in no system.
    pub fn electrophile_cost(&self, atom: AtomId) -> Cost {
        self.least(atom, PiAtom::electrophile_cost)
    }

    /// Returns the lowest [`nucleophile_cost`](PiAtom::nucleophile_cost) of
    /// `atom` over the systems it is in.
    pub fn nucleophile_cost(&self, atom: AtomId) -> Cost {
        self.least(atom, PiAtom::nucleophile_cost)
    }

    /// Returns the lowest
    /// [`pair_delocalisation`](PiAtom::pair_delocalisation) of `atom` over
    /// the systems it is in.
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

/// Finds the π systems of `mol`, in order of the first atom of each.
///
/// An atom is in a π system if it has one of these:
///
/// - a double or triple bond;
/// - a lone pair adjacent to a π system (the nitrogen of an amide, the
///   oxygen of an ester, a halogen on a benzene ring);
/// - an empty orbital. An empty orbital with no adjacent π system is a
///   system by itself.
///
/// The two π bonds of a triple bond are two systems. The two double bonds
/// of an allene are also two systems, because they are perpendicular.
///
/// A double bond of an atom with an expanded octet is omitted: the S=O of
/// a sulfone and the P=O of a phosphate are not π bonds like a C=O. A
/// nitro group gives the same result in either of its written forms.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the hydrogen count of any atom is
/// unknown ([`Molecule::check_hydrogens`]). The hydrogen count
/// distinguishes a lone pair from a C–H bond.
///
/// ```
/// use mm_algo::pi_systems;
///
/// // Acrolein, C=C–C=O. A nucleophile adds to the carbonyl carbon or to
/// // the terminal carbon of the C=C bond, but not to the central carbon.
/// let acrolein = mm_parse::smiles::molecule("C=CC=O").unwrap();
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

/// Implements [`pi_systems`] for a molecule whose hydrogen counts are
/// known.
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
    /// The bonds of an alkyl group, modelled as a donor, or of a sulfonyl
    /// or phosphoryl group, modelled as an acceptor.
    Group,
    /// One end of a π bond whose other end has no orbital for it, such as
    /// the oxygen of a sulfone. It is omitted from the systems.
    Dangling,
}

struct Orbital {
    atom: AtomId,
    kind: Kind,
    electrons: u8,
    h: f64,
    /// The amount that the σ charge of the atom adds to `h`.
    induced: f64,
    k: f64,
}

struct Basis {
    orbitals: Vec<Orbital>,
    /// For each orbital, the orbitals that it overlaps and the `k` of each
    /// overlap.
    joined: Vec<Vec<(usize, f64)>>,
}

impl Basis {
    fn of(mol: &Molecule) -> Basis {
        let mut orbitals: Vec<Orbital> = Vec::new();
        // The p orbitals of each atom, and the π bond that each one ends.
        let mut of_atom: AtomMap<Vec<(usize, Option<BondId>)>> = AtomMap::new(mol, Vec::new());
        for atom in mol.atoms() {
            let held: Vec<(u8, Option<BondId>)> = match atom.valence_orbitals() {
                // An atom with an expanded octet, such as the sulfur of SO₂,
                // gives no p orbital. None of its double bonds is a π bond
                // (see above).
                Some(valence) if !valence.expanded().is_empty() => Vec::new(),
                Some(valence) => valence
                    .p()
                    .iter()
                    .map(|occupant| match occupant.bond() {
                        Some(bond) if is_second_nitro_oxygen(atom, bond) => (2, Some(bond)),
                        bond => (occupant.electrons(), bond),
                    })
                    .collect(),
                // Use the charge-separated form: the nitrogen has one
                // electron, and the second oxygen has a pair.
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
                // Join the first p orbitals of the two atoms, then the
                // second p orbitals.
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
                    // The nitrogen of a nitro group (see above).
                    [(only, None)] if own.is_empty() => vec![only],
                    _ => own,
                }
            };
            pairs.extend(ends(a).into_iter().zip(ends(b)));
        }

        // An atom of the third period or a halogen keeps its lone pairs in
        // hybrid orbitals. One pair still overlaps an adjacent π system.
        for atom in mol.atoms() {
            let donor = matches!(
                atom.element(),
                Some(
                    Element::Sulfur
                        | Element::Selenium
                        | Element::Fluorine
                        | Element::Chlorine
                        | Element::Bromine
                        | Element::Iodine
                )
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

        // The σ charges do not include the net charge of a charged π
        // system. The π system holds that charge, and the σ charges would
        // otherwise depend on the atom that the input writes it on.
        let start = sigma_start(mol, &orbitals, &pairs);
        let charges = partial_charges_from(mol, start.clone());
        for orbital in &mut orbitals {
            let atom = mol.atom(orbital.atom);
            if atom.is(Element::Carbon) && start[orbital.atom] == 0.0 {
                orbital.induced = INDUCTION * charges[orbital.atom].max(0.0);
            }
        }

        // Add one group orbital for each alkyl group on each carbon. Thus a
        // CH₂ between two systems does not join them into one system.
        for atom in mol.atoms().filter(|atom| atom.is(Element::Carbon)) {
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
        // Mark an end of a π bond as `Kind::Dangling` if the other end has
        // no orbital for the bond.
        for &(orbital, bond) in of_atom.values().iter().flatten() {
            if bond.is_some() && joined[orbital].is_empty() {
                orbitals[orbital].kind = Kind::Dangling;
            }
        }
        Basis { orbitals, joined }
    }

    /// Solves one system. Builds the Hückel matrix of the orbitals
    /// `members`, calculates the orbital energies and fills the orbitals
    /// with electrons.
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
        // The energies are in order, lowest first: the occupied orbitals,
        // then the empty orbitals.
        let full = (electrons / 2) as usize;
        let homo = match electrons {
            0 => None,
            _ => Some(energies[(electrons as usize - 1) / 2]),
        };
        let lumo = energies.get(full).copied();

        // The energy that the system loses when one atom is removed and
        // the remaining orbitals hold `left` electrons.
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
                // The two electrons go to the atom, at the energy of its
                // own orbital.
                let giving = without(row, electrons.checked_sub(2)).map(|lost| lost - 2.0 * h);
                // The charge induced by the neighbours makes the new bond
                // stronger.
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
        // Count only the electrons in the system's own orbitals. The HOMO
        // of a donor group is not the HOMO of the system.
        let own_electrons: u32 = members.iter().filter(|&&o| own(o)).map(|&o| held(o)).sum();
        PiSystem {
            atoms,
            electrons: own_electrons,
            homo: homo.filter(|_| own_electrons > 0),
            lumo,
        }
    }
}

/// Returns the charge of each atom at the start of the calculation of σ
/// charges. This is the formal charge, except in a π system whose formal
/// charges do not sum to zero. In such a system, each atom that carries the
/// net charge starts at zero. An atom carries the net charge if its charge
/// has the sign of the net charge and no neighbour has the opposite charge.
/// The N⁺ and O⁻ of a nitro group therefore keep their charges.
///
/// `orbitals` and `pairs` are the p orbitals and their overlaps, before the
/// group orbitals are added.
fn sigma_start(mol: &Molecule, orbitals: &[Orbital], pairs: &[(usize, usize)]) -> AtomMap<f64> {
    // The root of the system of each orbital, by union–find.
    let mut root: Vec<usize> = (0..orbitals.len()).collect();
    fn find(root: &mut [usize], mut x: usize) -> usize {
        while root[x] != x {
            root[x] = root[root[x]];
            x = root[x];
        }
        x
    }
    for &(x, y) in pairs {
        let (a, b) = (find(&mut root, x), find(&mut root, y));
        root[a] = b;
    }
    let mut start: AtomMap<f64> = mol.atoms().map(|atom| f64::from(atom.charge)).collect();
    let systems: Vec<usize> = (0..orbitals.len()).map(|x| find(&mut root, x)).collect();
    let mut roots = systems.clone();
    roots.sort_unstable();
    roots.dedup();
    for system in roots {
        let mut atoms: Vec<AtomId> = orbitals
            .iter()
            .zip(&systems)
            .filter(|&(_, &of)| of == system)
            .map(|(orbital, _)| orbital.atom)
            .collect();
        atoms.sort_unstable();
        atoms.dedup();
        let net: i32 = atoms.iter().map(|&id| i32::from(mol.atom(id).charge)).sum();
        if net == 0 {
            continue;
        }
        for &id in &atoms {
            let atom = mol.atom(id);
            let carries = i32::from(atom.charge).signum() == net.signum()
                && !atom
                    .neighbours()
                    .any(|to| i32::from(to.charge).signum() == -net.signum());
            if carries {
                start[id] = 0.0;
            }
        }
    }
    start
}

/// Returns the total energy of `electrons` in orbitals of `energies`,
/// filled in the order given with two electrons each. Returns `None` if
/// there are more electrons than the orbitals can hold.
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

/// Returns `true` for a sulfur or phosphorus with a double bond to a
/// terminal oxygen, written as S=O or as S⁺–O⁻: a sulfone, a sulfoxide, a
/// sulfonate, a phosphonate.
fn is_past_octet_acceptor(atom: AtomRef<'_>) -> bool {
    matches!(atom.element(), Some(Element::Sulfur | Element::Phosphorus))
        && atom.bonds().any(|(bond, to)| {
            to.is(Element::Oxygen)
                && to.degree() == 1
                && (bond.order() == BondOrder::Double || (to.charge < 0 && atom.charge > 0))
        })
}

/// Returns `true` for the nitrogen of a nitro group, in either of its
/// written forms.
fn is_nitro(atom: AtomRef<'_>) -> bool {
    is_nitro_past_octet(atom)
        || (atom.is(Element::Nitrogen)
            && atom.charge > 0
            && atom
                .neighbours()
                .any(|to| to.is(Element::Oxygen) && to.degree() == 1))
}

/// Returns `true` if `atom` is the oxygen with the higher id of the two
/// oxygens of a nitrogen written with two N=O bonds, and `bond` is its
/// bond to that nitrogen.
fn is_second_nitro_oxygen(atom: AtomRef<'_>, bond: BondId) -> bool {
    atom.is(Element::Oxygen)
        && atom.bonds().any(|(to_nitrogen, nitrogen)| {
            to_nitrogen.id() == bond
                && is_nitro_past_octet(nitrogen)
                && nitrogen.bonds().any(|(other, oxygen)| {
                    other.order() == BondOrder::Double
                        && oxygen.is(Element::Oxygen)
                        && oxygen.id() < atom.id()
                })
        })
}

/// Returns `true` for an uncharged sp³ carbon bonded to carbons, hydrogens
/// and silicons only. The C–Si bond of an allylsilane donates electrons to
/// the π system, as a C–C bond does (the β-silicon effect).
fn is_alkyl(atom: AtomRef<'_>) -> bool {
    atom.is(Element::Carbon)
        && atom.charge == 0
        && atom.hybridisation() == Some(Hybridisation::Sp3)
        && atom.neighbours().all(|to| {
            matches!(
                to.element(),
                Some(Element::Carbon | Element::Hydrogen | Element::Silicon)
            )
        })
}

/// Returns the `h` and `k` of a p orbital of `atom` that holds `electrons`
/// of its own. `in_pi_bond` is `true` if the orbital is an end of a π
/// bond.
///
/// The parameters do not depend on where the input writes a charge in a π
/// system. An anion gets the parameters of the same atom with a double
/// bond, because one resonance form puts a double bond there: the O⁻ of an
/// enolate gets the parameters of the O of a C=O. A cation gets the
/// parameters of the same atom with a lone pair: the N⁺ of an iminium ion
/// gets those of the N of an enamine. The system therefore has one Hückel
/// matrix for all its resonance forms.
fn parameters(atom: AtomRef<'_>, electrons: u8, in_pi_bond: bool) -> (f64, f64) {
    let cation = atom.charge > 0;
    let pair = electrons == 2 && !in_pi_bond && atom.charge >= 0;
    match atom.element() {
        Some(Element::Carbon) => (0.0, 1.0),
        Some(Element::Boron) => (-0.5, 0.7),
        // The nitrogen of a nitro group.
        Some(Element::Nitrogen) if is_nitro(atom) => (2.0, 1.0),
        // An iminium ion is a carbocation next to the lone pair of an
        // amine, drawn in a different way. It gets the same parameters.
        Some(Element::Nitrogen) if pair || cation => (0.9, 1.0),
        Some(Element::Nitrogen) => (0.5, 1.0),
        Some(Element::Oxygen) if pair || cation => (1.5, 1.0),
        Some(Element::Oxygen) => (1.0, 1.0),
        Some(Element::Fluorine) => (3.0, 0.7),
        Some(Element::Chlorine) => (2.0, 0.5),
        Some(Element::Bromine) => (1.5, 0.4),
        Some(Element::Iodine) => (1.3, 0.35),
        Some(Element::Sulfur | Element::Selenium) if pair || cation => (1.3, 0.75),
        Some(Element::Sulfur | Element::Selenium) => (0.5, 0.8),
        Some(Element::Phosphorus) if pair || cation => (0.75, 0.75),
        Some(Element::Phosphorus) => (0.2, 0.8),
        // Use the difference in electronegativity from carbon. An element
        // with no electronegativity and a wildcard get the value of carbon.
        other => {
            let pull = other.and_then(Element::electronegativity).unwrap_or(2.55) - 2.55;
            if pair { (pull + 1.0, 0.6) } else { (pull, 0.8) }
        }
    }
}

/// Returns the eigenvalues of the symmetric `n` × `n` matrix `a`, largest
/// first. Uses Householder reduction to a tridiagonal matrix, then the QL
/// method with implicit shifts.
fn eigenvalues(mut a: Vec<f64>, n: usize) -> Vec<f64> {
    if n == 0 {
        return Vec::new();
    }
    let mut d = vec![0.0; n];
    let mut e = vec![0.0; n];
    // Reduce the matrix one row at a time, from the last row. Use only the
    // lower triangle.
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
    // `d` now holds the diagonal, and `e` holds the off-diagonal elements.
    e.rotate_left(1);
    e[n - 1] = 0.0;
    for l in 0..n {
        for _ in 0..64 {
            // Find the first index at or after `l` where the matrix splits.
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

    /// Returns the eigenvalues of a ring of `n` carbons, or of a chain if
    /// `closed` is `false`.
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
        // For any matrix, the eigenvalues keep the trace and the sum of
        // squares.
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
