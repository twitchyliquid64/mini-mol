//! Selection of the atom pairs that have non-bonded interactions.

use mm_core::Molecule;
use mm_space::{AllAtom, Grid, Point3, Positions};
use thiserror::Error;

/// The pairs of atoms that never have a non-bonded term: atoms that are
/// bonded to each other (1-2 pairs) or to a common atom (1-3 pairs).
///
/// The bond and angle terms of a force field describe the interaction
/// of these pairs. A neighbour list takes an `Exclusions` and omits its
/// pairs.
///
/// An atom is identified by its index in the order of the atoms of the
/// molecule.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Exclusions {
    /// For each atom, the indices of the atoms that it has no non-bonded
    /// term with, in ascending order.
    near: Vec<Vec<usize>>,
}

impl Exclusions {
    /// Returns the exclusions for `molecule`: each pair of atoms that are
    /// bonded to each other or to a common atom.
    pub fn of(molecule: &Molecule) -> Exclusions {
        let near = molecule
            .atoms()
            .map(|atom| {
                let mut near: Vec<usize> = atom
                    .neighbours()
                    .flat_map(|first| std::iter::once(first).chain(first.neighbours()))
                    .map(|other| other.id().index())
                    .filter(|&other| other != atom.id().index())
                    .collect();
                near.sort_unstable();
                near.dedup();
                near
            })
            .collect();
        Exclusions { near }
    }

    /// Returns exclusions for `atoms` atoms that exclude no pair. Use
    /// this for atoms that have no bonds, such as the atoms of a noble
    /// gas.
    pub fn none(atoms: usize) -> Exclusions {
        Exclusions {
            near: vec![Vec::new(); atoms],
        }
    }

    /// Returns the number of atoms that the exclusions are for.
    pub fn atoms(&self) -> usize {
        self.near.len()
    }

    /// Returns `true` if atoms `a` and `b` have no non-bonded term.
    ///
    /// # Panics
    ///
    /// Panics if `a` is not less than [`atoms`](Self::atoms).
    pub fn excludes(&self, a: usize, b: usize) -> bool {
        self.near[a].binary_search(&b).is_ok()
    }
}

/// The error for a pair of distances that do not make a [`Cutoff`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum InvalidCutoff {
    /// A distance is negative or is not finite.
    #[error("a cutoff distance is negative or is not finite")]
    OutOfRange,
    /// The distance at which the switch starts is not less than the
    /// distance at which it ends.
    #[error("the switch does not start at a smaller distance than the cutoff")]
    NoSwitchRange,
}

/// A distance beyond which a non-bonded term is zero, and a shorter
/// distance at which the term starts to decrease to zero.
///
/// A term that stops abruptly at a distance has a step in its energy,
/// and the force at the step is not the gradient of the energy. A
/// minimisation then does not converge and dynamics does not conserve
/// the energy. A `Cutoff` therefore multiplies each pair energy by a
/// switching function. The function is 1 up to the distance
/// [`on`](Self::on), and decreases smoothly to 0 at the distance
/// [`off`](Self::off). The energy and the force are continuous at every
/// distance.
///
/// The switching function is that of CHARMM. With `s` the squared
/// distance, `n` the square of `on` and `f` the square of `off`, it is
/// `(f − s)² (f + 2s − 3n) / (f − n)³`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cutoff {
    on: f64,
    off: f64,
}

impl Cutoff {
    /// Makes a cutoff that starts to decrease a term at `on` ångströms
    /// and makes it zero from `off` ångströms.
    ///
    /// # Errors
    ///
    /// Returns [`InvalidCutoff::OutOfRange`] if a distance is negative or
    /// is not finite. Returns [`InvalidCutoff::NoSwitchRange`] if `on` is
    /// not less than `off`.
    pub fn new(on: f64, off: f64) -> Result<Cutoff, InvalidCutoff> {
        let valid = |distance: f64| distance.is_finite() && distance >= 0.0;
        if !valid(on) || !valid(off) {
            Err(InvalidCutoff::OutOfRange)
        } else if on >= off {
            Err(InvalidCutoff::NoSwitchRange)
        } else {
            Ok(Cutoff { on, off })
        }
    }

    /// Returns the distance at which a term starts to decrease, in
    /// ångströms.
    pub fn on(self) -> f64 {
        self.on
    }

    /// Returns the distance from which a term is zero, in ångströms.
    pub fn off(self) -> f64 {
        self.off
    }

    /// Returns the value of the switching function for two atoms at the
    /// squared distance `squared`, and its derivative with respect to
    /// the squared distance. Returns `None` if the atoms are at or
    /// beyond the cutoff.
    ///
    /// If `squared` is NaN, the function returns `(1, 0)`. The pair term
    /// then gives a NaN energy.
    pub(crate) fn switch(self, squared: f64) -> Option<(f64, f64)> {
        let (on, off) = (self.on * self.on, self.off * self.off);
        if squared >= off {
            None
        } else if squared > on {
            let range = (off - on).powi(3);
            let left = off - squared;
            Some((
                left * left * (off + 2.0 * squared - 3.0 * on) / range,
                -6.0 * left * (squared - on) / range,
            ))
        } else {
            Some((1.0, 0.0))
        }
    }
}

/// A neighbour list: the pairs of atoms for which a
/// [`NonBonded`](crate::NonBonded) potential calculates a pair term.
///
/// A neighbour list is for a fixed number of atoms. An atom is
/// identified by its index in the slice of positions.
///
/// The crate has two neighbour lists. [`FixedPairs`] never changes.
/// [`VerletList`] has the pairs within a cutoff distance and updates
/// them as the atoms move. To use a different method, implement this
/// trait.
pub trait Neighbours {
    /// Returns the number of atoms that this neighbour list is for.
    fn atoms(&self) -> usize;

    /// Prepares the pairs for atoms at `positions`. A
    /// [`NonBonded`](crate::NonBonded) potential calls this method
    /// before each energy calculation.
    ///
    /// # Panics
    ///
    /// Panics if the length of `positions` is not equal to
    /// [`atoms`](Self::atoms).
    fn update(&mut self, positions: &[Point3]);

    /// Returns the pairs for the positions of the last call of
    /// [`update`](Self::update). Each pair occurs once and has two
    /// different indices that are less than [`atoms`](Self::atoms).
    ///
    /// The list can contain pairs that are further apart than the
    /// [cutoff](Self::cutoff). It must contain every pair within the
    /// cutoff that has a term.
    fn pairs(&self) -> &[(usize, usize)];

    /// Returns the cutoff that the potential applies to each pair term,
    /// or `None` if every pair in the list has its full term.
    fn cutoff(&self) -> Option<Cutoff> {
        None
    }
}

/// A neighbour list that does not change when the atoms move.
///
/// [`all`](Self::all) has every pair of atoms. This is correct for a
/// small molecule. For `n` atoms there are about `n²/2` pairs, which is
/// too many for a protein. For a large molecule, use a [`VerletList`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FixedPairs {
    atoms: usize,
    /// Each pair, with the lower index first.
    pairs: Vec<(usize, usize)>,
}

impl FixedPairs {
    /// Returns every pair of atoms that `exclusions` does not exclude.
    pub fn all(exclusions: &Exclusions) -> FixedPairs {
        let atoms = exclusions.atoms();
        let pairs = (0..atoms)
            .flat_map(|a| (a + 1..atoms).map(move |b| (a, b)))
            .filter(|&(a, b)| !exclusions.excludes(a, b))
            .collect();
        FixedPairs { atoms, pairs }
    }

    /// Returns the pairs of atoms that are at most `reach` ångströms
    /// apart at `positions` and that `exclusions` does not exclude.
    ///
    /// The list does not update. Atoms that start further apart and
    /// later approach each other have no term. Use a [`VerletList`] if
    /// the atoms move further than a few ångströms.
    ///
    /// # Panics
    ///
    /// Panics if `positions` and `exclusions` are for different numbers
    /// of atoms.
    pub fn within(exclusions: &Exclusions, positions: &Positions, reach: f64) -> FixedPairs {
        let atoms = exclusions.atoms();
        assert_eq!(positions.len(), atoms, "positions for other atoms");
        let pairs = Grid::new(positions)
            .pairs_within(reach)
            .into_iter()
            .map(|(a, b, _)| (a.index(), b.index()))
            .filter(|&(a, b)| !exclusions.excludes(a, b))
            .collect();
        FixedPairs { atoms, pairs }
    }
}

impl Neighbours for FixedPairs {
    fn atoms(&self) -> usize {
        self.atoms
    }

    fn update(&mut self, positions: &[Point3]) {
        assert_eq!(positions.len(), self.atoms, "positions for other atoms");
    }

    fn pairs(&self) -> &[(usize, usize)] {
        &self.pairs
    }
}

/// A neighbour list of the pairs within a cutoff distance, which updates
/// as the atoms move.
///
/// The list holds every pair that is closer than the cutoff plus a
/// margin, the skin. The list stays complete until an atom moves more
/// than half of the skin from its position when the list was made. Then
/// the list is made again from a [`Grid`]. The time to make the list is
/// proportional to the number of atoms, and so is the number of pairs.
/// With a skin of 2 Å, a minimisation or a dynamics run makes the list
/// once in about 10 to 50 steps.
///
/// The potential applies the [`Cutoff`] to each pair term, so the energy
/// does not change when the list is made again.
///
/// An atom whose position is not finite has no pairs.
///
/// # Examples
///
/// ```
/// use mm_sim::{Cutoff, Exclusions, LennardJones, PairTerm, Potential, VerletList};
/// use mm_space::Point3;
///
/// // 1000 argon atoms on a cubic lattice with a spacing of 3.8 Å.
/// let along = |cell: i32| f64::from(cell) * 3.8;
/// let at: Vec<Point3> = (0..1000)
///     .map(|i| Point3::new(along(i / 100), along(i / 10 % 10), along(i % 10)))
///     .collect();
///
/// let argon = LennardJones::new(at.iter().map(|_| (3.868, 0.185)));
/// let list = VerletList::new(Exclusions::none(at.len()), Cutoff::new(8.0, 10.0).unwrap());
/// let mut potential = argon.over(list);
/// assert!(potential.energy(&at).unwrap() < 0.0);
/// // The list has far fewer pairs than the 499 500 pairs of 1000 atoms.
/// assert!(potential.neighbours().len() < 150_000);
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct VerletList {
    exclusions: Exclusions,
    cutoff: Cutoff,
    /// The margin beyond the cutoff, in ångströms.
    skin: f64,
    /// The positions for which `pairs` was made, or `None` if no list
    /// has been made.
    reference: Option<Vec<Point3>>,
    pairs: Vec<(usize, usize)>,
    builds: usize,
}

impl VerletList {
    /// The default skin, in ångströms.
    pub const SKIN: f64 = 2.0;

    /// Makes a neighbour list of the pairs within `cutoff` that
    /// `exclusions` does not exclude, with a skin of 2 Å. The list has
    /// no pairs until a potential uses it.
    pub fn new(exclusions: Exclusions, cutoff: Cutoff) -> VerletList {
        VerletList {
            exclusions,
            cutoff,
            skin: VerletList::SKIN,
            reference: None,
            pairs: Vec::new(),
            builds: 0,
        }
    }

    /// Returns the same list with a skin of `skin` ångströms.
    ///
    /// A larger skin makes the list less frequently, but the list has
    /// more pairs. A skin of zero makes the list each time that an atom
    /// moves. A skin that is negative or NaN is replaced by zero.
    pub fn with_skin(mut self, skin: f64) -> VerletList {
        self.skin = skin.max(0.0);
        self.reference = None;
        self
    }

    /// Returns the number of times that the list was made.
    pub fn builds(&self) -> usize {
        self.builds
    }

    /// Returns the number of pairs in the list.
    pub fn len(&self) -> usize {
        self.pairs.len()
    }

    /// Returns `true` if the list has no pairs.
    pub fn is_empty(&self) -> bool {
        self.pairs.is_empty()
    }

    /// Returns `true` if a pair that is within the cutoff at `positions`
    /// can be absent from the list.
    fn is_stale(&self, positions: &[Point3]) -> bool {
        let limit = 0.25 * self.skin * self.skin;
        self.reference.as_ref().is_none_or(|reference| {
            reference.iter().zip(positions).any(|(&then, &now)| {
                // The comparison is false for NaN. An atom whose position
                // is not finite at both times has no pairs at both times.
                let stayed = (now - then).length_squared() <= limit;
                !stayed && (now.is_finite() || then.is_finite())
            })
        })
    }

    /// Makes the list for atoms at `positions`.
    fn build(&mut self, positions: &[Point3]) {
        let reach = self.cutoff.off + self.skin;
        // The grid accepts only finite positions. `finite` holds the
        // index of each atom that the grid contains.
        let finite: Vec<usize> = positions
            .iter()
            .enumerate()
            .filter(|(_, at)| at.is_finite())
            .map(|(atom, _)| atom)
            .collect();
        let points = Positions::from_points(finite.iter().map(|&atom| positions[atom]))
            .expect("every one of these points is finite");
        let exclusions = &self.exclusions;
        self.pairs.clear();
        self.pairs.extend(
            Grid::with_cell(&points, reach)
                .pairs_within(reach)
                .into_iter()
                .map(|(a, b, _)| (finite[a.index()], finite[b.index()]))
                .filter(|&(a, b)| !exclusions.excludes(a, b)),
        );
        let mut reference = self.reference.take().unwrap_or_default();
        reference.clear();
        reference.extend_from_slice(positions);
        self.reference = Some(reference);
        self.builds += 1;
    }
}

impl Neighbours for VerletList {
    fn atoms(&self) -> usize {
        self.exclusions.atoms()
    }

    fn update(&mut self, positions: &[Point3]) {
        assert_eq!(positions.len(), self.atoms(), "positions for other atoms");
        if self.is_stale(positions) {
            self.build(positions);
        }
    }

    fn pairs(&self) -> &[(usize, usize)] {
        &self.pairs
    }

    fn cutoff(&self) -> Option<Cutoff> {
        Some(self.cutoff)
    }
}

/// Selects the pairs of atoms of a molecule that have a non-bonded
/// term, as a [`FixedPairs`].
///
/// Atoms that are bonded to each other or to a common atom never have a
/// non-bonded term. See [`Exclusions`].
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum Contacts {
    /// Every pair. See [`FixedPairs::all`].
    #[default]
    All,
    /// The pairs that are at most this many ångströms apart in the
    /// conformer. See [`FixedPairs::within`].
    Within(f64),
}

impl Contacts {
    /// Returns the pairs of the atoms of `all_atom` that this value
    /// selects.
    pub fn pairs(self, all_atom: AllAtom<'_>) -> FixedPairs {
        let exclusions = Exclusions::of(all_atom.molecule());
        match self {
            Contacts::All => FixedPairs::all(&exclusions),
            Contacts::Within(reach) => FixedPairs::within(&exclusions, all_atom.positions(), reach),
        }
    }
}
