//! Second-order Møller–Plesset perturbation theory (MP2).
//!
//! Hartree–Fock gives each electron the average field of the other
//! electrons. The correlation energy is the difference between this
//! approximation and the exact energy in the same basis set. MP2 is the
//! lowest order of perturbation theory that gives a correlation energy.
//! It uses the orbitals and the orbital energies of the Hartree–Fock
//! calculation, and needs no iteration.

use mm_core::Element;

use crate::integrals::{Integrals, OrbitalIntegrals, Repulsion};
use crate::scf::{HartreeFock, Method, Orbitals, Spin};

/// The occupied orbitals that MP2 correlates.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Core {
    /// Correlate the electrons of all occupied orbitals.
    All,
    /// Do not correlate the electrons of the lowest occupied orbitals: one
    /// orbital for each atom from lithium to neon, five from sodium to
    /// argon, and the orbitals of the previous noble gas for a heavier
    /// atom. These core electrons change little when atoms make bonds, and
    /// basis sets such as cc-pVDZ have no functions to correlate them.
    Frozen,
}

/// The result of [`HartreeFock::mp2`].
///
/// The MP2 energy of the molecule is [`HartreeFock::energy`] plus
/// [`correlation`](Self::correlation).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Mp2 {
    /// The correlation energy, in hartree. It is negative, and it is the
    /// sum of [`same_spin`](Self::same_spin) and
    /// [`opposite_spin`](Self::opposite_spin).
    pub correlation: f64,
    /// The part of the correlation energy from pairs of electrons with the
    /// same spin, in hartree.
    pub same_spin: f64,
    /// The part of the correlation energy from pairs of electrons with
    /// opposite spins, in hartree.
    pub opposite_spin: f64,
    /// The number of frozen orbitals of each spin.
    pub frozen: usize,
}

impl Mp2 {
    /// Returns the correlation energy of spin-component-scaled MP2
    /// (SCS-MP2, Grimme 2003): 6/5 of the opposite-spin part plus 1/3 of
    /// the same-spin part, in hartree.
    pub fn scaled(&self) -> f64 {
        1.2 * self.opposite_spin + self.same_spin / 3.0
    }
}

/// Returns the number of core orbitals of an atom of `element`: the
/// occupied orbitals of the previous noble gas.
fn core_orbitals(element: Element) -> usize {
    match element.atomic_number() {
        0..=2 => 0,
        3..=10 => 1,
        11..=18 => 5,
        19..=36 => 9,
        37..=54 => 18,
        55..=86 => 27,
        _ => 43,
    }
}

/// The correlated orbitals of one spin: the occupied orbitals above the
/// frozen core, and the empty orbitals.
struct Correlated<'a> {
    occupied: Vec<Vec<f64>>,
    empty: Vec<Vec<f64>>,
    occupied_energies: &'a [f64],
    empty_energies: &'a [f64],
}

/// Returns the same-spin term `(ia|jb) [(ia|jb) − (ib|ja)]` of the MP2
/// energy. The second integral is the exchange integral.
fn same_spin_term(integrals: &OrbitalIntegrals, i: usize, a: usize, j: usize, b: usize) -> f64 {
    let direct = integrals.get(i, a, j, b);
    direct * (direct - integrals.get(i, b, j, a))
}

impl Correlated<'_> {
    /// Returns the correlated orbitals of `orbitals`: all orbitals except
    /// the lowest `frozen` occupied orbitals.
    fn new(orbitals: &Orbitals, frozen: usize) -> Correlated<'_> {
        let count = orbitals.energies.len();
        Correlated {
            occupied: orbitals.columns(frozen..orbitals.occupied),
            empty: orbitals.columns(orbitals.occupied..count),
            occupied_energies: &orbitals.energies[frozen..orbitals.occupied],
            empty_energies: &orbitals.energies[orbitals.occupied..],
        }
    }

    /// Returns the integrals `(ia|jb)`, where `i` and `a` are an occupied
    /// and an empty orbital of `self`, and `j` and `b` of `other`.
    fn integrals(&self, other: &Correlated, repulsion: &impl Repulsion) -> OrbitalIntegrals {
        repulsion.in_orbitals([&self.occupied, &self.empty, &other.occupied, &other.empty])
    }

    /// Returns the sum of `term(i, a, j, b)` divided by the energy
    /// denominator `εi + εj − εa − εb`, where `i` and `a` are an occupied and
    /// an empty orbital of `self`, and `j` and `b` of `other`.
    fn sum(&self, other: &Correlated, term: impl Fn(usize, usize, usize, usize) -> f64) -> f64 {
        let term = &term;
        self.occupied_energies
            .iter()
            .enumerate()
            .map(|(i, ei)| {
                self.empty_energies
                    .iter()
                    .enumerate()
                    .map(|(a, ea)| {
                        other
                            .occupied_energies
                            .iter()
                            .enumerate()
                            .map(|(j, ej)| {
                                other
                                    .empty_energies
                                    .iter()
                                    .enumerate()
                                    .map(|(b, eb)| term(i, a, j, b) / (ei + ej - ea - eb))
                                    .sum::<f64>()
                            })
                            .sum::<f64>()
                    })
                    .sum::<f64>()
            })
            .sum()
    }

    /// Returns the same-spin correlation energy of the electrons of one
    /// spin: half the sum of `(ia|jb) [(ia|jb) − (ib|ja)]` over the energy
    /// denominators.
    fn same_spin(&self, repulsion: &impl Repulsion) -> f64 {
        let integrals = self.integrals(self, repulsion);
        0.5 * self.sum(self, |i, a, j, b| same_spin_term(&integrals, i, a, j, b))
    }
}

impl<I: Integrals> HartreeFock<I> {
    /// Returns the MP2 correlation energy, with all electrons correlated or
    /// with a frozen core.
    ///
    /// This calculates the two-electron integrals again, because the
    /// result of the SCF does not keep them. To calculate them once, call
    /// [`hartree_fock_with_repulsion`](crate::hartree_fock_with_repulsion)
    /// and then [`mp2_with`](Self::mp2_with).
    ///
    /// The orbitals must be converged. If
    /// [`converged`](HartreeFock::converged) is `false`, the result has no
    /// meaning.
    ///
    /// ```
    /// use mm_core::{Atom, BondOrder, Element, Hydrogens, MoleculeBuilder};
    /// use mm_qm::{Core, Limits, hartree_fock};
    /// use mm_space::{AllAtom, Conformer, Point3, Positions};
    ///
    /// // Hydrogen fluoride, with the two atoms 0.92 Å apart.
    /// let mut builder = MoleculeBuilder::new();
    /// let f = builder.add_atom(Atom { hydrogens: Some(0), ..Atom::new(Element::Fluorine) });
    /// let h = builder.add_atom(Atom { hydrogens: Some(0), ..Atom::new(Element::Hydrogen) });
    /// builder.add_bond(f, h, BondOrder::Single).unwrap();
    /// let molecule = builder.build(Hydrogens::AsStated).unwrap();
    /// let positions = Positions::from_points([Point3::ORIGIN, Point3::new(0.92, 0.0, 0.0)]).unwrap();
    /// let all_atom = AllAtom::new(Conformer::new(&molecule, &positions).unwrap()).unwrap();
    ///
    /// let found = hartree_fock(all_atom, Limits::default()).unwrap();
    /// let all = found.mp2(Core::All);
    /// let frozen = found.mp2(Core::Frozen);
    /// // The core orbital of fluorine is frozen. It adds a little correlation.
    /// assert_eq!(frozen.frozen, 1);
    /// assert!(all.correlation < frozen.correlation && frozen.correlation < 0.0);
    /// ```
    pub fn mp2(&self, core: Core) -> Mp2 {
        self.mp2_with(&self.integrals().repulsion(), core)
    }

    /// Returns the MP2 correlation energy, as [`mp2`](Self::mp2) does, with
    /// the two-electron integrals `repulsion` of
    /// [`integrals`](HartreeFock::integrals).
    ///
    /// # Cost
    ///
    /// The time increases as o·N⁴ for o correlated orbitals of each spin
    /// and N basis functions. The memory for the integrals over the
    /// orbitals is o²v² numbers for v empty orbitals. The unrestricted
    /// method needs three such sets of integrals.
    pub fn mp2_with(&self, repulsion: &I::Repulsion, core: Core) -> Mp2 {
        let frozen = match core {
            Core::All => 0,
            Core::Frozen => self
                .system()
                .elements()
                .iter()
                .map(|&element| core_orbitals(element))
                .sum::<usize>()
                .min(self.orbitals(Spin::Beta).occupied),
        };
        let (same_spin, opposite_spin) = match self.method() {
            Method::Restricted => {
                let both = Correlated::new(self.orbitals(Spin::Alpha), frozen);
                let integrals = both.integrals(&both, repulsion);
                let opposite = both.sum(&both, |i, a, j, b| integrals.get(i, a, j, b).powi(2));
                // The two spins have the same orbitals, so each spin gives
                // half of this same-spin energy.
                let same = both.sum(&both, |i, a, j, b| same_spin_term(&integrals, i, a, j, b));
                (same, opposite)
            }
            Method::Unrestricted => {
                let alpha = Correlated::new(self.orbitals(Spin::Alpha), frozen);
                let beta = Correlated::new(self.orbitals(Spin::Beta), frozen);
                let same = alpha.same_spin(repulsion) + beta.same_spin(repulsion);
                let integrals = alpha.integrals(&beta, repulsion);
                let opposite = alpha.sum(&beta, |i, a, j, b| integrals.get(i, a, j, b).powi(2));
                (same, opposite)
            }
        };
        Mp2 {
            correlation: same_spin + opposite_spin,
            same_spin,
            opposite_spin,
            frozen,
        }
    }
}
