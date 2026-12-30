//! The choice of a correlation method and the correlation energy.
//!
//! Hartree–Fock gives each electron the average field of the other
//! electrons. The correlation energy is the difference between this
//! approximation and the exact energy in the same basis set. A correlation
//! method calculates an approximation of it from the orbitals of the
//! Hartree–Fock calculation.

use mm_core::Element;

use crate::cc::{CcOptions, CoupledCluster};
use crate::integrals::Integrals;
use crate::mp2::Mp2;
use crate::scf::{HartreeFock, Spin};

/// The occupied orbitals that a correlation method correlates.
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

impl Core {
    /// Returns the number of occupied orbitals of each spin of `found` that
    /// a correlation method does not correlate. It is at most the number of
    /// occupied beta orbitals.
    pub(crate) fn frozen<I: Integrals>(self, found: &HartreeFock<I>) -> usize {
        match self {
            Core::All => 0,
            Core::Frozen => found
                .system()
                .elements()
                .iter()
                .map(|&element| core_orbitals(element))
                .sum::<usize>()
                .min(found.orbitals(Spin::Beta).occupied),
        }
    }
}

/// The correlation method of a calculation, in
/// [`HfOptions::correlation`](crate::HfOptions::correlation).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum Correlation {
    /// No correlation method: the energy is the Hartree–Fock energy.
    #[default]
    None,
    /// Second-order Møller–Plesset perturbation theory
    /// ([`HartreeFock::mp2`]), for the electrons that the [`Core`] selects.
    Mp2(Core),
    /// The coupled-cluster method ([`HartreeFock::coupled_cluster`]): CCSD
    /// or CCSD(T).
    CoupledCluster(CcOptions),
}

/// The correlation energy of a calculation, in
/// [`Calculated::correlation`](crate::Calculated::correlation).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CorrelationEnergy {
    /// The options asked for no correlation method.
    None,
    /// The result of MP2.
    Mp2(Mp2),
    /// The result of the coupled-cluster method.
    CoupledCluster(CoupledCluster),
}

impl CorrelationEnergy {
    /// Returns the correlation energy in hartree. It is zero for
    /// [`CorrelationEnergy::None`].
    pub fn energy(&self) -> f64 {
        match self {
            CorrelationEnergy::None => 0.0,
            CorrelationEnergy::Mp2(mp2) => mp2.correlation,
            CorrelationEnergy::CoupledCluster(cluster) => cluster.correlation(),
        }
    }

    /// Returns the result of MP2, or `None` if the calculation used another
    /// correlation method or none.
    pub fn mp2(&self) -> Option<&Mp2> {
        match self {
            CorrelationEnergy::Mp2(mp2) => Some(mp2),
            CorrelationEnergy::None | CorrelationEnergy::CoupledCluster(_) => None,
        }
    }

    /// Returns the result of the coupled-cluster method, or `None` if the
    /// calculation used another correlation method or none.
    pub fn coupled_cluster(&self) -> Option<&CoupledCluster> {
        match self {
            CorrelationEnergy::CoupledCluster(cluster) => Some(cluster),
            CorrelationEnergy::None | CorrelationEnergy::Mp2(_) => None,
        }
    }
}
