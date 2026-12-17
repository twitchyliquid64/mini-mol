//! The options of a Hartree–Fock calculation and the calculation of a
//! molecule from them.

use mm_space::AllAtom;

use crate::basis::IncludedBasis;
use crate::gaussian::GaussianIntegrals;
use crate::integrals::Integrals;
use crate::mp2::{Core, Mp2};
use crate::scf::{HartreeFock, Limits, Method, NotComputed, SpinDensities, run};
use crate::system::{Multiplicity, System};

/// The options of a Hartree–Fock calculation.
///
/// The default is the STO-3G basis set, the lowest multiplicity for the
/// number of electrons, the restricted method for a singlet, no MP2 and the
/// default [`Limits`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HfOptions {
    /// The basis set.
    pub basis: IncludedBasis,
    /// The spin multiplicity, or `None` for the lowest multiplicity: a
    /// singlet for an even number of electrons and a doublet for an odd
    /// number.
    pub multiplicity: Option<Multiplicity>,
    /// The method if the multiplicity is a singlet. Every other
    /// multiplicity uses the unrestricted method. See
    /// [`System::with_singlet_method`].
    pub singlet: Method,
    /// The electrons for the MP2 correlation energy, or `None` for no MP2.
    pub mp2: Option<Core>,
    /// The convergence limits of the iteration.
    pub limits: Limits,
}

impl Default for HfOptions {
    fn default() -> Self {
        HfOptions {
            basis: IncludedBasis::Sto3g,
            multiplicity: None,
            singlet: Method::Restricted,
            mp2: None,
            limits: Limits::default(),
        }
    }
}

/// A Hartree–Fock calculation that is ready to run: the [`System`] of a
/// molecule and the integrals over its basis functions.
///
/// Use [`calculate`] to make and run the calculation in one step. Make a
/// `Calculation` to examine the size of the basis before the calculation
/// runs, for example to refuse a molecule that is too large.
///
/// ```
/// use mm_qm::{Calculation, HfOptions, IncludedBasis, Integrals};
/// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
///
/// let water = mm_parse::smiles::molecule("O").unwrap();
/// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
/// let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
///
/// let options = HfOptions { basis: IncludedBasis::Pople631gStar, ..HfOptions::default() };
/// let calculation = Calculation::new(water.all_atom(), &options).unwrap();
/// // The oxygen has fifteen basis functions and each hydrogen has two.
/// assert_eq!(calculation.integrals().size(), 19);
/// let found = calculation.run().unwrap();
/// assert!(found.hartree_fock.converged);
/// ```
#[derive(Debug, Clone)]
pub struct Calculation {
    system: System,
    integrals: GaussianIntegrals,
    mp2: Option<Core>,
    limits: Limits,
}

impl Calculation {
    /// Makes the calculation of a molecule with `options`.
    ///
    /// # Errors
    ///
    /// Returns [`NotComputed`] if:
    ///
    /// - two nuclei are at the same position;
    /// - the number of electrons is negative, or cannot have the
    ///   multiplicity of `options`;
    /// - the basis set does not cover an element.
    pub fn new(all_atom: AllAtom<'_>, options: &HfOptions) -> Result<Calculation, NotComputed> {
        let system = System::new(all_atom)?;
        let system = match options.multiplicity {
            Some(multiplicity) => system.with_multiplicity(multiplicity)?,
            None => system,
        }
        .with_singlet_method(options.singlet);
        let integrals = GaussianIntegrals::new(&system, options.basis.basis_set())?;
        Ok(Calculation {
            system,
            integrals,
            mp2: options.mp2,
            limits: options.limits,
        })
    }

    /// Returns the nuclei, the number of electrons and the multiplicity.
    pub fn system(&self) -> &System {
        &self.system
    }

    /// Returns the integrals over the basis functions. Their
    /// [`size`](crate::Integrals::size) is the number of basis functions.
    pub fn integrals(&self) -> &GaussianIntegrals {
        &self.integrals
    }

    /// Runs the calculation.
    ///
    /// The two-electron integrals take most of the memory. The function
    /// frees them before it returns.
    ///
    /// # Errors
    ///
    /// Returns [`NotComputed`] if the number of electrons of one spin is
    /// more than the orbitals can hold, or if the basis functions are
    /// almost linearly dependent.
    pub fn run(self) -> Result<Calculated, NotComputed> {
        self.run_with(None)
    }

    /// Runs the calculation, and starts the iteration from the density
    /// matrices of `start`. See [`hartree_fock_from`](crate::hartree_fock_from).
    ///
    /// # Errors
    ///
    /// Returns [`NotComputed::Start`] if `start` has a different number of
    /// basis functions or a different number of electrons of one spin, and
    /// [`NotComputed`] in the same cases as [`run`](Self::run).
    pub fn run_from(self, start: &HartreeFock) -> Result<Calculated, NotComputed> {
        self.run_with(Some(start.spin_densities()))
    }

    /// Runs the calculation from `start`, or from the guess of the method
    /// if `start` is `None`.
    fn run_with(self, start: Option<SpinDensities<'_>>) -> Result<Calculated, NotComputed> {
        let repulsion = self.integrals.repulsion();
        let found = run(self.system, self.integrals, &repulsion, self.limits, start)?;
        let mp2 = self.mp2.map(|core| found.mp2_with(&repulsion, core));
        Ok(Calculated {
            hartree_fock: found,
            mp2,
        })
    }
}

/// The result of a [`Calculation`].
#[derive(Debug, Clone, PartialEq)]
pub struct Calculated {
    /// The energy and orbitals.
    pub hartree_fock: HartreeFock,
    /// The MP2 correlation energy, if the options asked for it.
    pub mp2: Option<Mp2>,
}

/// Calculates the energy and orbitals of a molecule with the Hartree–Fock
/// method and `options`, and the MP2 correlation energy if the options ask
/// for it.
///
/// In this method each electron moves in the field of the nuclei and the
/// average field of the other electrons. Each orbital is a linear
/// combination of fixed basis functions centred on the atoms.
///
/// The calculation uses the positions of the nuclei and the number of
/// electrons. It does not use the bonds. Every hydrogen must be explicit
/// and have a position, which [`AllAtom`] guarantees. The number of
/// electrons is the sum of the atomic numbers minus the sum of the formal
/// charges.
///
/// The spin multiplicity selects the method. A singlet uses the restricted
/// method ([`Method::Restricted`]), unless [`HfOptions::singlet`] selects
/// the unrestricted method. Every other multiplicity, such as the doublet
/// of a radical or the triplet of O₂, uses the unrestricted method.
///
/// ```
/// use mm_qm::{HfOptions, Spin, calculate};
/// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
///
/// let water = mm_parse::smiles::molecule("O").unwrap();
/// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
/// let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
///
/// let found = calculate(water.all_atom(), &HfOptions::default()).unwrap().hartree_fock;
/// // Ten electrons occupy five of the seven orbitals.
/// assert_eq!(found.orbitals(Spin::Alpha).occupied, 5);
/// ```
///
/// # Cost
///
/// The time and the memory increase as the fourth power of the number of
/// basis functions, because the calculation keeps every two-electron
/// integral. The only reduction is that pairs of shells too far apart to
/// overlap are skipped. In a release build in STO-3G, water takes a
/// negligible time, alanine about 0.3 seconds, phenylalanine about 2
/// seconds and a nucleotide about 13 seconds. Larger molecules are not
/// practical. The integrals and the iterations each take about half of the
/// time. Each iteration of the unrestricted method costs more than an
/// iteration of the restricted method.
///
/// # Convergence
///
/// The iteration starts from the field of the nuclei alone and uses Pulay's
/// DIIS to accelerate convergence. If the iteration reaches the
/// [`rounds`](Limits::rounds) of the limits before it converges, the
/// function returns the current result with
/// [`converged`](HartreeFock::converged) set to `false`.
///
/// The unrestricted method can converge to a saddle point of the energy.
/// After the iteration, a stability analysis looks for a rotation of the
/// occupied orbitals into the empty orbitals that lowers the energy. If
/// there is one, the iteration starts again from the rotated orbitals.
/// The result can still be a local minimum above the lowest state of the
/// multiplicity. This happens most often when several orbitals have almost
/// the same energy. The stability analysis makes a matrix with one row for
/// each pair of an occupied and an empty orbital of the same spin. Its time
/// increases as the third power of the number of pairs, so it is a large
/// part of the time of the unrestricted method in a large basis set.
///
/// # Errors
///
/// Returns [`NotComputed`] in the cases of [`Calculation::new`] and
/// [`Calculation::run`].
pub fn calculate(all_atom: AllAtom<'_>, options: &HfOptions) -> Result<Calculated, NotComputed> {
    Calculation::new(all_atom, options)?.run()
}
