//! The options of a Hartree–Fock calculation and the calculation of a
//! molecule from them.

use std::fmt;
use std::sync::Arc;

use thiserror::Error;

use crate::basis::{BasisSet, BasisTable, IncludedBasis};
use crate::cc::CcNotConverged;
use crate::correlation::{Correlation, CorrelationEnergy};
use crate::gaussian::GaussianIntegrals;
use crate::integrals::Integrals;
use crate::scf::{
    HartreeFock, Method, MethodChoice, NotComputed, ScfLimits, Settings, Solved, SpinDensities, run,
};
use crate::system::System;

/// The basis set of [`HfOptions`]: one of the included basis sets, or any
/// other [`BasisSet`], such as a [`BasisTable`] that
/// [`BasisTable::parse`] reads.
///
/// ```
/// use mm_qm::{Basis, BasisTable, HfOptions, IncludedBasis};
///
/// let included = HfOptions { basis: IncludedBasis::CcPvdz.into(), ..HfOptions::default() };
/// let table = HfOptions { basis: BasisTable::cc_pvdz().into(), ..HfOptions::default() };
/// assert_eq!(included.basis.basis_set().name(), table.basis.basis_set().name());
/// assert!(matches!(table.basis, Basis::Custom(_)));
/// ```
#[derive(Clone)]
pub enum Basis {
    /// One of the basis sets of the crate.
    Included(IncludedBasis),
    /// Any other basis set.
    Custom(Arc<dyn BasisSet + Send + Sync>),
}

impl Basis {
    /// Returns a custom basis set.
    pub fn custom(basis: impl BasisSet + Send + Sync + 'static) -> Basis {
        Basis::Custom(Arc::new(basis))
    }

    /// Returns the basis set.
    pub fn basis_set(&self) -> &(dyn BasisSet + Sync) {
        match self {
            Basis::Included(included) => included.basis_set(),
            Basis::Custom(custom) => &**custom,
        }
    }
}

impl fmt::Debug for Basis {
    /// Writes the variant and the name of the basis set.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Basis::Included(included) => f.debug_tuple("Included").field(included).finish(),
            Basis::Custom(custom) => f.debug_tuple("Custom").field(&custom.name()).finish(),
        }
    }
}

impl PartialEq for Basis {
    /// Two included basis sets are equal if they are the same basis set.
    /// Two custom basis sets are equal only if they are the same value
    /// in memory.
    fn eq(&self, other: &Basis) -> bool {
        match (self, other) {
            (Basis::Included(a), Basis::Included(b)) => a == b,
            (Basis::Custom(a), Basis::Custom(b)) => Arc::ptr_eq(a, b),
            _ => false,
        }
    }
}

impl From<IncludedBasis> for Basis {
    fn from(included: IncludedBasis) -> Basis {
        Basis::Included(included)
    }
}

impl From<BasisTable> for Basis {
    fn from(table: BasisTable) -> Basis {
        Basis::custom(table)
    }
}

/// The options of a Hartree–Fock calculation: how to calculate.
///
/// The [`System`] has the properties of the molecule: the positions of the
/// nuclei, the number of electrons and the spin multiplicity.
///
/// The default is the STO-3G basis set, the [`MethodChoice::Automatic`]
/// method, no correlation method, the default [`ScfLimits`] and at most 3
/// instabilities.
#[derive(Debug, Clone, PartialEq)]
pub struct HfOptions {
    /// The basis set.
    pub basis: Basis,
    /// How the calculation selects the method from the multiplicity.
    pub method: MethodChoice,
    /// The correlation method.
    pub correlation: Correlation,
    /// The convergence limits of the iteration.
    pub limits: ScfLimits,
    /// The maximum number of times that the unrestricted method follows
    /// an instability of its result to a new result. Zero turns off the
    /// stability analysis. See [`calculate`] for its cost.
    pub instabilities: usize,
}

impl Default for HfOptions {
    fn default() -> Self {
        HfOptions {
            basis: Basis::Included(IncludedBasis::Sto3g),
            method: MethodChoice::Automatic,
            correlation: Correlation::None,
            limits: ScfLimits::default(),
            instabilities: 3,
        }
    }
}

/// The reason that a Hartree–Fock calculation gives no result.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum CalculationError<I = GaussianIntegrals> {
    /// The calculation cannot run.
    #[error(transparent)]
    NotComputed(#[from] NotComputed),
    /// The iteration did not converge within the
    /// [`rounds`](ScfLimits::rounds) of the limits. The value is the
    /// result of the last iteration. Its energy and orbitals are not
    /// self-consistent.
    #[error("the iteration did not converge in {} rounds", .0.hartree_fock.rounds)]
    NotConverged(Box<Calculated<I>>),
    /// The Hartree–Fock iteration converged, and the iteration of the
    /// coupled-cluster amplitudes did not.
    #[error("the Hartree–Fock calculation has no coupled-cluster energy")]
    ClusterNotConverged {
        /// The converged Hartree–Fock result.
        hartree_fock: Box<HartreeFock<I>>,
        /// The result of the last iteration of the amplitudes.
        #[source]
        source: CcNotConverged,
    },
}

/// A Hartree–Fock calculation that is ready to run: the [`System`] of a
/// molecule, the integrals over its basis functions, and the settings of
/// [`HfOptions`] other than the basis set.
///
/// Use [`calculate`] to make and run the calculation in one step. Make a
/// `Calculation` to examine the size of the basis before the calculation
/// runs, for example to refuse a molecule that is too large, or to start
/// the iteration from an earlier result with [`run_from`](Self::run_from).
///
/// [`Calculation::new`] makes the calculation of a [`System`] with
/// [`HfOptions`], in any [`Basis`]. [`Calculation::with`] makes it with
/// another implementation of [`Integrals`].
///
/// ```
/// use mm_qm::{Calculation, HfOptions, IncludedBasis, Integrals, System};
/// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
///
/// let water = mm_parse::smiles::molecule("O").unwrap();
/// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
/// let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
///
/// let system = System::new(water.all_atom()).unwrap();
/// let options = HfOptions { basis: IncludedBasis::Pople631gStar.into(), ..HfOptions::default() };
/// let calculation = Calculation::new(system, &options).unwrap();
/// // The oxygen has fifteen basis functions and each hydrogen has two.
/// assert_eq!(calculation.integrals().size(), 19);
/// let found = calculation.run().unwrap();
/// assert!(found.energy() < -75.0);
/// ```
#[derive(Debug, Clone)]
pub struct Calculation<I = GaussianIntegrals> {
    system: System,
    integrals: I,
    method: MethodChoice,
    correlation: Correlation,
    limits: ScfLimits,
    instabilities: usize,
}

impl Calculation {
    /// Makes the calculation of `system` with `options`.
    ///
    /// # Errors
    ///
    /// Returns [`NotComputed::NoBasis`] if the basis set does not cover an
    /// element.
    pub fn new(system: System, options: &HfOptions) -> Result<Calculation, NotComputed> {
        let integrals = GaussianIntegrals::new(&system, options.basis.basis_set())?;
        Ok(Calculation {
            system,
            integrals,
            method: options.method,
            correlation: options.correlation,
            limits: options.limits,
            instabilities: options.instabilities,
        })
    }
}

impl<I: Integrals> Calculation<I> {
    /// Makes the calculation of `system` with the integrals that `make`
    /// returns for `system`, and the settings of the default
    /// [`HfOptions`].
    ///
    /// Use it for an implementation of [`Integrals`] other than
    /// [`GaussianIntegrals`]. `make` receives the system, so that the
    /// integrals are over the basis functions on its nuclei.
    ///
    /// ```
    /// use mm_core::{Atom, Element, Hydrogens, MoleculeBuilder};
    /// use mm_qm::{BasisTable, Calculation, Core, Correlation, GaussianIntegrals, System};
    /// use mm_space::{AllAtom, Conformer, Point3, Positions};
    ///
    /// // H₂, with the two atoms 0.74 Å apart.
    /// let mut builder = MoleculeBuilder::new();
    /// let hydrogen = Atom { hydrogens: Some(0), ..Atom::new(Element::Hydrogen) };
    /// builder.add_atom(hydrogen);
    /// builder.add_atom(hydrogen);
    /// let molecule = builder.build(Hydrogens::AsStated).unwrap();
    /// let points = [Point3::ORIGIN, Point3::new(0.74, 0.0, 0.0)];
    /// let positions = Positions::from_points(points).unwrap();
    /// let all_atom = AllAtom::new(Conformer::new(&molecule, &positions).unwrap()).unwrap();
    ///
    /// let system = System::new(all_atom).unwrap();
    /// let basis = BasisTable::cc_pvdz();
    /// let calculation =
    ///     Calculation::with(system, |system| GaussianIntegrals::new(system, &basis)).unwrap();
    /// let found = calculation.with_correlation(Correlation::Mp2(Core::All)).run().unwrap();
    /// assert!(found.correlation.mp2().unwrap().correlation < 0.0);
    /// ```
    ///
    /// # Errors
    ///
    /// Returns the error of `make`.
    pub fn with<E>(
        system: System,
        make: impl FnOnce(&System) -> Result<I, E>,
    ) -> Result<Calculation<I>, E> {
        let integrals = make(&system)?;
        let defaults = HfOptions::default();
        Ok(Calculation {
            system,
            integrals,
            method: defaults.method,
            correlation: defaults.correlation,
            limits: defaults.limits,
            instabilities: defaults.instabilities,
        })
    }

    /// Returns the calculation with the convergence limits `limits`.
    pub fn with_limits(self, limits: ScfLimits) -> Calculation<I> {
        Calculation { limits, ..self }
    }

    /// Returns the calculation with the method choice `method`.
    pub fn with_method(self, method: MethodChoice) -> Calculation<I> {
        Calculation { method, ..self }
    }

    /// Returns the calculation that follows an instability of the
    /// unrestricted method at most `instabilities` times
    /// ([`HfOptions::instabilities`]).
    pub fn with_instabilities(self, instabilities: usize) -> Calculation<I> {
        Calculation {
            instabilities,
            ..self
        }
    }

    /// Returns the calculation with the correlation method `correlation`
    /// ([`HfOptions::correlation`]). The Hartree–Fock calculation and the
    /// correlation method use the same two-electron integrals, so they are
    /// calculated only once.
    pub fn with_correlation(self, correlation: Correlation) -> Calculation<I> {
        Calculation {
            correlation,
            ..self
        }
    }

    /// Returns the nuclei, the number of electrons and the multiplicity.
    pub fn system(&self) -> &System {
        &self.system
    }

    /// Returns the integrals over the basis functions. Their
    /// [`size`](crate::Integrals::size) is the number of basis functions.
    pub fn integrals(&self) -> &I {
        &self.integrals
    }

    /// Returns the method that the calculation uses: the method that the
    /// [`MethodChoice`] selects for the multiplicity of the system.
    pub fn method(&self) -> Method {
        self.method.method(self.system.multiplicity())
    }

    /// Runs the calculation.
    ///
    /// The two-electron integrals take most of the memory. The function
    /// frees them before it returns.
    ///
    /// # Errors
    ///
    /// Returns [`CalculationError::NotComputed`] if the number of electrons
    /// of one spin is more than the orbitals can hold, or if the basis
    /// functions are almost linearly dependent,
    /// [`CalculationError::NotConverged`] if the iteration does not
    /// converge, and [`CalculationError::ClusterNotConverged`] if the
    /// iteration of the coupled-cluster amplitudes does not converge.
    pub fn run(self) -> Result<Calculated<I>, CalculationError<I>> {
        self.run_with(None)
    }

    /// Runs the calculation, and starts the iteration from the density
    /// matrices of `start`.
    ///
    /// Use it for a series of calculations in which the nuclei move by
    /// small amounts, as in a scan along a bond, a geometry optimisation or
    /// the forces by finite differences. The density of the last
    /// calculation is near the result of the next one, so the iteration
    /// takes fewer rounds. The result also stays on the same solution as
    /// `start`: for example, the broken-symmetry solution of a stretched
    /// bond. The density matrices are in the basis functions of `start`,
    /// which move with the nuclei. For small movements this is a good
    /// start.
    ///
    /// The method can be different from the method of `start`. For
    /// example, a restricted result is a valid start for the unrestricted
    /// method.
    ///
    /// # Errors
    ///
    /// Returns [`NotComputed::Start`] if `start` has a different number of
    /// basis functions or a different number of electrons of one spin, and
    /// a [`CalculationError`] in the same cases as [`run`](Self::run).
    pub fn run_from<J: Integrals>(
        self,
        start: &HartreeFock<J>,
    ) -> Result<Calculated<I>, CalculationError<I>> {
        self.run_with(Some(start.spin_densities()))
    }

    /// Runs the calculation from `start`, or from the guess of the method
    /// if `start` is `None`.
    fn run_with(
        self,
        start: Option<SpinDensities<'_>>,
    ) -> Result<Calculated<I>, CalculationError<I>> {
        let settings = Settings {
            method: self.method(),
            limits: self.limits,
            instabilities: self.instabilities,
        };
        let repulsion = self.integrals.repulsion();
        let Solved { found, converged } =
            run(self.system, self.integrals, &repulsion, settings, start)?;
        let correlation = match self.correlation {
            Correlation::None => CorrelationEnergy::None,
            Correlation::Mp2(core) => CorrelationEnergy::Mp2(found.mp2_with(&repulsion, core)),
            Correlation::CoupledCluster(options) if converged => {
                match found.coupled_cluster_with(&repulsion, &options) {
                    Ok(cluster) => CorrelationEnergy::CoupledCluster(cluster),
                    Err(source) => {
                        return Err(CalculationError::ClusterNotConverged {
                            hartree_fock: Box::new(found),
                            source,
                        });
                    }
                }
            }
            // The amplitudes of orbitals that are not self-consistent have
            // no meaning, so the coupled-cluster calculation does not run.
            Correlation::CoupledCluster(_) => CorrelationEnergy::None,
        };
        let calculated = Calculated {
            hartree_fock: found,
            correlation,
        };
        match converged {
            true => Ok(calculated),
            false => Err(CalculationError::NotConverged(Box::new(calculated))),
        }
    }
}

/// The result of a [`Calculation`].
#[derive(Debug, Clone, PartialEq)]
pub struct Calculated<I = GaussianIntegrals> {
    /// The energy and orbitals.
    pub hartree_fock: HartreeFock<I>,
    /// The correlation energy of the method that the options asked for.
    pub correlation: CorrelationEnergy,
}

impl<I> Calculated<I> {
    /// Returns the total energy in hartree: the Hartree–Fock energy, plus
    /// the correlation energy if the calculation has it.
    ///
    /// ```
    /// use mm_qm::{Core, Correlation, HfOptions, System, calculate};
    /// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
    ///
    /// let water = mm_parse::smiles::molecule("O").unwrap();
    /// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
    /// let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
    /// let system = System::new(water.all_atom()).unwrap();
    ///
    /// let correlation = Correlation::Mp2(Core::Frozen);
    /// let options = HfOptions { correlation, ..HfOptions::default() };
    /// let found = calculate(system, &options).unwrap();
    /// let correlation = found.correlation.mp2().unwrap().correlation;
    /// assert_eq!(found.energy(), found.hartree_fock.energy + correlation);
    /// ```
    pub fn energy(&self) -> f64 {
        self.hartree_fock.energy + self.correlation.energy()
    }
}

/// Calculates the energy and orbitals of `system` with the Hartree–Fock
/// method and `options`, and the correlation energy if the options ask for
/// a correlation method.
///
/// In this method each electron moves in the field of the nuclei and the
/// average field of the other electrons. Each orbital is a linear
/// combination of fixed basis functions centred on the atoms.
///
/// The calculation uses the positions of the nuclei and the number of
/// electrons. It does not use the bonds. [`System::new`] makes the system
/// of a molecule. The number of electrons is the sum of the atomic numbers
/// minus the sum of the formal charges.
///
/// The spin multiplicity and [`HfOptions::method`] select the method
/// ([`MethodChoice::method`]). By default a singlet uses the restricted
/// method ([`Method::Restricted`]). Every other multiplicity, such as the
/// doublet of a radical or the triplet of O₂
/// ([`System::with_multiplicity`]), uses the unrestricted method.
///
/// ```
/// use mm_qm::{HfOptions, Spin, System, calculate};
/// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
///
/// let water = mm_parse::smiles::molecule("O").unwrap();
/// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
/// let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
///
/// let system = System::new(water.all_atom()).unwrap();
/// let found = calculate(system, &HfOptions::default()).unwrap();
/// assert!((found.energy() - -74.96).abs() < 0.01);
/// // Ten electrons occupy five of the seven orbitals.
/// assert_eq!(found.hartree_fock.orbitals(Spin::Alpha).occupied, 5);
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
/// [`rounds`](ScfLimits::rounds) of the limits before it converges, the
/// function returns [`CalculationError::NotConverged`], which contains the
/// result of the last iteration.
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
/// Returns a [`CalculationError`] in the cases of [`Calculation::new`] and
/// [`Calculation::run`].
pub fn calculate(system: System, options: &HfOptions) -> Result<Calculated, CalculationError> {
    Calculation::new(system, options)?.run()
}
