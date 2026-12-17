//! The options of a Hartree–Fock calculation and the calculation of a
//! molecule from them.

use crate::basis::IncludedBasis;
use crate::gaussian::GaussianIntegrals;
use crate::integrals::Integrals;
use crate::mp2::{Core, Mp2};
use crate::scf::{HartreeFock, Limits, NotComputed, SpinDensities, run};
use crate::system::System;

/// The options of a Hartree–Fock calculation: how to calculate.
///
/// The [`System`] has the properties of the molecule: the positions of the
/// nuclei, the number of electrons, the spin multiplicity and the method
/// for a singlet.
///
/// The default is the STO-3G basis set, no MP2 and the default [`Limits`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HfOptions {
    /// The basis set.
    pub basis: IncludedBasis,
    /// The electrons for the MP2 correlation energy, or `None` for no MP2.
    pub mp2: Option<Core>,
    /// The convergence limits of the iteration.
    pub limits: Limits,
}

impl Default for HfOptions {
    fn default() -> Self {
        HfOptions {
            basis: IncludedBasis::Sto3g,
            mp2: None,
            limits: Limits::default(),
        }
    }
}

/// A Hartree–Fock calculation that is ready to run: the [`System`] of a
/// molecule, the integrals over its basis functions, the convergence
/// limits, and the electrons for MP2.
///
/// Use [`calculate`] to make and run the calculation in one step. Make a
/// `Calculation` to examine the size of the basis before the calculation
/// runs, for example to refuse a molecule that is too large, or to start
/// the iteration from an earlier result with [`run_from`](Self::run_from).
///
/// [`Calculation::new`] makes the calculation of a [`System`] with
/// [`HfOptions`], in an [`IncludedBasis`]. [`Calculation::with`] makes it
/// with any implementation of [`Integrals`], for example the
/// [`GaussianIntegrals`] of a [`BasisTable`](crate::BasisTable) that
/// [`BasisTable::parse`](crate::BasisTable::parse) reads.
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
/// let options = HfOptions { basis: IncludedBasis::Pople631gStar, ..HfOptions::default() };
/// let calculation = Calculation::new(system, &options).unwrap();
/// // The oxygen has fifteen basis functions and each hydrogen has two.
/// assert_eq!(calculation.integrals().size(), 19);
/// let found = calculation.run().unwrap();
/// assert!(found.hartree_fock.converged);
/// ```
#[derive(Debug, Clone)]
pub struct Calculation<I = GaussianIntegrals> {
    system: System,
    integrals: I,
    mp2: Option<Core>,
    limits: Limits,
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
            mp2: options.mp2,
            limits: options.limits,
        })
    }
}

impl<I: Integrals> Calculation<I> {
    /// Makes the calculation of `system` with the basis functions of
    /// `integrals`, the default [`Limits`] and no MP2.
    ///
    /// [`System::method`] selects the method. The integrals must be over
    /// the basis functions on the nuclei of `system`.
    ///
    /// ```
    /// use mm_core::{Atom, Element, Hydrogens, MoleculeBuilder};
    /// use mm_qm::{BasisTable, Calculation, Core, GaussianIntegrals, System};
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
    /// let integrals = GaussianIntegrals::new(&system, &BasisTable::cc_pvdz()).unwrap();
    /// let found = Calculation::with(system, integrals).with_mp2(Core::All).run().unwrap();
    /// assert!(found.hartree_fock.converged);
    /// assert!(found.mp2.unwrap().correlation < 0.0);
    /// ```
    pub fn with(system: System, integrals: I) -> Calculation<I> {
        Calculation {
            system,
            integrals,
            mp2: None,
            limits: Limits::default(),
        }
    }

    /// Returns the calculation with the convergence limits `limits`.
    pub fn with_limits(self, limits: Limits) -> Calculation<I> {
        Calculation { limits, ..self }
    }

    /// Returns the calculation with the MP2 correlation energy of the
    /// electrons `core` ([`HartreeFock::mp2`]). The two calculations use
    /// the same two-electron integrals, so they are calculated only once.
    pub fn with_mp2(self, core: Core) -> Calculation<I> {
        Calculation {
            mp2: Some(core),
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
    pub fn run(self) -> Result<Calculated<I>, NotComputed> {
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
    /// [`NotComputed`] in the same cases as [`run`](Self::run).
    pub fn run_from<J: Integrals>(
        self,
        start: &HartreeFock<J>,
    ) -> Result<Calculated<I>, NotComputed> {
        self.run_with(Some(start.spin_densities()))
    }

    /// Runs the calculation from `start`, or from the guess of the method
    /// if `start` is `None`.
    fn run_with(self, start: Option<SpinDensities<'_>>) -> Result<Calculated<I>, NotComputed> {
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
pub struct Calculated<I = GaussianIntegrals> {
    /// The energy and orbitals.
    pub hartree_fock: HartreeFock<I>,
    /// The MP2 correlation energy, if the options asked for it.
    pub mp2: Option<Mp2>,
}

impl<I> Calculated<I> {
    /// Returns the total energy in hartree: the Hartree–Fock energy, plus
    /// the MP2 correlation energy if the calculation has it.
    ///
    /// ```
    /// use mm_qm::{Core, HfOptions, System, calculate};
    /// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
    ///
    /// let water = mm_parse::smiles::molecule("O").unwrap();
    /// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
    /// let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
    /// let system = System::new(water.all_atom()).unwrap();
    ///
    /// let options = HfOptions { mp2: Some(Core::Frozen), ..HfOptions::default() };
    /// let found = calculate(system, &options).unwrap();
    /// let correlation = found.mp2.as_ref().unwrap().correlation;
    /// assert_eq!(found.energy(), found.hartree_fock.energy + correlation);
    /// ```
    pub fn energy(&self) -> f64 {
        self.hartree_fock.energy + self.mp2.as_ref().map_or(0.0, |mp2| mp2.correlation)
    }
}

/// Calculates the energy and orbitals of `system` with the Hartree–Fock
/// method and `options`, and the MP2 correlation energy if the options ask
/// for it.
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
/// The spin multiplicity selects the method ([`System::method`]). A
/// singlet uses the restricted method
/// ([`Method::Restricted`](crate::Method::Restricted)), unless
/// [`System::with_singlet_method`] selects the unrestricted method. Every
/// other multiplicity, such as the doublet of a radical or the triplet of
/// O₂ ([`System::with_multiplicity`]), uses the unrestricted method.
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
/// let found = calculate(system, &HfOptions::default()).unwrap().hartree_fock;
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
pub fn calculate(system: System, options: &HfOptions) -> Result<Calculated, NotComputed> {
    Calculation::new(system, options)?.run()
}
