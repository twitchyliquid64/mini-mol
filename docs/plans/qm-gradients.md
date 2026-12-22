# Done plan: analytic gradients for Hartree–Fock (`mm-qm`)

The work was done on 2026-12-19.

## Goal

`HartreeFockPotential` returns forces from one gradient calculation,
not from 6N + 1 calculations of the energy. A step of a minimisation or
of dynamics then costs one SCF and one gradient.

## Design

- **A separate trait.** `GradientIntegrals: Integrals` has the
  derivative methods, and `GaussianIntegrals` implements it.
  `HartreeFock<I>::gradient()` exists only for `I: GradientIntegrals`.
  Another implementation of `Integrals` still compiles and has no
  gradient.
- **The contracted form.** No method returns the derivative of a
  matrix. `overlap_gradient(&weights)`, `core_gradient(&density)` and
  `repulsion_gradient(&alpha, &beta)` each take matrices and return one
  `Vec3` for each nucleus. The memory stays at N² numbers. The
  derivatives of the two-electron integrals are 12 times as many as the
  integrals, and they are never stored.
- **`GaussianIntegrals` keeps the nuclei.** `core_gradient` needs the
  charge and the position of each nucleus for the attraction term. The
  integrals are made for one `System`, so they keep a copy of its
  nuclei. A caller cannot give nuclei that do not agree with the
  functions.
- **Units.** `HartreeFock::gradient()` returns hartree for each bohr,
  one `Vec3` for each nucleus in the order of `System::nuclei`. The
  potential converts to kcal/mol/Å.
- **The derivative of a product is a product.** The derivative of a
  Cartesian Gaussian with respect to its centre is two Gaussians, with
  a power one higher and one lower. `Pair::derived` and
  `BlockPair::derived` make the Hermite expansion of this derivative
  (`derived` in `mcmurchie_davidson.rs`). The integral code then gives
  the derivative integrals with no other change. The Hermite tables
  have one more power of the first function.
- **Translational invariance.** For each quartet of blocks, the code
  calculates the derivatives with respect to three centres. The fourth
  is the negative of their sum. If the blocks of the second pair are on
  one nucleus, only two centres are calculated. A two-centre integral
  (overlap, kinetic energy) uses one derivative, and the attraction
  integral gets the derivative with respect to the nucleus from the two
  function centres. The sum of the gradient is therefore zero to
  rounding.
- **One factor for each integral.** The energy has a Coulomb term and
  an exchange term for each spin. For a quartet of blocks, the factor of
  the integral `(ij|kl)` is the mean over the eight orders of the four
  functions that give the same integral (`Densities::factor`). The
  code visits each quartet of blocks once and multiplies by the number
  of different orders.
- **Spherical basis sets.** The transform does not depend on the
  positions. Each density matrix is transformed to the Cartesian
  functions (`T D Tᵀ`), and the derivative integrals stay Cartesian.
- **The energy-weighted density comes from the orbitals** of the
  result: the sum over the occupied orbitals of each spin of the orbital
  energy times the products of its coefficients. One function gives the
  gradient of the restricted and of the unrestricted method.
- **Threads.** `repulsion_gradient` gives each thread the next block
  pair that no thread has taken, because the time of a block pair
  increases with its index. The parts are added in the order of the
  block pairs, so the result does not depend on the threads. With one
  processor, it starts no thread (WebAssembly cannot start one).
- **MP2 keeps finite differences.** The gradient of MP2 needs the
  relaxed density (the Z-vector equations).
- **The potential selects the method from the options.**
  `HartreeFockPotential::new` uses the analytic gradient if
  `HfOptions::mp2` is `None`, and finite differences if not.
  `with_finite_differences` makes a potential with finite differences
  for any options. `forces()` returns a `Forces` (`Analytic` or
  `FiniteDifference`). Inside, a `Mode` enum has the MP2 setting only in
  its finite-difference variant.

## Changes to the plan

- **No constructor takes a `Forces`.** The plan had the caller select
  `Forces::Analytic` or `Forces::FiniteDifference`. `HfOptions` has the
  MP2 setting, so a constructor with both arguments could state
  "analytic with MP2". The two constructors above cannot.
- **`core_gradient` has no nuclei argument** because the integrals keep
  the nuclei (above).
- **The attraction integral does not use one more order of the Coulomb
  recursion** for the derivative with respect to the nucleus. It uses
  the two function centres and translational invariance, which needs no
  new integral code. The two-electron derivatives do use one more order
  of `hermite` and of `Coulomb::fill`.
- **Step 5 is tests only.** The gradient of step 4 has no separate code
  for the unrestricted method, so the commit of step 5 adds the
  open-shell references and tests.
- **Step 7 optimised.** The first version called the integral code nine
  times for each quartet of blocks. On one processor the gradient took
  about 12 times as long as the energy. `quartet_gradient` fills the
  Coulomb table of each quartet of primitives once, and sums over the
  terms of the second pair once for the six derivatives of the first
  pair. The gradient then takes 3 to 4 times as long as the energy on
  one processor.

## What was checked

- Against PySCF 2.15.0 `nuc_grad_method` (`tests/gradient.rs`,
  `tests/data/gradient_reference.py`): the gradient of 23 closed-shell
  molecules (RHF) and 11 open-shell molecules (UHF), in STO-3G, 6-31G*
  (Cartesian) and cc-pVDZ (spherical). The limit is 10⁻⁶ hartree/bohr.
  The largest difference is 5.2 × 10⁻⁹ in STO-3G, 1.8 × 10⁻⁹ in 6-31G*
  and 2.6 × 10⁻⁹ in cc-pVDZ. The residual of the SCF is 10⁻⁹ in these
  tests, and PySCF continues to a gradient limit of 10⁻⁹.
- Each derivative term against central finite differences of its
  energy term, with matrices that are not densities, for three atoms
  (O, C, H) with no symmetry (unit tests of `gaussian.rs` and
  `system.rs`). The basis sets are 6-31G*, cc-pVDZ, and a spherical
  table with shells of each angular momentum from s to g, so the test
  includes integrals of four g shells. The overlap term agrees within
  4.4 × 10⁻⁸, the core term within 2.6 × 10⁻⁷, and the two-electron
  term within 6 × 10⁻⁹ of its largest value.
- The gradient against central finite differences of the energy
  (`tests/gradient.rs`, step 5 × 10⁻⁴ bohr): water with RHF in STO-3G
  and 6-31G* (1.3 × 10⁻⁷ hartree/bohr), NH₂ with UHF in STO-3G and
  cc-pVDZ (3.1 × 10⁻⁸), and H₂ stretched to 1.6 Å on the
  broken-symmetry solution, ⟨S²⟩ above 0.5 (5.2 × 10⁻⁹).
- The gradient of water in 6-31G* and of NH₂ in cc-pVDZ sums to less
  than 10⁻¹⁰, and the net torque is 3.9 × 10⁻¹⁰ and 1.2 × 10⁻¹⁰.
- The potential (`tests/potential.rs`). The tests from before the
  change pass with no change: the minimum of H₂, and the push that
  breaks the bond. With the default limits, the analytic forces of
  water differ from the finite differences by 6.2 × 10⁻⁴ kcal/mol/Å.
  With MP2, the forces are finite differences, and they agree with the
  slope of the energy with MP2.
- Velocity Verlet on water in STO-3G, from rest at a geometry 0.02 Å
  and 0.04 Å from the minimum, for 40 fs: the largest change of the
  total energy is 8.4 × 10⁻³ kcal/mol with a time step of 0.2 fs (the
  limit of the test is 0.02), and 2.1 × 10⁻³ with 0.1 fs. The kinetic
  energy reaches 1.4 kcal/mol. The change decreases as the square of
  the time step, so it is the error of the integrator and not of the
  forces.
- The time of the gradient against the time of one calculation of the
  energy (the integrals and the SCF, on one processor), release build,
  Apple M5 Pro with 18 processors
  (`cargo run --release -p mm-qm --example gradient_time`). The
  one-processor column is from a build with the number of threads set
  to 1:

  | molecule | basis | functions | energy | gradient | ratio | gradient, 1 processor | ratio |
  |---|---|---|---|---|---|---|---|
  | water | STO-3G | 7 | 0.001 s | 0.002 s | 2.6 | 0.003 s | 3.2 |
  | water | 6-31G* | 19 | 0.004 s | 0.006 s | 1.3 | 0.011 s | 2.4 |
  | ethanol | STO-3G | 21 | 0.040 s | 0.028 s | 0.70 | 0.126 s | 3.1 |
  | ethanol | 6-31G* | 57 | 0.247 s | 0.122 s | 0.50 | 0.837 s | 3.3 |
  | benzene | STO-3G | 36 | 0.247 s | 0.126 s | 0.51 | 0.823 s | 3.3 |
  | benzene | 6-31G* | 102 | 1.862 s | 0.795 s | 0.43 | 7.251 s | 3.9 |

  With 4 threads the ratio is 1.1 to 1.2 for ethanol and benzene. For
  benzene in 6-31G* with 12 atoms, the forces by finite differences
  took 73 calculations of the energy.
- The commits passed `cargo fmt`, clippy for the workspace with all
  features, and the tests of `mm-qm` with all features (the unit tests,
  the doc tests, and `gradient`, `potential`, `reference`, `mp2`,
  `unrestricted` and `start`). The tests of the whole workspace were not
  run locally.
- Not checked: the gradient of a converged result with f or g shells
  (the PySCF references of the gradient have at most d shells; the
  tests of the derivative terms include f and g shells), the gradient
  in WebAssembly, and a molecule larger than benzene.

## Limits that remain

- No analytic gradient of MP2, and no second derivatives.
- The gradient calculates every quartet of blocks that the Schwarz
  bound of the integrals keeps. It does not use the density to skip a
  quartet.
- The one-electron part runs on one processor: 0.14 s of the 0.80 s of
  benzene in 6-31G*. It calculates the two derivative pairs of each
  function pair for each nucleus.
- The SCF is now the main cost of a step. The "Known limits" of the
  electron clouds plan (the incremental Fock build, the stored
  integrals) are the next speed work.

## Work after the plan (2026-12-21)

- `mm minimise` minimises the energy of UFF or of Hartree–Fock with
  FIRE and writes the result. It is the first user of
  `HartreeFockPotential` outside the crate.
- The two-electron integrals of the energy are calculated on all
  processors. A measurement showed that they were 90 % of the time of an
  energy, and that one Fock build was less than 1 %, so the note above
  about the incremental Fock build is out of date. With 18 processors,
  the energy of benzene takes 0.033 s in STO-3G (0.243 s before) and
  0.37 s in 6-31G* (1.83 s before). The gradient is again the main cost
  of a step: 0.12 s and 0.76 s. `mm minimise` of benzene in STO-3G takes
  9.5 s for 57 steps (22.8 s before).
- `tests/minimum.rs` compares the minima with PySCF and geomeTRIC, and
  with PyQInt (`docs/validation.md`).
- Limits that remain: FIRE needs 40 to 100 steps for a small molecule,
  and a quasi-Newton method would need fewer. The finite differences of
  MP2 start one set of integral threads for each moved nucleus. The
  WebAssembly module and the demo page do not have the minimisation.
