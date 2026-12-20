# Done plan: MP2 and faster integrals (`mm-qm`)

The user asked for this on 2026-12-15, after step 9 of the electron
clouds plan (`docs/plans/qm-electron-clouds.md`). The work did MP2
first, then the speed.

## Goal

1. **MP2.** The correlation energy of second-order Møller–Plesset
   perturbation theory, for the restricted and the unrestricted
   method, with all electrons or with a frozen core. The result also
   gives the same-spin and opposite-spin parts, so that a caller can
   calculate SCS-MP2. The CLI and the demo offer MP2.
2. **Speed.** Less time for the two-electron integrals of the basis
   sets with general contractions (cc-pVDZ, cc-pVTZ, def2-TZVP), and
   for the eigenvalues of large matrices. The results must not change.

## MP2 design

- `Repulsion::in_orbitals` returns the integrals `(pq|rs)` for four
  sets of orbitals (`OrbitalIntegrals`). `StoredRepulsion` transforms
  its stored integrals one orbital of the first set at a time, so the
  extra memory is about N³/2 numbers. The cost is about o·N⁴ for o
  occupied orbitals.
- `HartreeFock::mp2(core)` calculates the two-electron integrals again,
  because the result of the SCF does not keep them. `mp2_with` takes
  integrals that the caller has.
- `Core::Frozen` freezes the orbitals of the noble-gas core of each
  atom: 1 for Li to Ne, 5 for Na to Ar, 9 for K to Kr. The number is
  at most the number of beta electrons.
- References: PySCF 2.15.0 `mp.MP2` on the restricted molecules of
  `hf_reference.txt` and the open-shell molecules of
  `uhf_reference.py`, with `frozen=None` and with the frozen core.
- `hartree_fock_with_repulsion` takes two-electron integrals that the
  caller keeps, so that the CLI and the wasm module calculate them once
  for the SCF and MP2.
- The wasm module takes the MP2 setting as a code: 0 for none, 1 for
  the frozen core, 2 for all electrons. `Calculation::start` takes an
  `Options` struct.

## What was checked for MP2

- Against PySCF 2.15.0 (`tests/mp2.rs`): the correlation energy and its
  same-spin and opposite-spin parts agree within 10⁻⁷ hartree for 34
  molecules (23 closed-shell, 11 open-shell) in STO-3G and 6-31G*, and
  14 of them in cc-pVDZ, with all electrons and with the frozen core.
- The wrapper `mini-mol.js` in Node, release module, with the frozen
  core. The time of Hartree–Fock alone, then with MP2:

  | molecule | basis | functions | HF | HF and MP2 |
  |---|---|---|---|---|
  | water | cc-pVTZ | 58 | 4.31 s | 4.33 s |
  | benzene | STO-3G | 36 | 1.58 s | 1.55 s |
  | ethene | def2-TZVP | 86 | 15.4 s | 16.2 s |
  | acetic acid | 6-31G* | 68 | 6.42 s | 7.52 s |
  | O₂ triplet | cc-pVDZ | 28 | 0.64 s | 0.64 s |

  The integrals take most of the time, so MP2 adds little.
- The demo page in headless Chromium: triplet O₂ with MP2 (frozen
  core) shows the MP2 row. The page has no errors.

## Speed design

A profile of formaldehyde in cc-pVTZ showed the parts of the time. The
changes below each removed the largest part.

- **Integrals over whole shells** (`quartets.rs`). The table of Hermite
  Coulomb integrals of a quartet of primitives does not depend on the
  powers of x, y and z. It is now calculated once for each quartet of
  primitives and used for every function of the four shells. Before, it
  was calculated again for each quartet of functions: 81 times for a
  quartet of p shells.
- **Blocks for general contractions.** Shells of one atom with the same
  angular momentum and the same exponents are one `Block` with several
  contractions. Their primitive integrals are calculated once. In
  cc-pVTZ, the two contracted s shells of carbon share 10 primitives.
  Shells that use only some of the primitives (the parser drops a
  coefficient of zero) stay separate blocks.
- **The two-step McMurchie–Davidson contraction.** For each pair of
  components of the second pair, the sum over its Hermite terms comes
  first, for every Hermite order of the first pair. Then each pair of
  components of the first pair takes the sum over its own terms. The
  index of a sum of two orders in the Coulomb table is the sum of their
  indices, so the indices are calculated once for each quartet of
  blocks.
- **The Schwarz bound for each block pair**, not for each function pair.
  It skips fewer integrals, so the results do not change.
- **The Fock build as vector operations.** For fixed functions a, b
  and c, the stored integrals over the fourth function are consecutive.
  The six terms of each integral (two Coulomb, four exchange) become
  dot products and sums of scaled rows. The old loop made 16 updates for
  each integral.
- **Householder and QL for the eigenvalues** (`matrix.rs`), in place of
  Jacobi. The method is that of EISPACK `tred2` and `tql2`.
- `the_integrals_of_whole_shells_equal_the_integrals_of_each_function`
  compares the new integrals with the old integral of each function
  quartet (kept for the test), in cc-pVTZ and def2-TZVP. The energies of
  the CLI did not change in the six decimal places that it prints.

## What was checked for the speed

- The CPU time of `mm shape --hartree-fock` in a release build, before
  and after. The energies are equal to 6 decimal places:

  | molecule | basis | before | after |
  |---|---|---|---|
  | water | cc-pVTZ | 3.52 s | 0.15 s |
  | formaldehyde | cc-pVTZ | 26.1 s | 0.83 s |
  | ethene | def2-TZVP | 12.3 s | 0.59 s |
  | ethene | cc-pVDZ | 1.90 s | 0.14 s |
  | methanethiol | 6-31G* | 1.13 s | 0.13 s |
  | HCl | cc-pVTZ | 8.65 s | 0.14 s |

  In STO-3G, alanine takes 0.27 s, phenylalanine 2.4 s, and the
  nucleotides A and DT 13 s.
- The wrapper `mini-mol.js` in Node, with the release module. The SCF
  time against the table of step 8: water in cc-pVTZ 0.19 s (4.76 s),
  ethene in cc-pVDZ 0.17 s (2.80 s), ethene in def2-TZVP 0.76 s
  (16.1 s), formaldehyde in cc-pVTZ 1.16 s (33.2 s), benzene in STO-3G
  0.33 s (1.48 s).
- The reference tests now have all 23 molecules in cc-pVDZ, 21 in
  def2-TZVP and 17 in cc-pVTZ (before: 10, 8 and 5), all 11 open-shell
  molecules in cc-pVDZ (before: 9) and all 34 MP2 molecules in cc-pVDZ
  (before: 14). The larger set showed that the orbital energies need a
  residual of 10⁻⁸ to agree with PySCF within 10⁻⁵, as the unrestricted
  tests found before. The tests of `reference.rs` now use it.
- A profile after the changes: in formaldehyde in cc-pVTZ, the
  iterations take about half of the time and the integrals the other
  half. The eigenvalues take less than 1%.
- A test of the eigenvalues for sizes 0, 1, 2, 6 and 40, a matrix with
  four equal eigenvalues, and a diagonal matrix.
- A later review found that the QL method looped forever for a matrix
  with a NaN, because a NaN never satisfies the convergence test. The
  method now stops after 60 iterations for one eigenvalue, and the SCF
  then stops because its energy is not finite. A test covers this case.
