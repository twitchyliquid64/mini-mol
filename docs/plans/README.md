# Done plans

Each file here is a plan that is done. A done plan records the state at
the time the work ended. Its decision records explain why the code is
shaped as it is. Read the relevant plan before you change that code.

A done plan does not change after it closes. The current list of open
work is in `PLAN.md`, which collects the items that each plan left
open. `docs/validation.md` has the numbers of each comparison with a
reference.

## Molecule model and fragments

- `wildcard-atoms.md`: wildcard atoms and attachment
  points in `mm-core`, `mm-parse`, `mm-query` and `mm-draw`, and the
  crate `mm-fragment` (Murcko scaffolds, the replacement of a core or
  of its side chains, RECAP, BRICS and R-group decomposition).

## Reactions (`mm-rxn`)

- `../reactions.md`: the `Reaction`, `ReactionQuery` and
  `Transform` types, reaction SMILES, search in reactions, the
  application of a transform, and the search for a synthesis route. The
  file is also the design note of `mm-rxn`, so it is not in this
  directory.

## Reaction prediction (`mm-predict`)

Read these in order. Each plan changes parts of the one before it.

- `reaction-prediction.md`: the rules, the score and its
  scale, the named reactions, and the validation on the USPTO sample.
- `inorganic-reactions.md`: the generator rules, the ionic
  view of a molecule, the sources of the potentials and the solubility
  products, and the acid-base rules.
- `course-of-a-flask.md`: the competitions, the terms of a
  reaction in water and of the driving force, the free ions, and the
  rounds of a course with amounts.
- `precision-first-prediction.md`: the claim policy
  (`Predicted::claim`, `Share::AMBIGUOUS`), the held-out USPTO file and
  its rule for changes, the split of the score into one file for each
  mechanism, `Kinetics`, and the rules that step 11 added.
- `side-reaction-statistics.md`: the rate of a rule that is fitted to
  patent reactions, the probability of a prediction and of an unlisted
  product, and the calibration gate that failed.
- `more-reaction-rules.md`: three wider rules and nine new rules, the
  rules that failed the gate, and the test file `uspto_test.tsv` that
  is measured only at the end of a plan.

## Quantum mechanics (`mm-qm`)

- `qm-electron-clouds.md`: the electron density and the
  orbitals on a lattice, the surfaces in the demo page, spherical
  functions, and unrestricted Hartree–Fock.
- `qm-mp2.md`: the MP2 correlation energy and faster
  integrals.
- `qm-gradients.md`: analytic gradients for Hartree–Fock,
  and `mm minimise`.

## Plans that are only in git history

- Substructure search and the 3D work: `git show 2761c9c:PLAN.md`.
  This explains `Conformer`, `AllAtom` and `Target`.
- The cheminformatics layer (canonical ranking and canonical SMILES,
  descriptors, Molfile/SDF/XYZ, standardisation and tautomers):
  `git show 87c87b7:PLAN.md`.
- Reactivity perception (`mm-react`), with its decisions, the changes
  to the plan, and the reference data of the three reviews:
  `git show 9c85817:PLAN.md`.
- Fingerprints and similarity (`mm-fingerprint`, `mm-similarity`),
  with its decisions (aromaticity, legacy chirality, the random source
  of the extra bits, sanitisation), the facts from the RDKit source and
  what was checked: `git show 89c6929:PLAN.md`.
