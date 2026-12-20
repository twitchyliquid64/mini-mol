# Plan: precision-first reaction prediction, and a refactor of `mm-predict`

Goal: a prediction that the model states must be right most of the time. A
missed reaction is better than a claimed reaction that does not happen. The
public API stays `predict(&Flask, &RuleSet, PredictOptions)` and
`course(&Mixture, ...)`.

## Rules for the executor

- Read `CLAUDE.md` first and follow it exactly: simplified technical English
  in comments, functional Rust, Conventional Commits, commit on `main`, one
  commit per step below, no branches.
- Never run `cargo test --workspace`. Before each commit run `cargo fmt --all`,
  `cargo clippy --all-targets --all-features -- -D warnings`, and
  `cargo test -p mm-predict` (about 40 s). If a step touches `mm-react` or
  `mm-rxn`, also run `cargo test -p mm-react` or `cargo test -p mm-rxn`. If
  CLI or wasm output changes, run `cargo test -p mm rxn` and
  `cargo test -p mm-wasm`.
- Do the steps in order. Do not start a step while a test fails.
- Phase 1 and phase 3 are refactors. They must not change a prediction. The
  proof is that these stay identical: in `crates/predict/tests/uspto.rs` the
  constants `RECOGNISED` 315, `TOP_1` 573, `TOP_3` 606, the list `MISSES`, and
  `COVERAGE` (1000, 328, 205, 194, 311, 326); and all 29 rows of
  `tests/selectivity.rs` pass with `DIFFERENCES` empty. If a refactor changes
  one of these, the refactor has a bug: fix it, do not edit the constant.
- In phase 2 the constants may change. A count may go up. A count may go down
  only where a step says so; then write the reason in the commit message.
- Do not write measured chemistry values from memory. Use only values that are
  already in the repository, or stop and ask.
- The patent source file is `.scratch/uspto/1976_Sep2016_USPTOgrants_smiles.rsmi`.
  It is git-ignored. Never commit it.
- Record each result in `docs/validation.md` with the date, in the style of
  the entries that are there.

## Phase 1: refactors that make phase 2 cheaper

1. **Shared test helpers.** Create `crates/predict/tests/common/mod.rs` with
   `molecules(column)`, `canonical(input)`, `flat(molecule)` (canonical SMILES
   with no stereo), `conditions(column)`, `rows(tsv)` (lines that are not
   comments, split on tabs), and one function for the pattern "rows that
   differ by more than a tolerance must equal a listed set" that
   `selectivity.rs` and `nucleophiles.rs` both write out. Replace the private
   copies in the 11 test files that define them. Add to the library
   `Prediction::has_product(&self, product: &CheckedMolecule) -> bool`, which
   compares with no stereo, and use it in the tests.
2. **Named SMARTS fragments.** In `crates/predict/src/named.rs` add macros next
   to the existing `amine!`, `acid!`, `hydroxy!`: `leaving!(class)` for
   `[Cl,Br,I,$([OX2]S(=O)(=O)[#6]):class]` (written 4 times now) and
   `anion!(class)` for the nucleophile list of the SN2 template. Use them in
   every template that has the pattern. The expanded strings must be
   byte-identical to the current ones, because `uspto_sample.py` holds a copy.
   Add a unit test per fragment with molecules that match and molecules that
   do not match.
3. **Const builder for `NamedReaction`.** Replace the 59 struct literals with
   `NamedReaction::new(name, forward, rate)` plus `const fn` setters
   (`.retro(..)`, `.needs(..)`, `.needs_conditions(..)`, `.reference_rate(..)`,
   `.log_k(..)`, `.centres(..)`, `.reagents(..)`, `.conditions(..)`). Defaults:
   no retro, no needs, reference rate 0, no equilibrium constant, no centre
   changes. Keep the fields public and keep every comment that gives a source
   for a value. The table order must not change.

## Phase 2: precision

4. **Precision test.** Add to `tests/uspto.rs` a test on
   `tests/data/uspto_unselected.tsv`. For each row build the flask from the
   mapped molecules and the recorded reagents, with no conditions, and call
   `predict` with `PredictOptions::default()`. Classify the first prediction:
   none, right (`has_product` of the recorded product), or wrong. Pin the three
   totals and the per-rule right and wrong counts in constants, and print the
   table. Baseline measured on 2026-12-20: none 620, right 192, wrong 188; of
   the wrong, 72 are proton transfers.
5. **Held-out sample.** Add an option `--seed N` and `--count N` to
   `uspto_sample.py --unselected`. Write `tests/data/uspto_heldout.tsv` with a
   different seed and 4000 rows. The precision test reports both files. Fix
   rules by reading the wrong rows of the first file only. Never read the rows
   of the held-out file; use only its counts.
6. **First step of a longer record.** For each wrong row, predict again with
   the predicted main product added to the flask molecules. If a prediction
   now has the recorded product, count the row as "first step" and not as
   wrong. Report the three classes: right, first step, wrong.
7. **Equilibria are not products.** `course.rs` has a private
   `is_equilibrium(prediction)`. Make it a public method
   `Prediction::is_equilibrium()` that is true for a proton transfer and for
   the generator rules "neutralisation" and "acid and carbonate". Add
   `Predicted::first_product()`: the first prediction that is not an
   equilibrium. The precision test, `tests/school.rs` and the CLI summary use
   it. In `crates/mm/src/rxn.rs` and `crates/wasm/src/predict.rs` list the
   equilibria after the product-forming predictions, under their own heading.
   Do not change scores or shares.
8. **Template audit.** Fix: the SN2 nucleophile must not match the O⁻ of a
   nitro group, an N-oxide, a sulfonate, a phosphate or a carboxylate that is
   already in a zwitterion pair `[N+]~[O-]`; add `!$([O-][N+,S,P])` or the
   narrowest exclusion that the fragment tests support. Then, for each rule
   with a wrong count of 3 or more in step 4, read its wrong rows in the first
   sample, and tighten the template or its `Requirements` when the same cause
   appears in 2 or more rows. One commit per rule, each with the before and
   after counts. Update the copy in `uspto_sample.py` in the same commit.
9. **Ambiguous flasks.** Add `Predicted::is_ambiguous(threshold: Share)`:
   true if the first product-forming prediction has a share below
   `threshold`. Do not change what `predict` returns. The CLI and the wasm
   report print "ambiguous" with the first two products when the share is
   below 0.75.
10. **Measure the tradeoffs. Do not gate a rule.** The user has not decided
    whether a rule must leave `RuleSet::standard()`. This step gives the
    numbers for that decision. Write an ignored test
    `the_tradeoff_of_precision_and_claims` that prints, on the held-out file,
    the number of claims, the number of right claims ("first step" rows count
    as right) and the precision right / claims for each of these policies:
    - no policy (the result of step 8);
    - drop each rule whose own precision is below 0.6, 0.7, 0.8, 0.9 (rules
      with fewer than 10 claims stay), and list the rules that each
      threshold drops;
    - count an ambiguous flask as no claim, for the share thresholds 0.6,
      0.75, 0.9;
    - each pair of a rule threshold and a share threshold.
    Also print the same table for "straightforward synthesis": the
    subset of rows with one or two flask molecules and a product of at most
    40 heavy atoms, because this is the case that must work first. Copy the
    printed table into `docs/validation.md`. Then stop and show the table to
    the user. No rule leaves the standard set in this plan.
11. **Coverage, last.** Write a script next to `uspto_sample.py` that gives each
    row of the first unselected sample that no rule covers a signature of its
    changed bonds from the atom maps of the source file, and prints the 30
    largest classes with 3 example rows each. Stop here and show the list to
    the user. Do not add rules in this plan.

## Phase 3: the remaining refactors

12. **Perception into `mm-react`.** Move the facts that `score.rs` computes
    from the molecule onto the `mm-react` types, with tests there: the number
    of β branches (`Saturated`), the ring position of a substituent relative
    to a carbon as ortho, meta or para (replaces `ring_distance` and the
    geometry in `ring_nitrogen_term` and `ortho_term`), the rank of a halide
    (`LeavingGroupKind`), and the number of substituents of a π carbon.
    `score.rs` keeps only the numbers.
13. **Split `score.rs` by mechanism.** Make `crates/predict/src/score/` with
    `mod.rs` (the types `Term`, `Factor`, `Score`, and the dispatch),
    `substitution.rs`, `elimination.rs`, `aromatic.rs`, `addition.rs`,
    `carbonyl.rs`, `radical.rs`, `inorganic.rs`. Each file has its constants
    and its term functions. The match in `terms()` calls one function per
    `RateModel` variant.
14. **One kinetics value.** Add `struct Kinetics { reference_rate: f64,
    log_k: Option<f64> }` with a method for the activation energy of a
    `RateModel`. `NamedReaction`, `Template` and `Prediction` hold or expose it
    in place of the separate fields. Keep `Prediction::log_k` as a method so
    callers do not break.
15. **Generated template list.** Add a test-only binary or an ignored test that
    writes `tests/data/templates.tsv` (name, forward SMARTS) from
    `NAMED_REACTIONS`. `uspto_sample.py` reads that file. Delete the `RULES`
    list of the script. Replace the test
    `the_script_has_the_forward_template_of_each_rule` with a test that the
    file is equal to the table.
16. **Equilibrium module.** Move `equilibrium_extent` and the code of
    `course::round` that computes the limits into
    `crates/predict/src/equilibrium.rs`. `round` then reads as: predict, find
    extents, apply limits, update amounts.

## Done when

- Phase 1 and 3: all pinned counts are identical and clippy is clean.
- Phase 2: `docs/validation.md` states the before and after numbers of each
  step and has the tradeoff table of step 10. The precision gate is a later
  decision of the user, made from that table.
