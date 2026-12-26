# Done plan: statistics for side reactions (`mm-predict`)

Status: written and approved on 2026-12-25. All 16 steps are done
(2026-12-25). The calibration gate (gate D) failed two times, and the user
approved the rest of the plan. `docs/validation.md` has each result.

Goal: each prediction states a probability, and each competition states
the probability of a product that no rule lists. The values come from
counts on patent reactions, not from new chemistry constants. The public
API stays `predict(&Flask, &RuleSet, PredictOptions)`.

## The model

- `P(product) = P(listed) × P(product | listed)`.
- `P(product | listed)` is the share. The share formula is a multinomial
  logit model, so one constant for each rule (the fitted rate, in log₁₀
  units) can be fitted by maximum likelihood. The terms inside a rule do
  not change.
- `P(listed)` is the fraction of the flasks of a rule whose recorded
  product is one of the listed outcomes. `1 − P(listed)` is the
  probability of an unlisted product: a side reaction that no rule gives.
- A rule with too few rows gets no fitted rate and no `P(listed)`. No
  value is better than an uncertain one.

## Known limits (write them in `lib.rs` and in the done plan)

- A patent records one product, and only reactions that worked. The
  probability is that of the recorded product of a patent. It is not a
  yield, and it is too high for a flask that a chemist would not run.
- A fit changes only the weights of the listed outcomes. It adds no
  outcome.
- The generator rules (redox, precipitation, acid-base, combustion) and
  the proton transfers get no fitted value.

## Rules for the executor

- Read `CLAUDE.md` and `docs/development.md` first. Read
  `docs/plans/precision-first-prediction.md` for the claim policy and
  the held-out rule.
- One commit for each step, on `main`. Before each commit run
  `cargo fmt --all`, `cargo clippy --all-targets --all-features -- -D
  warnings` and `cargo test -p mm-predict`. If the CLI or the wasm output
  changes, also run `cargo test -p mm rxn` and `cargo test -p mm-wasm`.
- Never read the rows of `uspto_heldout.tsv`. Use only its counts. Fit
  only on the new file `uspto_fit.tsv`.
- Do not write a chemistry value from memory. Each new number comes from
  a run that this plan names.
- The tests with textbook values must pass with no change to their
  expected values: `cases.tsv`, `school.tsv`, `course.tsv`,
  `competition.rs`, `selectivity.rs`, `nucleophiles.rs`, `amide.rs`.
- A snapshot of USPTO counts may change. Write it with `MM_BLESS=1` and
  give the reason in the commit message.
- Record each measurement in `docs/validation.md`, with the date, under
  a new heading "Statistics for side reactions (`mm-predict`)".
- If a gate fails, do what the step says. Do not tune a value until the
  held-out file passes.

## Definitions

- **Products of a row**: `predict` with `min_share: Share::ZERO` on the
  flask of the row (molecules and recorded reagents, no conditions),
  then `Predicted::products()` (no equilibria).
- **Winners**: the products for which `has_product(recorded product)` is
  true.
- **Choice set**: the products that have the same `competition` as the
  first winner.
- **Informative row**: the winners are all of one rule, and the choice
  set has an outcome of another rule. Skip a row with winners of two
  rules, and count the skipped rows.
- **Offset** of an outcome: its score minus its fitted-rate term. The fit
  therefore gives the same values when it runs again.
- **Listed row**: the row has a winner in the competition of its first
  product, or `is_first_step` is true for its first product.

## Phase 1: data

1. **Move the shared helpers.** Move `Unselected`, `read`, `unselected`,
   `is_first_step` and `classify_all` from `tests/uspto.rs` to
   `tests/common/mod.rs`. No snapshot may change. Commit:
   `refactor(predict): share the helpers of the USPTO tests`.
2. **Count the informative rows.** New file `tests/fit.rs`. Add the
   ignored test `the_rule_pairs_of_the_informative_rows`. For a file of
   rows it prints: the rows, the rows with a winner, the informative
   rows, the skipped rows, and for each pair of rules (winner, other)
   the number of rows. Run it on `uspto_unselected.tsv`. Record the
   counts. Let `f` be informative rows divided by rows.
3. **Write the fit file.** `N` is `600 / f`, rounded up to a thousand,
   at least 4000 and at most 20000. Run `uspto_sample.py --unselected
   --seed 20261225 --count N` with `--exclude` for `uspto.tsv`,
   `uspto_unselected.tsv` and `uspto_heldout.tsv`, on
   `.scratch/uspto/1976_Sep2016_USPTOgrants_smiles.rsmi`. Write
   `tests/data/uspto_fit.tsv`. Add the command to the doc comment of the
   script. The test reads the file with `std::fs` at run time, not with
   `include_str!`. Run the test of step 2 on it and record the counts.
   **Gate A:** if the file has fewer than 200 informative rows, or fewer
   than 5 rules with 20 or more informative rows, do not do phase 2.
   Record this and go to phase 3.

## Phase 2: the fitted rate of each rule

4. **The fit function.** In `tests/fit.rs` write a pure function
   `fit(rows, sd) -> BTreeMap<&str, f64>`. A row is a list of (rule,
   offset, is a winner). A rule with fewer than 20 informative rows has
   the value 0 and is not a parameter. The function maximises
   `Σ_rows ln(Σ_winners 10^(o+δ) / Σ_all 10^(o+δ)) − Σ_rules δ² / (2·sd²)`.
   The gradient for rule `r` is
   `ln 10 · Σ_rows (q_r − p_r) − δ_r / sd²`, where `p_r` is the sum of the
   model shares of the outcomes of `r` in the row, and `q_r` is 1 if the
   winners are of `r`, else 0. Use gradient ascent: start each iteration
   with the step 1, and halve the step until the objective increases.
   Stop when each part of the gradient is below 10⁻⁶. Fail after 100000
   iterations. Unit test: two rules with equal offsets, rule A wins 90
   of 100 rows, `sd` 100: `δ_A − δ_B` is `log₁₀ 9` within 0.01.
5. **Choose `sd`.** Sort the informative rows by identifier. Fold `k` has
   the rows with index `i` where `i mod 5 = k`. For `sd` in 0.5, 1, 2
   and 4, fit on four folds and sum the log-likelihood of the fifth
   fold, with no penalty. Take the `sd` with the largest sum. If two are
   equal, take the smaller `sd`. The ignored test
   `the_fitted_rates_of_the_rules` prints the four sums, fits on all
   rows with the chosen `sd`, and with `MM_BLESS=1` writes
   `tests/data/uspto_fit.txt`: the rule, the fitted rate with two
   decimals, and the number of informative rows.
6. **Put the fitted rates in the library.** Add `fitted_rate: f64` to
   `Kinetics` (0 in `Kinetics::NONE`), the const builder
   `NamedReaction::fitted_rate`, and `Factor::FittedRate` with the label
   "fitted to patent reactions". In `predict.rs`, next to the
   `Factor::ReferenceRate` term, add the term if the value is not 0.
   Write each value of `uspto_fit.txt` in `named.rs` by hand. Add the
   test `the_fitted_rates_are_equal_to_the_fit_file`. Change the helper
   of `tests/scale.rs` so that it also subtracts the fitted rate, and
   update its module comment.
7. **Gate B: the textbook tests.** If a textbook test fails, set the
   fitted rate of the two rules that the test compares to 0, give them
   as fixed to `fit`, fit again and repeat step 6. List each such rule
   in "Decisions".
8. **Gate C: the held-out file.** Run
   `the_precision_on_the_held_out_sample_does_not_change`. The baseline
   is right 1036, first step 36, wrong 309, precision 0.776. The change
   passes if right plus first step is higher and the precision is not
   lower. If it fails, repeat steps 5 to 8 once with the next smaller
   `sd`. If that fails too, set all fitted rates to 0, keep the code and
   the fit file, record the two results under the failed changes in
   `docs/validation.md`, and go to phase 3. Commit:
   `feat(predict): fit a rate for each rule to patent reactions`.

## Phase 3: the probability

9. **Count the listed rows.** Ignored test
   `the_listed_fraction_of_the_rules` on `uspto_fit.tsv`. For each row
   with a first product, the rule is the rule of the first product.
   `n` is the number of rows of the rule and `k` the number of listed
   rows. `p0` is `Σk / Σn`. For a rule with `n ≥ 20`,
   `listed = (k + 10·p0) / (n + 10)`. Other rules have no value. With
   `MM_BLESS=1`, append to `uspto_fit.txt` a second block: `p0`, then
   the rule, `listed` with two decimals, `k` and `n`.
10. **Gate D: calibration on the held-out file.** For each held-out row
    with a first product whose rule has a value, `p = listed × share`.
    The row is right if the first product has the recorded product or is
    a first step. Group the rows into 5 bins of `p` with equal width.
    The test `the_probability_is_calibrated_on_the_held_out_sample`
    writes the snapshot `uspto_heldout_calibration.txt`: for each bin the
    number of rows, the mean of `p` and the fraction of right rows. The
    gate passes if, in each bin with 30 or more rows, the two values
    differ by at most 0.10. If it fails, commit the test and the
    snapshot, record the result, stop, and ask the user. Do not do
    phase 4.
11. **The type and the API.** New file `src/probability.rs` with the
    newtype `Probability`, written like `Share`. Add the const builder
    `NamedReaction::listed(f64)`, and `Rule::listed() ->
    Option<Probability>`. Write the values of `uspto_fit.txt` in
    `named.rs`, and extend the test of step 6 to check them. Add
    `Competition::listed: Option<Probability>`: the value of the rule of
    the first product of the competition. Add
    `Predicted::probability(&self, &Prediction) -> Option<Probability>`:
    `listed × share`, or `None` for an equilibrium or a competition with
    no value. Add `Competition::unlisted()`: `1 − listed`. Each new
    public item has a doc comment with an example. `Predicted::claim`
    does not change. Commit: `feat(predict): the probability of a
    prediction and of an unlisted product`.
12. **A table for the claim policy.** In
    `the_tradeoff_of_precision_and_claims`, add the policies "claim only
    if the probability is at least 0.7, 0.8, 0.9". Run it and put the
    table in `docs/validation.md`. The user decides later whether
    `claim` uses the probability.

## Phase 4: routes, surfaces and documents

13. **The cost of a step.** `PredictedCost` uses
    `1 − ln(listed × share)`. For a rule with no value it uses `p0`, as
    the public constant `Probability::MEAN_LISTED`, so that a rule with
    no value is not cheaper than a rule with one. Update the doc comment
    and `tests/cost.rs`. Run `cargo test -p mm-rxn route` and
    `cargo test -p mm rxn`.
14. **CLI.** `mm rxn predict` prints the probability of each prediction
    that has one, and for each competition with a value the line of the
    unlisted product. Update the `long_about` and the tests.
15. **wasm and the demo page.** Add `probability` to each prediction and
    `unlisted` to each competition in the JSON, in `mini-mol.d.ts` and
    in the demo page. Run `cargo test -p mm-wasm`, build with
    `crates/wasm/build.sh`, and check the page in a browser.
16. **Documents.** In `lib.rs`, extend "The score" with the fitted rate,
    the probability and the known limits above. Move this plan to
    `docs/plans/side-reaction-statistics.md` as a done plan with
    "Progress", "Decisions and changes to the plan" and "What was
    checked". Add it to `docs/plans/README.md`. In `PLAN.md`, change the
    item "The weights of the terms of the score are not fitted" to state
    what is fitted now, and add each item that this plan leaves open.

## Done when

- `uspto_fit.tsv`, `uspto_fit.txt` and `uspto_heldout_calibration.txt`
  are in git, and the tests that compare them with `named.rs` pass.
- `docs/validation.md` has the counts of steps 2 and 3, the four sums of
  step 5, the held-out counts before and after step 8, the calibration
  bins of step 10 and the table of step 12.
- Each gate that failed is recorded with its numbers, and no value that
  failed a gate is in `named.rs`.

## Progress

All 16 steps are done. The held-out counts use the corrected definition of
a first step.

| `uspto_heldout.tsv` | right (with first steps) | wrong | precision |
|---|---|---|---|
| before | 1059 | 322 | 0.767 |
| with the fitted rates | 1076 | 313 | 0.775 |

Gates A, B and C passed. Gate D failed.

## Decisions and changes to the plan

- Step 1: `Claim` and `classify` also moved, because `classify_all` needs
  them. The new helper `map_rows` divides the rows among the threads.
- Steps 4 and 5 are one commit. The fit tests the slope at the new point
  of a step, not the value of the objective. The objective is concave, so
  this shows that it increases, and it has no rounding error near the
  maximum.
- Step 5: the evidence comes from the standard rules with each fitted
  rate set to 0. To subtract the term is not sufficient: if two rules
  give one reaction, `predict` keeps the higher score, so the fitted
  rates changed the choice sets of the next fit.
- Step 7: nine rules have the fitted rate 0 because of a textbook test.
  SN2 substitution and E2 elimination: `cases.tsv`, `selectivity.rs`,
  `course.tsv`. Amine alkylation: `nucleophiles.rs`. Carbonyl reduction
  and ester reduction: `cases.tsv`. N-acylation, O-acylation, amide
  coupling and reductive amination: `inorganic.rs`, which is not in the
  list of the plan. It requires that each template outcome is slower than
  a reaction of ions in water.
- Step 8: gate C passed with the first fit that passed gate B.
- Step 10: gate D failed. `is_first_step` counts a lower outcome of the
  same flask as a first step. The user approved the correction, and the gate
  was measured again. It failed again, in the bin from 0.2 to 0.4 only:
  the difference is 0.111 with 37 rows, and the limit is 0.10. The gate
  stays failed. The user accepted the result on 2026-12-25 and approved
  the rest of the plan. The documents state that a probability below 0.4
  is about 0.1 too high.
- Step 11: `Probability` has no `FromStr`, because no option reads one.
  It has `complement` and `of_share`.
- Step 12: the table is a separate test,
  `the_tradeoff_of_the_probability_and_claims`. It measures the held-out
  file once, and the other tradeoff test measures it five times.
- Step 13: `PredictedCost::probability` replaces `PredictedCost::share`. A
  step that no named reaction makes has the mean listed probability also,
  so that it does not become cheaper than a known step.
- The rule "no value that failed a gate is in `named.rs`" is not kept for
  gate D: the user approved the listed probabilities after it failed.

## What was checked

- The fit gives the same file when it runs again with the fitted rates in
  the library.
- The calibration test uses the public `Predicted::probability`, and it
  gives the same numbers as the first version, which read the fit file.
- The textbook tests pass with no change to their expected values.
- The demo page in Chrome: a flask with probabilities, a flask with two
  competitions and no probability, and a flask with no prediction. The
  page had no script error.
- The rows of `uspto_heldout.tsv` were not read. The cause of the failure
  of gate D was found on `uspto_fit.tsv`.
