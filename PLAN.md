# Plan: open work

This file has the active plan and the list of open work. The active
plan is "Statistics for side reactions".

The other documents:

- `CLAUDE.md`: the hard rules and the coding standards.
- `docs/development.md`: the model that every crate builds on, the
  dependencies of the crates, the pattern of the comparisons with RDKit,
  the surfaces of a feature, and the definition of done. Read it before
  any large piece of work.
- `docs/plans/README.md`: the done plans, by subject. Their decision
  records explain why the code is shaped as it is.
- `docs/reactions.md`: the design of `mm-rxn` and its decisions.
- `docs/validation.md`: each comparison with RDKit, other programs and
  published tables, with its date, commit and result.
- `docs/extended-stereo.md`: notes for a plan on allenes, atropisomers
  and coordination geometries.

## How to use this file

- Each subject below needs its own plan before work starts. The notes
  record what is already known.
- Write an active plan in this file, above "Open work". When the plan is
  done, move it to `docs/plans/` with the heading "Done plan", add it to
  `docs/plans/README.md`, and put each item that it leaves open in the
  list below.
- Remove an item from the list when the work is done. The done plans
  keep their own lists of limits as a record of their time. This list is
  the current one.

## Active plan: statistics for side reactions (`mm-predict`)

Status: written on 2026-12-25. The user approved it on 2026-12-25. Steps
1 to 11 are done (2026-12-25). Gate D failed two times, and the user
approved the rest of the plan. `docs/validation.md` has each result.

Goal: each prediction states a probability, and each competition states
the probability of a product that no rule lists. The values come from
counts on patent reactions, not from new chemistry constants. The public
API stays `predict(&Flask, &RuleSet, PredictOptions)`.

### The model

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

### Known limits (write them in `lib.rs` and in the done plan)

- A patent records one product, and only reactions that worked. The
  probability is that of the recorded product of a patent. It is not a
  yield, and it is too high for a flask that a chemist would not run.
- A fit changes only the weights of the listed outcomes. It adds no
  outcome.
- The generator rules (redox, precipitation, acid-base, combustion) and
  the proton transfers get no fitted value.

### Rules for the executor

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

### Definitions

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

### Phase 1: data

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

### Phase 2: the fitted rate of each rule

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

### Phase 3: the probability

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

### Phase 4: routes, surfaces and documents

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

### Decisions and changes to the plan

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

### Done when

- `uspto_fit.tsv`, `uspto_fit.txt` and `uspto_heldout_calibration.txt`
  are in git, and the tests that compare them with `named.rs` pass.
- `docs/validation.md` has the counts of steps 2 and 3, the four sums of
  step 5, the held-out counts before and after step 8, the calibration
  bins of step 10 and the table of step 12.
- Each gate that failed is recorded with its numbers, and no value that
  failed a gate is in `named.rs`.

## Open work

### Molecule model and text formats (`mm-core`, `mm-parse`)

- Hypervalent halogens. `Element::normal_valences` gives each halogen
  the valence 1 only. `Transform` uses the same table as a limit, so it
  refuses a neutral iodine with five bonds (the periodate row in
  `crates/standardise/tests/rdkit.rs`). The fix is a second table,
  `Element::allowed_valences` (1, 3, 5 and 7 for chlorine, bromine and
  iodine), used only for the limit. The inference of hydrogens does not
  change. This is one small commit and needs no plan
  (`docs/plans/wildcard-atoms.md`, "Hypervalent halogens").
- Stereo other than tetrahedral centres and double bonds: allenes,
  atropisomers and coordination geometries. `docs/extended-stereo.md`
  has the notes and the order of work.
- Whether a wildcard can be a stereocentre. The SMILES reader keeps `@`
  on a wildcard with four neighbours. RDKit removes it.
- Whether a wildcard in an aromatic ring (`c1cc*cc1`) is needed. RDKit
  reads it, and writes `*1ccccc1` for it. mini-mol gives
  `ErrorKind::AromaticWildcard`.
- The name of `CheckedMolecule` is an open question.

### Fragments (`mm-fragment`)

- BRICS has a build direction (`BRICSBuild` in RDKit). It is not done.

### Reactions (`mm-rxn`)

The section "Open items" of `docs/reactions.md` has the same items.

- The canonical form of a species makes a plain explicit hydrogen
  implicit, so `to_canonical_smiles` does not write the atom map of such
  a hydrogen.
- The order of `Outcomes` follows the order of the matcher, which is
  not specified.
- A product template can make an aromatic ring only from bonds written
  with `:` or between lowercase atoms. No test makes a new aromatic
  ring.
- `Transform::reversed` fails for a transform whose reactant side has a
  removed atom that does not state one element (`[F,Cl,Br]`).
- The route search is a depth-first search with iterative deepening. A
  best-first search and a policy that orders the transforms are later
  work.
- A large `ReactionLibrary` needs a screen before the exhaustive
  search. Measure on a real set before a design is chosen.
- CXSMILES fragment groups, canonical numbering of atom maps, and RXN
  and RDF files are not done.

### Reaction prediction (`mm-predict`)

The rule for a change to the rules: it must raise the right claims of
`uspto_heldout.tsv` and must not lower its precision.
`docs/validation.md` lists the changes that failed this rule.

- An amine hydrochloride written as one entry (`Cl.NO`) gives free HCl
  to the HX rules. A fix needs a model of the salt in the whole flask.
- 24 rows of the first file are amide couplings with no recorded
  coupling agent. They give no claim, and this is intended.
- The N-alkylation of a pyrazole, an imidazole or a triazole has two
  nitrogens that can react. A rule needs a way to choose between them.
- The cleavage of a tert-butyl ester and the aminolysis of an activated
  ester each lowered the held-out precision. The cause is not known,
  because the rows of the held-out file are not read.
- Many wrong claims are records of more than one step, such as an amide
  that then closes a ring. No single-step rule can make them right.
- `crates/predict/tests/data/uspto_coverage.py` groups the reactions
  that no rule covers. Run it to choose the next rules.
- The weights of the terms of the score are not fitted. A constant for
  each rule needs rate data for the reference reactions.
- No rule proposes a protecting group. A step with a competing site is
  only costly.
- Stereoselectivity (facial selectivity, E against Z) is not predicted.

### Inorganic reactions and the course of a flask (`mm-predict`)

The sections "Known limits" of `docs/plans/inorganic-reactions.md` and
`docs/plans/course-of-a-flask.md` have the reasons.

- Concentrations: an excess of a base that dissolves an amphoteric
  hydroxide, concentrated acids, the Nernst equation. A volume, and the
  temperature dependence of a rate.
- Kinetics instead of rounds. A slow outcome in a competition gets its
  full share before the next round starts.
- A reagent is not used up, so a stoichiometric reagent such as NaBH₄
  is never the limiting reagent. A template reaction is not balanced,
  so a course with one does not conserve each element.
- A fast equilibrium (a proton transfer, an imine formation) does not
  run in a course. An amine and a carboxylic acid give no salt in a
  course.
- A limiting acid with a carbonate gives carbon dioxide from half of
  the carbonate. The true product is the hydrogen carbonate.
- A metal in the flask stops the precipitation rule. A weak acid or a
  base in the flask also stops it.
- Water is a molecule with an amount, not a solvent. A flask with no
  water still has its reactions in water.
- An acid with a pKa of 5 or more, an acid with a charge, and a base
  that is not a salt, as balanced equations. The proton-transfer rules
  give these now. The hydronium ion (`[OH3+]`) as the written form of an
  acid.
- A metal and a halogen, sulfur or nitrogen. The peroxides and
  superoxides of the metals of groups 1 and 2. Fluorine does not
  displace a halide.
- A combustion has no product for a halogen, so a fuel with a halogen
  gives no prediction.
- Complex ions, electrolysis and thermal decomposition.
- Rows that the data tables lack: Zn(OH)₂, the hydrates, Ag₂O, an oxide
  for Li, K, Ca, Ba, Fe and Sn, and the solubility of some sulfates
  (CaCO₃ + H₂SO₄ gives only a proton transfer).

### Reactivity perception (`mm-react`)

- The pKa of a protonated dialkyl sulfide is −6.8, from the abstract of
  Bonvicini, Levi, Lucchini and Scorrano (*J. Chem. Soc., Perkin
  Trans. 2* 1972, 2267; doi:10.1039/P29720002267): pK(BH+) −6.7 to −6.9
  for alkyl methyl sulfides, by the method of Bunnett and Olsen. Reich
  gives −5.4, which is −H0 at half protonation, not a pKa. The full text
  was not read.
- Protonated dimethyl ether is −3.8 (Evans, Reich). Perdoncin and
  Scorrano (*J. Am. Chem. Soc.* 1977, **99**, 6983) give −2.48 by the
  method that gives the sulfide its value. The table therefore mixes two
  methods. The order of the two bases does not change.
- The IUPAC Digitized pKa Dataset has the licence CC BY-NC 4.0. It is
  not in the tests, because mini-mol has the licence Apache-2.0.
- The scores have no inductive effect on a π system, and poor values for
  Michael acceptors (validation error 6.2) and aromatic cations. The
  rules for amines, pyridines and phosphorus do not cover anilines, which
  score about 4 units too low.
- `anti_hydrogen` does not know rings that cannot flip, or norbornane.
- `ring_closures` treats the imide oxygens of an N-hydroxysuccinimide
  ester as amide oxygens, and lists their closures onto the activated
  carbon. An aromatic carbon of an aryl ester closes a ring onto its own
  acyl carbon through the ester oxygen.
- The values of tetrazole (4.84), pyrazole (2.61), thiazole (2.6) and
  1,2,4-triazole (2.5) come from OPERA and are not yet checked against a
  primary source: the papers are behind paywalls. The papers to check
  are Ostrovskii et al., Chem. Heterocycl. Compd. 1981, 17, 412
  (tetrazole), Forlani et al., J. Chem. Soc., Perkin Trans. 2 1979, 163
  (thiazole), and the azole basicity papers of Catalán and Elguero. An
  N-acyl sulfonamide gets the value of a sulfonamide. The `bulky` rule
  counts ring carbons.
- `is_meso` is true for every molecule with stated stereo that is
  identical to its mirror image. cis- and trans-1,4-dimethylcyclohexane
  are therefore meso. RDKit agrees, but many textbooks do not call these
  molecules meso.
- A Grignard reagent other than the methyl, ethyl and phenyl rows gets
  the roles of an organometallic carbon, not a name. PCl3, PCl5 and the
  Appel and Swern reagents have no row.
- Oxazole, isoxazole and 1,2,3-triazole are not bases. OPERA has no
  value for oxazole, and its value for isoxazole is doubtful. A carbanion
  other than an acetylide or cyanide gets the alkane value, 50.

### Fingerprints and similarity (`mm-fingerprint`, `mm-similarity`)

- Decision D12 of the plan is not confirmed. A generator uses the
  molecule as the caller gives it, and does not rewrite it as RDKit's
  sanitisation does (pentavalent nitro, perchlorate). Call
  `mm_standardise::cleanup` first to get the bits of RDKit for such
  input.
- The aromaticity model of mini-mol differs from RDKit for azulenes,
  porphyrins, flavins, borazine and arsole. 59 of 9,996 PubChem
  compounds (0.59%) have a different ECFP4 bit. This is below 1%, so no
  second perception was added. If this changes, add RDKit's model as an
  option of `Prepared` only.
- 101 of the 9,996 PubChem compounds (1.0%) differ because RDKit's
  Molfile reader keeps a hydrogen atom that defines the stereo of an
  imine, or that is on an oxonium. `mm-parse` makes it an implicit
  hydrogen.
- Chirality bits follow the true CIP labels, not RDKit's legacy labels
  (decision D5 of the plan).
- A click on a Morgan bit in the "similarity" tab of the demo was not
  tested in a browser.
- With no first pick, `max_min` picks item 0 first. RDKit picks a
  random item.

### Quantum mechanics (`mm-qm`)

The done plans in `docs/plans/` have the measurements.

- No analytic gradient of MP2, and no second derivatives. The finite
  differences of MP2 start one set of integral threads for each moved
  nucleus.
- No ROHF and no broken-symmetry singlet. A singlet biradical gets the
  restricted method. The SCF can find an excited state if no candidate
  start leads to the ground state.
- The gradient is the main cost of a minimisation step. It does not use
  the density to skip a quartet of blocks, and its one-electron part
  runs on one processor.
- FIRE needs 40 to 100 steps for a small molecule. A quasi-Newton method
  would need fewer.
- All two-electron integrals are stored: about N⁴/8 numbers for N
  functions. 100 functions need about 100 MB.
- A shell that uses only some of the primitives of a general
  contraction is a separate block, so its primitive integrals are
  calculated again. A spherical basis set costs the time and memory of
  its Cartesian form.
- `density_at` costs N² for each point. An evaluation from the occupied
  orbitals costs less.
- The WebAssembly module and the demo page do not have the minimisation
  with Hartree–Fock.

### Gaps with no notes

From a comparison with RDKit in December 2026. None of these has a
plan:

- Conformer generation by distance geometry (ETKDG), and MMFF94.
- Stereoisomer enumeration. `CheckedMolecule::possible_stereo` gives
  the atoms and bonds to enumerate.
- Radicals and dative bonds in `mm-core`.
- Maximum common substructure.
- SMARTS writing.
- Pharmacophore features and shape overlay.
- InChI.
- Python bindings, and a fuller JavaScript API over the crates.
- Serialisation.
- Parallel bulk operations.
