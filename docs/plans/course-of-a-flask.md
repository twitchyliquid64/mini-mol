# Done plan: the course of a flask (`mm-predict`)

Status: written on 2026-12-19. All 7 steps are done (2026-12-19). The
four open questions have answers: see "Answers to the open questions".
"Changes to the plan" records each gap that the work found and how it
was closed.

## Goal

The user gives several compounds, their amounts and the conditions.
`mm-predict` answers "what is in the flask at the end, and in what
amounts", and shows each reaction that leads there with its share.

Today `predict` gives one list of outcomes with shares that sum to 1
over the whole flask. Four faults stop it from being that answer:

- **F1. One total.** Two reactions that use no common molecule still
  divide one total. `[Zn] Cl CCC O=O --ignite` gives the combustion
  0.476 and the metal and acid 0.476. Both happen in full.
- **F2. The rule families are not calibrated.** `[Na+].[OH-] CC(=O)O
  CCBr` gives SN2 0.903 (score +2.10), E2 0.090 and no neutralisation
  (score 0). The neutralisation is the fastest reaction of the flask.
- **F3. The inorganic terms do not rank.** Each favourable ionic
  reaction has a term near 0. Zinc with Cu²⁺ and Ag⁺ gives 0.500 and
  0.500.
- **F4. One step, no amounts.** A product does not react again. There
  is no limiting reagent.

## Read first

- `PLAN.md`, "Read this before any large piece of work", and `CLAUDE.md`.
- `crates/predict/src/lib.rs` (the crate documentation: the score, the
  scale, the proton transfer), `predict.rs`, `rule.rs`, `score.rs`.
- The generator rules: `generate.rs`, `acid.rs`, `redox.rs`,
  `precipitate.rs`, `acid_base.rs`, `combustion.rs`.
- `docs/plans/inorganic-reactions.md`, with its section "Acids as ions
  and the acid-base rules".
- Tests: `crates/predict/tests/inorganic.rs` with
  `data/inorganic.tsv`, `school.rs`, `proton.rs`, `uspto.rs`.
- Surfaces: `crates/mm/src/rxn.rs` (`predicted`,
  `describe_predictions`, `PREDICT_ABOUT`), `crates/wasm/src/predict.rs`,
  `crates/wasm/js/mini-mol.js` and `.d.ts`, `crates/wasm/demo/index.html`.

## Rules for the agent that does this work

- One commit for each step, on `main`. Before each commit: `cargo fmt
  --all`, `cargo clippy --all-targets --all-features -- -D warnings`,
  then `cargo test -p mm-predict` (17 s, it includes the USPTO test).
  If the step changes a surface, also `cargo test -p mm rxn::`,
  `cargo test -p mm-wasm` and `cargo test -p mm-bio --doc`.
- Never run `cargo test --workspace`.
- The USPTO constants in `tests/uspto.rs` (`RECOGNISED` 315, `TOP_1`
  568, `TOP_3` 607) must not decrease. If a step lowers one, do not
  change the constant. Stop, list the rows that changed, and ask the
  user.
- Each fixed number in this plan is marked "assumption". Put it in one
  named constant with a doc comment that says it is an assumption and
  is not fitted. Do not tune a number to make a test pass. If a test of
  this plan fails with the stated number, stop and ask.
- Do not add a pKa, a potential or a solubility from memory. A new
  value needs a source that you read.
- After each step, add what you did and what differed from the plan to
  the section "Changes to the plan" of this plan in `PLAN.md`.

## Decisions

- **C1. A competition.** Two outcomes compete if they use a common
  molecule of the flask as a reactant. A competition is a set of
  outcomes joined by this relation, directly or through other outcomes
  (a connected component). A share is a fraction inside one
  competition. Two molecules of the flask are the same molecule if they
  have the same canonical SMILES.

  Rejected: a share for each molecule ("the fate of the zinc"). It is
  more exact, but one outcome then has several shares, and each surface
  needs a table for each molecule.
- **C2. The flat list stays.** `Predicted::predictions` stays one list
  in order of score, the highest first, then `Reaction::key`. Each
  prediction names its competition. So `predictions[0]` does not change
  for a flask with one competition, and the tests of the other plans
  keep their meaning.
- **C3. `min_share` applies inside a competition.**
- **C4. Ions in water react fast, and a solid reacts at its surface
  (assumption).** A generator rule for a reaction in water has one of
  two fixed terms:
  - `Factor::IonicReaction`, +8, if no reactant is a solid. The reason:
    ions in water combine at 10⁹ to 10¹¹ L/(mol·s), and the reference
    reactions of the templates are about 10 orders slower.
  - `Factor::SurfaceReaction` (new), +4, if a reactant is a solid
    (`State::of` gives `State::Solid`): a metal, or a solid salt such as
    calcium carbonate or copper(II) oxide. The reason: the area of the
    solid limits the rate. Zinc in an acid reacts in minutes, and a
    precipitate forms at once.

  Both values must be above the score of each template outcome in the
  tests. The highest today is hydroxide SN2, about +2.1.
  `Factor::NoRateModel` stays 0, also for combustion and for a metal
  with oxygen.
- **C5. The proton-transfer template keeps −10.** It is a reversible
  equilibrium, and another rule that does not go back decides the
  product. The acid-base generator rules get +8 or +4 through C4: they
  go to completion (water, a gas or a solid forms).
- **C6. Driving force ranks ionic outcomes (assumption).** The three
  terms that are now near 0 get the value `DRIVING_FORCE_WEIGHT × D`,
  with the weight 0.1. A reaction that is not favourable still has no
  outcome: the gate does not change.
  - `Factor::CellPotential`: D = ΔE° / 0.05916, for one electron.
  - `Factor::Solubility`: D = log₁₀(`INSOLUBLE_BELOW` / molar
    solubility).
  - `Factor::PkaDifference` in `acid_base.rs` only: D = pKa of the acid
    that the anion gives − pKa of the acid. The proton-transfer
    template keeps its present formula.

  The weight is small because the rate of a very favourable reaction
  depends little on its driving force. Expected: zinc with Ag⁺ and Cu²⁺
  gives about 0.83 and 0.17. Silver nitrate with chloride and iodide
  gives more AgI than AgCl.
- **C7. Amounts are for the course, not for `predict`.** `Flask` and
  `predict` do not change in the amounts step. A new owned type,
  `Mixture`, has each molecule with an `Amount` in moles. `Amount` is a
  newtype over `f64`: finite and not negative. The default amount is 1.
- **C8. One round.** A round runs `predict` on the mixture. In each
  competition, the outcomes share the material by their shares, and the
  competition runs until one reactant is used up:
  - the need of molecule i for one unit is nᵢ = Σⱼ shareⱼ × coefficientᵢⱼ;
  - the extent is ξ = minᵢ (amountᵢ / nᵢ) over the molecules with nᵢ > 0;
  - outcome j runs shareⱼ × ξ times: each reactant loses, and each
    product gains, coefficient × shareⱼ × ξ.

  The shares use all outcomes (`min_share` 0), so no material is lost.
  A reagent of the flask is not used up.
- **C9. The course.** Rounds repeat on the new mixture until no
  competition has ξ above 10⁻⁹, or after `max_rounds` (default 8). A
  molecule with an amount below 10⁻⁹ leaves the mixture. Equal
  molecules merge.
- **C10. A gas that forms leaves the flask.** A product with
  `State::Gas` is in the result, but not in the next round. A gas that
  the user gives stays for each round.
- **C11. The rules read free ions.** After round 1 the mixture has ions
  as separate molecules (`[Ag+]`, `[Cl-]`, `[H+]`). Step 5 makes each
  generator rule read them.
- **C12. No kinetics.** The course is a sequence of rounds, not an
  integration of rate equations. This is an open item.

## Steps

### Step 0. Put this plan in `PLAN.md` (done)

Done on 2026-12-19. The same commit moved the done plans to
`docs/plans/`.

### Step 1. Competitions (F1, C1 to C3)

In `crates/predict/src/predict.rs`:

- Add `pub struct Competition { pub molecules: Vec<usize> }`: the
  indices in `Flask::molecules` of the molecules that its outcomes use,
  in rising order.
- Add `pub competition: usize` to `Prediction` (an index in
  `Predicted::competitions`), and `pub competitions: Vec<Competition>`
  to `Predicted`. The competitions are in the order of their first
  prediction in `predictions`.
- In `predict`, after the duplicates are removed: find the flask
  indices of each prediction. A reactant of the reaction matches each
  flask molecule with the same canonical SMILES
  (`Species::canonical_smiles`, `mm_parse::smiles::write_canonical`).
  Join predictions with a common index (a small union-find over the
  flask indices, in a private function with unit tests). Then calculate
  the shares inside each competition, with the present formula
  (`10^(score − top)` over the sum). Then apply `min_share`.
- Check with a test that each reactant of each prediction of
  `school.tsv` and `inorganic.tsv` matches a flask molecule. If a
  template reactant does not, stop and ask.
- Update the documentation of `predict`, `Prediction::share`,
  `Predicted` and the crate (`lib.rs`, "The score"): a share is a
  fraction inside a competition.

Surfaces:

- CLI (`describe_predictions` in `crates/mm/src/rxn.rs`): if there is
  more than one competition, print a line before the predictions of
  each, such as `competition 1: [Zn] Cl`, and number the predictions
  inside it. With one competition the output does not change.
- wasm (`crates/wasm/src/predict.rs`): add `competition` (a number) to
  each prediction and `competitions` (each a list of `molecules`
  indices) to the report. Update the doc comment, `mini-mol.d.ts` and
  `mini-mol.js`.
- Demo: show a heading for each competition if there is more than one.

Tests (new file `crates/predict/tests/competition.rs`):

- `[Zn] Cl CCC O=O` with ignition: two competitions. The metal and
  acid has the share 1. The two combustions have 0.909 and 0.091.
- `[Zn] [Cu+2].[O-]S(=O)(=O)[O-] [Ag+].[O-][N+](=O)[O-]`: one
  competition (the zinc is common), and the shares sum to 1.
- A flask with one reaction: one competition, share 1.
- `CCCN CC(=O)O CC(=O)Cl`: one competition, N-acylation first
  (`proton.rs` has this flask).

Commit: `feat(predict,mm,wasm)!: give each share inside a competition`.

### Step 2. Ions in water react fast (F2, C4, C5)

- `crates/predict/src/score.rs`: `IONIC_REACTION.value` becomes 8.0.
  Add `Factor::SurfaceReaction` with the name `surface reaction`, and
  the constant `SURFACE_REACTION` with the value 4.0. Add each place
  that lists the factors: `Factor::name`, and the list of factor names
  in `crates/wasm/js/mini-mol.d.ts` if there is one.
- Add `pub(crate) fn water_term(reactants: &[&CheckedMolecule]) -> Term`
  to `generate.rs`: `SURFACE_REACTION` if `State::of` of a reactant is
  `State::Solid`, and `IONIC_REACTION` if not. Each place that uses
  `IONIC_REACTION` now calls it with the reactants of its reaction:
  `redox_terms` (give it the reactants as a new argument),
  `precipitate.rs` and `acid_base.rs`.
- Update the doc comments of the constants and of
  `Factor::IonicReaction`, the crate documentation (two places name the
  value 0), and `PREDICT_ABOUT` in `crates/mm/src/rxn.rs`. Do not
  change `docs/plans/inorganic-reactions.md`: it records the state at
  the end of that plan.
- Add to `inorganic.rs` a test that the score of each prediction of
  `school.tsv` and `cases.tsv` from a template rule is below
  `SURFACE_REACTION.value − 1`. It guards C4. The two constants are
  private, so write the numbers 4 and 8 in the test with a comment
  that names the constants.
- Add a test of the factors: zinc and hydrochloric acid, and calcium
  carbonate and hydrochloric acid, have `Factor::SurfaceReaction`.
  Silver nitrate and sodium chloride, and sodium hydroxide and
  hydrochloric acid, have `Factor::IonicReaction`.
- New tests in `competition.rs`:
  - `[Na+].[OH-] CC(=O)O CCBr`: neutralisation first, share above 0.99.
  - `ClCl [K+].[Br-] C=C`: halogen displacement first.
  - `[Zn] Cl [Na+].[OH-]`: neutralisation first, share above 0.99. The
    acid reacts with the dissolved base before it reacts with the
    metal.
- Expected changes in old tests: `tests/scale.rs` and each test that
  compares a score of a generator rule with 0. Change only the stated
  number. `proton.rs`
  `a_generator_rule_replaces_the_proton_transfer_of_an_acid_and_a_salt`
  must still pass.

Commit: `feat(predict)!: score a reaction of ions in water as fast`.

### Step 3. Driving force (F3, C6)

- `score.rs`: add `pub(crate) const DRIVING_FORCE_WEIGHT: f64 = 0.1`
  and `pub(crate) fn driving_force(d: f64) -> f64` (the weight times
  `d`). `redox_terms` uses it with `oxidant.volts() − reductant.volts()`
  over `Potential::NERNST_SLOPE`. The argument `electrons` of
  `redox_terms` is then not used: remove it, and remove
  `electrons()` in `redox.rs` if nothing else uses it.
- `precipitate.rs`: the `Factor::Solubility` term becomes
  `driving_force((INSOLUBLE_BELOW / product.molar_solubility()).log10())`.
- `acid_base.rs`: the `Factor::PkaDifference` term becomes
  `driving_force(pka − acid.pka)`.
- `equilibrium_fraction` stays for the proton-transfer template.
- Update the doc comments of the three factors in `score.rs` and the
  paragraph of the crate documentation that says "close to 0".

Tests (`competition.rs`):

- Zinc with CuSO₄ and AgNO₃: the silver outcome is first, with a share
  from 0.75 to 0.90.
- `[Ag+].[O-][N+](=O)[O-] [Na+].[Cl-] [Na+].[I-]`: the AgI outcome has
  a larger share than the AgCl outcome. (The two outcomes share the
  silver nitrate. If `precipitation` gives only one outcome for this
  flask, record that and keep the test for zinc.)
- `inorganic.tsv` must pass with no change: it checks the rule, the
  coefficients and the states of the first prediction only.

Commit: `feat(predict)!: rank ionic outcomes by their driving force`.

### Step 4. Bystanders and free ions (C11)

The course needs rules that still run when the flask has other
molecules and separate ions.

- `precipitate.rs`, `precipitation`: a molecule that is not a salt and
  not a strong acid no longer stops the rule if it is inert for it.
  A molecule is inert if it has no charge, `acid_below(molecule,
  ACID_LIMIT)` is `None`, and `mm_react::acidity` gives it no base site
  with a conjugate acid pKa above 5 (assumption: the same limit as for
  an acid). Water is one such molecule, so the test for water goes.
  Ethanol, hydrogen and propane are inert. Ammonia and acetic acid
  still stop the rule.
- `acid.rs`: `AcidHydrogens::conjugate_base` becomes
  `Option<CheckedMolecule>`. `acid_below` reads the molecule `[H+]`
  alone as an acid with the pKa 0 and no conjugate base. Each caller
  chains the option into its products (`redox.rs`
  `hydrogen_displacement`, `acid_base.rs` `salt_products`). In
  `salt_products`, an acid with no conjugate base gives the cations
  only.
- `acid_base.rs`, `acid_and_base`: a base can be the anion alone
  (`[OH-]`, `[O-]C(=O)[O-]`): remove the test `!cations.is_empty()`.
- Check, and add a row to `inorganic.tsv` for each:
  - `[Ag+] [Cl-]` gives `1 [Ag+].[Cl-] s` (precipitation).
  - `[Cu] [Ag+]` gives `1 [Cu+2] aq + 2 [Ag] s`.
  - `[Zn] [H+]` gives `1 [Zn+2] aq + 1 [H][H] g`.
  - `[H+] [OH-]` gives `1 O l` (neutralisation).
  - `ClCl [Br-]` gives `2 [Cl-] aq + 1 BrBr l`.
  - `[Ag+].[O-][N+](=O)[O-] [Na+].[Cl-] CCO` gives the precipitation.
  - `[Ag+].[O-][N+](=O)[O-] [Na+].[Cl-] N` gives no precipitation.
  If one of the first five gives nothing, find the test in the
  generator that refuses a lone ion and relax it in the same way.

Commit: `feat(predict): let the generator rules read free ions and
ignore inert molecules`.

### Step 5. Amounts and the course (F4, C7 to C10)

New file `crates/predict/src/course.rs`, exported from `lib.rs`:

- `pub struct Amount(f64)` with `Amount::new(f64) -> Option<Amount>`
  (finite, not negative), `Amount::ONE`, `value()`, and `Display`.
- `pub struct Mixture { pub contents: Vec<(CheckedMolecule, Amount)>,
  pub reagents: Vec<CheckedMolecule>, pub conditions: Conditions }`.
- `pub struct CourseOptions { pub max_rounds: usize }` with a
  `Default` of 8.
- `pub struct Round { pub predicted: Predicted, pub extents: Vec<f64> }`:
  `extents[k]` is shareₖ × ξ for `predicted.predictions[k]`.
  `predicted` is the result of `predict` with `min_share` 0.
- `pub struct Content { pub molecule: CheckedMolecule, pub amount:
  Amount, pub state: Option<State>, pub left: bool }`. `left` is `true`
  for a gas that left the flask (C10).
- `pub struct Course { pub rounds: Vec<Round>, pub contents:
  Vec<Content>, pub complete: bool }`. `complete` is `false` if the
  course stopped at `max_rounds`. The contents are in order of amount,
  the largest first, then canonical SMILES.
- `pub fn course(mixture: &Mixture, rules: &RuleSet, options:
  CourseOptions) -> Course`, as C8 to C10 state. Private functions,
  each with unit tests: `extent(amounts, needs) -> f64`, `merged`
  (equal molecules to one content), and `round`.

Details that are easy to get wrong:

- Build the `Flask` of a round from references to the molecules of the
  mixture. Map a flask index to a content by position.
- A reactant of a prediction can match two contents only if the user
  gave one molecule twice. Call `merged` on the mixture first.
- A product that equals a reactant of the same outcome (a spectator
  ion that is written on both sides) loses and gains the same amount.
  This needs no special case.
- A template reaction is not balanced (`Equation::Partial`). Use its
  coefficients as they are. Record this as a limit.
- The 10⁻⁹ limit is one constant, `NEGLIGIBLE`.

Tests (`crates/predict/tests/course.rs`, with a table
`data/course.tsv`: the molecules with amounts, the conditions, the
expected final contents with amounts, the number of rounds, the
reason). Compare amounts to 10⁻⁶. Rows:

- `1 [Na+].[OH-]`, `1 Cl`: Na⁺ 1, Cl⁻ 1, water 1. One round.
- `2 [Na+].[OH-]`, `1 OS(=O)(=O)O`: Na⁺ 2, sulfate 1, water 2.
- `1 [Na+].[OH-]`, `2 Cl`: Na⁺ 1, Cl⁻ 1, water 1, and HCl 1 is left.
- `1 [Zn]`, `3 Cl`: Zn²⁺ 1, Cl⁻ 2, HCl 1, and H₂ 1 with `left`.
- `1 [Zn]`, `1 [Cu+2].[O-]S(=O)(=O)[O-]`, `2 [Ag+].[O-][N+](=O)[O-]`:
  the end has Zn²⁺ 1, Cu²⁺ 1, Ag 2, sulfate 1, nitrate 2, and no zinc
  metal, no copper metal and no Ag⁺. The copper that forms in round 1
  reduces the silver ions that remain. More than one round.
- `1 [Ag+].[O-][N+](=O)[O-]`, `1 [Na+].[Cl-]`, `1 [Zn]`, `2 Cl`: the
  end is stable (`complete` is `true`) and each element is conserved.
- `1 CC(=O)O`, `1 [Na+].[OH-]`, `1 CCBr`: round 1 is the
  neutralisation. Record what round 2 gives. The acetate ion with
  bromoethane has an SN2 outcome today (score −1.86), so ethyl acetate
  is expected.
- A flask with no reaction: no rounds, and the contents are the input.
- A property test over all rows: for each element, the amount in the
  final contents equals the amount in the input, if each round used
  only balanced equations.

Commit: `feat(predict): follow a flask with amounts through its rounds`.

### Step 6. Surfaces of the course

- CLI: a new subcommand `mm rxn course` in `crates/mm/src/rxn.rs`. It
  takes the same arguments as `mm rxn predict`, without `--min-share`,
  and with `--max-rounds`. A molecule can have an amount before a
  colon: `2:Cl` is 2 mol of HCl, and `Cl` is 1 mol. A SMILES does not
  start with a digit, so the form is not ambiguous. Output: one block
  for each round (the predictions with an extent above `NEGLIGIBLE`,
  each with its rule, share, extent and equation text), then `at the
  end:` with one line for each content: the amount, the SMILES, the
  state, and `(left the flask)` for a gas. Add the example to the
  `long_about` and tests beside the tests of `predicted`.
- wasm: a new export `mm_course` in `crates/wasm/src/lib.rs`, with the
  code in a new file `crates/wasm/src/course.rs` that follows
  `predict.rs`. The molecules have one on each line, with the same
  `amount:SMILES` form. The JSON has `rounds` (each with `predictions`
  as `mm_predict` gives them, plus `extent`) and `contents` (`smiles`,
  `amount`, `state`, `left`, `svg`). Add the wrapper and the types to
  `mini-mol.js` and `mini-mol.d.ts`.
- Demo: in the tab of the flask, a control "follow to the end" that
  calls `mm_course` and shows the rounds and the final contents. Build
  with `crates/wasm/build.sh` and check the page in a browser. Say in
  the report whether a person or only headless Chrome looked at it.
- `README.md`: one example of `course` (the zinc, copper and silver
  flask), which runs as a doctest of `mm-bio`.
- `docs/validation.md`: the date, the commit, and the result of
  `course.tsv` and of the USPTO counts.

Commit: `feat(mm,wasm): show the course of a flask`.

### Step 7. Close the plan

Fill "What was checked" and "Known limits". Move the plan to
`docs/plans/course-of-a-flask.md` with the heading "Done plan", as the
other done plans are. Update the first paragraph and the list of done
plans of `PLAN.md`, and the items of "Open items of inorganic
reactions" that this plan closes. Push.

## Known limits

- The fixed terms of C4 and C6 are assumptions. The surface term does
  not know the form of the solid: a powder and a lump have the same
  value.
- A competition joins outcomes through other outcomes, so two outcomes
  with no common molecule can divide one total.
- A limiting acid with a carbonate gives carbon dioxide from half of
  the carbonate. The true product is the hydrogen carbonate.
- A reagent is not used up. A stoichiometric reagent such as NaBH₄ is
  therefore never the limiting reagent.
- A template reaction is not balanced, so a course with one does not
  conserve each element.
- Rounds are not kinetics: a slow outcome in a competition gets its
  full share before the next round starts.
- No concentrations, no volume, no temperature dependence of a rate.
- A fast template outcome can come before a reaction with a solid
  reactant: phenol and bromine (+6.18) are above the surface term (+4).
  The user accepted this (step 2).
- A metal atom is not inert, so a metal in the flask stops the
  precipitation rule. Zinc, silver nitrate, sodium chloride and
  hydrochloric acid give no AgCl: the zinc reduces the silver ions first.
- A fast equilibrium (a proton transfer, an imine formation) does not
  run in a course. So an amine and a carboxylic acid give no salt in a
  course, and the HCl of a flask with water stays a molecule.
- Water is not a solvent of the model: in a course, it is a molecule
  with an amount, like the others. A flask with no water still has its
  reactions in water.
- A gas that forms leaves the flask before the next round, so the
  hydrogen of a metal and an acid does not burn in an ignited flask.
- A share of 10⁻⁸ still runs: a course can end with traces (below
  10⁻⁶ mol) of side products, such as the SN2 product of hydroxide in
  the flask of acetic acid, hydroxide and bromoethane.

## Changes to the plan

- Step 1 (done). As planned. Details that the plan did not state: an
  outcome whose reactants match no molecule of the flask is a
  competition by itself (the test over `school.tsv` and `inorganic.tsv`
  finds no such outcome). A competition with no prediction left after
  `min_share` is removed, and the others are numbered again. The
  molecules of a competition are those of the predictions that remain.
  The demo has a new example with two competitions.
- Step 2 (done). The premise of C4 was wrong: the highest template
  score in the tests is not hydroxide SN2 (+2.1). Six template outcomes
  of `school.tsv` and `cases.tsv` are above `SURFACE_REACTION − 1`:
  phenol and bromine with no catalyst +6.18, the bromination of anisole
  and of acetanilide with FeBr₃ +4.18 and +4.19, methyl bromide and
  ethoxide (SN2) +3.60, and sodium borohydride with an aldehyde +3.09
  and +3.16. All are below `IONIC_REACTION − 1`. On 2026-12-19 the user
  chose to keep +8 and +4. The guard test checks the template outcomes
  against `IONIC_REACTION − 1` (+7) only. So a fast template outcome
  can come before a reaction with a solid reactant. `water_term` is in
  `score.rs`, beside `redox_terms` and the two constants, and not in
  `generate.rs`. `mini-mol.d.ts` has no list of factor names: the doc
  comment of `score` names the two new terms. The tests of the CLI and
  wasm with two competitions changed their order: zinc and hydrochloric
  acid (+4) now come before the combustion (0).
- Step 3 (done). As planned. Zinc with Ag⁺ and Cu²⁺ gives 0.857 and
  0.143 (terms +2.64 and +1.86). Silver nitrate with chloride and iodide
  gives two precipitation outcomes: AgI 0.667 (+0.62) and AgCl 0.333
  (+0.32). Changed numbers in old tests: zinc and Cu²⁺ has the score
  +5.86, tin and lead nitrate is below +4.1, AgCl is above +8.3 and PbCl₂
  below +8.05. The CLI test of zinc and hydrochloric acid has +5.29.
  `Potential::log_k` of `mm-react` is no longer used by `mm-predict`.
- Step 4 (done). A gap in the definition of an inert molecule: a metal
  atom such as `[Zn]` has no charge and is neither an acid nor a base,
  so it was inert. Precipitation then ran beside the zinc, and the flask
  of zinc, CuSO₄ and AgNO₃ gave Ag₂SO₄ (+8.01) before the zinc reduced
  the silver ions. `is_inert` (in `acid.rs`) therefore also needs a
  molecule that is not a metal. The limit for a base site is the
  constant `BASE_LIMIT`, equal to `ACID_LIMIT`. The seven flasks of the
  plan gave the planned result with no other change. The row for
  `[H+] [OH-]` is written `[OH-] [H+]`, because the reactants of the
  table are in the order of the flask and the generator gives the base
  first. Ammonia gives no prediction at all with silver nitrate and
  sodium chloride, so the row is `-`.
- Step 5 (done), with two gaps found and closed:
  - A salt in water must be its ions. Without this, the zinc, copper
    and silver flask ends with part of the CuSO₄ as one molecule and
    part as free Cu²⁺ and sulfate. `course` therefore splits each
    molecule of more than one component with `State::Aqueous` into its
    components, at the start and after each round (`dissolved`). A
    solid salt, such as calcium carbonate, stays one molecule. The
    contents at the end are therefore ions, as C11 expects.
  - A fast equilibrium (an outcome with `Factor::FastEquilibrium`: a
    proton transfer or an imine formation) does not run in a course:
    its extent is 0, and the material of its share stays. Without this,
    the HCl in excess of `1 NaOH, 2 HCl` gives its hydrogen ion to the
    water of round 1 in round 2, and no HCl is left. This follows C5:
    an equilibrium does not decide the product. The cost: an amine and
    a carboxylic acid give no salt in a course.

  Other details: `Amount` also has `FromStr` (with `InvalidAmount`) and a
  `Default` of 1 mol. `NEGLIGIBLE` is public. The rules and the limits
  are in the documentation of `course` (the module is private). Results
  of the rows: each row of the plan gives the planned contents. The
  acetic acid, hydroxide and bromoethane flask gives ethyl acetate in
  round 2, as expected. The row with zinc, silver nitrate, sodium
  chloride and hydrochloric acid gives no AgCl: the zinc metal stops
  the precipitation rule (step 4), so the zinc reduces the silver ions
  in round 1 and the acid in rounds 1 and 2. Each element is conserved.
  `course.tsv` also has a combustion row: propane with 5 mol of oxygen
  leaves 0.25 mol of oxygen, because the incomplete combustion takes
  1/11 of the share.
- Step 6 (done). `split_amount` in `mm-predict` reads `2:Cl` for the CLI
  and for wasm, so the two read amounts in one way. An amount is read
  only if the text starts with a digit or a point, so a SMILES with an
  atom class such as `[CH3:1]O` is not an amount. The CLI subcommand
  prints `no reaction`, `1 round` or `N rounds`, one block for each
  round, `at the end:`, and a note if the course stopped at
  `--max-rounds`. The wasm report lists only the predictions of a round
  with an extent above `NEGLIGIBLE`, because each prediction has its
  drawings. `mini-mol.d.ts` has the new types `FlaskCourse` and
  `Prediction`. The demo has a button "follow to the end", two course
  examples, and the "predict" button removes an amount before a SMILES.
  Only headless Chrome looked at the demo page (through the DevTools
  protocol): the two-competition example, both course examples and
  "predict" with amounts in the text render with no error in the
  console. No person looked at it. The README has a Rust example of
  `course` (a doctest of `mm-bio`), a CLI example and a JS example.
- Tests after step 6 (asked by the user for the end of the work): unit
  tests of `water_term`, `driving_force`, `redox_terms`, `Amount` and
  `split_amount`; 4 rows of free ions in `inorganic.tsv`; courses with
  a reagent, with heat and with two competitions in one round; and
  `min_share` inside a competition. One bug: `split_amount("2")` gave
  2 mol of an empty SMILES. Its documentation states an error, so it is
  now `InvalidAmount::NoColon`. A compile-time assertion checks that
  `IONIC_REACTION` is above `SURFACE_REACTION`.
- Step 7 (done). The plan moved here. `PLAN.md` lists it with the done
  plans, and its "Open items of inorganic reactions" no longer has the
  limiting reagent and the precipitate after a neutralisation.

## What was checked

All on 2026-12-19.

- **Competitions.** `crates/predict/tests/competition.rs` (14 tests) and
  the unit tests of `competitions_of` in `predict.rs`. Zinc, hydrochloric
  acid, propane and oxygen (ignited) give two competitions: the metal
  and acid has the share 1, and the two combustions 0.909 and 0.091.
  Each reactant of each prediction of `school.tsv` and `inorganic.tsv`
  matches a molecule of its flask.
- **Rule families (C4).** Sodium hydroxide, acetic acid and bromoethane:
  the neutralisation is first, with a share above 0.99 (score +8.00
  against +2.10 for SN2). Zinc, hydrochloric acid and sodium hydroxide:
  the neutralisation is first, above 0.99. Chlorine, potassium bromide
  and ethene: the halogen displacement is first. The highest template
  score in `school.tsv` and `cases.tsv` is +6.18 (phenol and bromine),
  below `IONIC_REACTION − 1` (+7).
- **Driving force (C6).** Zinc with Ag⁺ and Cu²⁺: 0.857 and 0.143
  (terms +2.64 and +1.86). Silver nitrate with chloride and iodide: AgI
  0.667 (+0.62), AgCl 0.333 (+0.32).
- **Free ions (C11).** 11 new rows of `inorganic.tsv` (now 115 flasks:
  72 with the expected first prediction and 43 with no prediction).
- **Course.** `crates/predict/tests/course.rs` (11 tests) with the 10
  flasks of `tests/data/course.tsv`, and the unit tests of `course.rs`
  (10). Each flask ends with the expected contents within 10⁻⁶ mol and
  the expected number of rounds. Each element is conserved in each flask
  whose rounds use only balanced equations. Zinc, copper(II) sulfate and
  2 mol of silver nitrate: round 1 gives 0.857 mol of the silver outcome
  and 0.143 mol of the copper outcome, round 2 gives 0.143 mol of copper
  with silver ions, and the end is 2 Ag, 1 Zn²⁺, 1 Cu²⁺, 1 sulfate and
  2 nitrate. Acetic acid, hydroxide and bromoethane: ethyl acetate (1
  mol) in round 2. Magnesium and water with heat: Mg(OH)₂ precipitates
  in round 2.
- **USPTO.** `crates/predict/tests/uspto.rs` after each step: 607 rows,
  recognised 315, top-1 568, top-3 607. No count changed.
- **Surfaces.** `cargo test -p mm rxn::` (20 tests), `cargo test -p
  mm-wasm` (112 and 14 doc tests), `cargo test -p mm-bio --doc` (the
  README examples). The demo page was checked only in headless Chrome
  through the DevTools protocol, not by a person: the two-competition
  example, the two course examples and "predict" with amounts in the
  text show their results with no error in the console.
- **Workspace.** `cargo test --workspace --all-features` at commit
  `1da0b27`, run once at the end with the user's leave: 168 test
  binaries and doc-test groups, all pass.

## Answers to the open questions

On 2026-12-19 the user left these four choices to the agent, with one
rule: use what is most realistic for a simple experiment, and what the
API states.

- **The fixed term of an ionic reaction (C4).** +8 for a reaction with
  no solid reactant, and +4 for a reaction with a solid reactant. One
  value for both is not realistic: an acid neutralises a dissolved base
  before it dissolves a metal.
- **The weight of the driving force (C6).** 0.1, as the decision
  states. It gives a clear order with no outcome at a share of 0.
- **A gas that forms (C10).** It leaves the flask. The API has no
  closed vessel, and a simple experiment is in an open flask. A gas
  that the user gives stays, because the user put it in the flask.
- **The amount of a molecule (step 6).** `2:Cl` on the command line and
  in the text for wasm. The unit is the mole, and a molecule with no
  amount has 1 mol.
