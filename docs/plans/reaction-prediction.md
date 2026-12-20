# Done plan: reaction prediction (`mm-predict`)

Status: design agreed on 2026-12-15. All 9 steps are done (2026-12-16).

## Goal

Given the molecules in a flask (reactants in any order), the reagents
and the conditions, return the possible products in order of
likelihood, each with the reasons for its position. Give a cost to each
step of a route.

Today `Transform::run` returns every outcome with no order. An amide
coupling on 1,2-diaminopropane gives the two amides as equal outcomes.
A chemist expects the amide of the less hindered nitrogen (the NH₂ on
the CH₂). `routes` returns routes by depth only.

The plan also removes two pieces of API friction (steps 1 and 2).

## Facts that shape the plan

- The map numbers of an outcome are the positions of the atoms in the
  input molecules. An outcome does not record which atom each template
  class matched, so a rule cannot find "the atom of class 3".
- The 13 named reactions in `crates/wasm/src/route.rs` are written in
  the retrosynthetic direction. `Transform::reversed` of such a
  transform is too general for prediction: the amide coupling gets the
  reactant template `[N:3]`, which matches every nitrogen.
- The scores of `mm_react::reactive_sites` are fitted to Mayr's N and
  E. These are on a scale of log rate, so a difference of two scores of
  one role has a meaning. The scores of the two roles have different
  scales.
- The site scores are wrong for some arenes (halogens, nitriles,
  benzofuran). `mm_react::substituents` gives the textbook effect.
- 46 files define their own function from SMILES to `Molecule`. 56
  public functions return `Result<_, UnknownHydrogens>`, and 84 calls
  of `expect` in library code state that the counts are known.
- A molecule has an unknown hydrogen count only if it is built with
  `Hydrogens::AsStated`, or if it has a transition metal with no stated
  count. A molecule from SMILES always has known counts.

## Decisions

- **A1. A new crate, `mm-predict`.** It depends on `core`, `algo`,
  `query`, `parse`, `react` and `rxn`. This replaces D2 of
  `docs/reactions.md`, which put the rules in `mm-react`. `mm-react`
  stays perception only, as its module docs state.
- **A2. A checked molecule type in `mm-core`.** `CheckedMolecule` is an
  owned newtype of `Molecule` in which the hydrogen count of each atom
  is known. It implements `Deref<Target = Molecule>`.
  `Molecule::checked(self)` makes one and returns `UnknownHydrogens`
  otherwise. The functions that need the counts become methods of
  `CheckedMolecule` or take `&CheckedMolecule`, and do not return a
  `Result`. The methods of `Molecule` with the same names stay and call
  them, so the other crates change later. `Molecule` itself does not
  change: a rewrite of core to make every count known was rejected as
  too large.
- **A3. `smiles::molecule(&str) -> Result<CheckedMolecule, Error>`** in
  `mm-parse`. `smiles::parse` stays for callers that need the `Smiles`
  (title, classes, written order).
- **A4. A transform runs on an unordered set.**
  `Transform::run_unordered(&[&CheckedMolecule])` in `mm-rxn` tries
  each assignment of distinct molecules to the reactant templates. It
  removes equal outcomes across the assignments. A flask can hold more
  molecules than the transform has templates. One molecule is not used
  for two templates; a reaction of a molecule with itself needs the
  molecule twice in the input.
- **A5. An outcome records its match.** `Outcomes` yields an `Outcome`:
  the `Reaction`, and for each class of a reactant template the input
  molecule and the `AtomId` that it matched. `Transform::run` returns
  the same type. This is the join between a transform and the facts of
  `mm-react`, which name their atoms by id.
- **A6. A rule is a transform, its requirements and its roles.**

  ```rust
  pub struct Rule {
      name: &'static str,
      forward: Transform,
      /// The reagent roles and conditions that the reaction needs.
      requires: Requirements,
      /// The classes of the template atoms that the score uses.
      sites: Sites,   // an enum: one variant for each kind of reaction
  }
  ```

  `Sites` is an enum, for example `Substitution { nucleophile,
  electrophile, leaving }`, `Addition { alkene carbons }`,
  `AromaticSubstitution { carbon }`, `Reduction { carbon }`. Each
  variant has its own score function. A rule has no free-form score
  closure.
- **A7. A template states what is possible. The score states what is
  likely.** A forward template is general (each N–H nitrogen can be
  acylated). It excludes only what the mechanism excludes. The facts of
  `mm-react` put the poor sites low.
- **A8. Forward templates are written by hand.** Each named reaction
  has a forward and a retrosynthetic transform, its reagents and its
  `Conditions`, in one table in `mm-predict`. The table of
  `mm_wasm::route` moves there. A test runs each retrosynthetic
  transform on an example product and checks that the forward rule
  gives that product back from the reactants.
- **A9. The score is an estimate of the log₁₀ of a relative rate.** It
  is a sum of named terms (`Term { factor, value }`), so a prediction
  can state its reasons. The terms:
  - the score of the nucleophile site and of the electrophile site,
    each multiplied by the range of its scale;
  - a steric term from `Carbon::Saturated` substitution at the site and
    at the atoms next to it (this term separates the two nitrogens of
    1,2-diaminopropane);
  - the leaving group, from the pKa of its conjugate acid;
  - for an addition to an alkene, the `Polarity` and the π-site scores
    (Markovnikov), with the sign reversed for a rule that states
    anti-Markovnikov selectivity (hydroboration);
  - for electrophilic aromatic substitution, the class from
    `substituents` (`Directs`, `RingEffect`). The site score only
    orders the positions of one class, and a steric term separates
    ortho from para.
  A score is comparable only between the outcomes of one flask.
- **A10. A share for each outcome.** `share = 10^score / Σ 10^score`
  over all outcomes of all rules that run. `predict` returns the
  outcomes in order of share. `PredictOptions::min_share` removes the
  small ones (default 0.01).
- **A11. Chemoselectivity is competition between rules.** The reagents
  and the conditions select the rules that run (`Requirements` matches
  `ReagentRole` and `Conditions`). Sodium borohydride enables the
  reduction of aldehydes and ketones. Lithium aluminium hydride also
  enables the rules for esters and amides, through `HydrideStrength`.
  Two sites of one rule compete through their scores.
- **A12. The cost of a step comes from prediction.** `mm-rxn` gets a
  trait `StepCost { fn cost(&self, step: &Reaction) -> Option<Cost> }`.
  `None` means that the step is not feasible. `routes` becomes a
  best-first search on the sum of the costs, and a route records its
  cost. `mm-predict` implements the trait: it runs the forward rule on
  the reactants of the step, and the cost is `1 − ln(share)` of the
  wanted product. A step whose wanted product is not predicted has no
  cost. A source with no cost model (a `ReactionLibrary`) has cost 1
  for each step, which gives the order of today.

## API

```rust
pub struct Flask<'a> {
    pub molecules: &'a [&'a CheckedMolecule],
    pub reagents: &'a [&'a CheckedMolecule],
}

pub struct Prediction {
    pub reaction: Reaction,
    pub rule: &'static str,
    pub score: f64,
    pub share: f64,
    pub terms: Vec<Term>,
}

pub fn predict(flask: &Flask<'_>, rules: &RuleSet, options: PredictOptions) -> Vec<Prediction>;
```

`predict` has no error: the checked type removes the only one.

## Steps

Each step is one or more commits.

1. **`CheckedMolecule` and `smiles::molecule`** (A2, A3). Migrate
   `mm-core` (canonical ranking, possible stereo), `mm-query`
   (`Target::new`), the canonical SMILES writer, `mm-rxn` (`Species`,
   `Transform::run`, `Stock`, `routes`) and `mm-react` (`Reactant`,
   `reagent`). The signatures of `standardise`, `algo` and `bio` (31 of
   the 56) stay.
2. **Remove the local SMILES helpers** in the tests of the migrated
   crates, then in the others where the change is one line.
3. **`Outcome` and `run_unordered`** in `mm-rxn` (A4, A5).
4. **`mm-predict` with one rule**: amide coupling, `Flask`, `predict`,
   the nucleophile and steric terms. Acceptance: 1,2-diaminopropane
   gives the amide of the CH₂ nitrogen first.
5. **The 13 named reactions** as rules (A8), with the round-trip test.
   The wasm module uses the table of `mm-predict`.
6. **Textbook reactions** that use the other facts: addition of HBr to
   an alkene, hydroboration–oxidation, bromination and nitration of an
   arene, SN2 against E2, NaBH₄ against LiAlH₄.
7. **Route cost** (A12): `StepCost`, best-first `routes`.
8. **Validation** on USPTO (below), and the parameters adjusted once.
9. **Surfaces**: `mm rxn predict`, a wasm export, the shares in the
   "reactions" tab of the demo, the crate map and a README example.
   Update D2 and the open items of `docs/reactions.md`.

## Changes to the plan

- **Step 1: `Molecule::as_checked`.** It converts `&Molecule` to
  `&CheckedMolecule` with no copy. `CheckedMolecule` is
  `repr(transparent)`, and the conversion is one `unsafe` cast in
  `crates/core/src/checked.rs`. Without it, each function of
  `standardise`, `algo` and `bio` that keeps its `&Molecule` signature
  must copy the molecule to call `Target::new`.
- **Step 1: types that always have known counts hold a
  `CheckedMolecule`.** These are `Smiles`, `Folded`, `Species`,
  `Target`, `Reactant`, `Route`, `Descriptors` and the `Prepared` of
  `mm-fingerprint`. Their `molecule()` returns `&CheckedMolecule`.
  `into_molecule()` still returns `Molecule`, so that the local SMILES
  helpers of the tests do not change in step 1. `into_checked()` returns
  the `CheckedMolecule`. `Folded::into_parts` returns the
  `CheckedMolecule`.
- **Step 1: the edits return `Molecule`.** `delete_substructure` and
  `replace_substructure` take checked molecules. A cut next to an atom
  with no normal valences, such as a transition metal, gives that atom
  an unknown count, so the result is not checked.
- **Step 1: errors removed.** `RunError`, `SpeciesError` and `EditError`
  have no `UnknownHydrogens` variant. `Stock::from_molecules`,
  `Stock::add`, `routes`, `ReactionLibrary::making`, `reagent` and
  `Reactant::new` return no `Result`.
- **Step 2: helpers that add the input to the panic message stay.** 18
  test files had a helper that only unwrapped the result of the SMILES
  reader. Each call is now `smiles::molecule(..).unwrap()`. A helper that
  writes the input in its panic message (`unwrap_or_else(|e| panic!(..))`)
  stays, because a table-driven test needs the input to show which row
  failed. Such helpers in `bio`, `algo`, `parse` and `standardise` still
  return a `Molecule`.
- **Step 3: `Outcome` does not dereference to `Reaction`.** It has
  `reaction()` and `into_reaction()`. A `MatchedAtom` has the class, the
  template, the position of the input molecule and the atom. Only
  template atoms with a class are listed. `run_unordered` returns an
  iterator. It finds the matches of each template in each molecule once,
  and omits an outcome whose `Reaction::key` it has already returned.
  `run` still omits an outcome whose products it has already returned.
- **Step 4: `mm-predict` depends on `core`, `react` and `rxn` only.**
  The others of A1 are not needed yet.
- **Step 4: the nucleophile term is `0.6 × N`.** N is the estimate of
  Mayr's N from the site score (`−8 + 30 × score`), and 0.6 is a typical
  `s` of an amine. The steric term is `0.6 × ΔN` for each saturated carbon
  on the nucleophile, from the measured N of methyl-, propyl-, isopropyl-
  and tert-butylamine in water: +0.5, 0, −1.3 and −2.8. Branching at the
  β carbon has no term yet.
- **Step 4: `Sites::AcylSubstitution { nucleophile }`.** It has no
  electrophile class yet, because no term uses one.
- **Step 4: `Requirements` is a list of `Need` (`Base`,
  `HydrideDonor(at least)`).** The amide coupling needs no reagent:
  `mm_react::reagent` has no role for a coupling reagent.
- **Step 4: two rules that give one reaction keep the higher score.**
- **Step 5: `Sites::Nucleophile { nucleophile }`** replaces
  `AcylSubstitution`. The amide coupling, the Steglich esterification,
  the sulfonamide formation, the reductive amination and the Williamson
  ether synthesis use it. `Sites::Unscored` gives no terms. The
  metal-catalysed couplings, the click reaction, the hydrolysis, the Boc
  deprotection and the two reductions use it until step 6.
- **Step 5: `Need` has `Base`, `BronstedAcid` (each with the least
  strength), `HydrideDonor` (the least strength) and `Reductant`.** A
  rule needs a reagent if the reaction does not occur without it: the
  reductions, the hydrolysis, the deprotection, the Williamson ether
  synthesis (a base) and the Buchwald–Hartwig amination (a strong base).
  A coupling reagent and a palladium catalyst have no role, so the
  couplings need none.
- **Step 5: the forward template of the click reaction is in Kekulé
  form.** With aromatic atoms in the product template, the transform
  gives no outcome.
- **Step 5: the forward ester hydrolysis is for methyl esters only,** as
  the retrosynthetic template. An unmapped atom that a template deletes
  takes no other atom with it, so a longer alkyl group needs its own
  template.
- **Step 6: the textbook rules are in `NAMED_REACTIONS`** with
  `retro: None`, so the route search does not use them. They are HBr
  addition, hydroboration–oxidation, aromatic bromination and nitration,
  SN2, E2, and the reductions of an ester, an amide and an acid by a
  strong hydride donor.
- **Step 6: a consumed reagent with no specific role is a molecule of the
  flask.** `mm_react::reagent` gives BH₃ and FeBr₃ the same role (Lewis
  acid), and HNO₃ none. So HBr, BH₃, Br₂, HNO₃ and the nucleophile or
  base of SN2 and E2 are reactant templates. The nitration needs a strong
  Brønsted acid as a reagent.
- **Step 6: no polarity term for an addition.** The π-site score already
  orders the two carbons. The sign of the term is not reversed for a
  hydroboration: the boron is the electrophile, and it bonds to the
  carbon that the template class names.
- **Step 6: the E2 base term is the N of the basic atom, minus 1.** The
  offset sets E2 against SN2. It and the steric values give the textbook
  results for primary, secondary and tertiary bromides with ethoxide and
  tert-butoxide.
- **Step 6: equivalent sites count once.** `run_unordered` omits equal
  reactions, so the two ortho positions of toluene are one outcome. The
  hand cases have no case that needs a statistical factor.
- **Step 6: the hand cases** are `crates/predict/tests/data/cases.tsv`:
  33 rows. Each has a reason; none has a page reference yet.
- **Step 7: `routes` keeps its signature** and uses `UnitCost`.
  `routes_with_cost` takes a `StepCost`. With `UnitCost`, the routes are
  in order of their number of steps, not of their depth.
- **Step 7: the search is iterative deepening, not best-first.** At each
  molecule it keeps the cheapest routes. A step costs at least 1
  (`Cost::of_step` refuses less), so a route of depth `d` costs at least
  `d`, and the search stops when it has enough routes that cost no more
  than the next depth. `Route::Made` has the field `cost`, and
  `Route::cost` is the sum.
- **Step 7: `PredictedCost` uses the reagents of the named reactions.**
  `StepCost` gets only the reaction, so the model tries each named
  reaction whose forward rule makes the products of the step, with its
  usual reagents, and keeps the largest share. The wasm route search
  uses `PredictedCost` from step 9.
- **Step 8: the sample has 607 rows, not about 500.** The script takes
  at most 30 for each rule from 600,000 shuffled reactions. 20 rules
  reach 30, HBr addition has 7 and E2 elimination has none: a patent
  rarely makes an alkene with an alkoxide and an alkyl halide.
- **Step 8: the script selects a row with RDKit.** It runs each forward
  template with `RunReactants` on the mapped reactants, and keeps the row
  if one outcome is the recorded product, with no stereo. The script has
  a copy of the forward templates. `uspto.rs` checks that the copy is
  equal to `NAMED_REACTIONS`. The selection does not use mini-mol, so a
  fault of `Transform` shows as a miss and is not removed from the
  sample.
- **Step 8: the mapped reactants are the flask, the rest are reagents.**
  A reactant is mapped if one of its map numbers is in the product. A
  CXSMILES fragment group (`f:`) is one molecule, so a salt is one
  reagent. A reagent group with no charged fragment is a solution (TFA
  in CH₂Cl₂), and each fragment is a separate reagent.
- **Step 8: the reagents and the rank are measured separately** (the
  open question on the USPTO reagents). Patents often omit a reagent
  (the H₂ of a hydrogenation, the base of an alkylation), or write one
  that `mm_react::reagent` does not recognise (borane as `B` or `B#B`,
  Pd(OH)₂, SnCl₂, Fe). The test counts the rows whose recorded reagents
  meet the requirements of the rule (468 of 607). For the rank, the test
  adds the usual reagents of the rule if the recorded ones do not meet
  them. The test fails if the count of recognised rows, of rank 1 or of
  rank 3 or less decreases, or if the rows with no rank 1 differ from
  `MISSES`.
- **Step 8: products are compared with no stereo.** The rules do not
  predict stereoselectivity (an open question), and patents record
  products with stereo that the reactants do not state, or with a
  centre inverted (a Mitsunobu reaction recorded as an esterification).
- **Step 8: the adjustment.** It was made once, after the first run,
  and the 33 hand cases still pass. The first run (after the reagent
  fixes below) had 549 rows of rank 1. Each change and the rows it
  fixed:
  - The ester hydrolysis needs a strong nucleophile as well as a strong
    base (`Need::Nucleophile`). Before, the base role of LiAlH₄ enabled
    the hydrolysis. An unscored rule has the score 0, which is more than
    the score of most reductions, so the hydrolysis came first in 9 ester
    and acid reductions.
  - `Sites::CrossCoupling` for the Suzuki, Sonogashira and
    Buchwald–Hartwig couplings: the term of the halogen is 1 for
    iodine, 0 for bromine and −1 for chlorine, from the order of the
    oxidative addition. It fixed the two rows of a bromo-iodoarene.
  - A substitution term for an addition: −1 for each heavy atom bonded
    by a single bond to the carbon that bonds to the electrophile. The
    π-site score gives the two carbons of some alkenes (allyl amines,
    1,1-dialkyl alkenes) the same value. It fixed 4 hydroborations and
    broke 1 (an N-allyl group that gives the secondary alcohol).
  - The Buchwald–Hartwig amination needs a moderate base, not a strong
    one. 22 of the 30 rows use Cs₂CO₃, K₃PO₄ or K₂CO₃. This changed only
    the count of recognised rows (455 to 468).
- **Step 8: fixes outside `mm-predict` that the sample found.**
  - `mm-parse` refused the SMILES of dibenzylideneacetone, which RDKit
    writes as `O=C(/C=C/c1ccccc1)/C=C/c1ccccc1`. The two marks on the
    carbon of the C=O belong to the two C=C, but the reader checked them
    as marks of the C=O. A double bond with no marked neighbour at one
    end is now not checked (the SMILES and the SMARTS readers).
  - `mm-react` did not recognise LiAlH₄ as `[H-].[H-].[H-].[H-].[Li+].[Al+3]`
    or DIBAL as `[H-].CC(C)C[Al+]CC(C)C`. The hydride ions of a reagent
    with one boron or aluminium cation now form one complex.
  - `Transform` kept the tetrahedral stereo of a carbon that lost its
    hydrogen to a new double bond, with a lone pair as the fourth
    neighbour. Only an element of group 15 or 16 now gets a lone pair,
    as in the SMILES reader.
- **After step 8: one scale for the scores of all rules.** Before, each
  term was an absolute value on the scale of its own factor (Mayr's N, E,
  the π-site score), and a rule with no terms had the score 0. The
  scores of two rules therefore could not be compared. Now each term is 0
  at a reference site: the nitrogen of propylamine (nucleophile and
  base), the C=O of acetone with NaBH₄ (electrophile of a reduction), the
  CH₂ of propene (π site of an addition), benzene (aromatic π site), and
  bromide (leaving group). The other terms were already 0 at a primary
  carbon, a carbon with no substituent, a monosubstituted alkene and
  bromine. The score is the log₁₀ of the rate relative to the reaction
  of the same rule on its reference sites with its usual reagents, so
  each rule on its reference sites has the score 0 (`tests/scale.rs`).
  An unscored rule means "as fast as a reference reaction".
  A reduction with a strong hydride donor gets the term
  `Factor::HydrideDonor`, +2.60: the value that gives the ester
  reduction of ethyl acetate with LiAlH₄ the score 0. A ketone stays
  before an ester. A rule has no constant of its own: a named reaction
  on its reference sites is assumed to run at the same, usual
  preparative rate. On the USPTO sample, the counts did not change (565
  and 607). Two misses were fixed (a Sonogashira coupling against the
  amide of a weak aminopyrimidine, an ester reduction against a
  hydrolysis), and two are new (an acid salt enables the Boc
  deprotection, which has the score 0).
- **Step 9: the surfaces.**
  - `mm rxn predict MOLECULE... [--reagent SMILES]... [--min-share F]`
    writes one line for each prediction (rank, share, rule, products)
    and one line with the score and its terms.
  - `mm_wasm::prediction` and the export `mm_predict` return at most 20
    predictions as JSON, each with the share, the score, the terms, the
    products and a reaction scheme. The JavaScript method is `predict`.
  - The route search of `mm-wasm` uses `PredictedCost`, and each route
    reports its `cost`. The cheapest route comes first. On the first
    example of the demo, the route that does the Suzuki coupling first
    costs 2.00. The route that does the amide coupling first costs 2.69,
    because the aryl bromide of the amide is a second site. A search
    takes 60 to 220 ms in Node for the examples of the demo.
  - `mm rxn route` keeps `UnitCost`. Its transforms come from the user
    and have no forward rule, so `PredictedCost` would reject each step.
  - The "reactions" tab of the demo has a second part, "The products of
    a flask", between the transform and the route search. It shows a bar
    for the share, the scheme, and the terms of the score of each
    prediction, with six examples.
  - The README has the crate in the crate map, a Rust example, the CLI
    output and the JavaScript call. `mm-bio` has `mm-predict` as a dev
    dependency for the README doctests.

## Validation

- **Hand cases.** `crates/predict/tests/data/cases.tsv`: about 5 rows
  for each rule, each with the flask, the reagents and the expected
  major product, and a source (a textbook page or a paper) where the
  result is not obvious. The test checks the first prediction.
- **USPTO.** A committed sample of about 500 atom-mapped reactions from
  the USPTO set of Lowe (CC0), limited to the reaction classes that the
  rules cover. A script selects the sample, as for the RDKit data. The
  test records the top-1 and top-3 accuracy and fails if either
  decreases. A list holds the known misses with their reasons.
- A parameter is changed only if the hand cases still pass.

## What was checked

- The 33 hand cases of `tests/data/cases.tsv` (2026-12-16).
- The USPTO sample (2026-12-16): 607 reactions of the patent grants of
  Lowe, RDKit 2026.09.3 for the selection. The source file
  (`1976_Sep2016_USPTOgrants_smiles.rsmi`, 1,808,937 reactions) is not
  committed. The counts after the adjustment:

  | rule | rows | rank 1 | reagents recognised |
  |---|---|---|---|
  | amide coupling | 30 | 30 | 30 |
  | Steglich esterification | 30 | 30 | 30 |
  | sulfonamide formation | 30 | 26 | 30 |
  | Suzuki coupling | 30 | 30 | 30 |
  | Sonogashira coupling | 30 | 29 | 30 |
  | Buchwald–Hartwig amination | 30 | 29 | 21 |
  | reductive amination | 30 | 30 | 19 |
  | Williamson ether synthesis | 30 | 30 | 25 |
  | CuAAC click reaction | 30 | 27 | 30 |
  | ester hydrolysis | 30 | 29 | 27 |
  | Boc deprotection | 30 | 30 | 28 |
  | carbonyl reduction | 30 | 30 | 22 |
  | nitro reduction | 30 | 30 | 5 |
  | ester reduction | 30 | 25 | 10 |
  | amide reduction | 30 | 28 | 9 |
  | carboxylic acid reduction | 30 | 29 | 7 |
  | addition of HBr | 7 | 4 | 7 |
  | hydroboration–oxidation | 30 | 28 | 30 |
  | aromatic bromination | 30 | 21 | 30 |
  | aromatic nitration | 30 | 21 | 18 |
  | SN2 substitution | 30 | 29 | 30 |
  | all | 607 | 565 | 468 |

  Top-3: 607. Before the adjustment, 549 rows had rank 1. Before the
  reagent fixes, and with no usual reagents added, 391 rows had rank 1
  and 429 had rank 3 or less.
- Equal scores are in the order of the key of the reaction
  (`Reaction::key`). Before, their order depended on the last bits of the
  scores, and one tie of the sample had rank 1 on CI and rank 2 locally.
  With the fixed order, 4 tied rows have rank 1. This is not a
  prediction: the key happens to put the recorded product first.
- What the 42 misses show, with the reasons in `MISSES`:
  - Aromatic substitution (18). The directing model has no values for
    the positions of heteroaromatic rings (benzothiophene, thiophene,
    indole, pyridine N-oxide, fused azines), and does not choose
    between two rings of one molecule. Three rows have two positions with
    nearly equal shares.
  - Rules with no score (11). A coupling reagent and a palladium
    catalyst have no reagent role, so an acid and an amine give an amide
    with no coupling reagent (3), and an aryl iodide couples with no
    palladium (3). A hydroxide among the reagents enables the ester
    hydrolysis, which has the score 0 (2). An acid salt (the TFA salt of
    an amine, EDC hydrochloride) enables the Boc deprotection (2). Two
    methyl esters of one molecule tie (1).
  - Chemoselectivity of the reductions (5). The patents reduce one
    group and keep another (an ester and a lactam, an amide and an acid)
    with a reagent that the test replaces with LiAlH₄, or with a
    reagent that has no rule (a mixed anhydride and NaBH₄).
  - The halogen term does not order two positions of one halogen (1).
  - The anti-Markovnikov addition of HBr (3). One row has a peroxide;
    no rule describes the radical addition.
  - Hydroboration (2): an N-allyl group and a vinyl thiazole give the
    secondary alcohol.
  - A sulfonamide of a primary amine where the model prefers the
    secondary amine of the same molecule (1).
  - Azide as the base of an E2 (1): the base term uses the nucleophile
    score, not the basicity.
- The reagents that are not recognised: H₂ is missing in most
  hydrogenations (the catalyst alone is recorded), borane has no hydride
  role, and SnCl₂, Fe and Zn have no reductant role.
- Step 9: the tests of `mm rxn` and of `mm-wasm` (`prediction`, the
  export `mm_predict`, `route`), and the README doctests in `mm-bio`.
  The demo page in headless Chromium, in the light and the dark scheme:
  each of the six examples gives its expected first prediction (86 %
  amide on the CH₂ amine, 100 % reduction of the ketone, 80 % E2 for
  isopropyl bromide with ethoxide, 90 % para bromination of anisole), a
  bad SMILES shows the error of its part, and there is no error in the
  console.

## Open questions

- The name of `CheckedMolecule`.
- The weights of the terms of A9 are not fitted. All rules now share one
  scale, but each rule on its reference sites has the same score. A
  constant for each rule needs rate data for the reference reactions.
- Roles for coupling reagents and palladium catalysts, so that the
  couplings need them; a hydride role for borane; the hydrogenation
  catalyst as a reductant when the patent omits H₂.
- Protecting groups. A12 makes a step with a competing site costly, but
  no rule proposes a protection.
- Stereoselectivity (facial selectivity, E against Z) is not in this
  plan.
