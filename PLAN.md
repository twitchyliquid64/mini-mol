# Plan: future work

This file records the guidance that applies to any large piece of work
in mini-mol, the active plan, and the notes on work that is not started
yet. The active plan is "Wildcard atoms and attachment points", below.
The plan "Reaction prediction (`mm-predict`)" and the `mm-qm` plans are
done.

The completed plans are in git history. Their decision records explain
why the code is shaped as it is. Read the relevant part before you
change that code:

- Substructure search and the 3D work: `git show 2761c9c:PLAN.md`.
  This explains `Conformer`, `AllAtom`, `Target` and `Structure`.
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

Other notes:

- `docs/extended-stereo.md`: allenes, atropisomers and coordination
  geometries.
- `docs/reactions.md`: reactions, transforms and synthesis routes
  (`mm-rxn`): the design, its decisions, the changes to the plan and
  what was checked.
- `docs/validation.md`: each comparison with RDKit, other programs and
  published tables, with its date, commit and result.

## Read this before any large piece of work

### Rules

`CLAUDE.md` has the hard rules. The ones that agents most often break:

- Comments and doc comments are in Simplified Technical English.
- Never run `cargo test --workspace`. The tests of the whole workspace
  take about an hour. CI runs them on each push.
- Run only the tests that the change affects: select them by name or
  by test file (`cargo test -p mm-core canon`). Run the tests of a
  whole crate only if the change affects all of it.
- Before each commit, run these three, in this order:
  `cargo fmt --all`,
  `cargo clippy --all-targets --all-features -- -D warnings`, and the
  affected tests. CI uses `--all-features`, so also run the tests of a
  feature that the change affects with that feature.
- Use Conventional Commits. Commit each step separately, on
  `main`. Push at the end of the session.
- Errors are `thiserror` enums. No `unwrap()` outside tests.
- A new dependency needs a reason. Most work can be done with `std`,
  `nom` and `thiserror`.

### The model that everything builds on

- A `Molecule` (`crates/core/src/molecule.rs`) is immutable. Its
  `AtomId`s and `BondId`s are dense indices. To change a molecule, build
  a new one with `MoleculeBuilder`. `MoleculeBuilder::append(mol, f)`
  copies a molecule with atoms changed or removed, and keeps the stereo
  that is still valid. `Molecule::with_atoms(f)` does this for a change
  to the atoms only. `Molecule::fold_hydrogens()` converts plain
  hydrogen atoms to hydrogen counts.
- An `Atom` has `kind: AtomKind` (an element or a wildcard),
  `charge: i8`, `isotope: Option<u16>` and `hydrogens: Option<u8>` (the
  implicit hydrogen count; `None` means unknown). `Atom::element()`
  returns `None` for a wildcard. No reader makes a wildcard yet (see
  "Wildcard atoms and attachment points"). A `CheckedMolecule` is a
  molecule in which each count is known. It dereferences to `Molecule`.
  `Molecule::checked` makes one, and `Molecule::as_checked` makes a
  `&CheckedMolecule` with no copy. `mm_parse::smiles::molecule` returns
  one. There is no radical count and no atom property bag. Data for
  each atom that is not part of the graph goes in an `AtomMap<T>`
  beside the molecule, as `Locants` and `Positions` do.
- `BondOrder` is `Single`, `Double` or `Triple`. An aromatic ring is
  stored in a Kekulé form with `Bond::is_aromatic` set if the source
  marked it. `MoleculeBuilder::add_aromatic_bond(a, b,
  AromaticOrder::Open)` lets `build` assign the single and double bonds
  (`crates/core/src/kekule.rs`).
- Aromaticity for every algorithm is `Aromaticity::default()`, which is
  Hückel's rule on the relevant cycles (`Ring::huckel`,
  `AtomRef::in_aromatic_ring`). It is not RDKit's model. The two differ
  for some rings, for example azulene. `Molecule::rings()` returns the
  relevant cycles, not an SSSR.
- Stereo is `Tetrahedral` (a centre, four `Neighbour`s and a `Winding`)
  and `BondStereo` (a double bond and a `Geometry`). It is stored
  against atom ids, not against the order of the source text. There is
  no other kind of stereo.
- `Molecule::is_same_molecule` and `map_onto`
  (`crates/core/src/matching.rs`) are an exact isomorphism test. Read
  the module docs: they define which molecules are "the same" (explicit
  and implicit hydrogens are equivalent, the Kekulé forms of a ring are
  equivalent, tautomers and the two nitro forms are different).
- Substructure search is `mm-query`. A `Target::new(&mol)` needs known
  hydrogen counts. `mm_parse::smarts::parse` reads a pattern.
  `Query::atom_class` returns the `:n` class of a pattern atom.
  Not read: `@?`, `Z`, component grouping outside a reaction.
  `mm_parse::smarts::parse_reaction` reads a reaction SMARTS into a
  `Query` for each reactant, agent and product template. If a
  piece of work needs a SMARTS feature that the parser rejects, add the feature
  to the parser and matcher in a separate commit, with a row in
  `crates/parse/tests/data/smarts_rdkit.py`. Do not rewrite the pattern
  to avoid it.
- Reactions are `mm-rxn`. A `Reaction` has `Species` in three roles,
  each a molecule with an `AtomMap<Option<MapNumber>>` beside it.
  `Transform::run` applies a reaction SMARTS to molecules with the rules
  of RDKit and returns each outcome as a `Reaction`. Read the module
  docs of `transform` before you change how hydrogens or stereo are
  handled.
- 3D: `mm_space::Positions` is a point for each atom. A `Conformer` is
  a molecule and positions that agree with its stated stereo.
  `mm_space::perceive_stereo(mol, positions, centres, bonds)` reads
  stereo from coordinates at the atoms and bonds that the caller lists.
  `AllAtom` is a conformer with every hydrogen as an atom.
- 2D: `mm_layout::layout(&mol)` returns a `Layout` with a 2D point for
  each atom and a `Wedge` for stereo bonds.

### Crate dependencies

Each crate and the workspace crates that it depends on:

- `core`: none.
- `query`, `space`, `algo`: `core`.
- `layout`, `qm`: `core`, `space`.
- `parse`: `core`, `query`, `space`, `layout`.
- `draw`: `core`, `space`, `layout`.
- `sim`: `core`, `space`, `algo`.
- `structure`: `core`, `space`, `parse`.
- `descriptors`: `core`, `query`, `parse`.
- `standardise`: `core`, `query`, `algo`, `parse`.
- `bio`: `core`, `algo`, `parse`.
- `react`: `core`, `algo`, `query`, `parse`.
- `rxn`: `core`, `algo`, `query`, `parse`.
- `predict`: `core`, `parse`, `react`, `rxn`.
- `similarity`: none.
- `fingerprint`: `core`, `query`, `algo`, `parse`, `similarity`.
- `mm`, `wasm`: most of the crates above.

A new crate must not create a cycle. A dev-dependency on `mm-parse` is
allowed in every crate, and most tests use it to read SMILES.

Add a new crate to `[workspace] members` and to
`[workspace.dependencies]` in the root `Cargo.toml`. Its own
`Cargo.toml` inherits everything with `workspace = true`. Copy
`crates/query/Cargo.toml` as the template.

### How RDKit reference data works here

The pattern is in `crates/parse/tests/data/smarts_rdkit.py` and
`crates/parse/tests/smarts_rdkit.rs`:

1. A Python script in `tests/data/` has the input molecules inline and
   prints tab-separated values. Its docstring gives the command, which
   is `uv run --with rdkit python -I path/to/script.py > path/to/file.tsv`.
   The first line of the output is a `#` comment with the RDKit version.
2. The script and the TSV are both committed. `cargo test` reads the
   TSV with `include_str!` and never runs Python.
3. The Rust test has a `DIFFERENCES` constant. It lists each case where
   mini-mol intentionally differs from RDKit, with the mini-mol value
   and the reason. The test fails if a difference is not listed, and
   also if a listed difference no longer occurs.

Use this pattern for every comparison with RDKit. An unexplained difference is a bug
until someone understands it. A difference caused by the aromaticity
model is expected and goes in the list.

Where work copies data from RDKit (SMARTS tables, parameters,
transform lists), take it from the RDKit source at the tag of the wheel
that `uv` installs (<https://github.com/rdkit/rdkit>), not from memory
and not from the numbers in a plan. RDKit has the BSD 3-Clause
licence. Put the copied data in its own file with a header that names
the RDKit source file, the version, and the copyright notice.

### Surfaces

A new feature ends with three surfaces over the library API:

- **CLI**: a subcommand in `crates/mm/src/`, one file per subcommand,
  registered in `main.rs` with a `long_about` that has an example. See
  `find.rs` (`mm match`) for the pattern.
- **wasm**: `crates/wasm/src/lib.rs` exports `extern "C"` functions that
  take a string and return JSON made with `crates/wasm/src/json.rs`.
  `report.rs` builds the report for `mm_describe`.
  `crates/wasm/js/mini-mol.js` wraps the exports and `mini-mol.d.ts`
  declares the types. `crates/wasm/build.sh` builds the module and
  copies it to `js/mini_mol.wasm`. Git ignores that file, so build it
  before you open the demo page.
- **Demo page**: `crates/wasm/demo/index.html`. It has tabs for its
  modes. Check the page in a browser after a change
  (`python3 -m http.server --directory crates/wasm 8000`).

Also update the crate map and add one example to `README.md`. The
README examples run as doctests of `mm-bio`.

### Definition of done

- Every step is committed. Each commit passed `cargo fmt --all`,
  clippy and the tests that the change affects.
- The acceptance tests of the plan exist and pass.
- The plan has a "What was checked" section, with the numbers from
  any one-off check.
- Decisions that the code does not show are recorded in the plan,
  with the reason.

---

## Done plan: reaction prediction (`mm-predict`)

Status: design agreed on 2026-12-15. All 9 steps are done (2026-12-16).

### Goal

Given the molecules in a flask (reactants in any order), the reagents
and the conditions, return the possible products in order of
likelihood, each with the reasons for its position. Give a cost to each
step of a route.

Today `Transform::run` returns every outcome with no order. An amide
coupling on 1,2-diaminopropane gives the two amides as equal outcomes.
A chemist expects the amide of the less hindered nitrogen (the NH₂ on
the CH₂). `routes` returns routes by depth only.

The plan also removes two pieces of API friction (steps 1 and 2).

### Facts that shape the plan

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

### Decisions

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

### API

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

### Steps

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

### Changes to the plan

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

### Validation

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

### What was checked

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

### Open questions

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

---

## Done plan: inorganic reactions (`mm-predict`)

Status: decisions agreed on 2026-12-19. All 7 steps are done
(2026-12-19).

The note that started this plan was `docs/inorganic-reactions.md`. It
has the gap, the state of the code before the work, and the first
design: `git show 15e0fb8:docs/inorganic-reactions.md`.

### Goal

`mm-predict` predicts the inorganic reactions of school chemistry: a
metal with an acid, with water, with the salt of another metal or with
oxygen, a halogen with a halide, a precipitation, a gas from a salt, and
a combustion. Each prediction is a balanced equation with the state of
each species. A flask with no favourable reaction gives no prediction: a
wrong product is worse than no prediction.

### Decisions

Agreed with the user on 2026-12-19:

1. **Coefficients.** Each species of a `Reaction` has an integer
   coefficient. This breaks the API of `mm-rxn` and changes D4 of
   `docs/reactions.md`.
2. **The equation.** The user sees the full equation with the spectator
   ions, as `predict` gave before.
3. **Fixed choices.** Nitric acid and sulfuric acid are dilute.
   Aluminium reacts as its potential states. Lead metal gives no
   prediction. Sodium and oxygen give Na₂O. Each is a recorded limit.
4. **Incomplete combustion.** A fuel with carbon has a second outcome
   with CO, with a lower score. The complete combustion is always first.

Made during the work:

5. **Generator rules.** A `Rule` is a `Template` (a reaction SMARTS, as
   before) or a `Generator` (a function from the flask to balanced
   reactions). A template cannot state a coefficient or read a data
   table. A generator gives the complete equation, so `predict` adds no
   spectator ions to it.
6. **A condition is a gate.** `Condition::Ignition` is a third
   condition. A combustion does not run without it, and a metal reacts
   with oxygen only with heat. No negative score stands for a condition.
7. **Data with a source that was read.** Each row of a data table has
   its source. A value that no read source gives is not in the table,
   and the model then gives no prediction.
8. **One limit for "insoluble".** A salt is insoluble if its molar
   solubility, from its solubility product, is below 0.02 mol/L. With
   this limit each salt of the table is on the side that the solubility
   guidelines give it. A unit test checks this.
9. **A precipitate needs a solubility product.** The guidelines alone
   do not give a precipitate, because the solid can have another
   formula (silver ions and hydroxide ions give Ag₂O).
10. **One ion for each metal.** The table has one ion for a metal. If
    the oxidant can oxidise that ion further (Fe²⁺ to Fe³⁺ with dilute
    nitric acid or the silver ion), there is no prediction.

### What was built

- `mm-rxn`: `Coefficient` on each `Species`, `Reaction::balanced` and
  `Reaction::is_balanced`. The balancer finds the null space of the
  matrix of elements and charge with exact rational arithmetic (std
  only). It gives no answer if the equation has no solution or more than
  one.
- `mm-react`: `particles` (the ionic view of a molecule: ions, metal
  atoms and molecules), `Metal`, `Potential` and `halogen_potential`
  (standard reduction potentials), `solubility`, `SolubilityProduct` and
  `INSOLUBLE_BELOW`.
- `mm-predict`: `Rule::Generator`, `Condition::Ignition`, `State`, the
  states of the products and `Equation` on a `Prediction`, and ten
  generator rules: metal and acid, metal and water, metal and hot water,
  metal and alcohol, metal displacement, halogen displacement, metal and
  oxygen, precipitation, acid and sulfite, combustion.
- Score: `Factor::CellPotential` (log₁₀ K = n ΔE° / 0.05916),
  `Factor::Solubility`, `Factor::IonicReaction` (fixed, 0) and
  `Factor::IncompleteCombustion` (fixed, −1).
- Surfaces: `mm rxn predict --ignite` and the equation line, the fields
  `reactants`, `coefficient`, `state`, `balanced` and `equation` of the
  wasm report, states in the reaction scheme of `mm-draw`, examples in
  the demo page and the README.

### Changes to the plan

- **Sources.** The plan named the CRC Handbook and Bard, Parsons and
  Jordan. They could not be read. The potentials are from Bratsch,
  J. Phys. Chem. Ref. Data 1989, 18, 1 (the copy of NIST). The
  solubility products, the solubility guidelines, the pKa of sulfurous
  acid and the facts about water and oxygen are from OpenStax,
  *Chemistry 2e*. The values differ a little from those of the note
  (AgCl 1.6×10⁻¹⁰ and not 1.8×10⁻¹⁰).
- **The limit for an insoluble salt** is 0.02 mol/L and not the
  0.01 mol/L that the note gave as an example. At 0.01 mol/L, PbCl₂,
  PbBr₂ and Ag₂SO₄ are soluble, against the guidelines.
- **The limit for an acid** is a pKa below 5 and not "about 3", so that
  a carboxylic acid gives hydrogen with magnesium.
- **Sulfur dioxide** comes from a generator and not from a template like
  that of the hydrogen carbonate ion. The sulfite ion takes two hydrogen
  ions, and the equation needs the coefficient 2.
- **The alkali metal rule.** The named reaction "reaction with an alkali
  metal" is removed. "metal and water" and "metal and alcohol" replace
  it and give the hydrogen. Two rows of `school.tsv` name the new rules.
  Their products did not change.
- **Magnesium and hot water** give the hydroxide (OpenStax, Figure
  18.6), and not the oxide that steam gives.
- **The reaction of a metal with oxygen** has no term from the
  potentials. The potentials are for reactions in water.
- **Tests.** The rows for the new rules are in a new file,
  `crates/predict/tests/data/inorganic.tsv`, and not in `school.tsv`.
  The new test checks the coefficients and the states, which the test of
  `school.tsv` does not read.

### What was checked

- `crates/rxn/tests/balance.rs`: 15 equations, with one that cannot be
  balanced and one with two solutions.
- `crates/react/tests/ions.rs`, `redox.rs` and `solubility.rs`: the
  ionic view of each way to write a salt, the order of the potentials
  against the activity series of school chemistry, and the limit for an
  insoluble salt against the solubility guidelines for each of the 41
  rows.
- `crates/predict/tests/inorganic.rs`: 73 flasks. 40 have the expected
  rule, coefficients, products and states. 33 have no prediction: Cu +
  HCl, Ag + ZnSO₄, I₂ + KCl, NaCl + KNO₃, propane and oxygen with no
  ignition, and others.
- `crates/predict/tests/uspto.rs` after each of the steps 2 to 6: the
  counts did not change (607 rows, recognised 315, top-1 568, top-3
  607).
- The other tests of `mm-predict`, the `rxn::` tests of the CLI, the
  tests of `mm-wasm` and `mm-draw`, and the README doctests.
- The demo page in headless Chrome (2026-12-19): each new example gives
  the expected predictions, the scheme has the coefficients and the
  states, and the page logs no error.

### Acids as ions and the acid-base rules (2026-12-19)

This work came after the 7 steps.

- **An acid has two written forms.** `acid_below` in
  `crates/predict/src/acid.rs` reads the molecule (`Cl`) and the ions
  (`[H+].[Cl-]`). The pKa of the second form is the pKa of the acid that
  the anion gives. Nitric acid has no row in `mm_react::acidity`, so it
  is a fixed case with the pKa 0.
- **A strong acid is a salt for a precipitation.** Its cation is the
  hydrogen ion. A hydrogen ion stays in the water with the anion of a
  strong acid. With another anion there is no precipitation.
- **Three generator rules** in `crates/predict/src/acid_base.rs`:
  "neutralisation" (a hydroxide or an oxide), "acid and carbonate" (a
  carbonate or a hydrogen carbonate) and "acid and sulfite", which moved
  from `precipitate.rs`. The acid must have a pKa below 5 and below the
  pKa of the acid that the anion gives (14.0, 6.35 and 1.80). If the
  cation and the anion of the acid give an insoluble salt with a
  solubility product, the product is the solid: Ba(OH)₂ + H₂SO₄ gives
  BaSO₄(s).
- **Score.** The terms are `Factor::PkaDifference` and
  `Factor::IonicReaction` (0), as for the sulfite rule. The
  proton-transfer rules give the same flasks a score near −10, so the
  generator rule is first. This is an assumption: the fixed term of an
  ionic reaction is not fitted, and SN2 with hydroxide has a higher
  score than a neutralisation.
- **Tests.** `inorganic.tsv` has 104 flasks: 62 with a prediction and 42
  with none. Five rows of `school.tsv` name the new rules, and the row
  for a carbonate now expects carbon dioxide. The USPTO counts did not
  change.
- **Other changes.** `Prediction::product_states` replaces the field
  `states`. The generator rules share `generate.rs` and `acid.rs`.

### Known limits

- The flask has no amounts and no concentrations. So there is no
  limiting reagent, an acid is dilute, and an excess of a base does not
  dissolve Al(OH)₃, Pb(OH)₂ or Sn(OH)₂.
- Aluminium reacts with an acid, although its oxide layer makes the real
  reaction slow. Lead metal does not react. Sodium and oxygen give Na₂O,
  and not the peroxide.
- No precipitate for Zn(OH)₂ (the source has no solubility product), for
  a hydrate (CaSO₄·2H₂O, MgCO₃·3H₂O), or for silver ions with hydroxide
  ions.
- A precipitation needs a flask of salts, strong acids and water. A
  weak acid or a base in the flask stops the rule.
- No oxide for Li, K, Ca, Ba, Fe and Sn. No reaction of a metal with a
  halogen. Fluorine does not displace a halide.
- A carbonate and sulfuric acid give only a proton transfer if the
  data do not give the solubility of the sulfate (CaCO₃ + H₂SO₄).
- A combustion gives N₂ from nitrogen and has no product for a halogen,
  so a fuel with a halogen gives no prediction. It gives no soot.
- No complex ions, no electrolysis, no thermal decomposition.

---

## Active plan: wildcard atoms and attachment points

Status: design agreed on 2026-12-15. Step 1 is done. This is decision D11
of `docs/reactions.md`. It starts after step 3 of the prediction plan,
and its step 1 goes before step 4 of that plan, because it changes
`Atom` for every crate.

### Goal

- `*`, `[*:1]` and `[1*]` in SMILES are atoms of a `Molecule`: read,
  write, canonical form, hydrogen counts, aromaticity and substructure
  search.
- The work that needs them: Murcko scaffolds, RECAP and BRICS
  fragmentation, the replacement of a core with the side chains
  returned, and R-group decomposition.

### Facts that shape the plan

- Library code reads `Atom::element` 292 times: 115 comparisons with
  `==` or `!=`, 46 `match` or `matches!`, and 65 calls of a property
  (`symbol` 22, `atomic_number` 12).
- Each property of `Element` is total: `atomic_weight() -> f64`,
  `period() -> Period`. A wildcard has no true value for most of them.
- `mm-parse` rejects `*` in SMILES (`ErrorKind::Wildcard`). SMARTS has
  `*` as `AtomPrimitive::Any`. There is no CXSMILES reader.
- RDKit writes `[1*]` (an isotope on the dummy atom) for BRICS and for
  `ReplaceCore`, and `[*:1]` (an atom map) for R-group decomposition.
  RECAP and BRICS in RDKit are tables of reaction SMARTS with `*` in
  the products.
- `Transform` copies an atom that no template matches without change.

### Decisions

- **B1. A wildcard is an atom with its own kind.** `Atom::element`
  becomes `Atom::kind: AtomKind`, with `AtomKind::Element(Element)` and
  `AtomKind::Wildcard`. `Atom::element()` returns `Option<Element>`.
  `Element` does not change and stays a set of real elements.

  Rejected: `Element::Wildcard`, as in RDKit. It needs a false value
  for each property, and each `_ =>` arm of a `match` accepts it with
  no check. Rejected: attachment points beside the molecule. Stereo,
  canonical ranking, layout, drawing and the SMILES writer already
  handle atoms, and each needs a special case for an attachment point
  that is not an atom (`Neighbour` needs a new variant).
- **B2. A wildcard has no valences.** Its hydrogen count is never
  inferred: it is 0 unless the source states it. It has no limit on its
  bonds. It can have a charge, because SMILES permits `[*+]`.
- **B3. Labels.** `[1*]` is the `isotope` field of the atom. `[*:1]` is
  an atom class beside the molecule, as for every other atom. A
  function that returns attachment points uses the isotope, as RDKit
  does for BRICS, and `write_with_classes` writes the other form.
- **B4. Each consumer decides once, at its boundary.**

  | Crate | A wildcard atom |
  |---|---|
  | `core` canonical ranking | atomic number 0; the isotope separates labels |
  | `core` Hückel, Kekulé | a ring with a wildcard is not aromatic; a wildcard with an aromatic bond is an error at first |
  | `algo` CIP | lowest priority; compare with RDKit |
  | `query` | `*` matches it, an element primitive does not, `[#0]` (new) matches only it |
  | `parse` SMILES | read and written; `*` with no property has no brackets |
  | `parse` Molfile | `R#` and `*` atoms: later |
  | `layout`, `draw` | an atom with the label `*`, or `R1` for label 1 |
  | `fingerprint` | atomic number 0, as RDKit |
  | `descriptors` | weight 0 and `*` in the formula, as RDKit |
  | `rxn` | permitted (B5) |
  | `standardise` | permitted and not changed |
  | `react`, `qm`, `sim`, `space` (conformers), `bio` | an error at the boundary (`Reactant::new`, the basis set, the force field) |

- **B5. Transforms.** An attachment point of an input molecule goes
  through a transform with no new code. D8 changes in one place: a
  product template atom with no map that is written `*` makes a
  wildcard atom, with the isotope that the template states. RDKit has
  the same rule.
- **B6. A new crate, `mm-fragment`,** above `mm-rxn`. RECAP and BRICS
  are tables of RDKit's reaction SMARTS, in their own files with the
  RDKit notice, run with `Transform`.
- **B7. R-group decomposition starts small.** One core, with labelled
  attachment points or with none (then each substituted core atom gets
  a label). If the core has more than one match, the first match in
  canonical order is used. RDKit selects a match by a score over the
  whole set of molecules; the differences go in the list.
- **B8. No CXSMILES in this plan.** Attachment points in CXSMILES need
  a reader for the whole extension block. This is an open item.
- **B9. This work does not change the valence table.** See "Hypervalent
  halogens" below.

### Steps

1. **`AtomKind`** (B1). One mechanical commit with no change of
   behaviour: no code makes a wildcard yet. Each crate of the last row
   of B4 refuses a wildcard at its boundary, except `react` (see
   "Changes to the plan").
2. **SMILES** read and write, the canonical form, hydrogen counts and
   the aromaticity rule. A comparison with RDKit for canonical SMILES
   with wildcards.
3. **Search**: a target with wildcards, `[#0]`, and a `Query` made from
   a molecule in which each wildcard is `*`.
4. **Layout, drawing, fingerprints, descriptors**, each with rows in
   its RDKit comparison.
5. **Transforms** (B5), with rows in `transform_rdkit.rs`.
6. **`mm-fragment`: Murcko scaffolds** and the generic framework.
   These need no wildcard; they are here because of the crate.
   Compare with `MurckoScaffold`.
7. **`replace_core` and `replace_side_chains`**, with the side chains
   returned with `[n*]`. Compare with `ReplaceCore` and
   `ReplaceSidechains`.
8. **RECAP, then BRICS.** Compare with `Recap` and `BRICS.BRICSDecompose`.
9. **R-group decomposition** (B7). Compare with `rdRGroupDecomposition`.
10. **Surfaces**: `mm fragment`, wasm exports, a demo tab, the crate
    map and a README example. Update D8 and D11 of `docs/reactions.md`
    and "The model that everything builds on" above.

### Changes to the plan

- **Step 1: `AtomKind::Wildcard` is the first variant.** The derived
  order then sorts a wildcard before each element, as atomic number 0
  does in the canonical ranking.
- **Step 1: `Formula` counts wildcards** (`Formula::wildcards`) and
  writes them last as `*`, as RDKit does (`C2H5*`). The weight of a
  wildcard is 0.
- **Step 1: `react` gives no error.** `Reactant::new` no longer returns
  a `Result` (the `CheckedMolecule` change of the prediction plan). A
  wildcard goes to the arm for "no role" or "other atom" at each site,
  so it is never a reactive site or a role.
- **Step 1: the errors at the boundary.** `ConformerError::Wildcard`
  in `space`; `qm`, `sim` and the 3D views in `wasm` take a conformer and
  rely on it. `mm_bio::RecogniseError` (`UnknownHydrogens` or
  `Wildcard`) is the new error of the six recognition functions. The
  callers in `mm` and `wasm` still `expect` it. They need an error
  message before step 2 reads `*`.
- **Step 1: `mm_space::stereo::check` is public.** The 3D guess of
  `layout` checks only the stereochemistry, so a molecule with a
  wildcard still gets a layout.
- **Step 1, for later steps:** the label `R1` in `draw` is step 4. The
  Morgan hash of a labelled wildcard (`[1*]`) uses a mass difference of
  0; compare with RDKit in step 4. The CIP rule 2 uses the isotope label
  of a wildcard; compare with RDKit. `descriptors` counts a wildcard as
  neither a heavy atom nor a heteroatom.

### Hypervalent halogens

`Element::normal_valences` gives each halogen the valence 1 only, as
the OpenSMILES organic subset does. `Transform` uses the same table as
a limit, so it refuses a neutral iodine with five bonds (the periodate
row in `crates/standardise/tests/rdkit.rs`).

The table has two uses that need different values: the inference of
hydrogens, and the limit on bonds. The fix is a second table,
`Element::allowed_valences` (1, 3, 5 and 7 for chlorine, bromine and
iodine), used only for the limit. The inference does not change, so no
SMILES reads differently. This is one small commit with no dependence
on wildcards. It is not a step of this plan.

### Open questions

- The CIP priority of a wildcard, and of two wildcards with different
  labels.
- Whether a wildcard in an aromatic ring (`c1cc*cc1`) is needed. RDKit
  reads it.
- Whether `descriptors` should return an error for a wildcard and not
  follow RDKit.
- BRICS has a build direction (`BRICSBuild`). It is not in this plan.

---

## Done plan: MP2 and faster integrals (`mm-qm`)

The user asked for this on 2026-12-15, after step 9 of the electron
clouds plan, below. The work did MP2 first, then the speed.

### Goal

1. **MP2.** The correlation energy of second-order Møller–Plesset
   perturbation theory, for the restricted and the unrestricted
   method, with all electrons or with a frozen core. The result also
   gives the same-spin and opposite-spin parts, so that a caller can
   calculate SCS-MP2. The CLI and the demo offer MP2.
2. **Speed.** Less time for the two-electron integrals of the basis
   sets with general contractions (cc-pVDZ, cc-pVTZ, def2-TZVP), and
   for the eigenvalues of large matrices. The results must not change.

### MP2 design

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

### What was checked for MP2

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

### Speed design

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

### What was checked for the speed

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

---

## Done plan: electron clouds (`mm-qm`)

### Goal

Calculate the electron density and the orbitals of any simple molecule,
and display them as surfaces. `mm-qm` started as restricted
Hartree–Fock in STO-3G with s and p functions only, in one piece. The
plan makes its parts replaceable, adds d functions and higher, and adds
the values on a lattice. The display is the last part.

### Steps

Steps 1 to 9 are done.

1. Done (`edad5b3`). `BasisSet` trait and `Shell`. A shell has an
   angular momentum and any number of primitives. `Sto3g` implements
   the trait.
2. Done (`acad34f`). Integrals for Cartesian Gaussians of any angular
   momentum up to g (`HIGHEST_ANGULAR_MOMENTUM`). `BasisTable` reads a
   table in the NWChem format. The crate includes 6-31G and 6-31G*.
   `hartree_fock_in` takes a basis set.
3. Done (`14f2393`). `Integrals` and `Repulsion` traits. The SCF
   procedure uses only these traits. `GaussianIntegrals` and
   `StoredRepulsion` implement them. `System` is the nuclei and the
   number of electrons. `hartree_fock_with` takes a `System` and any
   `Integrals`. The Fock matrix build uses the symmetry of the
   two-electron integrals.
4. Done (`8531c56`). `HartreeFock` keeps the orbital coefficients.
   `density_at` and `orbital_at` return values at a point.
5. Done (`219cdbd`, `a6e510d`). `Lattice`, the `Samples` trait for the
   destination of the lattice values, `Volume` (in memory), `CubeFile`
   and `write_cube`. `mm shape` has `--basis` and `--density`.
6. Done (`e729e9f`, `1549c14`, and the commit that adds `--surface`).
   `Lattice`, `Volume` and `Samples` moved to `mm-space`.
   `mm_space::isosurface` makes a `Mesh` from a `Volume` by marching
   tetrahedra. `Mesh::write_obj` writes the OBJ format. `mm shape` has
   `--surface` and `--level`.
7. Done. The wasm exports and a WebGL view in the demo page. The plan
   is "Step 7: surfaces in the demo page", below.
8. Done (`befd0a0`, and the commit that adds the basis sets to the CLI
   and the demo). `Form` (Cartesian or spherical) on `BasisSet`, read
   from the `BASIS` line of a table. `spherical.rs` gives the real solid
   harmonics of each shell as combinations of the normalised Cartesian
   functions. `GaussianIntegrals` calculates every integral over the
   Cartesian functions and transforms it. The crate includes cc-pVDZ,
   cc-pVTZ and def2-TZVP. See "Step 8: spherical functions", below.
9. Done (`b315980`, and the commit that adds the spin to the CLI and
   the demo). Unrestricted Hartree–Fock, for radicals and for molecules
   such as O₂. `System` has a `Multiplicity`. A singlet uses the
   restricted method and every other multiplicity the unrestricted
   method. See "Step 9: unrestricted Hartree–Fock", below.

### Step 7: surfaces in the demo page

The user agreed the plan on 2026-12-15, with the WebGL overlay (step d)
first. Steps a to e and g are done (`63ae7d3`, `f0bf0ac`, `e65abba`, and the
commit that adds the potential). Step f is not needed: on 2026-12-15 the
user looked at the orbitals and said that the overlay looks fine.

#### Goal

A new tab of the demo page, "orbitals". The user gives a small
molecule as SMILES and selects a basis set. The page shows the
molecule as balls and sticks, with the surface of the electron density
or the two lobes of one orbital. The user can turn and zoom the view,
select any orbital from a list with its energy, and change the level of
the surface.

#### Facts that shape the plan

- The 3D view of the page (`scene()` in `demo/index.html`) is a 2D
  canvas. It paints balls and sticks from back to front. It has no
  depth buffer and no WebGL. The page uses no library.
- The module has no `wasm-bindgen`. Each export takes UTF-8 bytes and
  returns JSON (`crates/wasm/src/lib.rs`). A `Relaxation` keeps state
  between calls with a handle, and runs in a worker
  (`js/relax-worker.js`).
- The Space tab shows components of the CCD. Most of them are too large
  for Hartree–Fock in a browser: AMP has about 140 functions in STO-3G,
  so the stored integrals need about 400 MB.
- `Relaxation::start` already makes 3D coordinates from SMILES: a 3D
  guess from the layout, hydrogens, then UFF.
- Hartree–Fock has no forces, so it cannot optimise a geometry.

#### Steps

a. **A calculation with a handle, in Rust.** A new module
   `crates/wasm/src/orbitals.rs`, with a dependency on `mm-qm`. A
   `Calculation` starts from SMILES and a basis set. It makes the
   geometry as a relaxation does and minimises it with UFF to
   convergence. Put the shared part of `Relaxation::start` in one
   function. It then runs Hartree–Fock and keeps the `HartreeFock`. The
   first report has the atoms, the bonds, the energy, the orbital
   energies, the number of occupied orbitals, the Mulliken charges, the
   dipole and the number of basis functions. A molecule with more than
   `MAX_FUNCTIONS` basis functions is refused before the SCF starts
   (100 functions need about 100 MB). `mm-qm` needs a count of the
   functions of a basis set for a system, if it does not have one.
b. **Surfaces on request.** `Calculation::surface(field, level,
   spacing)` samples the density or one orbital on a lattice around the
   atoms and returns the meshes as JSON with flat arrays: `positions`,
   `normals` and `triangles`. An orbital gives two meshes: the positive
   lobe, and the negative lobe from the negated volume. A new level or
   a new orbital does not run the SCF again. Native tests check the
   JSON, the size limit, and that the HOMO of water has two lobes.
c. **The exports and the JavaScript.** `mm_qm_start(ptr, len, basis)`,
   `mm_qm_surface(handle, field, level, spacing)` and
   `mm_qm_free(handle)`, with wrappers in `mini-mol.js` and types in
   `mini-mol.d.ts`. A worker `js/orbitals-worker.js` runs the
   calculation, because the SCF and the lattice take seconds. It sends
   the arrays of the meshes as transferable `Float32Array` and
   `Uint32Array`. A call into the module cannot stop part way, so the
   page stops a calculation in progress by terminating the worker and
   starting a new one.
d. **A WebGL surface over the balls and sticks.** A WebGL canvas
   on top of the 2D canvas of `scene()`, with the same rotation, scale
   and zoom. `scene()` gives its rotation and scale to the overlay. The
   surface is translucent, with diffuse light and a brighter edge. The
   overlay draws the back faces first and then the front faces, so
   that the blending is approximately correct without sorting.
   The known fault: the surface always covers the atoms, also where
   it is behind them. A density surface contains all the atoms, so the
   fault does not show. The lobes of an orbital can look wrong.
e. **The tab.** SMILES input with examples (water, formaldehyde,
   ethene, formic acid, benzene), the basis set, the list of orbitals
   with their energies and HOMO and LUMO marked, "density" as the
   first item, and a level slider. A change of the slider asks the
   worker for a new surface only. A summary shows the energy, the
   dipole and the time of each part.
f. **If the fault of step d is bad: balls and sticks in WebGL.**
   Draw atoms as spheres and bonds as cylinders in the same WebGL
   canvas, with one depth buffer. Do this only if the orbitals look
   wrong in step e.
g. **Done: colour the density surface by the electrostatic
   potential.** `Field::Density(Shading::Potential)` (code −2) adds the
   potential at each vertex, and the tab has a "colour by potential"
   button. The user decided on 2026-12-15 that the CLI needs no
   `--orbital`.

#### Decisions of the draft

- **A new tab with SMILES, not the Space tab.** Most CCD components are
  too large. Small molecules from SMILES are fast and show the orbitals
  that a chemist knows (the π orbitals of ethene and benzene).
- **The geometry comes from UFF.** Hartree–Fock has no forces. A UFF
  geometry is sufficient for a picture.
- **The limit is a number of basis functions**, not of atoms, because
  the memory and the time depend on the functions.
- **The mesh is made in Rust**, with `mm_space::isosurface`. The page
  only draws it.
- **JSON with flat arrays first.** The density of water in 6-31G* has
  about 4000 vertices and 8000 triangles: about 50 000 numbers.
  Measure the time to make, send and parse the JSON. Add a binary
  result only if that time is a significant part of the total.
- **WebGL 1 or 2 with no library**, as the rest of the page has no
  library.

#### Acceptance

- Native tests of steps a and b pass.
- In a browser: water, ethene and benzene in STO-3G, and water in
  6-31G*, show the density and every orbital. The HOMO of ethene is a π
  orbital with one lobe above and one below the plane of the molecule.
- The plan records, for each of those molecules, the time of the SCF,
  of the lattice, of the mesh and of the transfer, and the change in
  the size of the module.

#### Open questions

- The value of `MAX_FUNCTIONS`. It is 100. The SCF time increases as
  N⁴, so 100 functions take about 30 s (from benzene in 6-31G, 66
  functions, 5.7 s). The page has a stop button, so 100 stays until
  someone finds the wait too long. The basis sets of step 8 have more
  primitives for each function: formaldehyde in cc-pVTZ, 88 functions,
  takes 33 s.

#### Changes to the plan

- **The overlay draws only the nearest front face**, not the back faces
  and then the front faces. A first pass writes the depth of the front
  faces, and a second pass blends the colour of the faces at that
  depth. The result needs no sorting and shows no inner faces. A lobe
  behind another lobe shows only where the front lobe does not cover
  it.
- **`mm-qm` needed no change.** `GaussianIntegrals::new` does not
  calculate the two-electron integrals, so `integrals.size()` counts the
  functions before the expensive part.
- **No time of the lattice and of the mesh separately in the browser.**
  The module has no clock. The worker measures each call, and the native
  numbers below separate the parts.
- **The potential is interpolated from a coarse lattice.** The exact
  potential costs an integral over each pair of basis functions, for
  each vertex: 2.1 s for the 11 876 vertices of benzene in STO-3G
  (native, release). `Calculation` calculates it only at the corners of
  the cubes of a lattice with a spacing of 0.3 Å that contain a vertex,
  and interpolates. This takes 0.63 s. The error against the exact
  values, with the same surfaces:

  | molecule | basis | range | largest error | RMS error |
  |---|---|---|---|---|
  | water | STO-3G | ±48 | 1.5 | 0.55 |
  | formic acid | 6-31G | ±90 | 3.0 | 0.56 |
  | benzene | STO-3G | ±14 | 1.0 | 0.47 |
  | acetate | STO-3G | ±201 | 1.8 | 0.50 |
  | methylammonium | STO-3G | ±182 | 3.0 | 0.59 |

  (kcal/mol). A spacing of 0.4 Å is twice as fast, but its largest
  error for benzene is 2.1, 15% of the range.
- **The colour scale of the potential is the 95th percentile of |V|**,
  not the largest value, and the surface is more opaque (0.8) than the
  other surfaces. With the largest value, one vertex at the tip of a
  lone pair made the rest of the surface pale.
- **`OrbitalsWorker` compiles the module once** and gives the compiled
  module to each new worker, so a stop does not fetch the module again.

#### What was checked in step 7

- Native tests of `Calculation` (`crates/wasm/src/orbitals.rs`) and of
  the exports through their handles (`crates/wasm/src/lib.rs`).
- The wrapper `mini-mol.js` in Node 2026-12-15, with the release
  module. The time of the SCF, then of the density surface and the two
  HOMO surfaces at a spacing of 0.2 Å:

  | molecule | basis | functions | SCF | density | HOMO |
  |---|---|---|---|---|---|
  | water | STO-3G | 7 | 0.01 s | 0.03 s | 0.04 s |
  | water | 6-31G* | 19 | 0.03 s | 0.03 s | 0.05 s |
  | ethene | STO-3G | 14 | 0.03 s | 0.04 s | 0.06 s |
  | formaldehyde | 6-31G | 22 | 0.08 s | 0.05 s | 0.07 s |
  | benzene | STO-3G | 36 | 1.46 s | 0.15 s | 0.19 s |
  | benzene | 6-31G | 66 | 5.74 s | 0.33 s | 0.28 s |

  The density of benzene has about 24 000 triangles. JSON was not a
  significant part of the time, so the module has no binary result.
- The module grew from 2.24 MB to 2.37 MB.
- The tab in headless Chrome (Playwright, SwiftShader WebGL), light and
  dark themes: the density of ethene; the HOMO of ethene is a π orbital
  with a positive lobe on one side of the plane and a negative lobe on
  the other; the HOMO and HOMO−1 of benzene have the same energy, and so
  do the LUMO and LUMO+1; the LUMO of formaldehyde is the C=O π*
  orbital with a node between C and O. Stop during benzene in 6-31G,
  then a new calculation, works. The errors of a radical, of text that
  is not SMILES, of too many functions and of iron show in the page.
- The potential in headless Chrome: water, formic acid and benzene show
  red at the lone pairs of oxygen and over the π faces of benzene, and
  blue at the hydrogens. Benzene in STO-3G takes 0.9 s for the surface
  with the potential. With the potential on, an orbital still shows its
  two lobes, and the plain density comes back when it is off.
- Not checked: a browser with a real GPU, and Firefox and Safari.

### Step 8: spherical functions

The user asked for step 8 on 2026-12-15.

#### Decisions

- **Transform the Cartesian integrals; do not calculate spherical
  integrals.** `GaussianIntegrals` keeps its Cartesian functions and a
  `Transform` (`spherical.rs`). Each one-electron matrix is `Tᵀ M T`.
  The two-electron integrals stay Cartesian: `StoredRepulsion`
  transforms the density to the Cartesian functions (`T D Tᵀ`) and the
  Coulomb and exchange matrices back. This is exact, and the SCF and
  the `Integrals` traits do not change. The cost is that a spherical
  basis set takes the time and the memory of its Cartesian form.
- **The form belongs to the basis set**, as in the NWChem format.
  `BasisSet::form` is a required method. `BasisTable` reads `SPHERICAL`
  from the `BASIS` line and is Cartesian otherwise, as NWChem is.
  `BasisTable::with_form` changes it. The 6-31G file says `SPHERICAL`,
  which has no effect because it has no d shells.
- **The solid harmonics come from a recurrence, not from tables.** The
  recurrences of Helgaker, Jørgensen and Olsen (6.4.70 to 6.4.72) give
  the polynomials for any `l`. Each spherical function is then
  normalised from the integrals of the monomials, so the constants of
  the polynomials do not matter. The order is `m = -l, ..., l`, except
  that a p shell keeps the order x, y, z. A Cartesian basis set, or a
  spherical one with only s and p shells, has `Transform::Identity`.
- **cc-pVDZ is included as well.** It is the cheapest spherical basis
  set, so it is useful for the tests and in the demo.
- **The wasm limit counts Cartesian functions.** `MAX_FUNCTIONS` is
  about memory, and the stored integrals are over the Cartesian
  functions. `GaussianIntegrals::cartesian_size` gives the number. The
  message gives both numbers when they differ.

#### What was checked in step 8

- The real solid harmonics of degree 0 to 4 have a Laplacian of zero
  and `2l + 1` members. The spherical functions of d, f and g shells
  are orthonormal with the real overlap integrals.
- Against PySCF 2.15.0 with `cart=False` and the same table files, with
  the limits of the other basis sets: all 23 reference molecules in
  cc-pVDZ in a one-off run (67 s in the test profile). The tests keep
  10 molecules in cc-pVDZ, 8 in def2-TZVP and 5 in cc-pVTZ, because of
  the time. `hf_basis.py` still makes the 6-31G* file byte for byte.
- The Cartesian form of cc-pVDZ gives water one more function and a
  lower energy than the spherical form.
- `mm shape --basis cc-pvtz` on water at the experimental geometry
  gives −76.057249 hartree.
- The wrapper `mini-mol.js` in Node 2026-12-15, with the release
  module. The time of the SCF, then of the density surface and the
  HOMO surfaces at a spacing of 0.2 Å:

  | molecule | basis | functions | SCF | density | HOMO |
  |---|---|---|---|---|---|
  | water | cc-pVDZ | 24 | 0.15 s | 0.06 s | 0.07 s |
  | water | def2-TZVP | 43 | 1.18 s | 0.10 s | 0.13 s |
  | water | cc-pVTZ | 58 | 4.76 s | 0.15 s | 0.13 s |
  | ethene | cc-pVDZ | 48 | 2.80 s | 0.15 s | 0.16 s |
  | ethene | def2-TZVP | 86 | 16.1 s | 0.34 s | 0.21 s |
  | formaldehyde | cc-pVTZ | 88 | 33.2 s | 0.33 s | 0.22 s |

  Benzene in cc-pVDZ is refused: 114 functions, 120 Cartesian. The
  module is 2.57 MB. The three tables are 89 kB of text.
- Not checked: the new basis sets in a browser.

### Step 9: unrestricted Hartree–Fock

The user asked for step 9 on 2026-12-15.

#### Decisions

- **The multiplicity selects the method.** `System::with_multiplicity`
  sets it. The default is the lowest for the number of electrons: a
  singlet for an even number and a doublet for an odd number. A singlet
  uses the restricted method, and every other multiplicity uses the
  unrestricted method. There is no restricted open-shell method (ROHF)
  and no unrestricted singlet.
- **One SCF loop for both methods.** A `Channel` is a set of orbitals
  with its occupations and the factor of its exchange matrix. The
  restricted method has one channel, with two electrons in each
  orbital. The unrestricted method has one channel for each spin. DIIS
  extrapolates all channels with one set of weights.
- **Several starts for the unrestricted method.** The start from the
  core Hamiltonian converged to an excited state for NH₂ and HO₂. The
  SCF now starts from a field with spin-averaged occupations. Then it
  tries the aufbau occupation, and for each singly occupied orbital an
  occupation in which a beta electron of the highest doubly occupied
  orbital moves to that orbital. Each candidate converges to loose
  limits (`START`), and the lowest energy continues to the full limits.
  A selection by the energy at the start failed for HO₂. A move into an
  empty orbital never gave the lowest state, so the SCF does not try it.
- **The API keeps the alpha orbitals as the default.** `orbitals(Spin)`
  gives the orbitals of one spin. In the restricted method both spins
  give the same orbitals. `homo` and `lumo` take the highest occupied
  and the lowest empty orbital of both spins. `spin_density_at`,
  `mulliken_spins` and `spin_squared` are new.
- **The wasm exports take a spin.** `mm_qm_start` takes a multiplicity
  (0 for the lowest). `mm_qm_surface` takes a spin (0 for alpha, 1 for
  beta), and the field code −3 is the spin density. The spin density
  gives two meshes, as an orbital does.

#### What was checked in step 9

- Against PySCF 2.15.0 `UHF`, with the lower energy of its `1e` and
  `minao` starts: 11 open-shell molecules in STO-3G and in 6-31G*, and
  9 in cc-pVDZ (`tests/unrestricted.rs`). The energy, ⟨S²⟩, the orbital
  energies of each spin, the Mulliken charges and spin populations, the
  dipole, and the density and spin density at points agree. The
  molecules are Li, the N quartet, NH₂, CH₃, the CH₂ triplet, the O₂
  triplet, HO₂, HCO, NH₃⁺, SiH₃ and PH₂, at perturbed geometries. Atoms
  and linear radicals with a degenerate π shell (OH, NO, SH, the O atom)
  are not in the set, because the values at points depend on the choice
  among degenerate orbitals. The H atom has a separate test, because
  PySCF uses a different code for one electron.
- The restricted references in STO-3G, 6-31G, 6-31G* and the spherical
  basis sets still pass.
- `mm shape` on O₂ (1.21 Å) with `--multiplicity 3` gives −147.634049
  hartree and ⟨S²⟩ 2.003, and `--multiplicity 2` is refused.
- The wrapper `mini-mol.js` in Node, with the release module: the
  methyl radical and the O₂ triplet in STO-3G take 0.01 s, HO₂ in
  6-31G* 0.39 s and the CH₂ triplet in cc-pVDZ 0.16 s. A spin density
  surface takes 0.03 to 0.10 s.
- The demo page in headless Chromium: the methyl radical and triplet O₂
  examples, the spin density, a beta orbital, and the error for a
  singlet methyl radical. The page has no errors.

#### Limits

- No ROHF and no broken-symmetry singlet. A singlet biradical gets the
  restricted method.
- The SCF can still find an excited state if no candidate start leads
  to the ground state.
- The allyl radical in STO-3G has ⟨S²⟩ 1.05 against 0.75 for a pure
  doublet. Spin contamination of this size is normal for UHF and is
  shown in the report.

### Decisions

- **No trait for one basis function.** Integrals are over pairs and
  quartets of functions, and the speed comes from data that a pair
  shares (`Pair` in `mcmurchie_davidson.rs`). The seam is the whole set
  of integrals (`Integrals`), so another function type or another
  integral method is a new implementation of that trait.
- **`Repulsion` returns J and K, not the integrals.** An implementation
  can store the integrals, calculate them for each call, or fit the
  density. Unrestricted Hartree–Fock and density functional methods
  need J and K separately.
- **No trait for the method.** Restricted and unrestricted Hartree–Fock
  share one SCF loop and differ only in their channels (step 9). Design
  a trait when a method needs a different loop, such as density
  functional theory.
- **Cartesian functions first.** 6-31G* is defined with six Cartesian d
  functions, so it needs no transform. Each Cartesian function is
  normalised separately. PySCF does not normalise them this way, but
  the energy, the charges, the dipole and the density do not depend on
  the normalisation of one function.
- **`HartreeFock<I = GaussianIntegrals>`.** The default type keeps the
  callers of `hartree_fock` unchanged.
- **Basis set data is a file, not Rust.** The tables of 6-31G and
  6-31G* are the NWChem-format files of the Basis Set Exchange, in
  `crates/qm/src/basis/`. STO-3G is still the table in `basis.rs`.
- **The reference script reads the same table files.** The tables of
  PySCF differ from those of the Basis Set Exchange in the last
  digits, which changes the energy by about 10⁻⁷ hartree.
  `crates/qm/tests/data/hf_basis.py` gives PySCF the files that the
  crate includes.
- **The density is in atomic units** (electrons per cubic bohr), and
  points are in ångströms, as in the other crates. Cube files and the
  usual surface values (0.002) use atomic units.
- **A `Samples` destination owns its lattice.** `sample` reads the
  lattice from the destination, so the values and the lattice cannot
  disagree.
- **The lattice type is `Lattice`, not `Grid`.** `mm_space::Grid` is
  the neighbour search grid.
- **`Lattice`, `Volume` and `Samples` are in `mm-space`.** They do not
  depend on chemistry, and the surface code of step 6 uses them. They
  were in `mm-qm` until step 6. `mm-qm` does not export them again:
  each type has one path.

- **Marching tetrahedra, not marching cubes.** Each cube is six
  tetrahedra on its main diagonal (the Freudenthal division). The field
  is linear in a tetrahedron, so no case is ambiguous and the method
  needs no table of cases. Adjacent cubes divide their shared faces the
  same way, so the mesh has no holes. The cost is about twice as many
  triangles as marching cubes.
- **The winding of a triangle comes from the midpoints of its edges.**
  A lattice value equal to the level puts a vertex on a point of the
  lattice and can give a triangle with zero area. Its winding from its
  own vertices is then arbitrary. The midpoints always make a triangle
  with an area, on the same side of each corner.
- **A point is inside if its value is larger than the level.** The
  normals and the front of each triangle point to the lower values,
  which is out of the density. For the negative lobe of an orbital,
  make a volume of the negated orbital.
- **`isosurface` takes a complete `Volume`, not a `Samples` stream.**
  The normals use the values on both sides of a point, so a stream
  needs three planes of the lattice in memory. A `Volume` of 100³
  points is 8 MB, which is acceptable. Make a streaming builder if the
  memory becomes a problem.

### What was checked

- Against PySCF 2.15.0, on the 23 molecules of
  `crates/qm/tests/data/hf_reference.txt`: the energy within 10⁻⁷
  hartree, orbital energies and Mulliken charges within 10⁻⁵, the
  dipole within 10⁻⁴ D, the potential and the density at one point
  within 10⁻⁶. All 23 pass in STO-3G and 6-31G. In 6-31G*, 21 are in
  the test: acetate and methanethiol are left out because they take
  most of the time. Both passed in a one-off run on 2026-12-14.
- A cube file of water in 6-31G* from `mm shape --density`, read by
  the cube reader of PySCF: the values agree with the density of PySCF
  at the same points within 1 part in 10⁴, which is the precision of
  the positions and values in the file.
- The lattice sum of the density of H₂ gives 2 electrons within 0.01.
- The isosurface of a sphere, a torus, and the density of water at
  0.002: each edge is in two triangles with opposite directions. The
  Euler characteristic is 2 for the sphere and 0 for the torus. The
  enclosed volume of the sphere agrees with 4πr³/3 within 1%, and the
  normals agree with the radial direction. The surface of water in
  6-31G* from `mm shape --surface` has 8248 triangles and encloses
  21.3 Å³. On 2026-12-15 the user opened that OBJ file in a viewer. The
  shape was as expected: the oxygen with a bump for each hydrogen.
- f shells were checked in step 8, against PySCF in cc-pVTZ and
  def2-TZVP. g shells are checked only for their orthonormality: no
  included basis set has g functions.
- The commits of steps 1 to 5 passed `cargo fmt`, clippy for the
  workspace, and the tests of `mm-qm`, `mm` and the README examples.
  The tests of the whole workspace were not run locally. CI runs them.

### Known limits

- The integrals and the iterations of the SCF take about equal time.
  Each iteration reads every stored integral. The unrestricted method
  reads them once for each spin. An incremental Fock build, or one pass
  for both spins, are the next gains.
- A shell that uses only some of the primitives of a general
  contraction is a separate block, so its primitive integrals are
  calculated again.
- A spherical basis set costs the time and memory of its Cartesian
  form (step 8).
- All two-electron integrals are stored: about N⁴/8 numbers for N
  functions. 100 functions need about 100 MB.
- `density_at` costs N² for each point. An evaluation from the
  occupied orbitals costs less, if lattice sampling becomes slow.

---

## Done plan: analytic gradients for Hartree–Fock (`mm-qm`)

The work was done on 2026-12-19.

### Goal

`HartreeFockPotential` returns forces from one gradient calculation,
not from 6N + 1 calculations of the energy. A step of a minimisation or
of dynamics then costs one SCF and one gradient.

### Design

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

### Changes to the plan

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

### What was checked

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

### Limits that remain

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

---

## Future work

Each subject here needs its own plan before work starts. The notes
record what is already known.

### Reactions and graph editing

`docs/reactions.md` is the plan, and it is done: the `Reaction`,
`ReactionQuery` and `Transform` types in `mm-rxn`, reaction SMILES,
search in reactions, the application of a transform, the small edit
operations, and the search for a synthesis route. Its last three
sections list the changes to the plan, what was checked, and the open
items.

Two plans above continue this work. "Reaction prediction
(`mm-predict`)" covers prediction and the cost of a route step.
"Wildcard atoms and attachment points" covers wildcard atoms, Murcko
scaffolds, BRICS and RECAP fragmentation, R-group decomposition, and
the replacement of a core with the side chains returned. The second
plan also records the fix for hypervalent halogens, which is separate
work.

The normalisation rules of `mm-standardise` are now transforms
(2026-12-15). `normalise` reads RDKit's reaction SMARTS with
`Transform::parse` and runs them on each connected component. The
hand-written tables of changes and `rules.rs` are gone. The work found
two gaps in `Transform`, now fixed or recorded in `docs/reactions.md`:
an aromatic ring system with a changed atom gets a new Kekulé form, and
a neutral iodine with five bonds is refused (one row of the RDKit
comparison).

### Open items of inorganic reactions

These remain from the plan "inorganic reactions". The section "Known
limits" of that plan has the reasons.

- Amounts and concentrations: a limiting reagent, an excess of a base
  that dissolves an amphoteric hydroxide, concentrated acids, the Nernst
  equation.
- An acid with a pKa of 5 or more, an acid with a charge, and a base
  that is not a salt, as balanced equations. The proton-transfer rules
  give these now. The hydronium ion (`[OH3+]`) as the written form of an
  acid.
- A flask with an acid, a base and a salt gives only the neutralisation,
  and not the precipitate that can follow.
- A metal and a halogen, sulfur or nitrogen. The peroxides and
  superoxides of the metals of groups 1 and 2.
- Complex ions, electrolysis and thermal decomposition.
- Rows that the data tables lack: Zn(OH)₂, the hydrates, Ag₂O, an oxide
  for Li, K, Ca, Ba, Fe and Sn.

### Open items of fingerprints and similarity

These remain from the fingerprints and similarity plan.

- D12 is not confirmed. A generator uses the molecule as the caller
  gives it, and does not rewrite it as RDKit's sanitisation does
  (pentavalent nitro, perchlorate). Call `mm_standardise::cleanup`
  first to get the bits of RDKit for such input.
- The aromaticity model of mini-mol differs from RDKit for azulenes,
  porphyrins, flavins, borazine and arsole. 59 of 9,996 PubChem
  compounds (0.59%) have a different ECFP4 bit. Below 1%, so no second
  perception was added. If this changes, add RDKit's model as an option
  of `Prepared` only.
- 101 of the 9,996 PubChem compounds (1.0%) differ because RDKit's
  Molfile reader keeps a hydrogen atom that defines the stereo of an
  imine, or that sits on an oxonium. mm-parse makes it an implicit
  hydrogen.
- Chirality bits follow the true CIP labels, not RDKit's legacy labels
  (D5).
- A click on a Morgan bit in the "similarity" tab of the demo was not
  tested in a browser.
- With no first pick, `max_min` picks item 0 first. RDKit picks a
  random item.

### Open items of `mm-react`

These remain from the reactivity perception plan.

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

### Other gaps, not planned

For the record, from a comparison with RDKit in December 2026:
conformer generation by distance geometry (ETKDG) and MMFF94;
stereoisomer enumeration; stereo beyond tetrahedral and double
bonds; radicals, dative bonds and wildcard atoms in `mm-core`; maximum
common substructure; SMARTS writing; pharmacophore features and shape
overlay; InChI; Python bindings; serialisation; parallel bulk
operations.
