# Plan: future work

This file records the guidance that applies to any large piece of work
in mini-mol, the active plans, and the notes on work that is not
started yet. There are two active plans, below: "The course of a flask
(`mm-predict`)" and "Wildcard atoms and attachment points".

The done plans are in `docs/plans/` and in git history. Their decision
records explain why the code is shaped as it is. Read the relevant part
before you change that code:

- Reaction prediction (`mm-predict`): `docs/plans/reaction-prediction.md`.
  This explains the rules, the score and its scale, the named
  reactions, and the validation on the USPTO sample.
- Inorganic reactions (`mm-predict`): `docs/plans/inorganic-reactions.md`.
  This explains the generator rules, the ionic view of a molecule, the
  sources of the potentials and the solubility products, and the
  acid-base rules.
- MP2 and faster integrals (`mm-qm`): `docs/plans/qm-mp2.md`.
- Electron clouds (`mm-qm`): `docs/plans/qm-electron-clouds.md`.
- Analytic gradients for Hartree–Fock (`mm-qm`):
  `docs/plans/qm-gradients.md`.

The older plans are only in git history:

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

## Active plan: the course of a flask (`mm-predict`)

Status: written on 2026-12-19. Steps 0 to 6 are done. Step 7 is not
started. The four open questions have answers: see "Answers to the
open questions".

### Goal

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

### Read first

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

### Rules for the agent that does this work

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

### Decisions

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

### Steps

#### Step 0. Put this plan in `PLAN.md` (done)

Done on 2026-12-19. The same commit moved the done plans to
`docs/plans/`.

#### Step 1. Competitions (F1, C1 to C3)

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

#### Step 2. Ions in water react fast (F2, C4, C5)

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

#### Step 3. Driving force (F3, C6)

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

#### Step 4. Bystanders and free ions (C11)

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

#### Step 5. Amounts and the course (F4, C7 to C10)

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

#### Step 6. Surfaces of the course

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

#### Step 7. Close the plan

Fill "What was checked" and "Known limits". Move the plan to
`docs/plans/course-of-a-flask.md` with the heading "Done plan", as the
other done plans are. Update the first paragraph and the list of done
plans of `PLAN.md`, and the items of "Open items of inorganic
reactions" that this plan closes. Push.

### Known limits to record (do not fix in this plan)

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

### Changes to the plan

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

### What was checked

Nothing yet.

### Answers to the open questions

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

Two plans continue this work. "Reaction prediction (`mm-predict`)", in
`docs/plans/reaction-prediction.md`, covers prediction and the cost of
a route step.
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
limits" of `docs/plans/inorganic-reactions.md` has the reasons. The
active plan "The course of a flask" covers amounts and a limiting
reagent.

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
