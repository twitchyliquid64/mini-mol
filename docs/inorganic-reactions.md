# Inorganic reactions: combustion, precipitation, metals and displacement

This note records a gap in reaction prediction (`mm-predict`) and what it
takes to close it. It is not a phase plan yet. Write the plan when the
work starts, and make the decisions in "Decisions to make first" with the
user before any code.

Status: not started (2026-12-16).

## The gap

`mm-predict` predicts the simple reactions of school chemistry for
organic molecules, and acid–base reactions. It does not predict four
classes of school reactions that are not organic:

| Class | Examples | What `predict` gives now |
|---|---|---|
| Combustion | CH₄ + 2 O₂ → CO₂ + 2 H₂O; propane, ethanol, glucose | No prediction. |
| Precipitation | AgNO₃ + NaCl → AgCl(s) + NaNO₃; BaCl₂ + Na₂SO₄; Pb(NO₃)₂ + 2 KI; CuSO₄ + 2 NaOH → Cu(OH)₂(s) | No prediction. |
| Metal + acid | Zn + 2 HCl → ZnCl₂ + H₂(g); Mg + H₂SO₄; Cu + HCl gives nothing | No prediction. |
| Displacement (redox) | Zn + CuSO₄ → ZnSO₄ + Cu; Cl₂ + 2 KBr → 2 KCl + Br₂; Fe + CuSO₄ | No prediction. |

Related reactions that belong to the same work:

- a metal and water (2 Na + 2 H₂O → 2 NaOH + H₂), and a metal and oxygen
  (2 Mg + O₂ → 2 MgO). The rule "reaction with an alkali metal" covers
  the first for Li, Na and K, but it does not give the H₂ (see "What
  mini-mol has now");
- a gas from an ammonium salt and a base (NH₄Cl + NaOH → NH₃(g)), and
  from a sulfite and an acid (SO₂);
- the tests for metal ions with sodium hydroxide (coloured hydroxide
  precipitates), which are precipitations.

A user who tries school chemistry in the CLI or the demo meets these
reactions early. Each answer must be correct or empty: a wrong product
is worse than no prediction.

## What mini-mol has now

Read these files first. The facts here are from commit `819150d`.

**The pipeline.** `predict` (`crates/predict/src/predict.rs`) takes a
`Flask` (molecules, which can react, and reagents, which select rules by
their roles) and a `RuleSet`. Each `Rule` (`crates/predict/src/rule.rs`)
is a forward `Transform` (reaction SMARTS, `crates/rxn/src/transform.rs`),
the reagent roles that it needs (`Requirements`, a list of `Need`), and
the template atoms that its score uses (`Sites`). `predict` runs each
rule on the molecules in any order, scores each outcome
(`crates/predict/src/score.rs`), removes equal reactions, and returns the
outcomes in order of share. The score is an estimate of the log₁₀ of a
relative rate, and is a sum of named `Term`s. All rules share one scale.
The crate documentation (`crates/predict/src/lib.rs`) describes the scale.

**The rules.** `NAMED_REACTIONS` (`crates/predict/src/named.rs`) is a
table of about 46 named reactions, each with a handwritten forward
template. `RuleSet::standard` (`crates/predict/src/rules.rs`) is the
forward rule of each named reaction, then the proton-transfer rules
(`crates/predict/src/proton.rs`).

**What already works for ions.** These parts are a base for the new work:

- Proton transfer (`proton.rs`, `Sites::ProtonTransfer`). An acid of one
  molecule gives a hydrogen to a base of another molecule if the pKa
  difference is positive. The pKa values come from `mm_react::acidity`
  (`crates/react/src/acidity.rs`, table in
  `crates/react/src/data/acidity.rs`, with a source for each row). A
  hydrogen carbonate that gains a hydrogen gives CO₂ and water in one
  step. This covers neutralisation and acid + carbonate.
- Spectator ions (`with_spectators` in `predict.rs`). A charged component
  of a reactant that the reaction does not change becomes a product. So
  HCl + NaOH gives `[Cl-].O.[Na+]`, and the charges balance.
- `mm_react::reagent` (`crates/react/src/reagent.rs`) gives the roles of
  a reagent. It contains `ionised`, a private function that splits ionic
  bonds to metals (`Cl[Ag]` to `[Ag+].[Cl-]`), and `spectators`. It has a
  table of known reagents (`crates/react/src/data/reagents.rs`).
- The rule "reaction with an alkali metal" (`named.rs`) is a template:
  `[OX2;!H0:1].[Li,Na,K;+0:2]>>[-:1].[+:2]`. It gives the alkoxide or the
  hydroxide and the metal cation. It loses the hydrogen, so no H₂ is a
  product.

**The tests.** `crates/predict/tests/data/school.tsv` has 67 flasks of
school chemistry, with the expected first rule and product, or `-` for no
prediction. `crates/predict/tests/school.rs` runs them and asserts the
number of rows. `crates/predict/tests/uspto.rs` measures the rules on 607
reactions from patents: the counts (recognised 468, top-1 565, top-3
607) must not decrease, and the rows that miss rank 1 must be in
`MISSES`.

## Why the template model cannot do these reactions

1. **The products do not come from a local pattern.** A transform edits
   the bonds of matched atoms. The products of a combustion come from the
   whole formula (C₃H₈ gives 3 CO₂ and 4 H₂O). The products of a
   precipitation and a displacement come from data tables (solubility,
   reduction potentials), not from the structure. One template for each
   compound is not a solution.
2. **The reactions need stoichiometry.** Zn + 2 HCl, 2 Mg + O₂ and
   Pb²⁺ + 2 I⁻ need coefficients. `Reaction` (`crates/rxn/src/reaction.rs`)
   has no coefficients. Decision D4 of `docs/reactions.md` says that two
   equal species in one role state a stoichiometry of two. Nothing in the
   code balances an equation, and the templates drop neutral by-products
   (the water of an esterification) on purpose.
3. **The reactions need conditions.** A combustion needs ignition.
   Precipitation and the redox reactions of ions are in water. `Flask`
   has no conditions (its documentation says that no rule uses them).
   Two scores already work around this: the term `LIGHT` (−8) of a
   radical halogenation stands for the light that the flask cannot state,
   and the carbocation term of an alcohol dehydration
   (`carbocation_term`) partly stands for the high temperature.
4. **The answers need states.** "AgCl(s)", "H₂(g)" and "(aq)" are the
   point of a precipitation or a gas test. `Species` and `Prediction`
   have no state.

## What it takes

Four steps. Step 1 changes public APIs and is about as large as steps 2
to 4 together. Steps 2 to 4 are independent of each other after step 1.
Each is a data table, a generator, and test rows.

### Step 1: foundations

**1a. Coefficients and a balancer (`mm-rxn`).**

- Give each species of a `Reaction` a stoichiometric coefficient (a
  positive integer), or add a separate list of coefficients. Update D4 of
  `docs/reactions.md`. Reaction SMILES has no coefficients, so the reader
  sets 1 and the writer repeats a species or writes 1. Decide which.
  `Reaction::key` (used to remove equal predictions) must include the
  coefficients.
- Add a balancer: given the reactant and product species, find the
  smallest positive integer coefficients that conserve each element and
  the charge. This is the integer null space of the matrix of element
  counts and charges. Use exact rational arithmetic (`i64` or `i128`
  numerators and denominators with a gcd) and std only. Return `None` if
  the null space does not have dimension 1 or if a coefficient is not
  positive. Count implicit hydrogens.
- The generators of steps 2 to 4 know their coefficients. Use the
  balancer to check them in tests, and for any general case.

**1b. Rules that are not templates (`mm-predict`).**

- `Rule` is now one `Transform` with `Sites`. Add a second kind: a
  generator, which reads the whole flask and returns reactions with their
  terms. For example, an enum `Rule { Template(..), Generator(..) }`, or
  a trait that both kinds implement. A generator has a name and
  `Requirements`, like a template rule.
- `predict.rs` calls `rule.forward()` in three places, and
  `crates/predict/src/cost.rs` in one. Each must handle a generator:
  - `unmet`: a generator reports itself only if it would give an
    outcome with the missing reagent. The simplest way: a generator gives
    a "would match" test.
  - `reactant_reagents`: skip generators, as the code skips proton
    transfers now.
  - `outcomes` and the cost of a route step: run the generator.
  - `steps.rs` (retrosynthesis) uses only `NAMED_REACTIONS` with a
    retrosynthetic transform. A generator has none. No change.
- `with_spectators` must not add an ion that a generator already put in
  a product (for example in a precipitate).

**1c. Conditions on the flask.**

- Add conditions to `Flask`, for example
  `Conditions { heat: bool, light: bool, ignition: bool }`, with
  `Default` all false. Water as the solvent can be assumed for ionic
  reactions. A solvent field is not needed now.
- Let a rule need a condition: a new `Need` variant, or a separate field
  of `Requirements`. Report a missing condition like a missing reagent
  (the CLI prints "note: ... needs ...").
- Add the flags to the CLI (`crates/mm/src/rxn.rs`, `--heat`, `--light`,
  `--ignite`) and to the wasm API (`crates/wasm/src/predict.rs` and the
  `.d.ts` files in `crates/wasm/js`).
- Optional, a decision: replace `LIGHT` with a need for light, so that a
  radical halogenation does not run in the dark. This changes two rows of
  `school.tsv`, which then need `--light`.

**1d. An ionic view and states.**

- Make the ion splitting of `mm_react::reagent` public, as a function
  that returns the ions of a molecule: monatomic cations and anions, the
  common polyatomic ions (sulfate, nitrate, carbonate, hydrogen
  carbonate, hydroxide, phosphate, acetate, ammonium), and neutral metal
  atoms (`[Zn]`). Identify a polyatomic ion by its canonical SMILES in a
  table. Users write salts in several ways: `[Ag+].[O-][N+](=O)[O-]`,
  `[Ag]Cl`, `Cl[Ag]`, `[Cu+2].[O-]S([O-])(=O)=O`. Test each form.
- Add a state to each product of a `Prediction` (solid, liquid, gas,
  aqueous, or unknown for organic products). Keep it in `mm-predict`, not
  in `mm-rxn`: reaction SMILES has no states. Sources of the state: a
  small table of gases and liquids at 25 °C (H₂, O₂, N₂, CO₂, CO, SO₂,
  NH₃, Cl₂, F₂, NO, NO₂, CH₄ are gases; H₂O and Br₂ are liquids), a
  precipitate from step 3, a metal or I₂ is a solid, and other ions in
  water are aqueous. The CLI prints the state after each product.

### Step 2: redox (metal + acid, displacement, metal + water or oxygen)

**Data.** A table of standard reduction potentials in
`crates/react/src/data/`, with a source for each row, as
`data/acidity.rs` does. Use the CRC Handbook or Bard, Parsons and Jordan,
*Standard Potentials in Aqueous Solution*. About 25 couples. Approximate
values, for orientation only (check each against the source): Li⁺/Li
−3.04, K⁺/K −2.93, Ca²⁺/Ca −2.87, Na⁺/Na −2.71, Mg²⁺/Mg −2.37, Al³⁺/Al
−1.66, Zn²⁺/Zn −0.76, Fe²⁺/Fe −0.44, Ni²⁺/Ni −0.26, Sn²⁺/Sn −0.14,
Pb²⁺/Pb −0.13, H⁺/H₂ 0, Cu²⁺/Cu +0.34, Ag⁺/Ag +0.80, Au³⁺/Au +1.50,
I₂/I⁻ +0.54, Br₂/Br⁻ +1.07, Cl₂/Cl⁻ +1.36, F₂/F⁻ +2.87, H₂O/H₂ (pH 7)
−0.41 and (pH 14) −0.83, O₂/H₂O +1.23.

**Generator.** Find a reductant in one molecule (a neutral metal atom, a
halide ion, H₂) and an oxidant in another (a metal cation, the H⁺ of an
acid, a halogen X₂, O₂, water). The reaction runs if E°(oxidant) is
greater than E°(reductant). Balance the electrons with the least common
multiple of the two electron counts. The products are the oxidised and
reduced forms, and the new ions pair with the spectator ions.

- Metal + acid: the H⁺ of an acid with a pKa below about 3 (use
  `mm_react::acidity`) gives H₂(g). Cu, Ag and Au do not react.
- Metal + water: Li, Na, K and Ca react with water at room temperature,
  Mg only with steam (a heat condition). This generator replaces the
  template "reaction with an alkali metal", and gives H₂. Keep the
  alcohol case (Na + ethanol gives sodium ethoxide and H₂): an alcohol is
  an acid that is weaker than water, so it needs its own entry.
- Metal + salt: Zn + Cu²⁺ gives Zn²⁺ + Cu(s). Fe + Cu²⁺ gives Fe²⁺.
- Halogen + halide: Cl₂ + 2 Br⁻ gives 2 Cl⁻ + Br₂. I₂ + Cl⁻ gives
  nothing.
- Metal + O₂ (heat): the oxide, with its formula from the charges
  (MgO, Al₂O₃, CuO). Sodium and potassium give peroxides and superoxides
  in excess O₂. Give Na₂O and record the limit.

**Special cases to put in the table, not in code.**

- Oxidation states. Fe gives Fe²⁺ with an acid and Fe³⁺ with Cl₂. Give
  each metal the oxidation state for each class of oxidant.
- Oxidising acids. Nitric acid gives NO (dilute) or NO₂ (concentrated),
  not H₂, and it dissolves copper. Concentrated sulfuric acid gives SO₂.
  The flask has no concentrations. Treat nitric acid as dilute, and
  sulfuric acid as dilute (it gives H₂). Record this.
- Kinetic exceptions. Aluminium reacts slowly because of its oxide
  layer. Lead stops with HCl and H₂SO₄ because PbCl₂ and PbSO₄ are
  insoluble. Decide whether to predict these or to leave them as limits.

### Step 3: precipitation and gases

**Data.** A table of solubility products (Ksp at 25 °C), with sources
(CRC Handbook), for the common insoluble salts. Approximate values:
AgCl 1.8×10⁻¹⁰, AgBr 5×10⁻¹³, AgI 8.5×10⁻¹⁷, BaSO₄ 1.1×10⁻¹⁰, CaCO₃
3.4×10⁻⁹, PbI₂ 9.8×10⁻⁹, PbCl₂ 1.7×10⁻⁵, Mg(OH)₂ 5.6×10⁻¹²,
Cu(OH)₂ about 10⁻²⁰, Fe(OH)₂ about 10⁻¹⁵, Fe(OH)₃ about 10⁻³⁹. Plus the
textbook rules for the salts that are always soluble: the group 1
cations, ammonium, nitrate, acetate, and most chlorides and sulfates.
Define "insoluble" with one stated limit (for example a molar solubility
below 0.01 mol/L) and use it for every salt.

**Generator.** Collect the ions of all molecules. For each cation of one
molecule and anion of a different molecule, find the salt in the table.
If it is insoluble, the outcome is the precipitate with the coefficients
from the charges (Pb²⁺ + 2 I⁻), and the other ions stay in solution as
spectators. Write a precipitate as one species with several components
(`[Pb+2].[I-].[I-]`), as the reactants already are.

**"No reaction" is half of this step.** NaCl + KNO₃, and KCl + NaNO₃,
give nothing. A flask of soluble salts must give an empty result. The CLI
can add a note: "all ions stay in solution".

**Gases.** Proton transfer gives NH₃ from an ammonium ion and a base, and
CO₂ from a hydrogen carbonate. With states from step 1d they show as
gases. A sulfite and an acid (SO₂) needs a template like the hydrogen
carbonate template in `proton.rs`.

### Step 4: combustion

**Generator.** A molecule with only C, H, O, N and S, with O₂ (`O=O`) as
another molecule, and the ignition condition. Complete combustion gives
CO₂, H₂O, N₂ and SO₂. For CₓHᵧO_zN_wS_v the O₂ needed is
x + y/4 − z/2 + v. Multiply by the smallest integer that makes all
coefficients integers. Check with the balancer. H₂ + O₂ and the metals
(step 2) are combustions too.

**The gate.** Without the ignition condition, the generator does not run.
If it ran in every flask that has O₂, it would come first in many
organic flasks. Do not use a negative score instead of the gate.

**Limit.** Incomplete combustion (CO, C) needs the amount of O₂. The
flask has no amounts. Leave it out, or show it as a second outcome with a
lower score, and record the choice.

### Scoring on the shared scale

All rules share one score scale (see `lib.rs`), and the new rules must
use it. Existing patterns to follow:

- A thermodynamic term like the pKa term of a proton transfer
  (`proton_transfer_terms` in `score.rs`): the log₁₀ of the fraction that
  reacts at equilibrium for equal amounts. It is close to 0 for a
  favourable reaction. Reject the outcome if the reaction is not
  favourable. For redox, log₁₀ K = n ΔE° / 0.05916 at 25 °C. For a
  precipitation, use the Ksp and the stated limit.
- Fixed terms with a documented reason: `FAST_EQUILIBRIUM` (−10),
  `LIGHT` (−8) and `FORCING` (−6) in `score.rs`.

These ionic reactions are fast in water, and they seldom share a flask
with organic rules. A fixed term of 0 for each class is a reasonable
start. Check it with the USPTO test: a precipitation or a redox generator
must not take rank 1 from a recorded product. The molecules of USPTO
flasks are the mapped reactants, and some of them are salts.

## Tests

- Unit tests of the balancer: methane, propane, glucose, Al + O₂,
  Pb(NO₃)₂ + KI, a reaction that cannot be balanced, and one with two
  independent solutions.
- Unit tests of the ion splitting for each way to write a salt (step 1d).
- Rows in `school.tsv` for each class, and rows for no reaction:
  - Zn + HCl gives ZnCl₂ and H₂. Mg + H₂SO₄. Cu + HCl gives nothing.
  - Zn + CuSO₄ gives Cu. Ag + ZnSO₄ gives nothing. Fe + CuSO₄ gives
    Fe²⁺ and Cu.
  - Cl₂ + KBr gives Br₂. Br₂ + KI gives I₂. I₂ + KCl gives nothing.
  - AgNO₃ + NaCl, BaCl₂ + Na₂SO₄, Pb(NO₃)₂ + KI, CuSO₄ + NaOH each give a
    precipitate. NaCl + KNO₃ gives nothing.
  - Methane, propane and ethanol with O₂ and ignition give CO₂ and H₂O.
    Propane with O₂ and no ignition gives nothing.
  - Na + water gives NaOH and H₂. Mg + O₂ with heat gives MgO.
  - NH₄Cl + NaOH gives NH₃ as a gas.

  The test reads the first prediction only. For a check of coefficients
  and states, add a column or a separate test file.
- `uspto.rs` must pass unchanged. Run `cases.rs`, `school.rs`,
  `predict.rs`, `proton.rs`, `cost.rs` and `named.rs` of `mm-predict`,
  the `rxn::` tests of the CLI, and the `predict` tests of `mm-wasm`.
  If `mm-rxn` changes (step 1a), run its tests, `crates/rxn/tests/*.rs`.
  Do not run the tests of the whole workspace (see `CLAUDE.md`).

## Limits that remain after this work

- No amounts, so no limiting reagent. Excess NaOH that redissolves
  Al(OH)₃ or Zn(OH)₂ (amphoteric hydroxides) is not predicted.
- No complex ions: Cu(NH₃)₄²⁺, the silver–ammonia ion of Tollens'
  reagent, the copper complexes of Fehling's and Benedict's solutions.
  Tollens' and Fehling's tests for an aldehyde also need a reagent role
  for an oxidant that oxidises an aldehyde but not an alcohol
  (`OxidantKind` in `crates/react/src/reagent.rs`).
- No concentrations, so no Nernst correction, and the choice between
  dilute and concentrated acid is fixed (step 2).
- Kinetic exceptions (passivation, protective layers) only where the
  table lists them.
- Electrolysis and thermal decomposition (CaCO₃ → CaO + CO₂) are other
  classes. They need the heat condition and a table of decompositions.

## Decisions to make first

Ask the user. The recommendations were given on 2026-12-16 and are not
yet agreed:

1. **Coefficients.** A coefficient for each species of `Reaction`, which
   breaks the API of `mm-rxn` (recommended), or repeated species, as D4
   says now.
2. **Conditions.** Conditions on `Flask` (recommended). If yes, decide
   whether `LIGHT` and the carbocation term become needs for light and
   heat.
3. **The equation that the user sees.** The full equation with
   spectator ions (recommended, and the same as the spectator ions of
   `predict` now), the net ionic equation, or both.

## Pitfalls from the work so far

- In a transform, a reactant template atom without a class is removed.
  Each atom that a template names and that must stay in the product must
  have a class. Use recursive SMARTS (`$(...)`) for a neighbour that only
  restricts the match.
- `crates/predict/tests/data/uspto_sample.py` has a copy of the forward
  template of each entry of `NAMED_REACTIONS`, in the same order. The
  test `the_script_has_the_forward_template_of_each_rule` checks it. A
  generator that is not in the table does not need a line.
- If two rules give the same products with the same score, the outcome
  of the earlier rule is kept (the sort in `predict` is stable).
- New broad rules often match solvents or reagents in the USPTO flasks
  (CH₂Cl₂, sulfonyl chlorides). Run `uspto.rs` early, and read its list
  of new misses.
- The ester and acid templates assume an unnamed coupling reagent:
  ethanoic acid + ethanol with no catalyst gives "Steglich
  esterification". This is a convention of the existing rules, not part
  of this gap.
