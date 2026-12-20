# Done plan: inorganic reactions (`mm-predict`)

Status: decisions agreed on 2026-12-19. All 7 steps are done
(2026-12-19).

The note that started this plan was `docs/inorganic-reactions.md`. It
has the gap, the state of the code before the work, and the first
design: `git show 15e0fb8:docs/inorganic-reactions.md`.

## Goal

`mm-predict` predicts the inorganic reactions of school chemistry: a
metal with an acid, with water, with the salt of another metal or with
oxygen, a halogen with a halide, a precipitation, a gas from a salt, and
a combustion. Each prediction is a balanced equation with the state of
each species. A flask with no favourable reaction gives no prediction: a
wrong product is worse than no prediction.

## Decisions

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

## What was built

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

## Changes to the plan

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

## What was checked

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

## Acids as ions and the acid-base rules (2026-12-19)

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

## Known limits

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
