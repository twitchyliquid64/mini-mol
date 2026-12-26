# Done plan: more reaction rules (`mm-predict`)

Status: all 15 steps are done (2026-12-25). `docs/validation.md`, "More
reaction rules", has the counts of each change.

## Goal

More right claims with no loss of precision. The start is 1026 right of
1288 claims (0.797) on `uspto_heldout.tsv`.

## Facts

- The comparison with a learned model (`docs/validation.md`) shows that
  coverage is the largest difference. The row counts below are the
  uncovered rows of `uspto_unselected.tsv` that the model gets right.
- Some gaps are rules with a pattern that is too narrow. These come first.
- A template rule makes no claim until it has a listed fraction. The
  fraction needs 20 or more rows of `uspto_fit.tsv`. A claim needs a
  probability of 0.7, so the fraction must be 0.7 or more.

## Hard rules

- Never read the rows of `uspto_heldout.tsv`. Use only its counts. The
  same rule applies to the new test file of step 14.
- Use only counts of `uspto_fit.tsv`. Read only the rows of
  `uspto_unselected.tsv` to design a rule.
- Do not write a chemistry value from memory. Each rate has a cited
  source or is marked as an assumption.
- The gate: a change must raise the right claims (with the first steps) of
  `uspto_heldout.tsv` and must not lower its precision. If it fails,
  revert the change and record the result in `docs/validation.md`.

## The work for each rule

1. Count the rows of `uspto_fit.tsv` that the draft template covers. If a
   new rule has fewer than 20, skip it and record the count.
2. Add the template, its needs, its conditions and its textbook tests.
3. Calculate its listed fraction from `uspto_fit.tsv`.
4. Measure the gate.
5. Commit each kept rule separately, with its counts in
   `docs/validation.md`.

## Steps: wider patterns for existing rules

- [x] 1. Suzuki coupling: also an aryl chloride. The pattern has only Br
      and I (4 rows).
- [x] 2. Nucleophilic aromatic substitution by an amine: also a
      sulfoxide, a sulfone and a methylthio group as the leaving group
      (about 5 rows).
- [x] 3. Williamson ether synthesis: also a secondary halide, and an
      aliphatic alcohol with a strong base. The pattern has only a phenol
      and a CH₂ group (about 5 rows).
- [x] 4. Aromatic bromination: also N-bromosuccinimide. Check that the
      pattern matches electron-rich heteroarenes (5 rows).

## Steps: new rules

- [x] 5. Mitsunobu reaction. It needs a phosphine and an
      azodicarboxylate, and it inverts the carbon (about 6 rows).
- [x] 6. Cleavage of an aryl methyl ether by BBr₃, AlCl₃ or pyridine
      hydrochloride (about 6 rows).
- [x] 7. Cleavage of a methoxymethyl (MOM) or tetrahydropyranyl (THP)
      ether by an acid (about 5 rows).
- [x] 8. Acid chloride from a carboxylic acid and thionyl chloride or
      oxalyl chloride (4 rows). It must not take claims from the amide
      coupling, which accepts the same reagents.
- [x] 9. Sulfonate ester from an alcohol and a sulfonyl chloride (4
      rows).
- [x] 10. Heck reaction (4 rows).
- [x] 11. Knoevenagel condensation (about 4 rows).
- [x] 12. Wittig reaction and Horner–Wadsworth–Emmons reaction (4 rows).

## Steps: the end

- [x] 13. Fit the rates and the listed fractions again, once. Keep the new
      values only if the textbook tests and the gate pass.
- [x] 14. Make a new test file of 4000 rows with `uspto_sample.py` and a
      new seed, with no row of the other files. Measure the rules before
      and after this plan on it, once. `uspto_heldout.tsv` has guided many
      choices, so its precision can be too high.
- [x] 15. Run the comparison with the learned model again. Update
      `docs/validation.md`, `docs/reactions.md` and the open work below.

## Not in this plan

- The cleavage of a tert-butyl ester and the aminolysis of an activated
  ester. Both failed the gate, and the cause is not known.
- The N-alkylation of an azole (about 10 rows). It needs a way to choose
  between two nitrogens, and its own plan.
- The hydrazinolysis of a phthalimide, the Michael addition and the
  halogen–lithium exchange. Each has only 2 to 4 rows. They are the next
  candidates if their counts on `uspto_fit.tsv` are larger.

## Result

- `uspto_test.tsv`, a file that decided no change: 1038 right of 1308
  claims (0.794) before the plan, and 1157 of 1436 (0.806) after it. The
  counts of right claims have the first steps.
- `uspto_heldout.tsv`, the file of the gate: 1026 of 1288 (0.797) before, and
  1163 of 1434 (0.811) after.
- Wider rules: the Suzuki coupling (aryl chloride), the aromatic substitution
  by an amine (alkyl sulfoxide or sulfone) and the Williamson ether synthesis
  (secondary halide).
- New rules: the Williamson ether synthesis from an alcohol, two brominations
  by N-bromosuccinimide, the Mitsunobu reaction, the acid chloride, the
  sulfonate ester, the Knoevenagel condensation, the Wittig reaction and the
  Horner–Wadsworth–Emmons reaction.
- Not kept: the cleavage of an aryl methyl ether (step 6, failed the gate),
  the cleavage of a MOM or a THP ether (step 7, no claim) and the Heck
  reaction (step 10, 15 rows).

## Decisions and changes to the plan

- **The benzylic bromination is not in the plan.** N-bromosuccinimide with a
  radical initiator brominates the methyl group and not the ring. Step 4
  needs this rule, or it gives the wrong site.
- **Patterns are chosen on the fit file.** The test
  `the_listed_fraction_of_some_rules` prints the claims of a draft rule on
  `uspto_fit.tsv`. In the later steps, only the best version was measured on
  the held-out file. In steps 2 and 3, more versions were measured there, so
  its precision is less independent.
- **The effect of one rule is measured on the rows that it matches**
  (`the_effect_of_some_rules_on_the_held_out_sample`). No other row can
  change if a rule is added. The full held-out file is still measured
  before each commit.
- **A phosphine is an oxygen acceptor.** `mm_react::reagent` gives this role
  from the structure. The role `Azodicarboxylate` is new.
- **The new rules have no retrosynthetic transform.** The route search does
  not use them.
- **Two reference rates are assumptions**, and the code says so: the
  benzylic bromination (+3) and the sulfonate ester (+3, the value of the
  sulfonamide formation).

## What was checked

- Each commit of a rule: `cargo clippy` for the workspace, and all the tests
  and doctests of `mm-predict`.
- The tests of `mm-react` for the roles of a reagent, and the tests of `mm`
  and `mm-wasm` for reactions, routes and predictions.
- The new test file shares no identifier with the other four files.
- The rows of `uspto_heldout.tsv` and `uspto_test.tsv` were not read.
