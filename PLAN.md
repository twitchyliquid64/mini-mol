# Plan: open work

This file has the list of open work. There is no active plan.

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

The gate of a rare rule is different. A rule is rare if it adds fewer than 100
claims on `uspto_heldout.tsv`. Its result there is reported, but does not
decide. These conditions decide:

1. The pattern, the needs, the rates and the listed fraction are fixed before
   the measurement.
2. The sample is new: `uspto_sample.py --unselected` with a new seed, and an
   `--exclude` for each file of reactions and each earlier sample that chose
   or measured the rule.
3. The rule adds 100 or more claims on the sample. A claim that another rule
   loses counts against it (`the_effect_of_some_rules_on_the_held_out_sample`
   with `MM_ROWS`).
4. The lower limit of the one-sided 95% Wilson interval of the precision of
   the added claims is not less than the precision of all the claims on
   `uspto_heldout.tsv`.
5. Condition 4 is also true with one row for each patent.
6. Each version of a rule has one measurement. A failed version needs a new
   sample.

- An amine hydrochloride written as one entry (`Cl.NO`) gives free HCl
  to the HX rules. A fix needs a model of the salt in the whole flask.
- 24 rows of the first file are amide couplings with no recorded
  coupling agent. They give no claim, and this is intended.
- The N-alkylation of a pyrazole, an imidazole or a triazole has two
  nitrogens that can react. A rule needs a way to choose between them.
- The cleavage of a tert-butyl ester and the aminolysis of an activated
  ester each lowered the held-out precision. The cause is not known,
  because the rows of the held-out file are not read.
- The cleavage of a MOM or a THP ether has a listed fraction below 0.7.
- "saponification" has no listed fraction, so it makes no claim. A version
  that claims failed the gate (`docs/validation.md`, "Saponification").
- "phosphate ester formation" and "phosphodiester coupling" have no listed
  fraction. They need a sample with a filter for phosphorus before the gate of
  a rare rule (`docs/validation.md`, "Phosphate esters").
- Many wrong claims are records of more than one step, such as an amide
  that then closes a ring. No single-step rule can make them right.
- `crates/predict/tests/data/uspto_coverage.py` groups the reactions
  that no rule covers. Run it to choose the next rules.
- Coverage is the largest difference from a learned model
  (`docs/validation.md`, "More reaction rules"). The chlorination by N-chlorosuccinimide gives
  the right product too seldom (0.775 of 253 claims).
- `uspto_heldout.tsv` has decided the changes of three plans.
  `uspto_test.tsv` is for one measurement at the end of a plan. Do not use
  it to choose a rule.
- Seven rules have a rate that is fitted to patent reactions
  (`docs/plans/side-reaction-statistics.md`). The weights of the terms
  inside a rule are not fitted. Nine rules with sufficient reactions have
  no fitted rate, because the value broke a textbook test. For the
  acylations, the amide coupling and the reductive amination the limit is
  the score of a reaction of ions in water, not a measured rate.
- The probability of a prediction is about 0.1 too high below 0.4. Many of
  these predictions are one of two sites of one rule, and a rate for each
  rule does not change the order of two sites. The calibration gate
  failed in the bin from 0.2 to 0.4.
- No rule proposes a protecting group. A step with a competing site is
  only costly.
- Stereoselectivity is not predicted, with one exception: the Heck reaction
  and the Horner–Wadsworth–Emmons reaction make a 1,2-disubstituted alkene
  as E. The Wittig reaction gives no geometry, so the route search does not
  use it for an alkene with a stated E or Z.
- The route search has no retrosynthetic transform for the acid chloride,
  the sulfonate ester, the Knoevenagel condensation, the halogenations and
  the cleavage of an aryl methyl ether.
- A reaction that makes a salt is only in `uspto_salts.tsv`
  (`uspto_sample.py --salts`). The other files and the fitted values do not
  include one. Do not read the rows of this file: use only its counts.
- The amine of a Cbz deprotection can also close a lactam with an ester of the
  same molecule. A rule for this failed its measurement
  (`docs/validation.md`, "Lactams from a Boc or a Cbz amine").
- A count of the products of an amine must include `uspto_salts.tsv` or
  another sample with `--salts`. An amine that is a salt is not in the other
  samples, so they show too few amines.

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

- No analytic gradient of MP2 or of the coupled-cluster energy, and no
  second derivatives. The finite differences of a correlation method
  start one set of integral threads for each moved nucleus.
- The coupled-cluster method of an unrestricted result uses dense
  tensors over spin orbitals, so it is practical for about 50 basis
  functions. Tensors for each combination of spins would take 16 times
  less memory.
- The coupled-cluster method keeps the integrals over four empty
  orbitals, V⁴ numbers, without their symmetry. In WebAssembly it runs
  on one thread, so the demo page has a limit of 80 basis functions for
  the restricted method and 40 for the unrestricted method.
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
