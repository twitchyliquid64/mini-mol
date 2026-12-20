# Plan: future work

This file records the guidance that applies to any large piece of work
in mini-mol, the active plan, and the notes on work that is not
started yet. There is one active plan, below: "Wildcard atoms and
attachment points".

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
- The course of a flask (`mm-predict`): `docs/plans/course-of-a-flask.md`.
  This explains the competitions, the terms of a reaction in water and
  of the driving force, the free ions, and the rounds of a course with
  amounts.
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
limits" of `docs/plans/inorganic-reactions.md` has the reasons. The plan
"The course of a flask" (`docs/plans/course-of-a-flask.md`) closed two
items: amounts with a limiting reagent (`course`), and the precipitate
that can follow a neutralisation (a later round of a course gives it).
Its "Known limits" lists what it left open.

- Concentrations: an excess of a base that dissolves an amphoteric
  hydroxide, concentrated acids, the Nernst equation. Kinetics instead
  of rounds.
- An acid with a pKa of 5 or more, an acid with a charge, and a base
  that is not a salt, as balanced equations. The proton-transfer rules
  give these now. The hydronium ion (`[OH3+]`) as the written form of an
  acid.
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
