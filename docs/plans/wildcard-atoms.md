# Plan: wildcard atoms and attachment points

Status: design agreed on 2026-12-15. This is decision D11 of
`docs/reactions.md`. Step 1 is done (commit `115baaf`). Step 2 is done
(2026-12-21): `mm-parse` reads and writes `*` in SMILES. Step 3 is done
(2026-12-21): `[#0]` in SMARTS, and a wildcard of a molecule used as a
query. Step 4 is done (2026-12-21): the label `R1` in a drawing, and
the comparisons with RDKit for descriptors, fingerprints and CIP labels.
Step 5 is done (2026-12-21): a transform makes a wildcard atom. Step 6
is done (2026-12-21): the crate `mm-fragment` has `murcko_scaffold` and
`generic_framework`. Step 7 is done (2026-12-21): `replace_core` and
`replace_side_chains`. Step 8 is done (2026-12-22): `recap` and
`brics`. Step 9 is done (2026-12-22): `decompose_r_groups`. Step 10 is done
(2026-12-22): `mm fragment`, the wasm exports and the demo tab. The
plan is done. The plan was
paused from 2026-12-15 to 2026-12-21, because the work on `mm-predict`
came first.

## Goal

- `*`, `[*:1]` and `[1*]` in SMILES are atoms of a `Molecule`: read,
  write, canonical form, hydrogen counts, aromaticity and substructure
  search.
- The work that needs them: Murcko scaffolds, RECAP and BRICS
  fragmentation, the replacement of a core with the side chains
  returned, and R-group decomposition.

## Facts that shape the plan

- Library code reads `Atom::element` 292 times: 115 comparisons with
  `==` or `!=`, 46 `match` or `matches!`, and 65 calls of a property
  (`symbol` 22, `atomic_number` 12).
- Each property of `Element` is total: `atomic_weight() -> f64`,
  `period() -> Period`. A wildcard has no true value for most of them.
- Before step 2, `mm-parse` rejected `*` in SMILES
  (`ErrorKind::Wildcard`). SMARTS has `*` as `AtomPrimitive::Any`. There
  is no CXSMILES reader.
- RDKit writes `[1*]` (an isotope on the dummy atom) for BRICS and for
  `ReplaceCore`, and `[*:1]` (an atom map) for R-group decomposition.
  RECAP and BRICS in RDKit are tables of reaction SMARTS with `*` in
  the products.
- `Transform` copies an atom that no template matches without change.

## Decisions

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

## Steps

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

## Changes to the plan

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

- **Step 2: a bond to a wildcard with no symbol is a single bond.**
  RDKit reads `c1ccc2c(c1)*CC2` in this way, and writes
  `*1CCc2ccccc21`. A wildcard is never written in lowercase.
- **Step 2: the error for an aromatic wildcard is
  `ErrorKind::AromaticWildcard`.** It replaces `ErrorKind::Wildcard`. A
  wildcard never gets a double bond from the Kekulé assignment. If a
  group of lowercase atoms has no Kekulé form and a wildcard is bonded
  to the group, the reader gives this error at the wildcard, as for
  `c1cc*cc1`. RDKit reads that ring with a double bond to the wildcard.
  B4 planned an error for each wildcard with an aromatic bond. That rule
  also refused the strings that RDKit writes for a wildcard in a ring
  that is fused to an aromatic ring.
- **Step 2: `c1cc*c1` is read.** The four lowercase atoms have a Kekulé
  form with no double bond to the wildcard, so the molecule is
  `*1C=CC=C1`. The ring is not aromatic here. RDKit calls it aromatic
  and writes `*1cccc1`. The graph is the same.
- **Step 2: a wildcard can be a neighbour of a stereocentre or of a
  double bond with a geometry.** `@` on a wildcard itself is read as on
  each other atom: the wildcard needs four neighbours.
- **Step 2: the callers of `mm_bio::classify` in `mm` and `wasm`** give
  a molecule with a wildcard the classification `Other`. `mm locate`
  still finds the locants of its rings. The 3D guess in `wasm`
  (`mm_relax_start`, `mm_qm_start`) returns an error report for a
  wildcard, and no longer panics.
- **Step 3: `[#0]` is `AtomPrimitive::Wildcard`.** It matches a
  wildcard atom of the target and no atom of an element.
- **Step 3: `Query::from_molecule` does not compare the isotope of a
  wildcard.** The isotope is a label (B3), so the `[1*]` of a core
  matches each atom. Step 1 compared it. A charge on a wildcard is
  compared. RDKit differs: a wildcard of a molecule that is used as a
  query matches only a wildcard of the target, and `[1*]` matches only
  `*` and `[1*]`. RDKit needs `AdjustQueryProperties` with
  `makeDummiesQueries` to get the rule of mini-mol, and then only for a
  wildcard with no label.
- **Step 4: a wildcard with an isotope label is drawn as `R` and the
  label,** as in `R1`. The label is part of the symbol, not a
  superscript before it. A wildcard with no label is drawn as `*`.
- **Step 4: the CIP rules do not use the label of a wildcard.** The
  note of step 1 said that rule 2 uses it. The code of step 1 gives each
  wildcard the mass 0, and RDKit does the same: `[1*][C@H]([2*])N` gets
  no label in both. The centre is still a possible stereocentre, and the
  canonical ranking still separates the two labels.
- **Step 4: `descriptors` keeps the rule of step 1.** A wildcard is not
  a heteroatom, and a ring is a heterocycle only if it has an atom of an
  element that is not carbon. RDKit counts a wildcard in both. Each
  difference is in `DIFFERENCES` of `crates/descriptors/tests/rdkit.rs`.
  This answers one open question: `descriptors` gives no error for a
  wildcard.
- **Step 5: `[#0]` in a product template also makes a wildcard
  atom,** as `*` does. A mapped atom that the product template writes
  as `*` or `[#0]` keeps its element, as in RDKit. `[C:1][Br:2]>>[C:1][1*:2]`
  gives the bromine the isotope 1, as for each other stated isotope.
  `TransformError::NoElement` is now the error for a new atom that
  states neither one element nor a wildcard.
- **Step 6: the scaffold follows RDKit's `MurckoDecompose`.** It keeps
  each atom with a double bond to a ring atom or to a linker atom. The
  hydrogen count of an atom that loses a side chain is inferred again,
  as RDKit does: `C[N+]1(C)CCCC1` gives `C1CC[NH2+]C1`, and
  `FS1(F)(F)(F)CCCC1` gives thiolane. `murcko_scaffold` returns a
  `Scaffold`: the molecule, and the map from each atom of the source
  molecule to its copy.
- **Step 6: stereo of a scaffold.** A centre that loses a side chain
  loses its chirality. A double bond keeps its geometry if each end
  still has a neighbour in the scaffold. RDKit keeps or removes such a
  geometry: the result depends on the neighbour that its record names.
  Then `effective_stereo` removes each configuration that gives no
  stereoisomer in the scaffold.
- **Step 6: `generic_framework` returns a `Result`.** An atom with more
  than four neighbours cannot be a carbon atom
  (`FrameworkError::TooManyNeighbours`). RDKit also gives an error
  there. A wildcard becomes a carbon atom, as in RDKit. The framework
  has no stereo.
- **Step 6: `mm-fragment` depends only on `mm-core`** at this step.
  Decision B6 puts it above `mm-rxn`; that dependency starts with the
  RECAP and BRICS tables in step 8.
- **Step 7: the core is a list of atoms, not a query.** `replace_core`
  and `replace_side_chains` take `&[AtomId]`, in the order of the query
  atoms (`Match::atoms`). The caller selects the match, and
  `mm-fragment` needs no dependency on `mm-query`. RDKit's `ReplaceCore`
  has the same form with its `matches` argument.
- **Step 7: no `labelByIndex`.** RDKit can label each wildcard with the
  index of its core atom. R-group decomposition (step 9) gives labels
  that belong to core atoms, so step 7 has only the labels 1, 2, 3.
- **Step 7: each cut bond gets its own wildcard atom,** in both
  functions. `ReplaceSidechains` of RDKit changes the side chain atom
  to a wildcard, so that atom keeps its charge and can have two bonds
  to the core. `replace_side_chains` makes a new wildcard with no
  charge for each bond.
- **Step 7: the order of two labels on one core atom is the order of
  the side chain atoms.** RDKit sorts by core atom and then by the
  address of the wildcard atom in memory.
- **Step 8: `mm-fragment` now depends on `mm-rxn` and `mm-parse`.**
  `recap` runs each rule with `Transform`, and it uses the canonical
  SMILES of a fragment to find equal fragments. The rules are in
  `crates/fragment/src/data/recap.rs`, with the notice of RDKit.
- **Step 8: `recap` returns the hierarchy.** `Recap` gives the leaves,
  the children of the molecule, and each fragment. RDKit returns the
  same hierarchy of nodes.
- **Step 8: the rule for small fragments is stated on the atoms.**
  RDKit refuses a cut if the SMILES of a fragment, without `*` and
  `()`, is empty, `C`, `CC` or `CCC`. That test depends on the order in
  which RDKit writes the atoms: `*C(C)C` (isopropyl) is kept. The
  function `is_small_alkyl` gives the same answer for each of the 47
  ways to put wildcards on a chain of three carbon atoms (checked
  against RDKit one time, not in the test files).
- **Step 10: two wasm exports.** `mm_fragments` gives the scaffold,
  the generic framework and the RECAP and BRICS fragments of one
  molecule. `mm_r_groups` gives the R groups of a series. The JavaScript
  methods are `fragments` and `rGroups`. There is no export for
  `replace_core`: `mm fragment cut` is its only surface.
- **Step 10: `mm fragment` has five subcommands:** `scaffold`, `cut`,
  `recap`, `brics` and `rgroups`.
- **Step 9: the core is a molecule, and a label is an isotope.**
  `decompose_r_groups` takes the core as a molecule. A wildcard atom
  with a label and one bond is an attachment point (`[1*]`, decision
  B3). The R groups and the returned core use the same form. A core
  from SMARTS is not in this step.
- **Step 9: the match is selected by three rules,** not only by the
  canonical order of decision B7: the fewest substituted core atoms
  with no label, then the most R groups that an earlier molecule has at
  the same label, then the canonical ranks of the matched atoms. With
  the canonical order only, a molecule can use an atom with no label
  when its substituents fit the labels of the core, and the labels of a
  symmetric core differ from molecule to molecule. The result depends
  on the order of the molecules. RDKit uses a score over all the
  molecules.
- **Step 9: one label for each core atom.** Two substituents on one
  core atom are one R group with two parts. RDKit does the same for an
  atom with no attachment point in the given core, and adds a label
  for an atom that has one.
- **Step 9: a hydrogen group only where the core atom has a hydrogen.**
  It is `[1*H]`. A label that only has hydrogen groups stays in the
  table. RDKit removes such a label.
- **Step 9: `mm-fragment` now depends on `mm-query` and `mm-algo`**
  (the search for the core, and the connected components of the side
  chains).
- **Step 8: `brics` follows `BRICSDecompose`, not `FindBRICSBonds`.**
  It returns the fragments that no rule can cut. The bond types are in
  14 groups and each group is applied one time, as in RDKit, so the
  result is that of RDKit and not the result of one cut at each BRICS
  bond. The reaction SMARTS are built from the tables of environments
  and bond types in `crates/fragment/src/data/brics.rs`, as RDKit
  builds them. A function for the BRICS bonds (`FindBRICSBonds`) and a
  function that joins fragments (`BRICSBuild`) are not in this plan.
- **Step 8: a fragment keeps only effective stereo.** A centre with two
  equal groups that each end in `*` loses its chirality, as in RDKit.
- **Step 7: only effective stereo is copied.** A stated configuration
  that gives no stereoisomer in the molecule is removed before the cut.
  If it is copied, the labels of the wildcards can make the neighbours
  of the centre different, and the result then has a configuration
  that the molecule does not have.

## What was checked

- **Step 2, canonical SMILES and possible stereo against RDKit
  2026.09.3** (`crates/parse/tests/data/canonical_rdkit.py`, 58
  molecules with wildcards, 580 random SMILES). Each random SMILES of a
  molecule gives one canonical SMILES, and two molecules that RDKit
  tells apart get different strings. The possible stereocentres and
  double bonds agree with `FindPotentialStereo` for all 58, with no new
  entry in `STEREO_DIFFERENCES`. No molecule of the 58 has a ring that
  needs a double bond to a wildcard.
- **Step 2, one-off check of how RDKit reads wildcards:** `*` has no
  hydrogens and `[*H2]` has two; `[*]` is written `*`; `c1cc*cc1`,
  `*1C=CC=CC=1` and `*1C=CC=C1` become aromatic rings with an aromatic
  wildcard; `*[C@H](*)N` loses its mark, and `[1*][C@H]([2*])N` keeps
  it. The CIP label of `*[C@H](C)N` is R in RDKit and in mini-mol. The
  new CIP labeller of RDKit gives no label to `[1*][C@H]([2*])N`.
- **Step 3, substructure counts against RDKit 2026.09.3**
  (`crates/parse/tests/data/smarts_rdkit.py`): 10 more molecules, each
  with a wildcard, and 25 more patterns, most with `[#0]`. The file has
  3,808 more rows. Each count agrees, with no new entry in
  `DIFFERENCES`, and no earlier row changed.
- **Step 4, descriptors against RDKit 2026.09.3**
  (`crates/descriptors/tests/data/descriptors_rdkit.py`, 23 more
  molecules, each with a wildcard). The weight, the exact mass, the
  heavy atom count, the TPSA, the hydrogen bond counts, the rotatable
  bonds, the Crippen values and the carbocycle counts agree. The
  heteroatom count differs for each of the 23, and a heterocycle count
  for 2, by the rule above. `[*H2]C` also differs in the Crippen values
  and in QED: RDKit gives a hydrogen on a wildcard the type of a
  hydrogen on a heteroatom, and mini-mol gives it no type.
- **Step 4, fingerprints against RDKit 2026.09.3:** the same 23
  molecules in the files of Morgan, atom pairs and topological torsions,
  RDKit paths, and MACCS keys. Each fingerprint agrees, with no new
  listed difference. This includes the Morgan code of a labelled
  wildcard.
- **Step 4, CIP labels against RDKit 2026.09.3**
  (`crates/algo/tests/data/cip_rdkit.py`, 23 more molecules). 22 agree.
  The one difference is `C[*@](N)(O)F`: RDKit removes the chirality of a
  wildcard when it reads the SMILES, and mini-mol keeps it and gives the
  label S.
- **Step 4, layout:** a wildcard gets the position that a carbon gets
  in its place (`crates/layout/tests/layout.rs`).
- **Step 5, transforms against RDKit 2026.09.3**
  (`crates/rxn/tests/data/transform_rdkit.py`, 27 more rows): 9 with a
  wildcard in the input molecules, 13 with a new atom that is written as
  a wildcard, and 5 with a mapped atom that is written as a wildcard.
  Each row agrees, with no new entry in `DIFFERENCES`.
- **Step 6, scaffolds and frameworks against RDKit 2026.09.3**
  (`crates/fragment/tests/data/murcko_rdkit.py`, 787 molecules: the 749
  of the descriptors comparison and 38 cases for this step). Three
  values for each molecule: the scaffold, the framework of the
  scaffold, and the framework of the molecule. 6 of the 2,361 values
  are in `DIFFERENCES`: 2 scaffolds where mm-fragment keeps the
  geometry of a double bond and RDKit removes it; 1 scaffold (quinine)
  where `effective_stereo` of `mm-core` keeps the chirality of a
  bridgehead with two equal branches; 3 frameworks where RDKit keeps a
  radical electron.
- **Step 10, surfaces**: unit tests of the output of each `mm fragment`
  subcommand and of the two wasm reports. The JavaScript methods were
  called from Node with each example of the demo tab. The script of the
  demo page passes a syntax check. The page was not opened in a
  browser.
- **Step 9, R groups against RDKit 2026.09.3**
  (`crates/fragment/tests/data/rgroup_rdkit.py`): 13 series, each one
  core and 2 to 6 molecules, 51 rows. For each row the test compares
  whether the molecule has the core, and the R groups. For 4 series
  with a core that has no symmetry, each label must agree. For the
  other 9 series, the connected parts of the R groups must agree with
  no regard to the labels, because RDKit and mm-fragment select
  different matches of a symmetric core. The hydrogen groups are not
  compared in those 9 series. Each row agrees.
- **Step 8, BRICS against RDKit 2026.09.3**
  (`crates/fragment/tests/data/brics_rdkit.py`, 824 molecules: the 749
  of the descriptors comparison and 75 cases). Two sets of fragments
  for each molecule: `BRICSDecompose` with its default settings and
  with a minimum size of 3 atoms. 3 molecules are in `DIFFERENCES`:
  heme b, because mini-mol makes each pyrrole ring of a porphyrin
  aromatic and RDKit makes two (this difference is also in the
  descriptors comparison); perchlorate and `CN(=O)=O`, because the
  reader of RDKit changes their charges and no rule cuts them. The test
  takes about 20 seconds.
- **Step 8, RECAP against RDKit 2026.09.3**
  (`crates/fragment/tests/data/recap_rdkit.py`, 806 molecules: the 749
  of the descriptors comparison and 57 cases for this step). Three sets
  of fragments for each molecule: the leaves, each fragment of the
  hierarchy, and the leaves with a minimum size of 5 atoms. Each set
  agrees, with one exception: for nitrofurantoin and rifampicin,
  mm-fragment keeps the geometry of the hydrazone double bond beside a
  cut, and RDKit removes it. The test checks that this is the only
  difference for the two molecules.
- **Step 7, side chains and cores against RDKit 2026.09.3**
  (`crates/fragment/tests/data/replace_rdkit.py`): 16 cores and the
  molecules of the descriptors comparison, with 28 cases for this step;
  2,707 rows of one molecule and one match, each with the result of
  `ReplaceCore` and of `ReplaceSidechains`. The test gives the match of
  RDKit to mm-fragment, so the search does not affect the comparison.
  The test does not compare the order of two labels on one core atom or
  the charge of a wildcard (see "Changes to the plan"). 34 of the 5,414
  values are in `DIFFERENCES`, all for `replace_side_chains`: 14 where
  RDKit makes one wildcard for two bonds, and 20 where RDKit keeps the
  hydrogen count of an atom that is written in brackets. The script
  leaves out a match that cuts an aromatic bond, because the order of
  that bond depends on the Kekulé form.
- **Step 2, no panic:** each `mm` subcommand that takes SMILES, and
  each wasm export, was run with molecules that have wildcards. The
  wasm test `each_export_answers_a_molecule_with_a_wildcard_atom` keeps
  this check for wasm.

## Hypervalent halogens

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

## Open questions

- Whether a wildcard can be a stereocentre. The SMILES reader keeps `@`
  on a wildcard with four neighbours. RDKit removes it.
- Whether a wildcard in an aromatic ring (`c1cc*cc1`) is needed. RDKit
  reads it, and writes `*1ccccc1` for it. mini-mol gives
  `ErrorKind::AromaticWildcard`.
- BRICS has a build direction (`BRICSBuild`). It is not in this plan.
