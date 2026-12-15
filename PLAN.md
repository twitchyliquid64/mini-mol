# Plan: future work

This file records the guidance that applies to any large piece of work
in mini-mol, the active plan, and the notes on work that is not started
yet. The active plan is "Fingerprints and similarity".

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

Other notes:

- `docs/extended-stereo.md`: allenes, atropisomers and coordination
  geometries.
- `docs/validation.md`: each comparison with RDKit, other programs and
  published tables, with its date, commit and result.

## Read this before any large piece of work

### Rules

`CLAUDE.md` has the hard rules. The ones that agents most often break:

- Comments and doc comments are in Simplified Technical English.
- While you work, run only the tests of the crate you change, or one
  test by name (`cargo test -p mm-core canon`). Do not run the tests of
  the whole workspace while you work: they take about 5 minutes.
- Before each commit, run these three commands, in this order:
  `cargo fmt --all`, `cargo clippy --all-targets -- -D warnings`, and
  `cargo test --workspace`. This is the only time to run the tests of
  the whole workspace.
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
- An `Atom` has `element`, `charge: i8`, `isotope: Option<u16>` and
  `hydrogens: Option<u8>` (the implicit hydrogen count; `None` means
  unknown). There is no radical count, no wildcard atom and no atom
  property bag. Data for each atom that is not part of the graph goes in
  an `AtomMap<T>` beside the molecule, as `Locants` and `Positions` do.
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
  Not read: `@?`, `Z`, component grouping. If a
  piece of work needs a SMARTS feature that the parser rejects, add the feature
  to the parser and matcher in a separate commit, with a row in
  `crates/parse/tests/data/smarts_rdkit.py`. Do not rewrite the pattern
  to avoid it.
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
  clippy and `cargo test --workspace`.
- The acceptance tests of the plan exist and pass.
- The plan has a "What was checked" section, with the numbers from
  any one-off check.
- Decisions that the code does not show are recorded in the plan,
  with the reason.

---

## Active plan: fingerprints and similarity

Written on 2026-12-14. Phases 0 to 8 are done. The acceptance of the whole plan is met: see the last entry of "What was checked".

### Goal

Two new crates. `mm-fingerprint` calculates the fingerprints of RDKit.
`mm-similarity` has the fingerprint types, the similarity between them
and the bulk operations. A bit that mini-mol sets is the bit that
RDKit 2026.09.3 sets for the same molecule. A user can then mix
fingerprints from mini-mol with fingerprints from RDKit.

The scope, in the order of the phases:

1. The fingerprint types and Tanimoto, Dice and Tversky.
2. Morgan fingerprints (ECFP), with the bit information.
3. Feature Morgan fingerprints (FCFP).
4. Atom pairs and topological torsions.
5. MACCS keys.
6. The RDKit path fingerprint.
7. Bulk operations: one against many, a similarity matrix, Butina
   clustering, MaxMin selection.
8. The surfaces: CLI, wasm, demo page, README.

Not in scope: the binary and base64 formats of RDKit bit vectors, 3D
atom pairs, pharmacophore fingerprints, the Avalon, pattern and layered
fingerprints, parallel bulk operations, and a search index.

### Decisions

**D1. Equal bits.** Each fingerprint is a port of the RDKit algorithm,
with the hash function of RDKit. The acceptance test of each kind
compares the sparse counts with RDKit, not only the similarity. Tom
agreed to this on 2026-12-14.

**D2. Port the generator API, not the old functions.** RDKit has two
APIs. The code follows `rdFingerprintGenerator`
(`Code/GraphMol/Fingerprints/*Generator.cpp`), which RDKit recommends.
The old functions (`GetMorganFingerprintAsBitVect`) give different
bits for some kinds, and they are not a goal.

**D3. The structure of RDKit is kept.** In RDKit, each kind of
fingerprint only makes a list of environments, and each environment
has a code. One shared function makes the result from the codes: it
takes the code modulo the size, adds the extra bits for each feature,
and applies the count simulation. mini-mol has the same two layers.
This keeps the folding equal for every kind, and a new kind is only a
new environment generator.

**D4. The aromaticity model stays `Aromaticity::default()`.** RDKit
uses its own model for the bond invariant (an aromatic bond has the
type 12), for `[a]` in the feature definitions, for the π electron
count of atom pairs and for the atom invariant of the path fingerprint.
mini-mol takes each of these from `Target::is_aromatic_atom` and
`Target::is_aromatic_bond`. The bits are therefore equal only where
the two models agree. A molecule where they differ goes in
`DIFFERENCES` with the reason.

The two models were compared on 2026-12-14 (see "What was checked
before the plan"). They differ in about 3% of the molecules that have
an aromatic bond, always because mini-mol finds a bond aromatic and
RDKit does not. The classes are the fusion bond of azulene, the
macrocycle of a porphyrin, rings with boron or arsenic, and one bond
of a flavin. In none of these is the model of RDKit better chemistry,
so the default model does not move to it. A fifth class, a ring with
a sulfone sulfur, was an error of mini-mol, and phase 0 corrects it.

The default model does not change for the sake of equal bits. Every
other algorithm uses it, and their tests and tuned values depend on
it. The one-off check of phase 2 measures the difference on 10,000
compounds of PubChem. Then decide, with Tom:

- If fewer than about 1% of the molecules have a different bit, the
  difference is documented and nothing more is done.
- If more, add the model of RDKit as a second perception that only
  `mm-fingerprint` uses, as an option of `Prepared`. It is a port of
  `Code/GraphMol/Aromaticity.cpp`, and it gives the aromatic bonds as a
  `BondMap<bool>`. `Target` then needs a constructor that takes such a
  map. This is a phase of its own, after phase 2. It does not replace
  `Aromaticity::default()` anywhere else.

Result (2026-12-14): 59 of 9,996 PubChem compounds (0.59%) have a
different ECFP4 bit because of the aromaticity model (see "What was
checked"). This is below 1%, so the difference is documented, and no
second perception is added.

**D5. Chirality uses the legacy labels of RDKit.** RDKit 2026.09.3 has
`GetUseLegacyStereoPerception() == True`. With `includeChirality`, the
Morgan code then takes the R or S label from the legacy perception,
not from the new CIP labeler. `mm_algo::cip_labels` follows the new
labeler. The two agree for most centres. Phase 2 measures the
difference. If it is small, the cases go in `DIFFERENCES`. If it is
not, stop and ask: the choices are to port the legacy ranking or to
document that chirality bits follow true CIP labels.

Result (2026-12-14): of the 199 molecules of the test set with stereo,
8 differ (simvastatin, pravastatin, ethinylestradiol, finasteride,
rifampicin, alpha-pinene, vitamin D3, a saxitoxin fragment). In each,
the legacy perception of RDKit gives the wrong label to at least one
centre, and `mm_algo::cip_labels` gives the labels of RDKit's new
`CIPLabeler`. The difference is small, so the cases are in
`DIFFERENCES`. The chirality bits follow the true CIP labels, and the
legacy ranking is not ported.

**D6. Hydrogens.** A fingerprint is calculated on the molecule after
`Molecule::fold_hydrogens()`, as the descriptors are. RDKit reads
SMILES in the same way. The bit information gives the atom ids of the
molecule of the caller, through the map of the fold. A molecule with
an unknown hydrogen count is an error (`UnknownHydrogens`).

**D7. The default options are the defaults of RDKit.**
`MorganOptions::default()` has radius 3 and size 2048, as
`GetMorganGenerator()` has. Named constructors give the common sets:
`MorganOptions::ecfp4()` (radius 2), `ecfp6()`, `fcfp4()`. The CLI
uses radius 2, because ECFP4 is the common choice, and prints the
options that it used.

**D8. Two fingerprints of different sizes do not compare.** A
similarity function on two `BitFingerprint`s returns an error if the
sizes differ. Bulk operations take a `Library`, which holds many
fingerprints of one size in one allocation, so the size is checked
once when a fingerprint is added.

**D11. Two crates.** The types, the similarity and the bulk operations
are arithmetic on bits and use no chemistry. They are in
`mm-similarity`, which depends on no other crate of the workspace. The
generators are in `mm-fingerprint`. The reasons are the build time and
the separation: work on a generator does not compile the bulk code
again, the tests of `mm-similarity` do not build a parser, and a
program that only compares fingerprints needs no `Molecule`. Each
kind of fingerprint does not get its own crate, because the kinds
share `Prepared`, the hash and the function that makes the result.

**D9. Formats for exchange.** `BitFingerprint` reads and writes three
text forms: the list of the bits that are set, the string of `0` and
`1` (`ToBitString`), and the hex text of FPS files (`BitVectToFPSText`).
The binary pickle of RDKit is not read.

**D10. No new dependency.** Popcount is `u64::count_ones`. The Mersenne
twister of phase 6 is written by hand, because RDKit uses parameters
that no crate has.

**D12. The molecule is not sanitised as RDKit sanitises it.** Added
during phase 2, to be confirmed by Tom. RDKit's `MolFromSmiles` rewrites
some groups before a generator sees them: `N(=O)=O` becomes the
charge-separated nitro group, and the perchlorate ion becomes
`[Cl+3]` with four `[O-]`. A generator of mini-mol uses the molecule as
the caller gives it, as every other algorithm here does.
`mm_standardise::cleanup` gives the same nitro group as RDKit, so a
caller who wants the bits of RDKit for such input standardises first.
The two molecules of the test set (pentavalent nitro, perchlorate) are
in `DIFFERENCES` with this reason. The acceptance of the whole plan
names only D4 and D5 as causes. This is a third cause, and the plan
does not handle it in another way.

### What was checked before the plan

On 2026-12-14, with RDKit 2026.09.3:

- A port of the Morgan algorithm in 40 lines of Python, with the hash
  function below, gives the sparse counts of
  `GetMorganGenerator(radius=2)` for 8 molecules (rings, a charge, an
  isotope, a cage, caffeine, aspirin). The hash and the rule for
  duplicate environments are therefore understood.
- `DataStructs.TanimotoSimilarity` and `DiceSimilarity` of two empty
  bit vectors are 0.0.
- The defaults of the generators: Morgan has radius 3 and no count
  simulation. Atom pairs and topological torsions have count
  simulation on. The path fingerprint has 2 bits for each feature,
  paths of 1 to 7 bonds, and branched paths. All have size 2048.
- MACCS keys are a vector of 167 bits. Bit 0 is never set.
- The aromatic bonds of mini-mol (the matches of `a:a` in `mm match`)
  against `Bond.GetIsAromatic` of RDKit, for the 726 molecules of the
  descriptor tests. 375 molecules have an aromatic bond in one of the
  two programs. 11 of them differ, in 48 of 3,890 aromatic bonds. Each
  different bond is aromatic only in mini-mol. The molecules: azulene
  (two forms) and guaiazulene (1 bond each), porphine (two rows) and
  heme b (6 each), borazine (6), arsole (5), riboflavin (1), and
  piroxicam and meloxicam (5 each, the ring with the sulfone). The set
  has many unusual rings on purpose, so a set of drugs is expected to
  differ less. After the correction of phase 0, piroxicam and meloxicam
  agree, and 9 molecules differ.

### Facts from the RDKit source

Read the files at the tag `Release_2026_09_3` before you write code.
These notes say where to look. They do not replace the source.

- `Code/RDGeneral/hash/hash.hpp`. The hash result has 32 bits.
  `hash_combine(seed, v)` is
  `seed ^= hash(v) + 0x9e3779b9 + (seed << 6) + (seed >> 2)`, with
  wrapping arithmetic. The hash of a 32-bit integer is the integer. The
  hash of a vector or a pair starts from 0 and combines each element.
- `FingerprintUtil.cpp`, `getConnectivityInvariants`. The Morgan
  invariant of an atom is the hash of this vector: atomic number, total
  degree (hydrogens included), total hydrogen count, charge, the mass
  difference, and a final 1 only if the atom is in a ring. The mass
  difference is the mass of the atom minus the standard atomic weight,
  truncated to an integer. It is 0 for an atom with no stated isotope.
- `MorganGenerator.cpp`, `getEnvironments`. Each round sorts the
  neighbours as pairs (bond invariant, atom invariant), combines the
  layer number, the invariant of the atom and each pair, and keeps the
  set of bonds that the environment covers. An environment whose bond
  set occurred before is dropped, and its atom makes no more
  environments. Among environments of one round with equal bond sets,
  the one with the lowest code is kept, then the lowest atom index.
  The order between different bond sets does not change the result.
- `MorganGenerator.cpp`, `MorganBondInvGenerator`. The bond invariant
  is the value of the RDKit bond type (1, 2, 3, and 12 for aromatic).
  With chirality, a double bond with stereo has a different value. Take
  the enum values from `Bond.h`.
- `FingerprintGenerator.cpp`, `getFingerprintHelper`, `getFingerprint`
  and `getCountFingerprint`. These have the folding, the count
  simulation (bounds 1, 2, 4, 8, which divide the size by 4) and the
  extra bits for each feature. The extra bits come from a Mersenne
  twister with special parameters, seeded with the code of the
  environment, through `boost::uniform_int<>(0, INT_MAX)`.
- `FingerprintUtil.cpp`, `getFeatureInvariants` and `smartsPatterns`.
  The six feature definitions of FCFP. Pattern *i* sets bit *i* of the
  invariant of each atom that it matches.
- `FingerprintUtil.cpp`, `getAtomCode`, and `AtomPairGenerator.cpp`,
  `TopologicalTorsionGenerator.cpp`. The atom code has the branch
  count, the π electron count (`numPiElectrons` in
  `Code/GraphMol/Atom.cpp` or near it) and an index in a table of 16
  atomic numbers. The paths of the torsions come from
  `findAllPathsOfLengthN` in `Code/GraphMol/Subgraphs/`.
- `RDKitFPGenerator.cpp` and `generateBondHashes`. The path fingerprint
  uses `findAllSubgraphsOfLengthsMtoN`.
- `MACCS.cpp`. 166 keys as SMARTS with count limits, and some keys in
  code (the count of aromatic rings, the count of fragments).
- `Code/DataStructs/BitOps.cpp` for the similarity functions and their
  results for empty vectors. `Code/SimDivPickers/MaxMinPicker.h` and
  `rdkit/ML/Cluster/Butina.py` for phase 7.

Data that is copied (the feature SMARTS, the table of atomic numbers,
the MACCS keys) goes in its own file under
`crates/fingerprint/src/data/`, with the header that "How RDKit
reference data works here" requires.

### The crates

`crates/similarity`, package `mm-similarity`. It depends on no crate
of the workspace, only on `thiserror`. It has `BitFingerprint`,
`CountFingerprint`, the text forms, the similarity functions,
`Library`, Butina clustering and MaxMin selection.

`crates/fingerprint`, package `mm-fingerprint`. It depends on
`similarity` for the types, on `core`, `query` and `parse` (to read
the SMARTS of its tables, as `mm-descriptors` does) and on `algo` (CIP
labels for chirality). It has `Prepared`, the hash, each generator and
the tables that are copied from RDKit. It exports the types of
`mm-similarity` again, so a caller needs one crate.

Neither makes a cycle, and only `mm` and `wasm` depend on them. Add
both to the list of crate dependencies above.

A sketch of the public API. The names can change, the shape must not:

```rust
// mm-similarity

/// A bit vector with a fixed size.
pub struct BitFingerprint { /* words: Box<[u64]>, size: u32 */ }
/// Counts by code, not folded or folded. Sorted by code.
pub struct CountFingerprint { /* entries: Vec<(u64, u32)>, size: Option<u32> */ }

pub fn tanimoto(a: &BitFingerprint, b: &BitFingerprint) -> Result<f64, SizeMismatch>;
pub fn dice(..);
pub fn tversky(.., alpha: f64, beta: f64);
// The same three for CountFingerprint.

pub struct Library { .. }         // many BitFingerprints of one size

// mm-fingerprint

/// A molecule that is ready for every generator: hydrogens folded,
/// a `Target`, and the map back to the atoms of the caller.
pub struct Prepared<'m> { .. }
impl Prepared<'_> { pub fn new(molecule: &Molecule) -> Result<Prepared<'_>, UnknownHydrogens>; }

pub struct Morgan { .. }          // from MorganOptions
pub struct AtomPairs { .. }       // from AtomPairOptions
pub struct Torsions { .. }
pub struct Paths { .. }
// Each has:
//   fn bits(&self, &Prepared) -> BitFingerprint
//   fn counts(&self, &Prepared) -> CountFingerprint          (folded)
//   fn sparse_counts(&self, &Prepared) -> CountFingerprint   (not folded)
//   fn explain(&self, &Prepared) -> (BitFingerprint, BitInfo)

pub fn maccs(prepared: &Prepared) -> BitFingerprint;          // 167 bits
```

`BitInfo` gives, for each bit, the environments that set it. An
environment is an enum: a Morgan centre with its radius, an atom pair
with its distance, or a path of atoms. Each options struct has a
meaningful `Default` (D7) and is `Clone + Debug + PartialEq`.

The generators do not fail after `Prepared::new`. Each crate has one
`thiserror` enum. `mm-similarity`: a size of 0, a size mismatch, and a
text form that does not parse. `mm-fingerprint`: count bounds that do
not fit the size, and the errors of `mm-similarity`, wrapped.

### Phases

Each phase is one or more commits. Each commit passes the three
commands of `CLAUDE.md`. A phase is done when its acceptance test
passes and `docs/validation.md` has its row.

The RDKit tests use the pattern of `smarts_rdkit.py`. The molecules
are those of `crates/descriptors/tests/data/descriptors_rdkit.py`
(726 molecules), so that the known aromaticity cases are the same.
Each TSV row has the name, the SMILES, and the sparse counts as
`code:count` pairs. The Rust test compares the whole map.

#### Phase 0: preparation

- Correct Hückel's rule for a ring atom that is not carbon and has a
  double bond only to atoms outside the ring system, such as the sulfur
  of a sulfone. It interrupts the loop. Before, it counted as an empty
  p orbital, and the sultam ring of piroxicam was aromatic. Remove the
  entries of `DIFFERENCES` that this correction ends. One commit.
- Move the table of standard atomic weights from
  `crates/descriptors/src/data/weights.rs` to `mm-core`, as
  `Element::standard_weight`. `mm-descriptors` then uses it. The
  descriptor tests must not change. One commit.
- Create the two crates, each with its `Cargo.toml` and its error
  type. One commit.

#### Phase 1: types and similarity (`mm-similarity`)

- `BitFingerprint`: set, test, count, iterate the bits that are set,
  fold to half the size, and the three text forms of D9.
- `CountFingerprint`: from a sorted iterator of codes, with `get`,
  `iter`, and `to_bits`.
- Tanimoto, Dice and Tversky for both types, with the results of RDKit
  for empty vectors.

Acceptance: `tests/similarity_rdkit.rs`. A script makes 200 pairs of
random bit vectors of sizes 64, 1024 and 2048 (with a fixed seed, and
with empty and full vectors) and 200 pairs of count vectors. It prints
each vector as FPS hex or as pairs, and the three similarities. The
test reads the vectors, so it also tests the FPS reader. Every value
agrees within 1e-12. No `DIFFERENCES`.

#### Phase 2: Morgan (ECFP)

- The hash function, in its own module with unit tests against values
  from the Python port.
- `Prepared`, the atom and bond invariants, the environments, and the
  shared function that makes the result (D3) with the count simulation.
- `MorganOptions`: radius, size, chirality, bond types, ring
  membership, count simulation with its bounds, redundant
  environments, and only nonzero invariants.
- `explain`, with atom ids of the molecule of the caller (D6).

Acceptance: `tests/morgan_rdkit.rs`.

- Sparse counts at radius 0, 1, 2 and 3 for the 726 molecules.
- The bits of size 2048 and 1024 at radius 2, and with count
  simulation.
- With chirality, for the molecules that have stated stereo. Measure
  the difference of D5 here, and record the decision.
- The bit information of 20 molecules against `AdditionalOutput`.
- A property test with no RDKit: 10 random SMILES of each of 100
  molecules give the same counts, and a molecule with hydrogen atoms
  gives the counts of the molecule without them.

One-off check, recorded in "What was checked": the first 10,000
compounds of a PubChem SDF, ECFP4 with size 2048. Report how many
molecules have every bit equal, and the cause of each class of
difference. Expect the causes to be the aromaticity model and the
molecules that one of the two readers rejects.

#### Phase 3: feature Morgan (FCFP)

- The six feature definitions as data. Each must parse. If the SMARTS
  parser rejects one, add the feature to the parser and the matcher in
  a separate commit with a row in `smarts_rdkit.py`. Do not rewrite the
  pattern.
- `Invariants::Feature` in `MorganOptions`, and custom patterns from
  the caller.

Acceptance: `tests/morgan_rdkit.rs` gets the feature columns: the
invariant of each atom, and the sparse counts at radius 2. The
invariants are compared first, because they show which definition
differs.

#### Phase 4: atom pairs and topological torsions

- The π electron count of RDKit and the atom code. Compare the atom
  codes with `rdMolDescriptors.GetAtomPairAtomCode` before the
  fingerprints.
- The matrix of topological distances, by breadth-first search from
  each atom. It stays private to the crate unless `mm-core` has a use.
- Atom pairs: minimum and maximum distance, count simulation on by
  default, the hashed code for a folded result and the packed code for
  a sparse result.
- Topological torsions: a port of `findAllPathsOfLengthN` for paths of
  atoms, the rule for a path that closes a ring, and the 64-bit packed
  code. The count of atoms in a torsion is an option (default 4).

Acceptance: `tests/pairs_rdkit.rs`. Atom codes, sparse counts and
folded counts for both kinds, 726 molecules, with and without
chirality.

#### Phase 5: MACCS keys

- The 166 keys as a data file: the SMARTS, the minimum count, and the
  keys that code calculates.
- Each SMARTS must parse (the same rule as phase 3).

Acceptance: `tests/maccs_rdkit.rs`. The 167 bits of each of the 726
molecules against `MACCSkeys.GenMACCSKeys`. A difference is listed by
key number, so that `DIFFERENCES` names the key and the reason.

#### Phase 6: the RDKit path fingerprint

This phase has the most risk. It needs three exact ports: the
enumeration of subgraphs, the Mersenne twister with the parameters of
RDKit, and `boost::uniform_int`.

- First, a spike of one hour: port the random source alone, and
  compare 1,000 seeds with values from RDKit (a path fingerprint with
  1 bit for each feature and with 2 gives the pairs). If the values
  cannot be made equal, stop. Then ship the path fingerprint only
  with 1 bit for each feature, state this limit in the docs, and
  record the reason here.
- A port of `findAllSubgraphsOfLengthsMtoN` and
  `findAllPathsOfLengthsMtoN`. Only the set of subgraphs must be equal,
  not their order.
- The atom invariant, the bond hashes, and the hash of a path.
- `PathOptions`: minimum and maximum length, branched paths, bond
  order, size, bits for each feature, count simulation.

Acceptance: `tests/paths_rdkit.rs`. Sparse counts with 1 bit for each
feature, and the bits of size 2048 with the defaults, 726 molecules.
Check the run time on the largest molecules of the set: the count of
subgraphs grows fast, and a test that takes more than 10 seconds in a
debug build needs a smaller maximum length for those molecules.

#### Phase 7: bulk operations (`mm-similarity`)

- `Library`: add fingerprints, the similarity of one query against
  all, the best *k*, and all above a limit. The loop works on the
  words of one allocation.
- A similarity matrix in condensed form (the lower triangle), as the
  Butina function of RDKit takes it.
- Butina clustering, a port of `rdkit/ML/Cluster/Butina.py` with the
  same order of ties, so that the clusters are equal. The option to
  reorder after each cluster is included.
- MaxMin selection, a port of `MaxMinPicker`. RDKit selects the first
  item with a random number. The test gives the first item to both
  programs (`firstPicks`), and the selection is then equal.

Acceptance: `crates/similarity/tests/bulk_rdkit.rs`. The script makes
the ECFP4 fingerprints of 300 molecules of the set with RDKit and
prints them as FPS hex, so the test needs no generator.
The best 10 for 20 queries, the Butina clusters at limits 0.2, 0.4
and 0.6, and a MaxMin selection of 30 from a given first item. No
`DIFFERENCES` is expected, because both programs use the same
fingerprints.

Also a benchmark with no test: the time for one query against 1
million fingerprints of size 2048 in a release build. Record it. No
SIMD code and no threads in this plan.

#### Phase 8: surfaces

- CLI `mm fingerprint`: a SMILES and a kind (`morgan`, `feature-morgan`,
  `atom-pairs`, `torsions`, `maccs`, `paths`) with its options. It
  prints the bits that are set, or `--hex`, `--counts`, `--json`, and
  `--explain` for the environments of each bit.
- CLI `mm similar`: a query SMILES and a file (SMILES or SDF). It
  prints the best *k* or all above a limit, with the similarity. An
  option selects the kind and the measure.
- CLI `mm cluster`: a file, a limit, and the Butina clusters. Add
  `--pick n` for a MaxMin selection.
- wasm: `mm_fingerprint` (bits and bit information as JSON) and
  `mm_similarity` (two SMILES, each kind, each measure), with the
  wrapper and the types in `mini-mol.js` and `mini-mol.d.ts`.
- Demo page: a "Similarity" tab. Two molecules, the similarity for
  each kind, and the list of Morgan bits. A click on a bit shows its
  atoms. If `mm-draw` cannot mark atoms, show the atom indices and
  record atom marks as future work. Do not add them in this plan.
- README: the crate map and one example. `docs/validation.md`: a
  section "Fingerprints and similarity" with a row for each test and
  each one-off check.

### Acceptance of the whole plan

- Each test above exists and passes, and each `DIFFERENCES` entry has
  a reason.
- For the 726 molecules, the ECFP4 bits of size 2048 are equal to
  those of RDKit for every molecule that is not in `DIFFERENCES`, and
  the list has only causes that D4 and D5 name.
- `mm fingerprint "CCO" morgan --hex` prints the text that
  `DataStructs.BitVectToFPSText` gives for the same options.

### Risks

- **Aromaticity** (D4) is the main cause of unequal bits. The one-off
  check of phase 2 gives the size of the problem on real data, and D4
  says what follows from each result.
- **Legacy chirality** (D5). Measured in phase 2.
- **The random source** of phase 6. The spike decides.
- **SMARTS features** that the parser does not read, in phases 3 and
  5. Each is a separate commit, and can add time.
- **RDKit SMARTS semantics.** A pattern can parse and still match
  differently, for example `v` (valence) or a ring bond. The
  comparison of the invariants in phase 3 and the keys in phase 5
  finds this.

### What was checked

Fill this in as each phase ends.

- Phase 1 (2026-12-14): the 400 pairs of `similarity_rdkit.rs` agree
  with RDKit within 1e-12. No `DIFFERENCES`.
- Phase 2 (2026-12-14): `morgan_rdkit.rs` compares the sparse counts
  of radius 0 to 3, the ECFP4 bits of sizes 2048 and 1024, the bits with
  count simulation, the sparse counts with chirality (199 molecules with
  stereo) and the bit information of 20 molecules. 707 of the 726
  molecules agree in every column. The 19 in `DIFFERENCES`: 9 for the
  aromaticity model (the 9 molecules above), 2 that RDKit's sanitisation
  rewrites (perchlorate as `[Cl+3]` with four `[O-]`, and `CN(=O)=O` as
  the charge-separated nitro group), and 8 for the legacy chirality
  labels (D5). In addition, the order of the environments within one bit
  of the bit information differs for 6 molecules: RDKit numbers the ring
  closure bonds of a SMILES string last, and it sorts the environments
  of one radius by their bonds. The test compares the environments of
  each bit as a set.
- Phase 2, one-off (2026-12-14, ECFP4, size 2048): the first 10,000
  compounds of PubChem (`Compound_000000001_000500000.sdf.gz`, CID 1 to
  10,442). mm-parse rejects 4 (Ce, Pr, Tc). Of the other 9,996, 9,813
  (98.2%) have every bit equal. The 183 others: 101 (1.0%) because
  RDKit's Molfile reader keeps a hydrogen atom that defines the stereo
  of an imine (`[H]/N=C(\N)...`) or sits on an oxonium, 59 (0.59%)
  because of the aromaticity model, and 23 (0.23%) because mm-parse
  gives implicit hydrogens to a metal atom where RDKit gives none (a
  one-bond Hg, Pb²⁺, Sn²⁺, Cd). Of the 59, mini-mol has more aromatic
  bonds in 51 (flavins, acridine and xanthene dyes, azulenes,
  porphyrins, a phosphazene). RDKit has more in 8: bilin pyrroles with
  exocyclic C=C, and fused rings with quinone C=O (indanthrone,
  hypocrellin). The aromaticity class is below 1%, so by D4 the
  difference is documented and the default model stays.
- After the plan (2026-12-14): the metal hydrogens are fixed in
  `mm-core`. Zinc, cadmium and mercury have no normal valences, as in
  RDKit. The valences of a charged atom are those of the element whose
  atomic number is the atomic number of the atom minus its charge, so
  Pb²⁺ (like mercury) and Sn²⁺ (like cadmium) have none. The implicit
  hydrogen counts of all 401,828 atoms of the 9,996 compounds now agree
  with RDKit, and 9,836 compounds (98.4%) have every ECFP4 bit equal.
  The 160 others are the 101 imine and oxonium hydrogens and the 59 of
  the aromaticity model.
- Phase 3 (2026-12-14): the six feature definitions parse with no
  change to the SMARTS parser. `morgan_rdkit.rs` compares the feature
  invariant of each atom (against `rdMolDescriptors.GetFeatureInvariants`)
  and the FCFP4 sparse counts. Every molecule that is not in
  `DIFFERENCES` agrees. Of the molecules in the list, the invariants
  differ for the five where RDKit does not make some atoms aromatic
  (porphine twice, heme b, borazine, arsole) and for pentavalent nitro,
  whose charged nitrogen matches `[#7;+]` in RDKit only.
- Phase 4 (2026-12-14): `pairs_rdkit.rs`. The atom codes of
  `GetAtomPairAtomCode`, and the sparse counts, folded counts and bits of
  both kinds, agree for 722 of the 726 molecules. The π electron count
  of RDKit (excess bond order, 0 for sp³, 1 for aromatic) agrees with
  `AtomRef::hybridisation` of mm-core on every atom of these molecules,
  sulfones and phosphates included. The 4 others: perchlorate and
  pentavalent nitro (sanitisation) and borazine and arsole (aromaticity).
  With chirality, 14 of the 199 molecules with stereo differ, all
  because of the legacy labels (D5). An atom code uses the label of
  every centre, so this is more than for Morgan: the legacy perception
  also labels the sulfoxide sulfur wrongly, gives R or S to
  pseudo-asymmetric centres (tropanes), and gives no label to
  myo-inositol.
- Phase 5 (2026-12-14): the 136 SMARTS patterns of `MACCS.cpp` parse
  with no change to the SMARTS parser. `maccs_rdkit.rs` compares the 167
  bits of the 726 molecules with `MACCSkeys.GenMACCSKeys`. 715 agree.
  The 11 others are the molecules with a different aromaticity or
  sanitisation (azulenes, riboflavin, porphines, heme b, borazine,
  arsole, perchlorate, pentavalent nitro), in 10 keys. Key 125 uses the
  relevant cycles of mm-core and not RDKit's symmetrized SSSR. No
  molecule of the test shows a difference from this.
- Phase 6 (2026-12-14): the spike passed. `src/random.rs` compares the
  first value of the twister with RDKit for 1,000 seeds (514 of them
  above 2^31). `tests/data/twister_rdkit.py` gets the values from a path
  fingerprint of size 2^31 with 2 bits for each feature. All agree, so
  the path fingerprint keeps RDKit's default of 2 bits for each feature.
  The subgraph search is a direct port of `recurseWalkRange`. The path
  search of the torsions is now shared, with RDKit's rule that a ring
  closure is allowed only in the step to the largest length.
  `paths_rdkit.rs` compares 4 columns for the 726 molecules: the sparse
  counts with 1 bit for each feature, and the bits (as FPS hex) of the
  defaults, of linear paths and of no bond order. 715 agree. The 11
  others are the molecules with a different aromaticity or
  sanitisation. Run time: 72 ms in a debug build for the slowest
  molecule (dodecahedrane, 26,144 subgraphs), and 2.3 s for the 726
  molecules with one generator. The maximum length stays at 7.
- Phase 7 (2026-12-14): `crates/similarity/tests/bulk_rdkit.rs`, on
  the ECFP4 fingerprints (FPS hex from RDKit) of the first 300
  molecules. The best 10 for 20 queries (indices and similarities, with
  no tolerance), the Butina clusters at the thresholds 0.2, 0.4 and 0.6
  with and without reordering, and MaxMin picks of 30 from the first
  picks 0 and 123: all equal to RDKit. Benchmark
  (`cargo run --release -p mm-similarity --example library_search`,
  Apple M5 Pro): one query against 1 million fingerprints of 2048 bits
  takes 6.8 ms for all similarities and 7.3 ms for the best 10. With no
  first pick, `max_min` picks item 0 first. RDKit picks a random item.
- Phase 8 (2026-12-14): `mm fingerprint`, `mm similar` and
  `mm cluster`. A unit test in `crates/mm/src/fingerprint.rs` checks that
  `mm fingerprint "CCO" morgan --hex` prints the text of
  `DataStructs.BitVectToFPSText` for the defaults of
  `GetMorganGenerator`. The command was also run against the output of
  RDKit by hand: equal. wasm: `mm_fingerprint` and `mm_similarity`,
  with `fingerprint` and `similarity` in `mini-mol.js` and
  `mini-mol.d.ts`, checked from Node. The dispatch over the six kinds is
  `Kind` and `Generator` in `mm-fingerprint`, which the command and the
  module share. The demo has a "similarity" tab (`#similarity`): the
  table of the 6 kinds and 3 measures, and the Morgan bits of each
  molecule. A click on a bit marks its atoms with the halos that the
  page already draws behind the atoms, so `mm-draw` needs no change. A
  headless Chrome run rendered the tab with the values of RDKit for
  aspirin and salicylic acid. The click on a bit was not run in a
  browser. The README has the two crates in the crate map, a Rust
  example (a doctest), command-line and JavaScript examples.

---

## Future work

Each subject here needs its own plan before work starts. The notes
record what is already known.

### Reactions and graph editing

What it is: reaction SMARTS (`reactants>>products`) applied to
molecules to give products, and the smaller editing operations built
on the same machinery.

Scope:

1. Reaction SMARTS and reaction SMILES in `mm-parse`: the `>` parts,
   atom maps, and component grouping `(C.C)`, which the SMARTS parser
   rejects now.
2. A `Reaction` type: reactant templates as `Query`s, product
   templates, and the atom map between them.
3. `Reaction::run(&[&Molecule])`: every way that the templates match,
   each giving a product set. Mapped atoms keep the properties that
   the product template does not state. Unmapped product atoms are
   created. Unmapped reactant atoms are removed. Each product carries
   the origin of each atom.
4. Stereo at mapped centres: kept, inverted or created, as the
   template states.
5. The small operations: delete a substructure, replace a
   substructure, replace a core and return the side chains.
6. Then, on top: Murcko scaffolds, BRICS and RECAP fragmentation,
   R-group decomposition, and the normalisation rules of
   `mm-standardise` rewritten as reaction SMARTS.

Reaction prediction is a separate subject. `mm-react` finds the facts
that prediction needs. The rules that use
those facts will make their products with the machinery of this
section.

What it needs: the graph edit primitive
`MoleculeBuilder::append_with` is the foundation. Canonical SMILES
removes duplicate products.

Design points already known:

- Atom maps are not part of a `Molecule`. `Smiles::atom_class` keeps
  them beside the molecule. Keep that shape: an `AtomMap<Option<u32>>`
  laid over a molecule, as `Locants` is.
- A product template can state an atom that no `Molecule` can hold
  until its hydrogens are fixed. Decide how hydrogen counts on product
  atoms are derived (RDKit recalculates them) before the API is drawn.
- Wildcard atoms and attachment points (`*`, `[*:1]`) are needed for
  side chains and scaffolds with exit vectors. `Atom` has no wildcard.
  This is a change to `mm-core`, or a separate type for a fragment
  with open positions. Decide it there, not in passing.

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
