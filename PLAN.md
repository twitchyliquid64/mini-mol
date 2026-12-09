# Plan: the cheminformatics layer

This plan adds the parts of a cheminformatics toolkit that sit on top of
the molecular graph: a canonical form, descriptors, small-molecule file
formats, and standardisation with tautomers. RDKit is the reference for
behaviour and for test data.

The plan has four phases. Each phase is written so that an agent with no
other context can do it. Do one phase per session, in order. Phases 3
and 4 use the results of phase 1.

| Phase | Subject | Main crates |
|---|---|---|
| 1 | Canonical ranking, canonical SMILES, possible stereocentres | `mm-core`, `mm-parse` |
| 2 | Descriptors | new `mm-descriptors`, `mm-core` |
| 3 | File formats: Molfile and SDF (V2000), XYZ | `mm-parse`, `mm-space` |
| 4 | Standardisation and tautomers | new `mm-standardise`, `mm-core` |

Two more subjects are described at the end as future work: fingerprints
and reactions. Do not start them as part of a phase.

The earlier plan (substructure search and the 3D work, both complete) is
in git history: `git show 2761c9c:PLAN.md`. Its decision records explain
why `Conformer`, `AllAtom`, `Target` and `Structure` are shaped as they
are. Read the relevant part if a phase touches one of them.

## Where we are

Update this list when a step lands.

1. [x] Phase 1: canonical ranking and canonical SMILES
2. [x] Phase 2: descriptors
3. [x] Phase 3: Molfile, SDF and XYZ
4. [x] Phase 4: standardisation and tautomers

---

## Read this before any phase

### Rules

`CLAUDE.md` has the hard rules. The ones that agents most often break:

- Comments and doc comments are in Simplified Technical English.
- Run `cargo clippy --all-targets -- -D warnings` for every change.
- Run only the tests of the crate you change while you work
  (`cargo test -p mm-core canon`). Run `cargo test --workspace` once at
  the end of the phase.
- Use Conventional Commits. Commit each step of a phase separately, on
  `main`. Push at the end of the session.
- Errors are `thiserror` enums. No `unwrap()` outside tests.
- A new dependency needs a reason. Everything in this plan can be done
  with `std`, `nom` and `thiserror`.

### The model that every phase builds on

- A `Molecule` (`crates/core/src/molecule.rs`) is immutable. Its
  `AtomId`s and `BondId`s are dense indices. To change a molecule, build
  a new one with `MoleculeBuilder`. `MoleculeBuilder::append(mol, f)`
  copies a molecule with atoms changed or removed, and keeps the stereo
  that is still valid. `mm_algo`'s private `rebuild` shows the pattern.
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
  Not read: ranges (`{2-3}`), `@?`, `z`/`Z`, component grouping. If a
  phase needs a SMARTS feature that the parser rejects, add the feature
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

`core` ← `query`, `space`, `algo` ← `layout` (core, space), `parse`
(core, query, space) ← `structure`, `bio`, `draw`, `sim` ← `mm`, `wasm`.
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

Use this pattern in every phase. An unexplained difference is a bug
until someone understands it. A difference caused by the aromaticity
model is expected and goes in the list.

Where a phase copies data from RDKit (SMARTS tables, parameters,
transform lists), take it from the RDKit source at the tag of the wheel
that `uv` installs (<https://github.com/rdkit/rdkit>), not from memory
and not from the numbers in this plan. RDKit has the BSD 3-Clause
licence. Put the copied data in its own file with a header that names
the RDKit source file, the version, and the copyright notice.

### Surfaces

Each phase ends with three surfaces over the library API:

- **CLI**: a subcommand in `crates/mm/src/`, one file per subcommand,
  registered in `main.rs` with a `long_about` that has an example. See
  `find.rs` (`mm match`) for the pattern.
- **wasm**: `crates/wasm/src/lib.rs` exports `extern "C"` functions that
  take a string and return JSON made with `crates/wasm/src/json.rs`.
  `report.rs` builds the report for `mm_describe`.
  `crates/wasm/js/mini-mol.js` wraps the exports and `mini-mol.d.ts`
  declares the types. `crates/wasm/build.sh` builds the module and
  copies it to `js/mini_mol.wasm`, which is committed.
- **Demo page**: `crates/wasm/demo/index.html`. It has tabs for its
  modes. Check the page in a browser after a change
  (`python3 -m http.server --directory crates/wasm 8000`).

Also update the crate map and add one example to `README.md`. The
README examples run as doctests of `mm-bio`.

### Definition of done for a phase

- Every step is committed. Clippy is clean. `cargo test --workspace`
  passes.
- The acceptance tests of the phase exist and pass.
- The phase has a "What was checked" section in this file, with the
  numbers from any one-off check (see each phase).
- "Where we are" is ticked. Decisions that the code does not show are
  recorded under the phase, with the reason.

---

## Phase 1: canonical ranking and canonical SMILES

### Goal

Give each molecule one canonical atom order and one canonical SMILES
string, so that two inputs are the same molecule exactly when their
canonical SMILES are equal. `smiles::write` is not canonical now: it
follows atom ids.

The same search also gives the symmetry classes of the atoms, and from
those the atoms and bonds that can be stereocentres. Phase 3 needs the
second result to read stereo from coordinates.

### The contract

For molecules `a` and `b` with known hydrogen counts:

    write_canonical(a) == write_canonical(b)  ⇔  a.is_same_molecule(&b)

with `Matching::default()` (stereo exact). The contract has one stated
limit: the SMILES writer drops stereo that SMILES cannot express (see
the docs of `smiles::write`), so two molecules that differ only in such
stereo get the same string. `CanonicalRanking` itself has no such limit.

The string is canonical for mini-mol. It is not RDKit's canonical
SMILES and will not be equal to it. Do not try to reproduce RDKit's
string.

### Design

**Where.** A new module `crates/core/src/canon.rs`. It reuses the
private `View` of `matching.rs`, which already folds plain explicit
hydrogens into counts, marks movable double bonds as `Alternating`, and
re-expresses stereo without the folded hydrogens. Move `View` and the
refinement function `classes` to a shared private module if that is
cleaner. The canonical form and the isomorphism test must use the same
normalisation, or the contract fails.

**Algorithm.** Individualisation and refinement, with an exact search:

1. Build the `View`. Give each atom an initial invariant from its
   `Label` and the sorted multiset of its `Link`s. Refine by the classes
   of the neighbours until the partition is stable.
2. If every cell has one atom, the order is done. Otherwise take the
   first smallest cell that has more than one atom. For each atom in
   it: put the atom in a cell of its own, refine, and recurse.
3. A leaf is a total order of the atoms. Its certificate is the
   molecule written in that order: the labels in order, the bonds as
   sorted `(i, j, kind)`, and the stereo. For a centre, the stereo part
   is the winding with its neighbours sorted by their new index (a
   hydrogen or lone pair sorts first). For a double bond, it is the
   geometry relative to the neighbour with the lowest new index at each
   end.
4. The canonical order is the leaf with the smallest certificate.
5. Two leaves with equal certificates give an automorphism. Collect the
   automorphisms in a union-find over atoms. Its sets are the symmetry
   classes (the orbits). Use the orbits to prune: at a search node, try
   only one atom from each known orbit of the automorphisms that fix
   the atoms already individualised.

The stereo is in the certificate and not in the refinement. This is
deliberate. It makes the result exact for meso compounds, for
pseudo-asymmetric centres and for a mark on an atom that is not a true
stereocentre (`C[C@H](C)O` and `C[C@@H](C)O` are the same molecule in
`is_same_molecule`, and get the same certificate here because the
search tries both orders of the two methyl groups and keeps the
smaller). A heuristic that folds parity into the invariants gets these
cases wrong.

**API** (names can change; the shape should not):

```rust
// mm-core
impl Molecule {
    /// Calculates the canonical order and the symmetry classes.
    pub fn canonical_ranking(&self) -> Result<CanonicalRanking, UnknownHydrogens>;
    /// Returns the same molecule with its atoms in canonical order.
    pub fn canonical_form(&self) -> Result<Canonical, UnknownHydrogens>;
    /// Returns the atoms and double bonds that can have stereo.
    pub fn possible_stereo(&self) -> Result<PossibleStereo, UnknownHydrogens>;
}
pub struct CanonicalRanking { /* rank: AtomMap<u32>, class: AtomMap<u32> */ }
pub struct Canonical { pub molecule: Molecule, pub map: AtomMap<Option<AtomId>> }
pub struct PossibleStereo { pub centres: Vec<AtomId>, pub bonds: Vec<BondId> }

// mm-parse
pub fn smiles::write_canonical(molecule: &Molecule) -> Result<String, UnknownHydrogens>;
```

- `rank` is a permutation of `0..len`. A plain explicit hydrogen ranks
  after every other atom, ordered by the rank of its neighbour.
- `class` has the same value for two atoms exactly when an automorphism
  of the molecule, stereo included, maps one to the other.
- `canonical_form` returns a molecule with: atoms in rank order; plain
  explicit hydrogens folded into counts (`map` is `None` for them);
  bonds added in sorted order; and the ring bonds of kind `Alternating`
  added with `add_aromatic_bond(.., AromaticOrder::Open)` so that
  `build` assigns one deterministic Kekulé form. Check that the
  kekuliser is deterministic for a fixed atom and bond order, and that
  an `Alternating` bond that is not in a ring keeps its order.
- `write_canonical` is `smiles::write(&mol.canonical_form()?.molecule)`.
  The existing writer is already deterministic for a fixed atom order:
  it starts at the lowest id and continues to the lowest unwritten
  neighbour. Do not write a second writer.

**Possible stereo.** A separate, small function on top of the classes:

- Calculate the symmetry classes with stereo ignored
  (`StereoMatching::Ignored` in the `View`).
- An atom is a possible centre if it can hold a `Tetrahedral` (four
  neighbours, or three and one hydrogen, or three and a lone pair on an
  element that `smiles.rs` accepts a lone pair for) and no two of its
  neighbours are in the same class.
- An atom with exactly two neighbours in the same class is still a
  possible centre if those two neighbours are in a ring through the
  atom, and that ring has another possible centre. This is the ring
  cis/trans case (1,4-dimethylcyclohexane). Iterate until no atom is
  added.
- A double bond is possible if each end has one or two other
  neighbours, the two neighbours of an end are not in the same class,
  and the bond is not in a ring of fewer than eight atoms.
- An amine nitrogen with three neighbours and a lone pair inverts
  freely. Exclude it unless it is a bridgehead in a ring system, as
  RDKit does.

### Steps

1. `canon.rs`: refinement, search, certificate, `canonical_ranking`.
   No pruning yet. Unit tests on small molecules.
2. Orbit pruning and the symmetry classes. Performance test below.
3. `canonical_form` and `smiles::write_canonical`.
4. `possible_stereo`, with the RDKit comparison.
5. CLI, wasm, demo, README.

### Tests and acceptance

In `crates/parse/tests/canonical.rs` (it needs the SMILES reader):

- **Invariance.** For each molecule of a corpus and several
  permutations of its atoms (`renumbered` in
  `crates/parse/tests/common/mod.rs`), `write_canonical` gives one
  string. Include stereo, charges, isotopes, explicit hydrogens,
  several components, fused aromatics and cages.
- **Contract.** Reuse the groups of `crates/parse/tests/same_molecule.rs`
  (`all_same`, `all_different`): equal strings within a same group,
  distinct strings within a different group.
- **Round trip.** `parse(write_canonical(m))` is the same molecule as
  `m`, and writes the same canonical string again.
- **RDKit random SMILES.** `tests/data/canonical_rdkit.py` prints, for
  about 300 molecules, ten random SMILES each
  (`Chem.MolToSmiles(m, doRandom=True)`) and RDKit's canonical SMILES
  as a group key. The test requires one canonical string for each
  group, and that two groups have the same string only if their
  molecules are the same by `is_same_molecule`. Include stereoisomer
  families: all isomers of tartaric acid, inositol, 1,4- and
  1,3-dimethylcyclohexane, 2,4-hexadiene, and a pseudo-asymmetric case
  such as 2,3,4-trihydroxyglutaric acid.
- **Symmetry classes.** Fixed expectations: benzene 1 class, toluene 5,
  cubane 1, naphthalene 3, both enantiomers of CHFClBr 5.
- **Possible stereo.** The same script prints RDKit's
  `FindPotentialStereo` result for each molecule. Compare the sets,
  with a `DIFFERENCES` list.
- **Performance.** In a release build: C60 fullerene, cubane,
  dodecahedrane, β-cyclodextrin and a 50-residue peptide each finish in
  under one second. Without orbit pruning C60 does not finish.

One-off check, with a throwaway program, recorded under "What was
checked": for every CCD component, the canonical SMILES of the
component equals the canonical SMILES of the molecule read from the
file's own SMILES descriptor, in exactly the cases where
`is_same_molecule` says they are the same.

### Surfaces

- `mm smiles` prints a `canonical` line. `mm smiles --canonical` prints
  only the canonical SMILES, for use in pipes.
- The wasm report gets `canonical` (string), a symmetry class for each
  atom, and `possibleStereo`. The demo page shows the canonical SMILES
  and marks unspecified stereocentres.

### Out of scope

- InChI and InChIKey. The reference implementation is about 100,000
  lines of C, and a rewrite is a project of its own. A binding to the
  C library would break the wasm build.
- A version-stable hash of the certificate.
- Symmetry-aware RMSD. It needs every automorphism, not only the
  classes. The search here can return them later.
- CIP labels (R/S, E/Z).

### Decisions

- **No `AromaticOrder::Open` in the canonical form.** `canonical_form`
  finds one perfect matching of the `Alternating` bonds itself
  (`kekule::pair_off`, in canonical order) and adds every bond with an
  explicit order. A double bond with a configuration is fixed as double
  before the matching. The kekuliser therefore cannot fail, and the
  Kekulé form depends only on the certificate.
- **Aromatic flags from Hückel's rule.** The canonical form flags the
  bonds of each ring that is aromatic by Hückel's rule, so that the
  string does not depend on the flags of the input. A ring that holds
  an end of a double bond with a configuration is not flagged: a bond
  between two lowercase atoms cannot carry a `/` or `\` mark, and the
  geometry would be lost. The CCD check found this (53 components).
- **Degree first in the initial colours.** The initial key is
  (degree, label, sorted links). The atom with rank 0 is then a chain
  end, and the canonical SMILES starts there (`CCO`, not `C(C)O`).
- **Stereo-inclusive symmetry classes.** A reflection is not an
  automorphism, because the stereo is in the certificate. Meso tartaric
  acid has 10 classes, and `C[C@H](C)O` has 4 (the mark on C2 is not a
  true centre, but the two methyls are still in different classes,
  because swapping them changes the stated winding).
  `possible_stereo` uses the classes with stereo ignored.
- **The tie rule of `possible_stereo` is more general than the design
  above.** A group of neighbours of a candidate in the same class is
  allowed if each member has a possible stereo element behind it. The
  search behind a member does not pass back through the candidate. For
  a tie through a ring, stated and unstated elements both count. For a
  tie between separate branches, the branches are first compared with
  the exact classes, with the candidate's own stereo removed; only
  unstated elements behind the branches that are still tied count. The
  sets shrink to a fixed point. This gives RDKit's answer for the ring
  cases (1,3,5-trimethylcyclohexane, inositols) and for the
  pseudo-asymmetric centres (2,3,4-trihydroxyglutaric acid,
  pentane-2,3,4-triol).
- **Possible centres.** Four neighbours (hydrogens included), or three
  and a lone pair on a group 15 or 16 element other than oxygen. A
  nitrogen with a lone pair also needs no conjugation and a
  three-membered ring or a bridgehead position, as RDKit does.
- **RDKit random SMILES.** `canonical_rdkit.py` drops a random SMILES
  that RDKit itself does not read back as the molecule of its key.
  RDKit 2026.09.3 has this fault for hexasubstituted cyclohexanes and
  inositols (20 of the 2,940 random SMILES). The dropped ones are
  listed as comments in the TSV.

### What was checked

- **Tests.** `crates/parse/tests/canonical.rs`: invariance under
  renumbering, the contract on the groups of
  `tests/common/groups.rs`, the round trip, fixed strings, the
  symmetry classes, and the RDKit data.
- **RDKit (2026.09.3).** 294 molecules, 2,920 random SMILES. Every
  group gives one canonical string, and two groups give the same string
  only if their molecules are the same. `possible_stereo` agrees with
  `FindPotentialStereo(cleanIt=True, flagPossible=True)` for all 294
  molecules except the two guanidines in `STEREO_DIFFERENCES`. There,
  RDKit accepts the C=NH bond of a guanidine, although the two NH2
  groups at the other end are equivalent.
- **Performance (release build, Apple silicon).** Time for
  `canonical_ranking` / `write_canonical`: C60 0.16 ms / 1.0 ms,
  cubane 0.01 ms / 0.03 ms, dodecahedrane 0.04 ms / 0.11 ms,
  β-cyclodextrin 0.09 ms / 7.1 ms, a 50-residue peptide 4.6 ms /
  4.7 ms.
- **CCD (components.cif of 2026-12-07, 52,302 components).** A
  throwaway program compared the component (read with
  `ccd::components`) with its SMILES descriptor (OpenEye
  `SMILES_CANONICAL`, else CACTVS). 49 components were not read
  (elements that mini-mol does not have, such as Pu and the
  lanthanides). 9 descriptors were not read (`[H]` written with
  `/`/`\` marks next to it, and the `|` bonds of RML). Of the remaining
  52,244 pairs:
  - 48,488 are the same molecule and have equal canonical SMILES.
  - 3,737 are different molecules and have different canonical SMILES.
    Most descriptors omit stereo that the component's coordinates give,
    or the reverse.
  - 0 are the same molecule with different canonical SMILES.
  - 19 are different molecules with equal canonical SMILES. All are in
    the stated limit of the contract: the canonical SMILES does not read
    back as the canonical form. The causes are marks on a conjugated
    chain that give a geometry to a double bond with none (OTT, the
    bilins and porphyrins), a mark on a ring double bond, a centre that
    SMILES cannot write (an oxygen with a hydrogen and a lone pair in
    543), and a double bond with no single bond to mark at one end.
    In PN2 the CCD reader gives a geometry from the coordinates to the
    C=C of a ketene (`C(N)=C=O`). The far end has only the C=O, so the
    geometry has no meaning. The CCD reader can skip a double bond
    with an end that has no other single bond; that is not done here.
  Before the aromatic-ring fix above, 72 pairs were in the last group.

---

## Phase 2: descriptors

### Goal

The numeric properties that are used to filter and describe small
molecules, with the same definitions and values as RDKit.

### Design

**Where.** A new crate `mm-descriptors` (`crates/descriptors`). It
depends on `mm-core`, `mm-query` and `mm-parse` (for SMARTS). Element
data goes in `mm-core`.

**Entry point.** Every descriptor needs known hydrogen counts, and most
need a `Target`. Check once:

```rust
pub struct Descriptors<'m> { /* molecule, Target, lazily calculated parts */ }
impl<'m> Descriptors<'m> {
    pub fn new(molecule: &'m Molecule) -> Result<Descriptors<'m>, UnknownHydrogens>;
    pub fn exact_mass(&self) -> Option<f64>;
    pub fn tpsa(&self) -> f64;
    // ...
}
```

Methods do not fail, except where a table has no value (see mass).
SMARTS tables are parsed once, in a `std::sync::LazyLock`.

**The descriptors**, each with the RDKit function that defines it:

| Method | RDKit | Notes |
|---|---|---|
| `molecular_weight` | `Descriptors.MolWt` | Average mass. Uses the isotope mass where `Atom::isotope` is set. `Formula::weight` ignores isotopes; leave it and document the difference. |
| `exact_mass` | `Descriptors.ExactMolWt` | Mass of the most abundant isotope of each element. |
| `heavy_atoms` | `HeavyAtomCount` | |
| `formal_charge` | `GetFormalCharge` | |
| `hbond_donors`, `hbond_acceptors` | `CalcNumHBD`, `CalcNumHBA` | SMARTS definitions from RDKit. |
| `lipinski_donors`, `lipinski_acceptors` | `NHOHCount`, `NOCount` | The counts of the rule of five. |
| `rotatable_bonds` | `CalcNumRotatableBonds` (strict) | The strict SMARTS from RDKit. |
| `tpsa` | `CalcTPSA` | Ertl's contributions. An option includes S and P. RDKit codes this by atom environment, not by SMARTS. |
| `crippen_log_p`, `crippen_mr` | `Crippen.MolLogP`, `MolMR` | Wildman and Crippen atom types: an ordered SMARTS table, the first match for an atom wins. Also return the contribution of each atom as an `AtomMap<(f64, f64)>`. |
| `fraction_sp3` | `CalcFractionCSP3` | |
| `rings` | `CalcNumRings` | RDKit counts the SSSR. Use bonds − atoms + components, which is the same number. |
| `aromatic_rings`, `aromatic_heterocycles`, ... | `CalcNumAromaticRings`, ... | From `Molecule::rings()` and Hückel. Differs from RDKit in cages and where the aromaticity models differ. |
| `heteroatoms` | `CalcNumHeteroatoms` | |
| `stereocentres`, `unspecified_stereocentres` | `CalcNumAtomStereoCenters`, `CalcNumUnspecifiedAtomStereoCenters` | From `Molecule::possible_stereo` of phase 1. |
| `lipinski_violations` | none | Count of the four rule-of-five limits that are broken. |
| `qed` | `QED.qed` | Bickerton's weighted desirability. Needs the eight properties above and the structural alert SMARTS from RDKit's `QED.py`. Do this last. |

**Isotope masses in `mm-core`.** Add `Element::monoisotopic_mass() ->
f64` and `Element::isotope_mass(mass_number: u16) -> Option<f64>`.
Generate the table with a committed script from RDKit's periodic table
(`GetMostCommonIsotopeMass`, `GetMassForIsotope`), in the style of the
existing element macro in `crates/core/src/elements.rs`. `exact_mass`
returns `None` if an atom has an isotope with no mass in the table.

### Steps

1. Isotope masses in `mm-core`.
2. The crate, `Descriptors::new`, and the descriptors that need no
   SMARTS: masses, counts, charge, rings, `fraction_sp3`.
3. Donors, acceptors and rotatable bonds.
4. TPSA.
5. Crippen logP and MR.
6. Stereocentre counts, rule of five, QED.
7. CLI, wasm, demo, README.

### Tests and acceptance

`crates/descriptors/tests/data/descriptors_rdkit.py` prints one row for
each molecule with every descriptor. Use about 500 molecules: the list
in `smarts_rdkit.py`, plus drugs and natural products that cover
charged groups, sulfur and phosphorus in several oxidation states,
halogens, isotopes, macrocycles and fused heteroaromatics. Write the
SMILES inline in the script.

`crates/descriptors/tests/rdkit.rs` compares every value: counts
exactly, masses to 10⁻⁶, logP, MR and QED to 10⁻⁴, TPSA to 10⁻². It has
a `DIFFERENCES` list. Expect entries for azulene-like rings, and for
ring counts in cages.

Also test that the atom contributions of Crippen sum to the total, and
that every descriptor is the same for a renumbered molecule.

### Surfaces

- `mm descriptors 'SMILES'` prints a two-column table. `--json` prints
  one JSON object.
- The wasm report gets a `descriptors` object. The demo page shows it
  as a table in the describe tab.

### Out of scope

Labute ASA and the VSA descriptors, topological indices (Balaban, Chi,
Kappa), BCUT, 3D descriptors, and RDKit's fragment counts (`fr_*`).
`mm_algo::functional_groups` stays hand-coded.

### Decisions

- **`Descriptors` has no lifetime.** `Descriptors::new` makes its own
  copy of the molecule, with every hydrogen atom that has one heavy
  neighbour folded into the count of that neighbour. It keeps a map
  from the input atoms to the folded atoms. The `Target` and the
  per-atom tables are calculated from the copy. An input with explicit
  hydrogen atoms therefore gives the same values as one with hydrogen
  counts. `molecule()` returns the copy.
- **`rings()` is the number of relevant cycles, not the cycle rank.**
  The design above was wrong: RDKit's `CalcNumRings` counts a
  symmetrised SSSR, which is larger than the cycle rank in cages.
  `Molecule::rings()` (the relevant cycles) gives the same number as
  RDKit for all 726 test molecules, cubane and β-cyclodextrin (135)
  included.
- **RDKit's atomic weights.** `molecular_weight` uses RDKit's average
  atomic weights (`crates/descriptors/src/data/weights.rs`, generated
  by `data/weights_rdkit.py`). `Element::atomic_weight` in `mm-core`
  keeps its own values, and `Formula::weight` uses them. The two can
  differ in the third decimal place.
- **`exact_mass` subtracts the mass of an electron for each unit of
  charge**, as RDKit does. A value is `None` if an atom has an isotope
  that the table does not have. `qed` uses the molecular weight and is
  `None` in the same case.
- **Options as enums.** `tpsa(PolarAtoms)` (`NitrogenOxygen`, the
  default, or `WithPhosphorusSulfur`) and `qed(QedWeights)` (`Mean`,
  the default, `Max` or `Unweighted`), not bool flags.
- **The Crippen table is the one in `Crippen.cpp`.** RDKit embeds the
  table as a string in the C++ source. The `Crippen.txt` file of the
  Python wheel differs from it in two rows (H2), and RDKit does not
  read that file. The atom types are found with `Uniqueness::Mapping`,
  and the first row that matches an atom gives its type.
  `crippen_contributions` gives the contribution of each input atom. An
  explicit hydrogen atom contributes 0, and the contribution of each
  hydrogen goes to its heavy neighbour.
- **Stereocentre counts against the non-legacy perception of RDKit.**
  The default (legacy) perception of RDKit finds no stereocentres in
  rings such as 1,4-disubstituted cyclohexanes.
  `descriptors_rdkit.py` calls `SetUseLegacyStereoPerception(False)`
  for the two stereo columns. This matches `possible_stereo`.
- **`entries()` lists every descriptor by name**, in a fixed order,
  with the default options. The CLI table, the CLI JSON and the wasm
  report all use it, so the three show the same names.
- **SMARTS parser changes, found by the RDKit data.** As RDKit does:
  an element that mini-mol does not have (`[#43]`, `[Ho]`) matches no
  atom and is not an error; `[Zn]` and `[Zr]` are elements and not the
  `Z` primitive; and an uppercase symbol outside the organic subset
  (`[Se]`, `[Te]`, `[As]`) is the element only, aromatic or not.
- **A `possible_stereo` fix, found by the RDKit data.** A tie through a
  ring now searches only the ring system of the tied neighbour. Before
  the fix, C4 of a 1-substituted 4-methylpiperidine was a possible
  centre if the substituent had a possible stereocentre. The new rows of
  `canonical_rdkit.tsv` test this.

### What was checked

- **Tests.** `crates/descriptors/tests/rdkit.rs` compares 34 columns
  for 726 molecules. `tests/properties.rs` tests that a renumbered
  molecule (the canonical form) and the same molecule with explicit
  hydrogen atoms give the same descriptors, that the Crippen and TPSA
  contributions sum to the totals, the rule-of-five violations, and the
  `None` cases.
- **RDKit (2026.09.3).** 726 molecules: the list of `smarts_rdkit.py`
  and drugs, natural products, salts, isotopes, cages and macrocycles.
  All values agree to the tolerances of the plan, except 16 molecules
  in `DIFFERENCES`:
  - Aromaticity (Hückel's rule against RDKit's model): azulene, azulene
    written in Kekulé form, guaiazulene, piroxicam, meloxicam,
    riboflavin, porphine, a chlorophyll fragment, heme b, borazine and
    arsole. The ring counts, and the Crippen, TPSA and QED values that
    depend on aromaticity, differ.
  - RDKit's SMILES reader changes the input (`MolOps::cleanUp`):
    perchlorate and a pentavalent nitro group become charge-separated.
  - Stereo that is not tetrahedral: RDKit counts the octahedral centre
    of SF6 and of PF6⁻ (the bmim salt). It also makes the phosphorus of
    hypophosphorous acid a stereocentre.
- **Performance (release build, Apple silicon).** `qed` takes about
  0.25 ms for each molecule. For all 726 molecules: `hbond_acceptors`
  16 ms, `rotatable_bonds` 63 ms, `crippen_log_p` 44 ms.

---

## Phase 3: Molfile, SDF and XYZ

### Goal

Read and write the two most common small-molecule coordinate formats.
After this phase a molecule from a vendor SDF or a docking pose can be
read with its stereo, and a minimised conformer can be written for
another tool.

### Design: Molfile and SDF (V2000)

**Where.** `crates/parse/src/molfile.rs` and `crates/parse/src/sdf.rs`.
`mm-parse` gains a dependency on `mm-layout` (no cycle: `mm-layout`
depends on core and space, and has `mm-parse` only as a
dev-dependency).

The format is the CTfile specification (BIOVIA, "CTfile Formats"). The
fields are in fixed columns. Read them by column, not by whitespace:
the counts line `100100` is 100 atoms and 100 bonds. Accept CRLF line
ends.

**What a read returns.**

```rust
pub struct Molfile {
    // molecule, title, comment, coordinates, skipped property lines
}
pub enum Coordinates {
    /// Every coordinate is zero.
    None,
    Flat(mm_layout::Coordinates),
    Space(mm_space::Positions),
}
impl Molfile {
    pub fn molecule(&self) -> &Molecule;
    pub fn conformer(&self) -> Option<Conformer<'_>>;   // Space only
    pub fn layout(&self) -> Option<Layout<'_>>;          // Flat only
    pub fn unclear_centres(&self) -> &[AtomId];
    pub fn unclear_bonds(&self) -> &[BondId];
}
pub fn molfile::parse(input: &str) -> Result<Molfile, Error>;
pub fn sdf::records(input: &str) -> impl Iterator<Item = Result<Record, Error>> + '_;
pub struct Record { pub molfile: Molfile, pub data: Vec<(String, String)> }
```

The file is 3D if any z coordinate is not zero, 2D if any x or y is not
zero, and has no coordinates otherwise. The `2D`/`3D` field of the
header is not trusted.

**Decisions.**

1. **Stereo comes from the coordinates and wedges, not from the parity
   fields.** This follows the existing rule that for a file the
   coordinates are the truth. The atom parity field and the chiral flag
   are ignored on read, as RDKit ignores them.
   - 3D: call `mm_space::perceive_stereo` at the centres and bonds of
     `Molecule::possible_stereo` (phase 1). The conformer then agrees
     with the molecule by construction.
   - 2D: a centre gets stereo only if one of its bonds is a wedge (bond
     stereo 1 is up, 6 is down, and the first atom of the bond line is
     the narrow end). Give the wide end of each wedge a z of ±1, and
     call `perceive_stereo` on these positions at the centres that have
     a wedge. `mm_layout`'s `to_3d_guess` (`crates/layout/src/lift.rs`)
     does the same lift for its own purpose. A double bond gets its
     geometry from the 2D coordinates, unless its bond stereo is 3
     (either) or one of its neighbours has a wavy bond (stereo 4).
   - A centre or bond where the drawing is ambiguous goes in
     `unclear_centres` or `unclear_bonds`, and gets no stereo.
   - No coordinates: no stereo.
2. **Hydrogen counts.** If the valence field of an atom is set, the
   count is that valence minus the bond sum (15 means zero). Otherwise
   build with `Hydrogens::Infer`. Compare the counts with RDKit over
   the test corpus and record the differences. Charged atoms and metals
   are where the MDL rules and `Element::normal_valences` can disagree.
3. **Charges and isotopes.** `M  CHG` and `M  ISO` lines override the
   atom block fields, as the specification says.
4. **Aromatic bonds** (type 4) go through `add_aromatic_bond(..,
   AromaticOrder::Open)`. The writer always writes a Kekulé form.
5. **What is refused, with a named error.** Radicals (`M  RAD`), query
   bond types 5 to 8, atom lists, the atom symbols `A`, `Q`, `*`, `L`,
   `R#`, and V3000 (`V3000` in the counts line). `Molecule` cannot hold
   these. An error gives the line number.
6. **What is skipped.** Other `M  ` property lines, including Sgroups.
   Their codes are kept in `Molfile::skipped()`, so a caller can see
   that the file had them. This is not an error because ChEMBL and
   PubChem files commonly have display Sgroups.
7. **SDF.** A record with an error does not stop the iterator: the
   reader continues after the next `$$$$`. An error gives the record
   number. Data fields keep their order. A field name is the text
   between `<` and `>` of the `> <name>` line.
8. **Writing.** `molfile::write(&Molecule)` (no coordinates),
   `write_flat(&Layout)` (2D, with wedges from `Layout::wedges`) and
   `write_space(Conformer)` (3D). Each returns `Result<String,
   TooLarge>`: V2000 holds at most 999 atoms and 999 bonds.
   `sdf::write` takes records. Hydrogens are written as the molecule
   has them; the writer does not add or remove atoms.

### Design: XYZ

**Where.** `crates/parse/src/xyz.rs`, and bond perception in
`crates/space/src/bonds.rs`.

An XYZ file has elements and positions and no bonds, so a read does not
return a `Molecule`:

```rust
pub struct Xyz { pub comment: String, pub elements: Vec<Element>, pub points: Vec<Point3> }
pub fn xyz::parse(input: &str) -> Result<Vec<Xyz>, Error>;       // one for each frame
pub fn xyz::write(conformer: Conformer<'_>, comment: &str) -> String;
impl Xyz {
    /// Returns the positions for `molecule`, if the elements are those
    /// of its atoms, in order.
    pub fn positions_for(&self, molecule: &Molecule) -> Result<Positions, Mismatch>;
}
```

There are two ways to get a molecule, and the API keeps them apart:

- The caller has the molecule (for example a file written earlier from
  an `AllAtom`): `positions_for`.
- The caller has only the file: `mm_space::guess_bonds(&elements,
  &points, total_charge) -> Result<Guessed, GuessError>`. The name says
  that it is a guess. The earlier plan states that nothing is guessed
  from distances inside `Structure::read`, and that stays true.

`guess_bonds`:

1. Two atoms are bonded if their distance is less than the sum of
   their covalent radii plus 0.45 Å (`Element::covalent_radius`). Use
   `mm_space::Grid` for the neighbour search.
2. Bond orders: the input must have every hydrogen as an atom. The
   unfilled valence of an atom is its normal valence minus its degree.
   Assign double and triple bonds between neighbours that both have
   unfilled valence. This is a matching problem, like kekulisation;
   where there is a choice, prefer the shorter bond.
3. Formal charges: an atom whose valence still does not fit gets a
   charge by simple rules (a nitrogen with four bonds is +1, an oxygen
   with one bond and no hydrogen is −1), so that the sum is
   `total_charge`. If no assignment fits, return an error that lists
   the atoms.
4. Stereo: `perceive_stereo` at `possible_stereo`.

`Guessed` holds the molecule and its positions. This function also
serves the item "bonds guessed from distances" that `mm-structure`
left for later, but do not wire it into `mm-structure` in this phase.

### Steps

1. `molfile::parse` without stereo: atoms, bonds, charges, isotopes,
   hydrogens, errors.
2. Stereo from 3D coordinates and from wedges.
3. `molfile::write*`.
4. `sdf::records` and `sdf::write`.
5. `xyz::parse`, `xyz::write`, `positions_for`.
6. `mm_space::guess_bonds`.
7. CLI, wasm, demo, README.

### Tests and acceptance

- `crates/parse/tests/data/molfile_rdkit.py` writes one SDF fixture
  from about 200 SMILES. For each molecule it writes three records: no
  coordinates, 2D with wedges (`Compute2DCoords`, `WedgeMolBonds`) and
  3D (`EmbedMolecule` with a fixed seed, hydrogens added). Each record
  has the source SMILES and RDKit's hydrogen count for each atom as
  data fields. Include every stereo family from phase 1.
- `crates/parse/tests/molfile.rs`: each 2D and 3D record is the same
  molecule as `smiles::parse` of its SMILES, stereo included. Each
  record with no coordinates is the same with
  `StereoMatching::Ignored`. `DIFFERENCES` as usual.
- Round trip: `parse(write_flat(layout(m)))` and
  `parse(write_space(conformer))` are the same molecule as `m`, for the
  corpus and for the CCD fixtures in `crates/parse/tests/data/*.cif`.
- One hand-written fixture for each refused feature and each error,
  and one with CRLF line ends, `M  CHG`, `M  ISO` and a skipped Sgroup.
- SDF: a file with a broken record in the middle gives the records on
  both sides and one error.
- XYZ: parse and write round trip. `guess_bonds` on the all-atom ideal
  coordinates of every CCD fixture gives the same molecule as the
  component. The same for about 30 molecules from SMILES after
  minimisation (the helper `relaxed` in
  `crates/sim/tests/from_smiles.rs` shows how to get positions), with
  aromatic rings, a nitro group, a carboxylate, an ammonium, a nitrile
  and a sulfone among them.

One-off checks, recorded under "What was checked":

- RDKit reads the files that mini-mol writes (2D and 3D) for the
  corpus, and gives the same canonical SMILES as for the source.
- If the network is available: the first 1,000 records of a PubChem or
  ChEMBL SDF read with no unexplained error.

### Surfaces

- `mm convert INPUT -o OUTPUT`. The format comes from the extension:
  `.smi`, `.mol`, `.sdf`, `.xyz`, and `.cif` (a CCD component, read
  only). SMILES to `.mol`/`.sdf` writes 2D coordinates from
  `mm_layout::layout`. `--3d` adds hydrogens and minimises first (the
  code path of `crates/wasm/src/relax.rs`). XYZ input uses
  `guess_bonds`, with `--charge`.
- `mm shape` also accepts `.mol`, `.sdf` and `.xyz`.
- wasm: `mm_molfile(smiles)` returns a 2D Molfile. The relax handle can
  return its current positions as SDF or XYZ. `mm_describe` accepts a
  Molfile as well as SMILES. Demo page: a download button for the
  Molfile, a download of the relaxed structure, and a text area or
  file drop that accepts a Molfile.

### Out of scope

V3000 and enhanced stereo, Mol2, the legacy PDB format, mmCIF writing,
compressed files, reading from a `BufRead` (the readers take `&str`,
as the CCD reader does), and Sgroup semantics.

### Decisions

- **`Molecule::effective_stereo`.** RDKit removes a stereo element from
  a file when its configuration gives no stereoisomer. A new function in
  `mm-core` does the same. It differs from `possible_stereo` in three
  ways. Only the stated elements are candidates. Only stated
  configurations break a tie between neighbours. A centre with three or
  more neighbours in one tie group is removed (the bridgeheads of
  quinuclidine). The Molfile reader and `guess_bonds` keep only the
  stereo that `effective_stereo` keeps.
- **Wedges use the model of `mm-layout`.** In 2D, a wedge gives its
  neighbour a depth of ±1 along a unit 2D direction, and a centre is
  flat below 0.05. This is the model that `mm_layout` uses for the
  wedges it draws, with the sign convention of `mm_space`. The flat
  threshold of `perceive_stereo` is too strict for a drawing: it lost
  the wedge at the quaternary bridgehead of camphor. Double bonds in 2D
  use `perceive_stereo` on the flat positions.
- **Crossed and wavy bonds mean "unknown" in 2D and in 3D.** A crossed
  double bond (3) or a wavy bond (4) at a centre removes that stereo
  element, also in a 3D record. `Molfile::unclear_centres` and
  `unclear_bonds` list them.
- **The writer marks unstated stereo.** A possible double bond with no
  stated geometry is written crossed (3). In 3D, a possible centre with
  no stated configuration gets a wavy bond (4), on a bond that is not
  at the end of a possible double bond. A round trip therefore does not
  add stereo that the molecule does not state.
- **`Header { title, comment }`** with a `Default`. The program line is
  `  mini-mol          2D` (or `3D`). 2D coordinates are written as
  the layout gives them, with no scaling.
- **The valence field holds hydrogen counts.** The reader infers the
  hydrogens of each atom from its valence. The writer sets the valence
  field only when the hydrogen count differs from what the reader
  infers. A charged atom with no valence field gets the hydrogens that
  fill its bond order sum up to the next valence for its charge, as
  RDKit does (`[NH4+]`, `[OH3+]`, `[CH3-]`). Every
  hydrogen count of the 588 RDKit records agrees with RDKit.
- **Charges in both places.** The writer puts a charge in the charge
  code of the atom block and in `M  CHG`, so old readers see it too.
  Isotopes go only in `M  ISO`.
- **`guess_bonds` rules.** Bonds come from covalent radii plus 0.45 Å.
  A period-2 atom keeps an octet; another atom takes the lowest
  valence that fits, or a charge of ±1. Bond orders come from an exact
  backtracking matching, shorter bonds first, with up to three atoms
  left unfilled. A neighbour of an unfilled atom then takes a higher
  neutral valence (sulfone, phosphate) or a charge of +1 (nitro). A
  carbocation passes its charge to the neighbour with the shortest bond,
  so guanidinium is C(=N⁺) and not C⁺.
- **`describe` of a Molfile in wasm** reads the file, writes the SMILES
  of its molecule with the title after it, and describes that SMILES.
  The report's `input` is that SMILES, and the drawing is mini-mol's
  own layout, not the coordinates of the file. A read error has a
  `line` and is a `MolfileError` in JavaScript.
- **The worker keeps the last relaxation** after it ends, so that
  `Run.export` can write its positions. The next `start` frees it.
- **RDKit differences** (`crates/parse/tests/molfile_rdkit.rs`):
  cubane in 3D (RDKit gives each carbon a configuration), the aziridine
  nitrogen of `C[C@H]1CN1C` in 3D (RDKit does not read it from 3D), and
  `CC1CCC(=CC(=O)O)CC1` in 3D (a crossed double bond; RDKit keeps the
  ring carbon). The four isomers of 2,3,4-trihydroxyglutaric acid with
  ends of the same configuration are compared without stereo at C3
  (`SAME_ENDS`).

### What was checked

- **Tests.** `crates/parse/tests/`: `molfile.rs` (20 hand-written
  fixtures, one for each refused feature and error, CRLF, `M  CHG`,
  `M  ISO` and a skipped Sgroup), `molfile_rdkit.rs`,
  `molfile_round_trip.rs` (2D, 3D, no coordinates, the 28 CCD fixtures
  and the RDKit records), `sdf.rs` and `xyz.rs`. `guess_bonds` in
  `crates/space/tests/guess_bonds.rs` (every CCD fixture, all atoms,
  ideal coordinates) and `crates/sim/tests/guess_bonds.rs` (34
  molecules from SMILES after minimisation).
- **RDKit (2026.09.3).** 588 records, 196 molecules, each with no
  coordinates, in 2D and in 3D. Every record gives the same molecule
  as the source SMILES, with the stereo that RDKit perceives, except
  the 3 differences above. Every hydrogen count agrees.
- **RDKit reads what mini-mol writes.** `mm convert` of the 165 SMILES
  of `molfile_rdkit.py` to SDF: all 165 2D records give RDKit the same
  canonical SMILES as the source. In 3D, 164 records (one molecule, a
  bridged bicycle, has no 3D guess): 3 differ. RDKit gives cubane
  configurations, and it reads a C=N–H geometry from the positions of
  guanidine and arginine, where mini-mol states none.
- **PubChem.** The SDF of CIDs 1 to 1,000 (2D, written by OEChem):
  every record reads, with no error and no warning, in 0.07 s in a
  release build. 993 give the same canonical SMILES as RDKit. 5 differ
  because RDKit reads a C=N–H geometry from the drawn hydrogen;
  PubChem's own SMILES states none, as mini-mol does. 2 are
  phenylmercury (CIDs 566 and 567), where mini-mol gives the mercury
  an implicit hydrogen and RDKit gives it none.

---

## Phase 4: standardisation and tautomers

### Goal

Turn the many ways that sources write one compound into one form:
strip counter-ions, normalise functional groups, fix charges, and
choose a canonical tautomer. With phase 1, this gives a key for
deduplication of real datasets. The reference is RDKit's
`rdMolStandardize`, for both the rules and the results.

### Design

**Where.** A new crate `mm-standardise` (`crates/standardise`). It
depends on `mm-core`, `mm-algo`, `mm-query` and `mm-parse`.

**Step 0: a graph edit primitive in `mm-core`.** Standardisation
changes bond orders and charges. `MoleculeBuilder::append` changes
atoms only. Add a way to copy a molecule with atoms changed or removed
and bond orders changed or bonds removed, for example
`append_with(mol, atom_fn, bond_fn)` where `bond_fn` returns
`Option<BondOrder>`. Stereo rules: a double bond that becomes single
loses its `BondStereo`; a centre that gains a double bond, or loses a
neighbour that is not replaced, loses its `Tetrahedral`; everything
else is kept as `append` keeps it. Bonds that the caller marks as
aromatic-open are assigned by `build`. Reactions (future work) will
use the same primitive, so keep it general and test it on its own.

**Rules without a reaction engine.** RDKit writes its normalisations
as reaction SMARTS. Reactions are future work here. So each rule is a
SMARTS pattern with atom classes, plus a small coded edit on the
matched atoms:

```rust
struct Rule {
    name: &'static str,
    pattern: &'static str,              // "[N:1](=[O:2])=[O:3]"
    edit: fn(&Molecule, &Match) -> Edits // set charge of :1 to +1, ...
}
```

Keep the rules in a table in RDKit's order, with RDKit's names. When
reactions exist, the table can become reaction SMARTS with no change
in behaviour.

**The operations**, each with its RDKit equivalent:

| Function | RDKit | Behaviour |
|---|---|---|
| `mm_algo::components(mol)` | `GetMolFrags` | The connected components as lists of atoms. Add it if it does not exist. |
| `disconnect_metals` | `MetalDisconnector` | Removes covalent bonds between metals and N, O, F and other non-metals, and moves the charge. |
| `normalise` | `Normalizer` | Applies the rule table until nothing changes (RDKit stops after 200 restarts). Examples: nitro and N-oxide to the charge-separated form, sulfoxide and sulfone to the form with double bonds, azide, diazo, charge recombination. |
| `reionise` | `Reionizer` | Moves protons so that the strongest acid is ionised first, from RDKit's ordered acid and base table. |
| `uncharge` | `Uncharger` | Neutralises by adding and removing hydrogens, as RDKit does it. `mm_algo::neutralise` stays as it is: it is the simple formal operation. Document the difference in both. |
| `remove_fragments` | `FragmentRemover` | Removes the components that match RDKit's salt and solvent list. Leaves the last component if every one matches. |
| `largest_fragment` | `LargestFragmentChooser` | RDKit's order: heavy atom count, then weight, then canonical SMILES. |
| `cleanup` | `Cleanup` | Fold hydrogens, `disconnect_metals`, `normalise`, `reionise`. |
| `fragment_parent`, `charge_parent` | `FragmentParent`, `ChargeParent` | `cleanup` then the largest fragment; that then `uncharge`. |
| `tautomers` | `TautomerEnumerator.Enumerate` | See below. |
| `canonical_tautomer` | `TautomerEnumerator.Canonicalize` | See below. |
| `tautomer_parent`, `super_parent` | `TautomerParent`, `SuperParent` | The pipelines. |

Every function takes `&Molecule` and returns a new `Molecule`, or a
`Result` with `UnknownHydrogens`. Options go in a `StandardiseOptions`
struct with a meaningful `Default`, following `PeptideOptions`.

**Tautomers.** Copy RDKit's transform list
(`Code/GraphMol/MolStandardize/TransformCatalog/tautomerTransforms.in`)
and scoring (`Tautomer.cpp`, `TautomerScoringFunctions`) from the
source. In outline, to be checked against the source:

- A transform is a SMARTS path. A hydrogen moves from the first atom to
  the last, and the bonds along the path exchange single and double.
  Some transforms give explicit bond orders and charges.
- Enumeration is a breadth-first search from the input: apply every
  transform at every match to every tautomer found, and keep the new
  ones, to RDKit's limits (1,000 tautomers, 1,000 transforms). Report
  whether the search finished or reached a limit; do not truncate
  silently. Identify tautomers by canonical SMILES (phase 1).
- A centre or double bond that takes part in a transform loses its
  stereo, as in RDKit's default.
- The score of a tautomer is a sum: a term for each aromatic ring, more
  for a carbocyclic one; terms for substructures such as C=O, N=O,
  P=O, an oxime, a benzoquinone; a penalty for each hydrogen on P, S,
  Se or Te. The canonical tautomer has the highest score. A tie is
  broken by the canonical SMILES.

**The main risk: Kekulé forms.** A `Molecule` stores one Kekulé form.
A transform path can run through an aromatic ring (2-hydroxypyridine to
2-pyridone, the NH shift of imidazole), and the stored form can have
its double bonds in the other arrangement. Recommended approach: match
on the `Target` (aromatic by Hückel; RDKit's patterns already allow
aromatic bonds on the path). To apply, set the path bonds to their new
orders, mark every other bond of the affected ring systems that was
`Alternating` as aromatic-open, and let `build` kekulise with the path
bonds fixed. If kekulisation fails, the product does not exist; drop
it. Prototype this on 2-pyridone, imidazole, guanine and warfarin
before the full list. If the approach fails, stop and record why in
this file before trying another.

**Known sources of difference from RDKit.** The aromatic ring terms of
the score use Hückel here. The tie-break uses mini-mol's canonical
SMILES, not RDKit's. Both go in `DIFFERENCES`, with the molecule.

### Steps

0. The edit primitive in `mm-core`.
1. The crate, `components`, `largest_fragment`, `remove_fragments`.
2. `normalise`, rule by rule, each with RDKit's own test molecules for
   that rule.
3. `uncharge` and `reionise`.
4. `disconnect_metals`, `cleanup`, `fragment_parent`, `charge_parent`.
5. Tautomer transforms and `tautomers`, after the prototype.
6. Scoring, `canonical_tautomer`, `tautomer_parent`, `super_parent`.
7. CLI, wasm, demo, README.

### Tests and acceptance

`crates/standardise/tests/data/standardise_rdkit.py` prints rows of:
operation, input SMILES, RDKit's output SMILES. For `tautomers` the
output is the sorted list of all tautomers. Inputs: the molecules in
RDKit's `testMolStandardize` tests for each rule, plus about 200 drugs
as salts, zwitterions, N-oxides, nitro compounds, metal complexes and
compounds with well-known tautomers (warfarin, guanine, barbiturates,
pyridones, tetrazoles, β-diketones).

`crates/standardise/tests/rdkit.rs`: for each row the output is the
same molecule as `smiles::parse` of RDKit's output
(`is_same_molecule`). For `tautomers` the two sets are equal. A
`DIFFERENCES` list as usual.

Also:

- Every operation is idempotent: `f(f(m))` is the same molecule as
  `f(m)`.
- Every operation gives the same molecule for a renumbered input.
- Every tautomer of a molecule has the same canonical tautomer.
- The edit primitive of step 0 has its own tests for each stereo rule.

### Surfaces

- `mm standardise 'SMILES'` prints the canonical SMILES after
  `cleanup`. `--parent fragment|charge|tautomer|super` selects a
  pipeline. `--steps` prints the molecule after each operation.
- `mm tautomers 'SMILES'` lists the tautomers with their scores, the
  canonical one first.
- The wasm report gets `standardised` (the canonical SMILES of the
  super parent) and `tautomers` (at most 50, with scores). The demo
  page gets a tab that shows the steps and draws the tautomers.

### Out of scope

Stereo parents and isotope parents, pKa prediction and protonation at
a pH, a tautomer-insensitive option for `is_same_molecule`, and an
RDKit-compatible aromaticity model.

### Decisions

- **The edit primitive is `MoleculeBuilder::append_with`.** The bond
  function returns a `BondEdit` (`Keep`, `Remove`, `Order`,
  `Aromatic(AromaticOrder)`), not an `Option<BondOrder>`. An aromatic
  bond with `AromaticOrder::Open` gets its order from `build`.
  `Molecule::without_stereo` removes the stereo of selected centres and
  bonds.
- **Rules are data, not coded edits.** A normalisation is a pattern
  with atom classes and a list of new charges and bond orders for the
  classes, generated from RDKit's reaction SMARTS. No rule needs a
  function. The same holds for the tautomer transforms.
- **Data copied from RDKit is in `crates/standardise/src/data/`.** Each
  file names its RDKit source file, the version (2026.09.3) and the
  licence: the normalisations, the acid and base pairs, the salts and
  solvents, the tautomer transforms and the terms of the tautomer
  score.
- **SMARTS parser additions.** RDKit's data uses the primitive `z`
  (the number of neighbours that are not carbon and not hydrogen) and
  ranges of counts (`D{2-3}`, `z{1-}`). Both are read now
  (`AtomPrimitive::HeteroNeighbours`).
- **The order of the input atoms has no effect.** Where RDKit uses the
  first match in the order of the input atoms, mini-mol uses the
  canonical rank, or the result whose canonical SMILES sorts first.
  This is the reason for most of the listed differences.
- **Emulation of RDKit's reader.** RDKit's SMILES reader changes some
  inputs before any operation runs. Two of its changes are part of
  this crate, because the results depend on them: a neutral
  pentavalent N=O becomes N⁺–O⁻ (a rule of our own, before RDKit's
  rules), and a single bond from an over-valent non-metal to a metal is
  dative and gives no charge when `disconnect_metals` removes it. The
  reader's change to the halogen oxides is not emulated.
- **`disconnect_metals` gives hydrogens as RDKit does.** An atom that
  loses a metal gets a hydrogen if RDKit's valence model gives it one
  (`C=C[Cu]` gives `C=C`).
- **The Kekulé approach of the plan works, with three checks.** A
  transform is matched on the `Target`, where a `-` or `=` of the
  pattern also accepts an aromatic bond. The path bonds get their new
  orders. The other aromatic bonds of the ring systems that the path
  touches are opened, and `build` assigns them. A product is dropped if
  the assignment fails, if the valence of an atom changes, or if an
  atom gets two double bonds that the transform does not state.
- **More tautomers than RDKit for some inputs.** RDKit tests a
  transform on the one Kekulé form that it stores. mini-mol accepts
  either form, so it finds tautomers that RDKit finds only from
  another input order. The listed cases are supersets of RDKit's
  sets.
- **RDKit's transforms are not symmetric.** The tautomers of a
  tautomer are not always the same set (`O=C1C=CCC=C1`). The plan did
  not ask for this property and no test asserts it. The canonical
  tautomer is the same for every tautomer of every test molecule.
- **The search runs with no stereo.** The stereo of the input is
  applied to each tautomer at the end, and removed at each atom and
  bond that the transforms changed.
- **The canonical tautomer.** The highest score, then the larger
  number of stereo configurations kept, then the canonical SMILES. A
  ring with a double bond from a ring atom to an outside carbon gets no
  aromatic ring score.
- **A fix in `mm-core`, found by the tautomer scores.** A ring carbon
  with a double bond to an outside carbon is not aromatic by Hückel's
  rule now. Before the fix, `C=C1NC=CN1` was aromatic.
- **The pipelines are not idempotent for every input.** RDKit's
  `Cleanup` is also not idempotent for the one test molecule where
  this shows (a vanadium ester). The test names the molecule.
- **wasm: a separate function, not part of the report.** The plan put
  `standardised` and `tautomers` in the report of `describe`. They are
  in `standardise()` (`mm_standardise`), so that `describe` does not
  enumerate tautomers for every key press. The result has the super
  parent, the molecule after each operation, and at most 50 tautomers,
  each with its score and a drawing.
- **CLI.** `mm standardise --steps` prints the name of each operation
  and the canonical SMILES after it. `mm tautomers` prints a note on
  stderr if the search stops at a limit.

### What was checked

- **Tests.** `crates/standardise/tests/rdkit.rs` compares 6,374 results
  of 13 operations with RDKit. `tests/tautomers.rs` compares the
  tautomer sets of 293 molecules and tests that every tautomer of a
  molecule has the same canonical tautomer. `tests/properties.rs` tests
  that every operation is idempotent, gives the same molecule for a
  renumbered input, and gives the same result for hydrogen atoms and
  hydrogen counts. The edit primitive has its own tests in
  `crates/parse/tests/edit.rs`.
- **RDKit (2026.09.3).** 804 molecules: the molecules of RDKit's own
  tests for each rule, salts, zwitterions, N-oxides, nitro compounds,
  metal complexes, drugs and compounds with well-known tautomers. 42
  results are in `DIFFERENCES`, each with its reason:
  - The order of the input atoms (17): the metal that takes the charge
    of a bridging chloride, the match that `Cleanup` uses when a rule
    matches in two ways, and the alpha carbon that loses a proton.
  - RDKit's reader changes iodine oxides to separate charges (3).
  - Aromaticity (9): Hückel's rule accepts the two fused rings of the
    N3-H tautomer of adenine and of similar purines, and RDKit gives
    them no ring score.
  - Ties in the score (12): each toolkit selects the tautomer whose
    canonical SMILES sorts first, and the two write different SMILES
    (indazole, 1,2,3-triazole).
  - One carbanion whose tautomers follow from a difference above.
- **Tautomer sets.** 287 of 293 sets are equal to RDKit's. The other 6
  contain RDKit's set and more tautomers (3-hydroxypyridine,
  2-naphthol, a methylthio-pyrimidinone, salbutamol sulfate,
  dinitrophenol, minoxidil).
- **wasm.** The module builds for `wasm32-unknown-unknown`.
  `standardise` takes 1 to 30 ms for the drug-size examples in Node,
  and about 100 ms for a hexaketone that reaches the transform limit
  (188 tautomers found).
- **Not checked.** The demo page's new tab was not opened in a
  browser. Its script was checked for syntax and its calls were run in
  Node.

---

## Future work

These two are not phases yet. Each needs its own plan, written when the
phases above are done. The notes here record what is already known.

The notes on allenes, atropisomers and coordination geometries are in
`docs/extended-stereo.md`.

### Fingerprints and similarity

What it is: fixed-length or sparse vectors that summarise the
substructures of a molecule, and similarity measures between them.
They are the basis of similarity search, clustering, diversity
selection and most machine learning on molecules. It is the largest
part of everyday RDKit use that mini-mol does not have.

Scope, in the order to build it:

1. A `Fingerprint` type: a folded bit vector with a fixed length, and
   a sparse count vector. Tanimoto, Dice and Tversky, with popcount.
2. Morgan fingerprints (ECFP): initial atom invariants (atomic number,
   degree, hydrogen count, charge, isotope, ring membership), iterated
   over a radius, with duplicate environments removed by their bond
   sets. Options for radius, length, counts and chirality. Also the
   bit information: which atom and radius set each bit.
3. Feature Morgan (FCFP), with RDKit's feature definitions as SMARTS.
4. Topological (path) fingerprints, atom pairs and topological
   torsions.
5. MACCS keys: 166 SMARTS and counts.
6. Bulk operations: similarity of one against many, a similarity
   matrix, Butina clustering, MaxMin selection.

Decision to make first: whether a bit must be equal to RDKit's bit.
Equal bits need RDKit's hash function and invariant order reproduced
exactly, and still differ where the aromaticity models differ. The
alternative is the same algorithm with our own hash, validated by
similarity rank correlation with RDKit. Equal bits make it possible to
mix with RDKit-generated data, which is a strong reason.

What it needs from the phases: nothing blocks it. SDF reading
(phase 3) gives it datasets. Standardisation (phase 4) should run
before fingerprints in any real pipeline. A new crate
`mm-fingerprint`, on core and query.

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
   R-group decomposition, and the phase 4 rule table rewritten as
   reaction SMARTS.

What it needs from the phases: the graph edit primitive of phase 4
step 0 is the foundation. Canonical SMILES (phase 1) removes duplicate
products.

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

### Other gaps, not planned

For the record, from a comparison with RDKit in December 2026:
conformer generation by distance geometry (ETKDG) and MMFF94; CIP
labels; stereoisomer enumeration; stereo beyond tetrahedral and double
bonds; radicals, dative bonds and wildcard atoms in `mm-core`; maximum
common substructure; SMARTS writing; pharmacophore features and shape
overlay; InChI; Python bindings; serialisation; parallel bulk
operations.
