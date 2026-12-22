# Development guide

Read this before any large piece of work in mini-mol. It describes the
model that every crate builds on, the dependencies of the crates, the
pattern of the comparisons with RDKit, the surfaces of a feature, and
the definition of done.

`CLAUDE.md` has the hard rules and the coding standards. `PLAN.md` has
the open work. `docs/plans/README.md` lists the done plans.

## Rules

`CLAUDE.md` has the rules. Two more apply:

- Errors are `thiserror` enums.
- A new dependency needs a reason. Most work can be done with `std`,
  `nom` and `thiserror`.

## The model that everything builds on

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
  returns `None` for a wildcard. The SMILES reader makes a wildcard from
  `*`; no other reader does (see `docs/plans/wildcard-atoms.md`). A
  `CheckedMolecule` is a molecule in which each count is known. It dereferences to `Molecule`.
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
  handled. `docs/reactions.md` has the design and its decisions.
- Fragments are `mm-fragment`: `murcko_scaffold`, `generic_framework`,
  `replace_core`, `replace_side_chains`, `recap`, `brics` and
  `decompose_r_groups`. A wildcard atom is an attachment point, and its
  isotope is its label (`[1*]`). A function that cuts bonds copies only
  the effective stereo and infers the hydrogen count of each atom of a
  cut bond again.
- 3D: `mm_space::Positions` is a point for each atom. A `Conformer` is
  a molecule and positions that agree with its stated stereo.
  `mm_space::perceive_stereo(mol, positions, centres, bonds)` reads
  stereo from coordinates at the atoms and bonds that the caller lists.
  `AllAtom` is a conformer with every hydrogen as an atom.
- 2D: `mm_layout::layout(&mol)` returns a `Layout` with a 2D point for
  each atom and a `Wedge` for stereo bonds.

## Crate dependencies

Each crate and the workspace crates that it depends on:

- `core`, `similarity`: none.
- `query`, `space`, `algo`: `core`.
- `layout`: `core`, `space`.
- `sim`: `core`, `space`, `algo`.
- `qm`: `core`, `space`, `sim`.
- `parse`: `core`, `query`, `space`, `layout`.
- `descriptors`: `core`, `query`, `parse`.
- `bio`: `core`, `space`, `algo`, `parse`.
- `react`: `core`, `algo`, `query`, `parse`.
- `rxn`: `core`, `algo`, `query`, `parse`.
- `standardise`: `core`, `algo`, `query`, `parse`, `rxn`.
- `fragment`: `core`, `algo`, `query`, `parse`, `rxn`.
- `predict`: `core`, `algo`, `parse`, `react`, `rxn`.
- `draw`: `core`, `space`, `layout`, `react`, `rxn`.
- `fingerprint`: `core`, `query`, `algo`, `parse`, `similarity`.
- `mm`, `wasm`: most of the crates above.

A new crate must not create a cycle. A dev-dependency on `mm-parse` is
allowed in every crate, and most tests use it to read SMILES.

Add a new crate to `[workspace] members` and to
`[workspace.dependencies]` in the root `Cargo.toml`. Its own
`Cargo.toml` inherits everything with `workspace = true`. Copy
`crates/query/Cargo.toml` as the template.

## How RDKit reference data works here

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

## Surfaces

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

## Definition of done

- Every step is committed. Each commit passed `cargo fmt --all`,
  clippy and the tests that the change affects.
- The acceptance tests of the plan exist and pass.
- The plan has a "What was checked" section, with the numbers from
  any one-off check.
- Decisions that the code does not show are recorded in the plan,
  with the reason.
- The plan is in `docs/plans/` with the heading "Done plan", and
  `docs/plans/README.md` lists it. Each open item that the plan leaves
  is in `PLAN.md`. `docs/validation.md` has each comparison with a
  reference.
