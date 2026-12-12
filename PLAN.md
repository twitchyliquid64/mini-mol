# Plan: future work

This file records the guidance that applies to any large piece of work
in mini-mol, and the notes on work that is not started yet.

The completed plans are in git history. Their decision records explain
why the code is shaped as it is. Read the relevant part before you
change that code:

- Substructure search and the 3D work: `git show 2761c9c:PLAN.md`.
  This explains `Conformer`, `AllAtom`, `Target` and `Structure`.
- The cheminformatics layer (canonical ranking and canonical SMILES,
  descriptors, Molfile/SDF/XYZ, standardisation and tautomers):
  `git show 87c87b7:PLAN.md`.

Other notes:

- `docs/extended-stereo.md`: allenes, atropisomers and coordination
  geometries.

## Read this before any large piece of work

### Rules

`CLAUDE.md` has the hard rules. The ones that agents most often break:

- Comments and doc comments are in Simplified Technical English.
- Run `cargo clippy --all-targets -- -D warnings` for every change.
- Run only the tests of the crate you change while you work
  (`cargo test -p mm-core canon`). Run `cargo test --workspace` once at
  the end of the work.
- Use Conventional Commits. Commit each step separately, on
  `main`. Push at the end of the session.
- Errors are `thiserror` enums. No `unwrap()` outside tests.
- A new dependency needs a reason. Everything in this plan can be done
  with `std`, `nom` and `thiserror`.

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

Use this pattern for every comparison with RDKit. An unexplained difference is a bug
until someone understands it. A difference caused by the aromaticity
model is expected and goes in the list.

Where work copies data from RDKit (SMARTS tables, parameters,
transform lists), take it from the RDKit source at the tag of the wheel
that `uv` installs (<https://github.com/rdkit/rdkit>), not from memory
and not from the numbers in this plan. RDKit has the BSD 3-Clause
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
  copies it to `js/mini_mol.wasm`, which is committed.
- **Demo page**: `crates/wasm/demo/index.html`. It has tabs for its
  modes. Check the page in a browser after a change
  (`python3 -m http.server --directory crates/wasm 8000`).

Also update the crate map and add one example to `README.md`. The
README examples run as doctests of `mm-bio`.

### Definition of done

- Every step is committed. Clippy is clean. `cargo test --workspace`
  passes.
- The acceptance tests of the plan exist and pass.
- The plan has a "What was checked" section, with the numbers from
  any one-off check.
- Decisions that the code does not show are recorded in the plan,
  with the reason.

---

## Future work

Each subject here needs its own plan before work starts. The notes
record what is already known.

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

What it needs: nothing blocks it. SDF reading gives it datasets.
Standardisation should run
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
   R-group decomposition, and the normalisation rules of
   `mm-standardise` rewritten as reaction SMARTS.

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

### Other gaps, not planned

For the record, from a comparison with RDKit in December 2026:
conformer generation by distance geometry (ETKDG) and MMFF94;
stereoisomer enumeration; stereo beyond tetrahedral and double
bonds; radicals, dative bonds and wildcard atoms in `mm-core`; maximum
common substructure; SMARTS writing; pharmacophore features and shape
overlay; InChI; Python bindings; serialisation; parallel bulk
operations.
