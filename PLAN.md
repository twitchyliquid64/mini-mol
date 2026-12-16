# Plan: future work

This file records the guidance that applies to any large piece of work
in mini-mol, the active plan, and the notes on work that is not started
yet. The active plan is "Electron clouds (`mm-qm`)", below.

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

## Done plan: MP2 and faster integrals (`mm-qm`)

The user asked for this on 2026-12-15, after step 9 of the electron
clouds plan, below. MP2 first, then the speed.

### Goal

1. **MP2.** The correlation energy of second-order Møller–Plesset
   perturbation theory, for the restricted and the unrestricted
   method, with all electrons or with a frozen core. Also the
   same-spin and opposite-spin parts, so that a caller can calculate
   SCS-MP2. In the CLI and the demo.
2. **Speed.** Less time for the two-electron integrals of the basis
   sets with general contractions (cc-pVDZ, cc-pVTZ, def2-TZVP), and
   for the eigenvalues of large matrices. The results must not change.

### MP2 design

- `Repulsion::in_orbitals` returns the integrals `(pq|rs)` for four
  sets of orbitals (`OrbitalIntegrals`). `StoredRepulsion` transforms
  its stored integrals one orbital of the first set at a time, so the
  extra memory is about N³/2 numbers. The cost is about o·N⁴ for o
  occupied orbitals.
- `HartreeFock::mp2(core)` calculates the two-electron integrals again,
  because the result of the SCF does not keep them. `mp2_with` takes
  integrals that the caller has.
- `Core::Frozen` freezes the orbitals of the noble-gas core of each
  atom: 1 for Li to Ne, 5 for Na to Ar, 9 for K to Kr. The number is
  at most the number of beta electrons.
- References: PySCF 2.15.0 `mp.MP2` on the restricted molecules of
  `hf_reference.txt` and the open-shell molecules of
  `uhf_reference.py`, with `frozen=None` and with the frozen core.
- `hartree_fock_with_repulsion` takes two-electron integrals that the
  caller keeps, so that the CLI and the wasm module calculate them once
  for the SCF and MP2.
- The wasm module takes the MP2 setting as a code: 0 for none, 1 for
  the frozen core, 2 for all electrons. `Calculation::start` takes an
  `Options` struct.

### What was checked for MP2

- Against PySCF 2.15.0 (`tests/mp2.rs`): the correlation energy and its
  same-spin and opposite-spin parts agree within 10⁻⁷ hartree for 34
  molecules (23 closed-shell, 11 open-shell) in STO-3G and 6-31G*, and
  14 of them in cc-pVDZ, with all electrons and with the frozen core.
- The wrapper `mini-mol.js` in Node, release module, with the frozen
  core. The time of Hartree–Fock alone, then with MP2:

  | molecule | basis | functions | HF | HF and MP2 |
  |---|---|---|---|---|
  | water | cc-pVTZ | 58 | 4.31 s | 4.33 s |
  | benzene | STO-3G | 36 | 1.58 s | 1.55 s |
  | ethene | def2-TZVP | 86 | 15.4 s | 16.2 s |
  | acetic acid | 6-31G* | 68 | 6.42 s | 7.52 s |
  | O₂ triplet | cc-pVDZ | 28 | 0.64 s | 0.64 s |

  The integrals take most of the time, so MP2 adds little.
- The demo page in headless Chromium: triplet O₂ with MP2 (frozen
  core) shows the MP2 row. The page has no errors.

### Speed design

A profile of formaldehyde in cc-pVTZ showed the parts of the time. The
changes below each removed the largest part.

- **Integrals over whole shells** (`quartets.rs`). The table of Hermite
  Coulomb integrals of a quartet of primitives does not depend on the
  powers of x, y and z. It is now calculated once for each quartet of
  primitives and used for every function of the four shells. Before, it
  was calculated again for each quartet of functions: 81 times for a
  quartet of p shells.
- **Blocks for general contractions.** Shells of one atom with the same
  angular momentum and the same exponents are one `Block` with several
  contractions. Their primitive integrals are calculated once. In
  cc-pVTZ, the two contracted s shells of carbon share 10 primitives.
  Shells that use only some of the primitives (the parser drops a
  coefficient of zero) stay separate blocks.
- **The two-step McMurchie–Davidson contraction.** For each pair of
  components of the second pair, the sum over its Hermite terms comes
  first, for every Hermite order of the first pair. Then each pair of
  components of the first pair takes the sum over its own terms. The
  index of a sum of two orders in the Coulomb table is the sum of their
  indices, so the indices are calculated once for each quartet of
  blocks.
- **The Schwarz bound for each block pair**, not for each function pair.
  It skips fewer integrals, so the results do not change.
- **The Fock build as vector operations.** For fixed functions a, b
  and c, the stored integrals over the fourth function are consecutive.
  The six terms of each integral (two Coulomb, four exchange) become
  dot products and sums of scaled rows. The old loop made 16 updates for
  each integral.
- **Householder and QL for the eigenvalues** (`matrix.rs`), in place of
  Jacobi. The method is that of EISPACK `tred2` and `tql2`.
- `the_integrals_of_whole_shells_equal_the_integrals_of_each_function`
  compares the new integrals with the old integral of each function
  quartet (kept for the test), in cc-pVTZ and def2-TZVP. The energies of
  the CLI did not change in the six decimal places that it prints.

### What was checked for the speed

- The CPU time of `mm shape --hartree-fock` in a release build, before
  and after. The energies are equal to 6 decimal places:

  | molecule | basis | before | after |
  |---|---|---|---|
  | water | cc-pVTZ | 3.52 s | 0.15 s |
  | formaldehyde | cc-pVTZ | 26.1 s | 0.83 s |
  | ethene | def2-TZVP | 12.3 s | 0.59 s |
  | ethene | cc-pVDZ | 1.90 s | 0.14 s |
  | methanethiol | 6-31G* | 1.13 s | 0.13 s |
  | HCl | cc-pVTZ | 8.65 s | 0.14 s |

  In STO-3G, alanine takes 0.27 s, phenylalanine 2.4 s, and the
  nucleotides A and DT 13 s.
- The wrapper `mini-mol.js` in Node, with the release module. The SCF
  time against the table of step 8: water in cc-pVTZ 0.19 s (4.76 s),
  ethene in cc-pVDZ 0.17 s (2.80 s), ethene in def2-TZVP 0.76 s
  (16.1 s), formaldehyde in cc-pVTZ 1.16 s (33.2 s), benzene in STO-3G
  0.33 s (1.48 s).
- The reference tests now have all 23 molecules in cc-pVDZ, 21 in
  def2-TZVP and 17 in cc-pVTZ (before: 10, 8 and 5), all 11 open-shell
  molecules in cc-pVDZ (before: 9) and all 34 MP2 molecules in cc-pVDZ
  (before: 14). The larger set showed that the orbital energies need a
  residual of 10⁻⁸ to agree with PySCF within 10⁻⁵, as the unrestricted
  tests found before. The tests of `reference.rs` now use it.
- A profile after the changes: in formaldehyde in cc-pVTZ, the
  iterations take about half of the time and the integrals the other
  half. The eigenvalues take less than 1%.
- A test of the eigenvalues for sizes 0, 1, 2, 6 and 40, a matrix with
  four equal eigenvalues, and a diagonal matrix.

---

## Done plan: electron clouds (`mm-qm`)

### Goal

Calculate the electron density and the orbitals of any simple molecule,
and display them as surfaces. `mm-qm` started as restricted
Hartree–Fock in STO-3G with s and p functions only, in one piece. The
plan makes its parts replaceable, adds d functions and higher, and adds
the values on a lattice. The display is the last part.

### Steps

Steps 1 to 9 are done.

1. Done (`edad5b3`). `BasisSet` trait and `Shell`. A shell has an
   angular momentum and any number of primitives. `Sto3g` implements
   the trait.
2. Done (`acad34f`). Integrals for Cartesian Gaussians of any angular
   momentum up to g (`HIGHEST_ANGULAR_MOMENTUM`). `BasisTable` reads a
   table in the NWChem format. The crate includes 6-31G and 6-31G*.
   `hartree_fock_in` takes a basis set.
3. Done (`14f2393`). `Integrals` and `Repulsion` traits. The SCF
   procedure uses only these traits. `GaussianIntegrals` and
   `StoredRepulsion` implement them. `System` is the nuclei and the
   number of electrons. `hartree_fock_with` takes a `System` and any
   `Integrals`. The Fock matrix build uses the symmetry of the
   two-electron integrals.
4. Done (`8531c56`). `HartreeFock` keeps the orbital coefficients.
   `density_at` and `orbital_at` return values at a point.
5. Done (`219cdbd`, `a6e510d`). `Lattice`, the `Samples` trait for the
   destination of the lattice values, `Volume` (in memory), `CubeFile`
   and `write_cube`. `mm shape` has `--basis` and `--density`.
6. Done (`e729e9f`, `1549c14`, and the commit that adds `--surface`).
   `Lattice`, `Volume` and `Samples` moved to `mm-space`.
   `mm_space::isosurface` makes a `Mesh` from a `Volume` by marching
   tetrahedra. `Mesh::write_obj` writes the OBJ format. `mm shape` has
   `--surface` and `--level`.
7. Done. The wasm exports and a WebGL view in the demo page. The plan
   is "Step 7: surfaces in the demo page", below.
8. Done (`befd0a0`, and the commit that adds the basis sets to the CLI
   and the demo). `Form` (Cartesian or spherical) on `BasisSet`, read
   from the `BASIS` line of a table. `spherical.rs` gives the real solid
   harmonics of each shell as combinations of the normalised Cartesian
   functions. `GaussianIntegrals` calculates every integral over the
   Cartesian functions and transforms it. The crate includes cc-pVDZ,
   cc-pVTZ and def2-TZVP. See "Step 8: spherical functions", below.
9. Done (`b315980`, and the commit that adds the spin to the CLI and
   the demo). Unrestricted Hartree–Fock, for radicals and for molecules
   such as O₂. `System` has a `Multiplicity`. A singlet uses the
   restricted method and every other multiplicity the unrestricted
   method. See "Step 9: unrestricted Hartree–Fock", below.

### Step 7: surfaces in the demo page

The user agreed the plan on 2026-12-15, with the WebGL overlay (step d)
first. Steps a to e and g are done (`63ae7d3`, `f0bf0ac`, `e65abba`, and the
commit that adds the potential). Step f is not needed: on 2026-12-15 the
user looked at the orbitals and said that the overlay looks fine.

#### Goal

A new tab of the demo page, "orbitals". The user gives a small
molecule as SMILES and selects a basis set. The page shows the
molecule as balls and sticks, with the surface of the electron density
or the two lobes of one orbital. The user can turn and zoom the view,
select any orbital from a list with its energy, and change the level of
the surface.

#### Facts that shape the plan

- The 3D view of the page (`scene()` in `demo/index.html`) is a 2D
  canvas. It paints balls and sticks from back to front. It has no
  depth buffer and no WebGL. The page uses no library.
- The module has no `wasm-bindgen`. Each export takes UTF-8 bytes and
  returns JSON (`crates/wasm/src/lib.rs`). A `Relaxation` keeps state
  between calls with a handle, and runs in a worker
  (`js/relax-worker.js`).
- The Space tab shows components of the CCD. Most of them are too large
  for Hartree–Fock in a browser: AMP has about 140 functions in STO-3G,
  so the stored integrals need about 400 MB.
- `Relaxation::start` already makes 3D coordinates from SMILES: a 3D
  guess from the layout, hydrogens, then UFF.
- Hartree–Fock has no forces, so it cannot optimise a geometry.

#### Steps

a. **A calculation with a handle, in Rust.** A new module
   `crates/wasm/src/orbitals.rs`, with a dependency on `mm-qm`. A
   `Calculation` starts from SMILES and a basis set. It makes the
   geometry as a relaxation does and minimises it with UFF to
   convergence. Put the shared part of `Relaxation::start` in one
   function. It then runs Hartree–Fock and keeps the `HartreeFock`. The
   first report has the atoms, the bonds, the energy, the orbital
   energies, the number of occupied orbitals, the Mulliken charges, the
   dipole and the number of basis functions. A molecule with more than
   `MAX_FUNCTIONS` basis functions is refused before the SCF starts
   (100 functions need about 100 MB). `mm-qm` needs a count of the
   functions of a basis set for a system, if it does not have one.
b. **Surfaces on request.** `Calculation::surface(field, level,
   spacing)` samples the density or one orbital on a lattice around the
   atoms and returns the meshes as JSON with flat arrays: `positions`,
   `normals` and `triangles`. An orbital gives two meshes: the positive
   lobe, and the negative lobe from the negated volume. A new level or
   a new orbital does not run the SCF again. Native tests check the
   JSON, the size limit, and that the HOMO of water has two lobes.
c. **The exports and the JavaScript.** `mm_qm_start(ptr, len, basis)`,
   `mm_qm_surface(handle, field, level, spacing)` and
   `mm_qm_free(handle)`, with wrappers in `mini-mol.js` and types in
   `mini-mol.d.ts`. A worker `js/orbitals-worker.js` runs the
   calculation, because the SCF and the lattice take seconds. It sends
   the arrays of the meshes as transferable `Float32Array` and
   `Uint32Array`. A call into the module cannot stop part way, so the
   page stops a calculation in progress by terminating the worker and
   starting a new one.
d. **A WebGL surface over the balls and sticks.** A WebGL canvas
   on top of the 2D canvas of `scene()`, with the same rotation, scale
   and zoom. `scene()` gives its rotation and scale to the overlay. The
   surface is translucent, with diffuse light and a brighter edge. The
   overlay draws the back faces first and then the front faces, so
   that the blending is approximately correct without sorting.
   The known fault: the surface always covers the atoms, also where
   it is behind them. A density surface contains all the atoms, so the
   fault does not show. The lobes of an orbital can look wrong.
e. **The tab.** SMILES input with examples (water, formaldehyde,
   ethene, formic acid, benzene), the basis set, the list of orbitals
   with their energies and HOMO and LUMO marked, "density" as the
   first item, and a level slider. A change of the slider asks the
   worker for a new surface only. A summary shows the energy, the
   dipole and the time of each part.
f. **If the fault of step d is bad: balls and sticks in WebGL.**
   Draw atoms as spheres and bonds as cylinders in the same WebGL
   canvas, with one depth buffer. Do this only if the orbitals look
   wrong in step e.
g. **Done: colour the density surface by the electrostatic
   potential.** `Field::Density(Shading::Potential)` (code −2) adds the
   potential at each vertex, and the tab has a "colour by potential"
   button. The user decided on 2026-12-15 that the CLI needs no
   `--orbital`.

#### Decisions of the draft

- **A new tab with SMILES, not the Space tab.** Most CCD components are
  too large. Small molecules from SMILES are fast and show the orbitals
  that a chemist knows (the π orbitals of ethene and benzene).
- **The geometry comes from UFF.** Hartree–Fock has no forces. A UFF
  geometry is sufficient for a picture.
- **The limit is a number of basis functions**, not of atoms, because
  the memory and the time depend on the functions.
- **The mesh is made in Rust**, with `mm_space::isosurface`. The page
  only draws it.
- **JSON with flat arrays first.** The density of water in 6-31G* has
  about 4000 vertices and 8000 triangles: about 50 000 numbers.
  Measure the time to make, send and parse the JSON. Add a binary
  result only if that time is a significant part of the total.
- **WebGL 1 or 2 with no library**, as the rest of the page has no
  library.

#### Acceptance

- Native tests of steps a and b pass.
- In a browser: water, ethene and benzene in STO-3G, and water in
  6-31G*, show the density and every orbital. The HOMO of ethene is a π
  orbital with one lobe above and one below the plane of the molecule.
- The plan records, for each of those molecules, the time of the SCF,
  of the lattice, of the mesh and of the transfer, and the change in
  the size of the module.

#### Open questions

- The value of `MAX_FUNCTIONS`. It is 100. The SCF time increases as
  N⁴, so 100 functions take about 30 s (from benzene in 6-31G, 66
  functions, 5.7 s). The page has a stop button, so 100 stays until
  someone finds the wait too long. The basis sets of step 8 have more
  primitives for each function: formaldehyde in cc-pVTZ, 88 functions,
  takes 33 s.

#### Changes to the plan

- **The overlay draws only the nearest front face**, not the back faces
  and then the front faces. A first pass writes the depth of the front
  faces, and a second pass blends the colour of the faces at that
  depth. The result needs no sorting and shows no inner faces. A lobe
  behind another lobe shows only where the front lobe does not cover
  it.
- **`mm-qm` needed no change.** `GaussianIntegrals::new` does not
  calculate the two-electron integrals, so `integrals.size()` counts the
  functions before the expensive part.
- **No time of the lattice and of the mesh separately in the browser.**
  The module has no clock. The worker measures each call, and the native
  numbers below separate the parts.
- **The potential is interpolated from a coarse lattice.** The exact
  potential costs an integral over each pair of basis functions, for
  each vertex: 2.1 s for the 11 876 vertices of benzene in STO-3G
  (native, release). `Calculation` calculates it only at the corners of
  the cubes of a lattice with a spacing of 0.3 Å that contain a vertex,
  and interpolates. This takes 0.63 s. The error against the exact
  values, with the same surfaces:

  | molecule | basis | range | largest error | RMS error |
  |---|---|---|---|---|
  | water | STO-3G | ±48 | 1.5 | 0.55 |
  | formic acid | 6-31G | ±90 | 3.0 | 0.56 |
  | benzene | STO-3G | ±14 | 1.0 | 0.47 |
  | acetate | STO-3G | ±201 | 1.8 | 0.50 |
  | methylammonium | STO-3G | ±182 | 3.0 | 0.59 |

  (kcal/mol). A spacing of 0.4 Å is twice as fast, but its largest
  error for benzene is 2.1, 15% of the range.
- **The colour scale of the potential is the 95th percentile of |V|**,
  not the largest value, and the surface is more opaque (0.8) than the
  other surfaces. With the largest value, one vertex at the tip of a
  lone pair made the rest of the surface pale.
- **`OrbitalsWorker` compiles the module once** and gives the compiled
  module to each new worker, so a stop does not fetch the module again.

#### What was checked in step 7

- Native tests of `Calculation` (`crates/wasm/src/orbitals.rs`) and of
  the exports through their handles (`crates/wasm/src/lib.rs`).
- The wrapper `mini-mol.js` in Node 2026-12-15, with the release
  module. The time of the SCF, then of the density surface and the two
  HOMO surfaces at a spacing of 0.2 Å:

  | molecule | basis | functions | SCF | density | HOMO |
  |---|---|---|---|---|---|
  | water | STO-3G | 7 | 0.01 s | 0.03 s | 0.04 s |
  | water | 6-31G* | 19 | 0.03 s | 0.03 s | 0.05 s |
  | ethene | STO-3G | 14 | 0.03 s | 0.04 s | 0.06 s |
  | formaldehyde | 6-31G | 22 | 0.08 s | 0.05 s | 0.07 s |
  | benzene | STO-3G | 36 | 1.46 s | 0.15 s | 0.19 s |
  | benzene | 6-31G | 66 | 5.74 s | 0.33 s | 0.28 s |

  The density of benzene has about 24 000 triangles. JSON was not a
  significant part of the time, so the module has no binary result.
- The module grew from 2.24 MB to 2.37 MB.
- The tab in headless Chrome (Playwright, SwiftShader WebGL), light and
  dark themes: the density of ethene; the HOMO of ethene is a π orbital
  with a positive lobe on one side of the plane and a negative lobe on
  the other; the HOMO and HOMO−1 of benzene have the same energy, and so
  do the LUMO and LUMO+1; the LUMO of formaldehyde is the C=O π*
  orbital with a node between C and O. Stop during benzene in 6-31G,
  then a new calculation, works. The errors of a radical, of text that
  is not SMILES, of too many functions and of iron show in the page.
- The potential in headless Chrome: water, formic acid and benzene show
  red at the lone pairs of oxygen and over the π faces of benzene, and
  blue at the hydrogens. Benzene in STO-3G takes 0.9 s for the surface
  with the potential. With the potential on, an orbital still shows its
  two lobes, and the plain density comes back when it is off.
- Not checked: a browser with a real GPU, and Firefox and Safari.

### Step 8: spherical functions

The user asked for step 8 on 2026-12-15.

#### Decisions

- **Transform the Cartesian integrals; do not calculate spherical
  integrals.** `GaussianIntegrals` keeps its Cartesian functions and a
  `Transform` (`spherical.rs`). Each one-electron matrix is `Tᵀ M T`.
  The two-electron integrals stay Cartesian: `StoredRepulsion`
  transforms the density to the Cartesian functions (`T D Tᵀ`) and the
  Coulomb and exchange matrices back. This is exact, and the SCF and
  the `Integrals` traits do not change. The cost is that a spherical
  basis set takes the time and the memory of its Cartesian form.
- **The form belongs to the basis set**, as in the NWChem format.
  `BasisSet::form` is a required method. `BasisTable` reads `SPHERICAL`
  from the `BASIS` line and is Cartesian otherwise, as NWChem is.
  `BasisTable::with_form` changes it. The 6-31G file says `SPHERICAL`,
  which has no effect because it has no d shells.
- **The solid harmonics come from a recurrence, not from tables.** The
  recurrences of Helgaker, Jørgensen and Olsen (6.4.70 to 6.4.72) give
  the polynomials for any `l`. Each spherical function is then
  normalised from the integrals of the monomials, so the constants of
  the polynomials do not matter. The order is `m = -l, ..., l`, except
  that a p shell keeps the order x, y, z. A Cartesian basis set, or a
  spherical one with only s and p shells, has `Transform::Identity`.
- **cc-pVDZ is included as well.** It is the cheapest spherical basis
  set, so it is useful for the tests and in the demo.
- **The wasm limit counts Cartesian functions.** `MAX_FUNCTIONS` is
  about memory, and the stored integrals are over the Cartesian
  functions. `GaussianIntegrals::cartesian_size` gives the number. The
  message gives both numbers when they differ.

#### What was checked in step 8

- The real solid harmonics of degree 0 to 4 have a Laplacian of zero
  and `2l + 1` members. The spherical functions of d, f and g shells
  are orthonormal with the real overlap integrals.
- Against PySCF 2.15.0 with `cart=False` and the same table files, with
  the limits of the other basis sets: all 23 reference molecules in
  cc-pVDZ in a one-off run (67 s in the test profile). The tests keep
  10 molecules in cc-pVDZ, 8 in def2-TZVP and 5 in cc-pVTZ, because of
  the time. `hf_basis.py` still makes the 6-31G* file byte for byte.
- The Cartesian form of cc-pVDZ gives water one more function and a
  lower energy than the spherical form.
- `mm shape --basis cc-pvtz` on water at the experimental geometry
  gives −76.057249 hartree.
- The wrapper `mini-mol.js` in Node 2026-12-15, with the release
  module. The time of the SCF, then of the density surface and the
  HOMO surfaces at a spacing of 0.2 Å:

  | molecule | basis | functions | SCF | density | HOMO |
  |---|---|---|---|---|---|
  | water | cc-pVDZ | 24 | 0.15 s | 0.06 s | 0.07 s |
  | water | def2-TZVP | 43 | 1.18 s | 0.10 s | 0.13 s |
  | water | cc-pVTZ | 58 | 4.76 s | 0.15 s | 0.13 s |
  | ethene | cc-pVDZ | 48 | 2.80 s | 0.15 s | 0.16 s |
  | ethene | def2-TZVP | 86 | 16.1 s | 0.34 s | 0.21 s |
  | formaldehyde | cc-pVTZ | 88 | 33.2 s | 0.33 s | 0.22 s |

  Benzene in cc-pVDZ is refused: 114 functions, 120 Cartesian. The
  module is 2.57 MB. The three tables are 89 kB of text.
- Not checked: the new basis sets in a browser.

### Step 9: unrestricted Hartree–Fock

The user asked for step 9 on 2026-12-15.

#### Decisions

- **The multiplicity selects the method.** `System::with_multiplicity`
  sets it. The default is the lowest for the number of electrons: a
  singlet for an even number and a doublet for an odd number. A singlet
  uses the restricted method, and every other multiplicity the
  unrestricted method. There is no restricted open-shell method (ROHF)
  and no unrestricted singlet.
- **One SCF loop for both methods.** A `Channel` is a set of orbitals
  with its occupations and the factor of its exchange matrix. The
  restricted method has one channel, with two electrons in each
  orbital. The unrestricted method has one channel for each spin. DIIS
  extrapolates all channels with one set of weights.
- **Several starts for the unrestricted method.** The start from the
  core Hamiltonian converged to an excited state for NH₂ and HO₂. The
  SCF now starts from a field with spin-averaged occupations. Then it
  tries the aufbau occupation, and for each singly occupied orbital an
  occupation in which a beta electron of the highest doubly occupied
  orbital moves to that orbital. Each candidate converges to loose
  limits (`START`), and the lowest energy continues to the full limits.
  A selection by the energy at the start failed for HO₂. A move into an
  empty orbital never gave the lowest state, so the SCF does not try it.
- **The API keeps the alpha orbitals as the default.** `orbitals(Spin)`
  gives the orbitals of one spin. In the restricted method both spins
  give the same orbitals. `homo` and `lumo` take the highest occupied
  and the lowest empty orbital of both spins. `spin_density_at`,
  `mulliken_spins` and `spin_squared` are new.
- **The wasm exports take a spin.** `mm_qm_start` takes a multiplicity
  (0 for the lowest). `mm_qm_surface` takes a spin (0 for alpha, 1 for
  beta), and the field code −3 is the spin density. The spin density
  gives two meshes, as an orbital does.

#### What was checked in step 9

- Against PySCF 2.15.0 `UHF`, with the lower energy of its `1e` and
  `minao` starts: 11 open-shell molecules in STO-3G and in 6-31G*, and
  9 in cc-pVDZ (`tests/unrestricted.rs`). The energy, ⟨S²⟩, the orbital
  energies of each spin, the Mulliken charges and spin populations, the
  dipole, and the density and spin density at points agree. The
  molecules are Li, the N quartet, NH₂, CH₃, the CH₂ triplet, the O₂
  triplet, HO₂, HCO, NH₃⁺, SiH₃ and PH₂, at perturbed geometries. Atoms
  and linear radicals with a degenerate π shell (OH, NO, SH, the O atom)
  are not in the set, because the values at points depend on the choice
  among degenerate orbitals. The H atom has a separate test, because
  PySCF uses a different code for one electron.
- The restricted references in STO-3G, 6-31G, 6-31G* and the spherical
  basis sets still pass.
- `mm shape` on O₂ (1.21 Å) with `--multiplicity 3` gives −147.634049
  hartree and ⟨S²⟩ 2.003, and `--multiplicity 2` is refused.
- The wrapper `mini-mol.js` in Node, with the release module: the
  methyl radical and the O₂ triplet in STO-3G take 0.01 s, HO₂ in
  6-31G* 0.39 s and the CH₂ triplet in cc-pVDZ 0.16 s. A spin density
  surface takes 0.03 to 0.10 s.
- The demo page in headless Chromium: the methyl radical and triplet O₂
  examples, the spin density, a beta orbital, and the error for a
  singlet methyl radical. The page has no errors.

#### Limits

- No ROHF and no broken-symmetry singlet. A singlet biradical gets the
  restricted method.
- The SCF can still find an excited state if no candidate start leads
  to the ground state.
- The allyl radical in STO-3G has ⟨S²⟩ 1.05 against 0.75 for a pure
  doublet. Spin contamination of this size is normal for UHF and is
  shown in the report.

### Decisions

- **No trait for one basis function.** Integrals are over pairs and
  quartets of functions, and the speed comes from data that a pair
  shares (`Pair` in `mcmurchie_davidson.rs`). The seam is the whole set
  of integrals (`Integrals`), so another function type or another
  integral method is a new implementation of that trait.
- **`Repulsion` returns J and K, not the integrals.** An implementation
  can store the integrals, calculate them for each call, or fit the
  density. Unrestricted Hartree–Fock and density functional methods
  need J and K separately.
- **No trait for the method.** Restricted and unrestricted Hartree–Fock
  share one SCF loop and differ only in their channels (step 9). Design
  a trait when a method needs a different loop, such as density
  functional theory.
- **Cartesian functions first.** 6-31G* is defined with six Cartesian d
  functions, so it needs no transform. Each Cartesian function is
  normalised separately. PySCF does not normalise them this way, but
  the energy, the charges, the dipole and the density do not depend on
  the normalisation of one function.
- **`HartreeFock<I = GaussianIntegrals>`.** The default type keeps the
  callers of `hartree_fock` unchanged.
- **Basis set data is a file, not Rust.** The tables of 6-31G and
  6-31G* are the NWChem-format files of the Basis Set Exchange, in
  `crates/qm/src/basis/`. STO-3G is still the table in `basis.rs`.
- **The reference script reads the same table files.** The tables of
  PySCF differ from those of the Basis Set Exchange in the last
  digits, which changes the energy by about 10⁻⁷ hartree.
  `crates/qm/tests/data/hf_basis.py` gives PySCF the files that the
  crate includes.
- **The density is in atomic units** (electrons per cubic bohr), and
  points are in ångströms, as in the other crates. Cube files and the
  usual surface values (0.002) use atomic units.
- **A `Samples` destination owns its lattice.** `sample` reads the
  lattice from the destination, so the values and the lattice cannot
  disagree.
- **The lattice type is `Lattice`, not `Grid`.** `mm_space::Grid` is
  the neighbour search grid.
- **`Lattice`, `Volume` and `Samples` are in `mm-space`.** They do not
  depend on chemistry, and the surface code of step 6 uses them. They
  were in `mm-qm` until step 6. `mm-qm` does not export them again:
  each type has one path.

- **Marching tetrahedra, not marching cubes.** Each cube is six
  tetrahedra on its main diagonal (the Freudenthal division). The field
  is linear in a tetrahedron, so no case is ambiguous and the method
  needs no table of cases. Adjacent cubes divide their shared faces the
  same way, so the mesh has no holes. The cost is about twice as many
  triangles as marching cubes.
- **The winding of a triangle comes from the midpoints of its edges.**
  A lattice value equal to the level puts a vertex on a point of the
  lattice and can give a triangle with zero area. Its winding from its
  own vertices is then arbitrary. The midpoints always make a triangle
  with an area, on the same side of each corner.
- **A point is inside if its value is larger than the level.** The
  normals and the front of each triangle point to the lower values,
  which is out of the density. For the negative lobe of an orbital,
  make a volume of the negated orbital.
- **`isosurface` takes a complete `Volume`, not a `Samples` stream.**
  The normals use the values on both sides of a point, so a stream
  needs three planes of the lattice in memory. A `Volume` of 100³
  points is 8 MB, which is acceptable. Make a streaming builder if the
  memory becomes a problem.

### What was checked

- Against PySCF 2.15.0, on the 23 molecules of
  `crates/qm/tests/data/hf_reference.txt`: the energy within 10⁻⁷
  hartree, orbital energies and Mulliken charges within 10⁻⁵, the
  dipole within 10⁻⁴ D, the potential and the density at one point
  within 10⁻⁶. All 23 pass in STO-3G and 6-31G. In 6-31G*, 21 are in
  the test: acetate and methanethiol are left out because they take
  most of the time. Both passed in a one-off run on 2026-12-14.
- A cube file of water in 6-31G* from `mm shape --density`, read by
  the cube reader of PySCF: the values agree with the density of PySCF
  at the same points within 1 part in 10⁴, which is the precision of
  the positions and values in the file.
- The lattice sum of the density of H₂ gives 2 electrons within 0.01.
- The isosurface of a sphere, a torus, and the density of water at
  0.002: each edge is in two triangles with opposite directions. The
  Euler characteristic is 2 for the sphere and 0 for the torus. The
  enclosed volume of the sphere agrees with 4πr³/3 within 1%, and the
  normals agree with the radial direction. The surface of water in
  6-31G* from `mm shape --surface` has 8248 triangles and encloses
  21.3 Å³. On 2026-12-15 the user opened that OBJ file in a viewer. The
  shape was as expected: the oxygen with a bump for each hydrogen.
- f shells were checked in step 8, against PySCF in cc-pVTZ and
  def2-TZVP. g shells are checked only for their orthonormality: no
  included basis set has g functions.
- The commits of steps 1 to 5 passed `cargo fmt`, clippy for the
  workspace, and the tests of `mm-qm`, `mm` and the README examples.
  The tests of the whole workspace were not run locally. CI runs them.

### Known limits

- The integrals and the iterations of the SCF take about equal time.
  Each iteration reads every stored integral. The unrestricted method
  reads them once for each spin. An incremental Fock build, or one pass
  for both spins, are the next gains.
- A shell that uses only some of the primitives of a general
  contraction is a separate block, so its primitive integrals are
  calculated again.
- A spherical basis set costs the time and memory of its Cartesian
  form (step 8).
- All two-electron integrals are stored: about N⁴/8 numbers for N
  functions. 100 functions need about 100 MB.
- `density_at` costs N² for each point. An evaluation from the
  occupied orbitals costs less, if lattice sampling becomes slow.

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

Not done, and each needs its own plan: wildcard atoms and attachment
points, and the work that needs them (Murcko scaffolds, BRICS and RECAP
fragmentation, R-group decomposition, replace a core and return the side
chains); a cost for the steps of a route; reaction prediction, which
uses the facts that `mm-react` finds and makes its products with
`Transform`.

The normalisation rules of `mm-standardise` are now transforms
(2026-12-15). `normalise` reads RDKit's reaction SMARTS with
`Transform::parse` and runs them on each connected component. The
hand-written tables of changes and `rules.rs` are gone. The work found
two gaps in `Transform`, now fixed or recorded in `docs/reactions.md`:
an aromatic ring system with a changed atom gets a new Kekulé form, and
a neutral iodine with five bonds is refused (one row of the RDKit
comparison).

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
