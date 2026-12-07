# Plan: substructure search

Find a pattern in a molecule, as RDKit's `HasSubstructMatch`,
`GetSubstructMatch` and `GetSubstructMatches` do. The pattern comes from
SMARTS, from a molecule (a SMILES used as a query), or from code. Update
the "Status" list as steps land.

## Where it lives

| Crate | Holds | Depends on |
|---|---|---|
| `mm-query` (new, `crates/query`) | The query graph and its atom and bond expressions, the target (a molecule with the properties that queries test), the matcher, and a query made from a molecule | `mm-core` |
| `mm-parse` | `smarts`: the SMARTS reader, and later a writer | adds `mm-query` |
| `mm` | `mm match <smarts> <smiles>` | adds `mm-query` |
| `mm-wasm` | A SMARTS box on the demo page that highlights the matched atoms | adds `mm-query` |

`mm-core` does not change. It already has `matching.rs`, but that module
tests whole-molecule identity (graph isomorphism with Kekulé and hydrogen
normalisation). Substructure search is a different problem: subgraph
monomorphism with predicates on atoms and bonds. The two share no code.
A separate crate keeps `mm-core` small, and the SMARTS reader stays with
the other readers in `mm-parse`.

## The types

In `mm-query`:

- `QueryAtomId(u32)` and `QueryBondId(u32)`: newtypes, as `AtomId` is.
  They are valid only for the query that made them.
- `Expr<P>`: a logical expression over primitives `P`:
  `Prim(P) | Not(Box<Expr>) | And(Vec<Expr>) | Or(Vec<Expr>)`. The SMARTS
  operators `!`, `&`, `,` and `;` and their precedence become this tree.
  The tree has no precedence of its own.
- `AtomPrimitive`, each with its SMARTS form:

  | Primitive | SMARTS | Meaning on the target atom |
  |---|---|---|
  | `Any` | `*` | every atom |
  | `Element(e)` | `#6`, `[Cl]` | the element |
  | `Aromatic` / `Aliphatic` | `a` / `A` | in an aromatic ring or not |
  | `TotalHydrogens(n)` | `H<n>` | implicit hydrogens plus hydrogen atom neighbours |
  | `ImplicitHydrogens(n)` | `h<n>` | implicit hydrogens only |
  | `Degree(n)` | `D<n>` | bonded atoms, including hydrogen atoms |
  | `Connectivity(n)` | `X<n>` | bonded atoms plus implicit hydrogens |
  | `Valence(n)` | `v<n>` | bond order sum plus implicit hydrogens; an aromatic bond counts with its Kekulé order |
  | `Charge(i8)` | `+`, `-2` | formal charge |
  | `Isotope(u16)` | `13C` | mass number; matches only an atom with that isotope set |
  | `InRings(Option<u8>)` | `R`, `R<n>` | in a ring; in exactly n rings (see "Rings" below) |
  | `SmallestRing(u8)` | `r<n>` | the size of the smallest ring that has the atom |
  | `RingBonds(u8)` | `x<n>` | the number of ring bonds of the atom |
  | `Hybridisation(h)` | `^<n>` | 0 for s, 1 for sp, 2 for sp², 3 for sp³ (an RDKit extension) |
  | `Recursive(Arc<Query>)` | `$(...)` | the first atom of the query matches here |

  SMARTS `c` is `And[Element(C), Aromatic]` and `C` is
  `And[Element(C), Aliphatic]`. An organic-subset atom outside brackets
  sets no hydrogen count, which is different from SMILES.
- `BondPrimitive`: `Single` (`-`), `Double` (`=`), `Triple` (`#`),
  `Aromatic` (`:`), `Ring` (`@`), `Any` (`~`). `Single` and `Double` match
  only bonds that are not aromatic, so `C=C` does not match benzene. A
  bond with no symbol is `Or[Single, Aromatic]`, as in SMARTS.
- `Query`: atoms with an `Expr<AtomPrimitive>`, bonds with an
  `Expr<BondPrimitive>`, adjacency, optional stereo (see phase 3), and an
  optional atom class (`:n`) for later use by reactions. `QueryBuilder`
  makes one, following the `MoleculeBuilder` pattern; the SMARTS reader
  uses it too.
- `Target<'m>`: a `&Molecule` and the per-atom and per-bond properties that
  the primitives need, calculated once: perceived aromaticity, total
  hydrogens, ring counts, smallest ring size, ring bond count. Build one
  target and use it for many queries.
  `Target::new(&Molecule) -> Result<Target, UnknownHydrogens>`, because
  the hydrogen primitives and Hückel's rule need known counts.
- `Match`: for each query atom, its target `AtomId`, indexed by
  `QueryAtomId`. It also gives the matched target bonds.
- `MatchOptions` (with `Default`):
  - `uniqueness: Uniqueness`: `AtomSet` (the default, as RDKit's
    `uniquify=True`) keeps one match for each set of target atoms.
    `Mapping` keeps every distinct mapping, so benzene matched by
    `c1ccccc1` gives 12.
  - `stereo: Stereo`: `Ignored` (the default, as RDKit) or `Checked`.
  - `limit: Option<NonZeroUsize>`: stop after this many matches. The
    default is no limit. The result is an iterator, so a caller can also
    stop early with `take`.

The entry points:

```rust
let query = mm_parse::smarts::parse("[OX2H][CX4]")?;   // an alcohol
let target = Target::new(&mol)?;
query.has_match(&target);                    // bool
query.first_match(&target);                  // Option<Match>
query.matches(&target, MatchOptions::default()); // impl Iterator<Item = Match>

let pattern = Query::from_molecule(&smiles::parse("c1ccncc1")?.into_molecule());
```

## Decisions, with reasons

1. **Aromaticity is perceived, not read from the source.** An atom or bond
   of the target is aromatic if it is in a ring whose `Ring::huckel()` is
   `Aromatic`. `Bond::is_aromatic` is not used, because it is only what
   the source stated: a molecule built in code in a Kekulé form has no
   flags, and `C1=CC=CC=C1` must match `c1ccccc1`. RDKit perceives
   aromaticity for the same reason. Our Hückel model and RDKit's model can
   disagree at the edges (exocyclic double bonds such as 2-pyridone, large
   rings). The RDKit cross-check tests list each case where they disagree.
2. **Rings are the relevant cycles** (`Molecule::rings`). RDKit's `R<n>`
   counts SSSR rings, and `r<n>` uses the SSSR too. For most molecules the
   two sets are the same. They differ in cages: a cubane atom is in 3
   relevant cycles but in 2 or 3 SSSR rings, by an arbitrary choice. Our
   answer has no arbitrary choice. The difference is documented on the
   primitive.
3. **The target keeps its explicit hydrogen atoms.** `[#1]` matches them,
   and `H<n>` and `D<n>` count them, as Daylight defines. The target is
   not normalised the way `is_same_molecule` normalises.
4. **A query made from a molecule tests what RDKit tests for a SMILES
   query**: element, a charge or isotope only if the query atom has one
   (so a neutral oxygen matches an oxide), and bond orders, with
   aromaticity perceived on the query molecule (so a Kekulé query matches
   an aromatic ring). It does not test hydrogen counts. A plain explicit
   hydrogen atom of the query molecule is removed, as RDKit's
   `MolFromSmiles` removes it.
5. **Recursive SMARTS is evaluated lazily, with a cache.** The first time
   the matcher asks whether `$(...)` holds at a target atom, it runs a
   search anchored at that atom and stores the answer for that pair.
6. **A query in several parts** (`C.C`) matches each part independently.
   Two parts can match in the same connected component of the target, as
   in RDKit. Component grouping with parentheses (`(C.C)`) is a reaction
   feature and is rejected with an error.
7. **Errors.** SMARTS errors have a byte offset and use the same
   `pointed` display as SMILES errors. `Target::new` fails with
   `UnknownHydrogens`. Matching itself cannot fail.

## The matcher

A backtracking search for subgraph monomorphisms, in the style of VF2,
with an explicit stack and not recursion. It is a resumable iterator: each
call to `next` continues the search from the last match.

1. For each query atom, find its candidates: the target atoms that
   satisfy its atom expression. If a query atom has none, or the query
   has more atoms than the target, there is no match.
2. Order the query atoms. Begin each connected part of the query at the
   atom with the fewest candidates. Next, take the unmapped atom with the
   most mapped neighbours, and then the fewest candidates. Each atom
   after the first in a part has a mapped neighbour (its parent).
3. The candidates of an atom that has a parent are the target neighbours
   of the parent's image. Keep those that are in the atom's candidate
   set and not yet taken.
4. A candidate fits if, for every mapped query neighbour, the target has a
   bond between the two images and the bond satisfies the bond
   expression. Extra bonds in the target are allowed (the subgraph does
   not have to be induced).
5. With `Uniqueness::AtomSet`, the sorted target atoms of each match go
   into a `HashSet`, and a match with a set already seen is skipped.
6. With `Stereo::Checked`, a complete match is tested against the query's
   chirality and double bond geometry before it is returned.

The existing `matching::Search` has the same structure, but it tests
equality of classes and not predicates. It stays as it is.

## Phases

Each phase is one or more commits on `main`, with clippy and the tests of
the crate that changes.

1. **`mm-query`: model and matcher.** `Expr`, the primitives, `Query`,
   `QueryBuilder`, `Target`, `Match`, `MatchOptions`, the matcher and
   `Query::from_molecule`. Tests build queries with `QueryBuilder` and
   targets from SMILES (`mm-parse` as a dev-dependency): each primitive;
   aromatic against Kekulé input; ring closures in the query; counts with
   both `Uniqueness` values; `limit`; disconnected queries; a query larger
   than the target.
2. **SMARTS reader in `mm_parse::smarts`.** The full Daylight grammar:
   atoms in and out of brackets, all primitives in the table, the four
   logical operators with their precedence, the bond primitives, branches,
   ring closures (`%nn` also), `.`, atom classes and `$(...)`. Rejected
   with an error: component grouping, `@?`, chirality classes other than
   `@`/`@@`/`@TH1`/`@TH2`, and the RDKit extensions other than `^`
   (`z`, `Z`, ranges such as `D{2-3}`). These can come later.
   Tests: grammar tests for the parser, and a table of (SMARTS, SMILES,
   number of unique matches) cases: 154 patterns in 72 molecules, and 16
   cases with stereo. The expected counts come from RDKit, made by
   `crates/parse/tests/data/smarts_rdkit.py` with
   `uv run --with rdkit` (RDKit is not installed here), and kept in
   `smarts_rdkit.tsv` with the RDKit version. RDKit reads the molecules
   with `removeHs=False`, so both keep their hydrogen atoms. A case where our aromaticity or ring
   model is different keeps our answer and has a comment that gives the
   reason.
3. **Stereo.** `@`, `@@` and `@H` in a query become a chirality over the
   query neighbours, plus an implicit hydrogen. With `Stereo::Checked`, a
   match maps them to target neighbours and compares with the target's
   `Tetrahedral` (`winding_of`). A query hydrogen maps to the target's
   implicit hydrogen or to its hydrogen atom. A target centre with no
   stated chirality does not match a query centre with one, as in RDKit.
   A query centre with fewer than three mapped neighbours is not
   checked. `/` and `\` do the same for double bonds against
   `BondStereo`.
4. **Use it.** `mm match <smarts> <smiles>` prints each match as the
   matched atoms, in the format of the other commands. On the wasm demo
   page, a SMARTS box highlights the matched atoms in the drawing.
   README: a new crate in the crate map and an example.

Property tests in phases 1 and 2: a molecule's own SMILES as a query
always matches itself, and the number of unique matches does not change
when the target atoms are renumbered (with the `renumbered` helper, which
moves from `crates/parse/tests/smiles_write.rs` to
`crates/parse/tests/common`).

## Out of scope for now

SMARTS writing, maximum common substructure, reactions (reaction SMARTS
and products), and rewriting `mm_algo::functional_groups` in SMARTS. Each
of these needs this work first.

## Decided

- The crate is `mm-query`.
- Phase 2 includes the RDKit extension `^` (hybridisation), because
  `mm-core` already has `Hybridisation`. Ranges and `z`/`Z` come later.

## Status

- [x] Phase 1: model and matcher
- [x] Phase 2: SMARTS reader. 11,105 counts from RDKit 2026.09.3 agree,
  except two for azulene (see `crates/parse/tests/smarts_rdkit.rs`).
- [x] Phase 3: stereo. It landed with phases 1 and 2: the matcher checks
  it, and the SMARTS reader reads `@`, `@@`, `/` and `\`.
- [x] Phase 4: `mm match`, `MiniMol.find` and a "Find a pattern" section
  on the demo page, and the README. The wasm report lists at most 1000
  matches.

---

# Plan: molecules in three dimensions

Where the work on 3D structure is going, and why it is shaped as it is.
Update the "Where we are" list as steps land.

## The approach

A `Molecule` stays a graph with no coordinates. Everything about where
atoms are lives in other crates, laid over a molecule by `AtomId`, the way
a `Layout` and a `Locants` are.

| Crate | Holds | Depends on |
|---|---|---|
| `mm-space` | Geometry over a molecule: points, conformers, measurement, rigid motion, stereo from coordinates, neighbour search, clashes, superposition, hydrogens, the surface as dots | `mm-core` |
| `mm-parse` | CCD ideal and model coordinates and leaving atoms; mmCIF `_atom_site` and `_struct_conn` as rows, with no chemistry | adds `mm-space` |
| `mm-structure` | What an experimental file is beyond one conformer: chains, residues, models, occupancy, B-factors | core, space, parse |
| `mm-sim` | Force field assignment (UFF), energy and forces, minimisation, dynamics, the field of point charges and their energy | core, space, algo |
| `mm-qm` (a demonstration) | Hartree–Fock on nuclei and an electron count | core, space |
| `mm-draw` | A conformer as balls and sticks, beside the skeletal formula it already drew | adds `mm-space` |

`mm-core` gains only per-element data (van der Waals and covalent radii).

## The types, and what each one promises

In `mm-space`:

- `Point3` is a position in ångströms and `Vec3` a step between two:
  point − point is a vector, point + vector a point, and two points
  cannot be added. `Direction` is a vector of length one. `Angle` is made
  from radians or degrees and is never a bare number.
- `Rigid` is a rotation and a translation, and nothing else: it cannot
  mirror, shear or scale, so moving a conformer cannot change its stereo.
- `Positions` is a finite point for every atom of a molecule, without the
  molecule: the 3D `layout::Coordinates`.
- `Conformer<'a>` is a `&Molecule` and a `&Positions` together, a `Copy`
  view. One exists only if the positions are **total** (a point for every
  atom), **finite**, and **agree with the stereo the molecule states**:
  every `Tetrahedral` and `BondStereo` is shown that way by the
  coordinates. `Conformer::new` checks, and names what disagrees.
- `Ensemble` is one or more `Positions` of the same molecule: NMR models,
  frames of a simulation.

Decisions made, with the reasons:

1. **A conformer cannot be changed.** Motion is by `Rigid`, which keeps
   the promises. A simulation works on buffers of its own and hands back
   `Positions`, checked again when made a `Conformer`: a blown-up step or
   a flipped centre is an error there, not a silent wrong state. The
   other way, a `positions_mut()`, would give up the promises.
2. **For a file the coordinates are the truth**, so stereo is read *from*
   them (`mm_space::perceive_stereo`) and the result agrees by
   construction. For coordinates made for a molecule that already states
   stereo, they must agree with it.
3. **`mm-parse` depends on `mm-space`**, so a reader gives back checked
   types, not bare `[f64; 3]`.
4. **A structure file is one flat `Molecule`**, with chains and residues
   as tables over it (as `Locants` is), not a molecule per chain:
   disulfides, glycans and covalent ligands cross chains, and non-bonded
   code wants one atom index. Risk not yet measured: building a
   `Molecule` (ring finding) for 100k atoms.
5. **Hydrogens are a proof type.** Clashes and drawing work on any
   conformer. A force field and QM need every hydrogen as an atom with a
   position: `AllAtom<'a>` wraps a conformer whose every atom has
   `hydrogens == Some(0)`, and `mm-sim`/`mm-qm` take that. `add_hydrogens`
   places them from `Hybridisation`, giving a new molecule, positions and
   the map from old atoms to new.

For `mm-structure` (step 3, done):

- `_atom_site` has no bonds. `mm_parse::mmcif` reads the rows as written,
  and `Structure::read` makes a molecule of them with a `Library` of CCD
  components. Bonds are the component's within a residue, `C`–`N` or
  `O3'`–`P` between residues numbered one after the other in a chain,
  and the covalent and disulfide rows of `_struct_conn`. Metal
  coordination is not a bond. Nothing is guessed from distances.
- **Stereo is what the first model shows**, read at the centres and
  double bonds the components state, so `Structure::conformer()` cannot
  fail. Where the model differs from the component,
  `Structure::departures()` lists it (`Opposite` or `NotShown`). This is
  decision 2 kept to the letter, and a change from the first sketch,
  which had the molecule state the component's stereo and the conformer
  check fail: then one flat centre in 100,000 atoms would leave a
  structure with no conformer, so no clashes, nothing.
- A centre whose hydrogen is not modelled is read with it as a count. A
  centre whose neighbour left on bonding (a sugar's C1, its O1 gone) is
  read with the atom of the other residue in that neighbour's place.
- Alternate locations are chosen when reading, a residue at a time (the
  most occupied on average, or one named), so two copies of an atom
  never share a graph, and a position that is a mixture of two residues
  is read as one of them.
- Only observed atoms are in the molecule. An atom's hydrogen count is
  its component's hydrogens that are not modelled, less one for each
  bond to another residue beyond those that make up for a leaving atom
  (the CCD's `pdbx_leaving_atom_flag`, now `Component::leaves`). It is
  `None` if a neighbour that does not leave is not modelled, or one that
  does is neither modelled nor made up for. `missing_atoms()` and
  `gaps()` list what is not there.
- Atom names are looked up within a residue, `Structure::atom(residue,
  name)`. Not a `Locants`: that is a list searched from the front, fine
  for a component and not for 300,000 atoms.

Left for later in `mm-structure`:

- Bonds guessed from distances, as a separate entry point named as a
  guess, for files whose components are not to hand.
- Components from the file itself. Files from the RCSB now carry
  `_chem_comp_atom` and `_chem_comp_bond` for the components they use:
  bonds, aromatic flags and the R/S and E/Z marks, but no charges and no
  coordinates. Enough to read a file with no CCD if charges are taken
  from `_atom_site.pdbx_formal_charge` or done without.
- Components from the residues `mm-bio` builds.
- A cyclic peptide or other join the file does not state is not made.
- Residues missing from the ends of a chain (needs `_entity_poly_seq`).
- Unit cells and symmetry mates; `_struct_conn` rows to a symmetry mate
  are skipped.

For hydrogens and `mm-sim` (step 4, done):

- `mm_space::AllAtom<'a>` wraps a conformer whose every atom has
  `hydrogens == Some(0)`. `add_hydrogens(conformer)` gives a
  `WithHydrogens { molecule, positions }`: the old atoms keep their ids
  (so no map is needed, a change from the sketch) and the hydrogens come
  after. Places are from `AtomRef::hybridisation`, staggered against the
  neighbour's bonds where there is a choice. A centre's counted hydrogen
  becomes an atom on the side it was taken to be, so stereo is kept.
- `MoleculeBuilder::append` now keeps a centre whose hydrogen atom is
  left out and counted on the centre instead (the opposite of what
  `add_hydrogens` does, and what cutting a component down to its heavy
  atoms needs).
- The force field is **UFF** (Rappé and others, 1992): parameters for
  every element from a table of 126 atom types, typed here from element
  and `hybridisation`. Chosen because a structure can hold anything in
  the CCD. `Uff::assign(AllAtom) -> Result<Uff, Unparameterised {
  atoms }>`: a missing parameter is found before the first step.
- `Potential` is the trait a minimiser and an integrator take: atoms
  count, and energy with forces added into a buffer, on bare slices.
  `Uff` is the one implementation.
- `minimise` (FIRE) and `Simulation` (velocity Verlet, NVE, seeded
  Maxwell-Boltzmann start) work on their own buffers and hand back
  `Positions`, which the caller makes a `Conformer` of: decision 1.

Left for later in `mm-sim`:

- Electrostatics are `Coulomb` beside `Uff` (step 5), with charges that
  stay as they were assigned. UFF was not fitted with them, there is no
  scaling of pairs three bonds apart, and no cutoff but the pair list's.
- No thermostat, periodic box, bond constraints or solvent.
- `Contacts::Within(reach)` makes its pair list once, from the starting
  shape. A list that is rebuilt as atoms move is not done, and nor is a
  cutoff that goes smoothly to zero.
- Metals take the first UFF type listed for their element. That fixes
  their van der Waals terms, which is all an unbonded ion has; a metal
  with bonds would want its geometry chosen.
- Angles at sp² atoms in three- and four-membered rings use the general
  form, where RDKit has special terms.
- The amide C-N bond has order 1.41 as the paper says. RDKit leaves it
  at 1, so amides are the one place the two differ in energy.
- `add_hydrogens` does not turn hydroxyls and amines to make hydrogen
  bonds, or flip histidine, asparagine and glutamine.

For the field of charges, drawing in 3D and `mm-qm` (step 5, done):

- `mm_sim::PointCharges` is a charge at each atom's place:
  `gasteiger(AllAtom)` from `mm_algo::partial_charges`, or `new` with
  charges from anywhere. It gives the potential and the field at a
  point, in kcal/mol for a unit of charge, and the dipole. It takes an
  `AllAtom` because a counted hydrogen has a charge and no place: with
  every hydrogen an atom the charges sum to the molecule's. It keeps
  the `AllAtom`, so it knows the molecule its charges are on.
- A dipole is measured from the middle of the atoms, here and in
  `mm-qm`: for a molecule with no charge that changes nothing, and an
  ion's then moves and turns with it. `dipole_about(point)` measures
  from anywhere else, the origin for what PySCF says.
- `mm_sim::Coulomb` is the energy those charges have from each other, a
  `Potential` over the pairs `Contacts` says (the type UFF's van der
  Waals terms use, now shared). It is made from a `PointCharges` and
  from nothing else, so there is one way to say what the charges are
  and they are worked out once. Two potentials in a tuple are a
  potential, and so is a reference to one: `minimise(&(&uff, &coulomb),
  ..)`.
- `mm_space::surface(conformer, probe, dots)` is the outside of a
  molecule as dots, by Shrake and Rupley's method: where the field is
  worth showing, and the solvent-accessible area as the sum of the
  dots' areas. `Positions::broadside()` is the `Rigid` that turns a
  shape to show the most of itself: its axes of inertia onto x, y and
  z.
- `Conformer::moved(&Rigid)` gives a `Moved`, which owns the new
  positions and hands out a `Conformer` with nothing to check: a rigid
  motion keeps every hand. `Positions::moved` is still there for
  positions with no molecule.
- `mm_draw::model(conformer)` draws balls and sticks as SVG, seen from
  along z with no perspective, far things first. There is no camera:
  to see another side, move the conformer by a `Rigid`, which is
  decision 1 again. Colours are by element or one for each atom
  (`Rgb::of_charge`).
- For the web the scene is built in JavaScript, on a canvas, from
  `mm_wasm::shape`: a CCD component's atoms turned broadside on, its
  bonds, each atom's charge and the potential at each dot of its
  surface, as JSON like `describe`. The page turns and repaints that
  with no call back into the module. The colours are worked out in
  Rust, so the page has no scheme of its own.
- `mm_qm::hartree_fock(AllAtom, Limits)` is restricted Hartree–Fock in
  STO-3G for hydrogen to argon. It takes the nuclei from the atoms and
  the electron count from their formal charges, and does not look at
  bonds. Integrals are McMurchie and Davidson's, over s and p functions
  only; the field is found with DIIS. It gives the energy, orbital
  energies, Mulliken charges, the dipole and the electrostatic
  potential at a point. What it refuses, it names: elements with no
  basis, an odd number of electrons, two nuclei in one place.
- `mm-qm` depends on nothing but core and space: its matrices and its
  eigenvalues (Jacobi) are its own, as `mm-space`'s are.
- `mm shape FILE.cif` says what a component's shape is like and, with
  `-o`, draws it.

Left for later here:

- 3D drawing takes a CCD component, not a structure: the wasm module
  has no CCD to make a `Structure` with, and a ball for each of 100,000
  atoms is not how anyone looks at a protein. Wants components from the
  file itself (see `mm-structure` above), and ribbons or a surface.
- No perspective, no depth cue, no labels in `mm_draw::model`.
- The surface is dots: no mesh, and no molecular (Connolly) surface.
- Hartree–Fock is closed shells only, with no forces on the nuclei, so
  it cannot be minimised or simulated with. Integrals over every two
  pairs of functions are kept in memory, and nothing runs on more than
  one thread: about 130 basis functions, a nucleotide, is the practical
  end.
- Charges fitted to the Hartree–Fock potential (ESP charges) would be
  the natural join between the two halves of this step. Not done.
- Hartree–Fock is not in the wasm module: a second or more with the
  page not answering wants a worker first.

3D to 2D has a way in that was there already: `Layout::new(mol, |a|
project(..))`.

## Not planned yet

- Making 3D coordinates from a bare graph (distance geometry).
- Finding which atoms *could* be stereocentres from the graph alone.
  `perceive_stereo` is told where to look. The CCD says where (its R/S
  and E/Z flags), and structures get stereo from components. It is needed
  for bonds guessed from distances. A sketch: sort atoms into classes as
  `matching` does; a centre is a candidate if no two neighbours share a
  class, or two do but lie on a ring through the centre that has another
  candidate.
- Unit cells and crystal symmetry.
- Writing mmCIF.

## What has been checked

Step 1, against the whole CCD (52,302 components, December 2026), by a
throwaway program that compared each molecule, stereo read from its
coordinates, with the file's own canonical SMILES (two for most, from
CACTVS and OpenEye):

- 97,807 SMILES are the same molecule, stereo included.
- 305, of 284 components, state the opposite somewhere. In 263 of those
  components the file's other SMILES agrees with us, so the two SMILES
  disagree with each other. Of the 21 where both disagree, 10 agree when
  read from the model coordinates instead (the ideal coordinates have
  the wrong hand), 5 do not, and the rest have no model or are mixed. No
  pattern that points at the reading.
- 4,399 differ only in what is stated. In 3,062 the SMILES states more:
  centres the CCD does not mark `R` or `S`, among them ring cis/trans
  (1,4-disubstituted cyclohexanes) and nitrogen and phosphorus centres.
  That is the "which atoms could be stereocentres" gap above. In 1,252
  we state more: the SMILES leaves out stereo the CCD marks.
- 635 components have a marked site left unread: 366 a bond only, 266 a
  centre only. The one bond looked at (in 02E) is a single bond the CCD
  marks `E`, which a molecule cannot hold; the rest were not looked at.
- 323 components have model coordinates that show other stereo than the
  ideal ones. `Component::conformer(Coordinates::Model)` says so.
- 49 components are not read at all, as before: elements and bond
  orders not yet known to `mm-core`.

The whole file reads in about 8 seconds.

Step 2: `clashes` at the usual 0.4 Å finds 13 pairs in the 50 shapes of
the amino acid and nucleotide fixtures, all between 0.41 and 0.57 Å and
four or five bonds apart, most of them two hydrogens 1.79 Å apart in an
ideal shape. None at 0.6 Å. So the measure is sound but 0.4 Å is tight
for hydrogens with these radii (H is 1.10 Å): expect a scatter of
marginal hits in any all-atom structure. What `clashes` does not yet
know: a clash is judged by element alone, so salt bridges and
carbonyl-carbonyl contacts get no allowance, and there is no symmetry
or periodic image.

Step 3, on whole entries from the PDB with the whole CCD (December
2026), by a throwaway program:

| Entry | What | Atoms | Read rows | Make structure |
|---|---|---|---|---|
| 1CRN | crambin | 327 | 0.3 ms | 0.7 ms |
| 6VXX | spike, 51 glycan chains | 23,694 | 13 ms | 17 ms |
| 1AON | GroEL/GroES | 58,870 | 29 ms | 24 ms |
| 5XNL | photosystem II supercomplex | 98,986 | 52 ms | 54 ms |
| 4YBB | two ribosomes | 294,856 | 187 ms | 453 ms |

So the risk in decision 4 is retired: one `Molecule` for 300,000 atoms,
rings and all, takes half a second. A disulfide closes a ring through
the backbone and `Molecule::rings` finds it (crambin has 11 rings: 8 in
side chains and 3 of these). That was not slow in anything tried,
including laminin's EGF repeats (1KLO) and a cross-linked capsid (1OHG),
but a protein with many nested disulfides is where ring finding would
show it first.

Crambin comes out as C202H317N55O64S6, which is its formula, from a file
with no hydrogens. Every fixture component written out as a file of one
residue reads back as the same molecule, and mirrored reads as its
mirror image with every centre listed.

Departures found: none in 16 of the 18 entries tried. 4HHB (1984) has 8:
three threonine beta carbons of the other hand and five centres too
flat to show one. 5XNL has 44 centres and 8 double bonds, the centres
looked at all C8 of chlorophyll b; not checked whether the model or the
component is at fault.

The sweep found one fault in the first version: an atom whose neighbour
was simply not modelled (a glycine with only its N) was taken to have
lost it on bonding. Hence the leaving flags.

Step 4. `Uff` against RDKit 2026.09.3 on 25 small molecules, each in a
shape knocked out of true so no term is at its minimum: energy within a
part in a million and every force within a part in 100,000 for 24 of
them, across alkanes, alkenes, alkynes, aromatics, acids, amines,
sulfur in three oxidation states, a phosphate, a peroxide, a disulfide,
cyclopropane and two ions. The 25th is acetamide, which differs by the
amide bond order above and agrees when that is set as RDKit has it.
Forces also agree with the energy's numerical slope.

`add_hydrogens` on the heavy atoms of twelve CCD components puts every
hydrogen whose place its neighbours fix within 0.2 Å of the component's
own.

End to end: crambin from its file (327 atoms), hydrogens added (644),
UFF with contacts within 12 Å, 300 steps of minimisation. The energy
falls, every centre keeps its hand, and the heavy atoms stay within
0.5 Å RMSD of the crystal.

Step 5. `hartree_fock` against PySCF 2.15.0 on 23 small molecules, ions
and atoms from hydrogen to argon, each in a shape knocked out of true:
the energy within 10⁻⁷ hartree for every one, orbital energies and
Mulliken charges within 10⁻⁵, the dipole within 10⁻⁴ D and the
potential at a point outside within 10⁻⁶. Benzene from its CCD
component comes to −227.8912 hartree, which is the number in print.
Built for release: alanine (37 functions) takes 1.3 s, benzene 1.1 s,
AMP (133 functions) 94 s.

Mulliken charges from STO-3G put back as point charges give a
potential of the right sign 5 Å out along the dipole of water,
formaldehyde and ammonia, and 0.4 to 1.1 of its size: a lone pair is
charge off to one side of an atom, and a charge at the atom cannot say
so. So the field of point charges is good for where and which way, and
not for how much.

`Coulomb`'s forces agree with the energy's numerical slope, and the
field with the potential's. `surface` gives two overlapping spheres the
area geometry says to half a part in a hundred with 2,000 dots each.

The page was looked at in Chrome with AMP, and `mm_wasm::shape` run on
ATP, heme, caffeine, glucose, NAD, cholesterol, aspirin, water and a
zinc ion fetched from the PDB: each read and drawn in 15 ms or less.

`superposition` pairs atoms as given. An RMSD that tries each way of
mapping a symmetric molecule onto itself (`Molecule::map_onto` gives one
mapping) is not done.

## Where we are

1. [x] `mm-space`: points, angles, rigid motion, positions, conformers,
   ensembles, measurement, stereo checked and perceived. The CCD reader
   keeps ideal and model coordinates and states stereo from them.
2. [x] `Grid` (cells in a hash map, any radius), `clashes`, van der
   Waals and covalent radii and `Element::is_metal` in `mm-core`,
   `superposition` (Horn's quaternions, so never a mirror) and `rmsd`.
3. [x] `mm_parse::mmcif` (rows of `_atom_site` and `_struct_conn`),
   `Component::leaves`, and `mm-structure`: `Library`, `Structure` with
   chains, residues, sites, models, missing atoms, gaps and departures.
4. [x] `add_hydrogens` and `AllAtom` in `mm-space`; `mm-sim`: `Uff`,
   `Potential`, `minimise`, `Simulation`.
5. [x] `PointCharges` and `Coulomb` in `mm-sim`; `surface` and
   `Positions::broadside` in `mm-space`; `mm_draw::model`; `mm-qm`:
   `hartree_fock`; `mm shape`; `mm_wasm::shape` and the page's view in
   three dimensions.

One commit a step.
