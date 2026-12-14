# Plan: future work

This file records the guidance that applies to any large piece of work
in mini-mol, the active plan, and the notes on work that is not started
yet.

The active plan is "Reactivity perception (`mm-react`)". Its steps 1 to 10 are done.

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

## Active plan: reactivity perception (`mm-react`)

### Goal

A later piece of work will predict the textbook reactions that are
likely between given molecules in given conditions. That work needs
facts about each molecule: its acids and bases, the environment of each
carbon, its leaving groups, its π bonds, and the role of each reagent.
This plan adds those facts. It does not add the rules, the mechanisms
or the products.

The term for the work of this plan is **perception**: a pure function
from a molecule to facts about its atoms and bonds.

### Decisions

Tom made these decisions on 2026-12-13, or delegated them as stated.

1. **A new crate, `mm-react`.** It depends on `mm-core`, `mm-algo`,
   `mm-query` and `mm-parse`. Only `mm` and `mm-wasm` depend on it.
   Nothing is added to `mm-core`. Reason: `mm-sim` and `mm-standardise`
   depend on `mm-algo`, and they must not compile reactivity code that
   they do not call.
2. **`reactive_sites` moves from `mm-algo` to `mm-react`.** Only `mm`
   and `mm-wasm` call it. `pi_systems` and `partial_charges` stay in
   `mm-algo`, because `mm-sim` uses them.
3. **`mm-algo` gains only general chemistry**: more `GroupKind`
   variants, `oxidation_states`, and the isomer `Relation`. These are
   useful without reactions.
4. **One pKa scale.** The scale is the aqueous scale, extended below 0
   and above 14 with the extrapolated values that textbook tables give.
   A second scale (DMSO) must stay possible. `Acid` and `Base`
   therefore give the pKa through a method, not a public field. A
   later `pka_in(scale)` method can be added without a breaking
   change.
5. **Free functions that take a `&Reactant`.** A `Reactant<'m>` is a
   molecule with known hydrogen counts and a cache of the expensive
   shared results. See "The `Reactant` type". Tom left the choice to
   the plan. Reason: `Reactant::new` is the one place that returns
   `UnknownHydrogens`, so no perception function returns a `Result`.
   The Hückel calculation and the search target are also made once.
6. **Enantiotopic atoms are not detected in this plan.** The API must
   allow them later. The rule that keeps this possible: no perception
   function merges two atoms into one fact. Each fact names its atoms.
   Equivalent atoms are grouped by a separate function, `distinct`,
   which uses `CanonicalRanking::class`. That class is the class of
   the atom under the automorphisms of the graph. It puts homotopic,
   enantiotopic and diastereotopic atoms in one class: the two methyl
   groups of 2-methylbutane are enantiotopic and have the same class.
   `distinct` therefore counts the products that differ in
   constitution, which is the usual textbook count. A later `Topicity`
   function can divide a class into homotopic, enantiotopic and
   diastereotopic atoms without a change to any fact type.
7. **Spectator ions are decided in `mm-react`, by element.** Tom
   delegated this. The fragment list of `mm-standardise` is not used.
   Reason: that list is for the removal of salts from a drug molecule.
   It contains hydroxide, chloride, ammonia and the common solvents,
   and in a reaction these are the reagents. The rule of `mm-react` is
   short: a monatomic cation of group 1 or group 2 is a spectator, and
   so is a quaternary ammonium ion with four carbon neighbours. A
   covalent bond from a group 1 or group 2 metal to N, O, S or a
   halogen is read as ionic. A bond from Li or Mg to carbon is kept,
   and the carbon is a carbanion equivalent.
8. **The rule representation is not decided.** The outputs of this plan
   must work with either representation (mechanism steps or reaction
   templates). See "How the facts reach the rules".

### The `Reactant` type

```rust
/// A molecule with known hydrogen counts, prepared for perception.
pub struct Reactant<'m> { /* the molecule and the caches */ }

impl<'m> Reactant<'m> {
    /// # Errors
    /// Returns `UnknownHydrogens` if a hydrogen count is unknown.
    pub fn new(molecule: &'m Molecule) -> Result<Self, UnknownHydrogens>;
    pub fn molecule(&self) -> &'m Molecule;
    pub fn pi_systems(&self) -> &PiSystems;      // made at first use
    pub fn groups(&self) -> &[FunctionalGroup];  // made at first use
    pub fn symmetry(&self) -> &CanonicalRanking; // made at first use
}
```

- The caches are `OnceLock` fields. A function that does not need
  Hückel does not pay for it.
- The `mm_query::Target` for the SMARTS tables is also cached, and is
  private.
- The molecule is used as written. An amine is a base and an ammonium
  ion is an acid. To apply conditions, change the molecule first (for
  example with `mm_standardise::protonate`) and make a new `Reactant`.
- The results of the perception functions are not cached. Each is
  cheap when the shared parts exist.

The name is not final. `Reactant` is also used for a reagent molecule.
If that reads badly in the rule code, rename it before step 3.

### The facts

Each function takes `&Reactant` and returns a plain value. The names
and fields here are the intended shape. Small changes during the work
are expected. Record each one under "Changes to the plan".

#### Acidity (`acidity.rs`)

```rust
pub fn acidity(reactant: &Reactant) -> Acidity;

pub struct Acidity { /* private */ }
impl Acidity {
    pub fn acids(&self) -> &[Acid];   // in order of atom
    pub fn bases(&self) -> &[Base];   // in order of atom
    pub fn strongest_acid(&self) -> Option<&Acid>;  // lowest pKa
    pub fn strongest_base(&self) -> Option<&Base>;  // highest conjugate acid pKa
}

/// An atom that can lose a hydrogen.
pub struct Acid { /* private */ }      // atom(), class(), pka()
/// An atom that can gain a hydrogen.
pub struct Base { /* private */ }      // atom(), class(), conjugate_acid()
```

- `Acid` and `Base` are two types. The number of a base is the pKa of
  its conjugate acid. Two types with two method names prevent the
  comparison of a pKa with a conjugate acid pKa by accident.
- `AcidClass` and `BaseClass` are enums, one variant for each row of
  the table: `SulfonicAcid`, `CarboxylicAcid`, `Phenol`, `Thiol`,
  `Ammonium`, `BetaDicarbonyl`, `Alcohol`, `Water`, `Amide`,
  `AlphaToKetone`, `AlphaToEster`, `AlphaToNitrile`, `AlphaToNitro`,
  `TerminalAlkyne`, `Amine`, `Benzylic`, `Allylic`, `Vinylic`,
  `Alkane`, and others as the table needs.
- An atom can be both: water, an alcohol, an amine.
- `Pka` moves from `mm-standardise` to `mm-algo` and gets a public
  constructor. `mm-standardise` exports it again, so its API does not
  change.
- The table is `data/acidity.rs`: class, SMARTS pattern, pKa, source.
  Take every value from a published table (the Evans pKa table, the
  Bordwell table for carbon acids, the CRC Handbook). Do not write a
  value from memory. The header of the file names the sources.
- The pKa is the value of the class. A second acidifying group on the
  same carbon has its own row (`BetaDicarbonyl`). Other substituent
  effects are not modelled. State this in the docs.
- `ionisable_sites` of `mm-standardise` stays as it is. It answers a
  different question (the charge state in water), and its pKa shift
  for a nearby charge does not apply here. Where the two tables have a
  row for the same group, a test checks that the values agree to
  within one unit.

#### Carbon environment (`carbon.rs`)

```rust
pub fn carbons(reactant: &Reactant) -> AtomMap<Option<Carbon>>;

pub enum Carbon {
    /// A carbon with single bonds only.
    Saturated(Saturated),
    /// A carbon of a C=C that is not in an aromatic ring.
    Vinylic,
    /// A carbon of an aromatic ring.
    Aryl,
    /// A carbon of a triple bond.
    Alkynyl,
    /// A carbon with a double bond to an atom that is not carbon.
    Heteroatom,
}

pub struct Saturated {
    pub substitution: Substitution,
    pub adjacent: Adjacent,
    pub bridgehead: bool,
}

/// The number of carbon neighbours.
pub enum Substitution { Methyl, Primary, Secondary, Tertiary, Quaternary }
```

- Substitution and the adjacent groups have meaning only for a
  saturated carbon, so only `Saturated` has them.
- `Adjacent` is a set with these members: allylic, benzylic,
  propargylic, α to C=O, α to a heteroatom with a lone pair. A carbon
  can be allylic and benzylic. Write the set by hand as a newtype over
  `u8` with named constructors and `contains`. Do not add the
  `bitflags` crate.
- `Substitution` derives `Ord`. `Degree` of `mm-algo` has three values
  and stays as it is.
- `bridgehead` is true for an atom in two or more rings of one ring
  system that is not a spiro atom. Bredt's rule uses it.
- The map has `None` for an atom that is not carbon.

#### Leaving groups (`leaving.rs`)

```rust
pub fn leaving_groups(reactant: &Reactant) -> Vec<LeavingGroup>;

pub struct LeavingGroup {
    /// The bond that breaks.
    pub bond: BondId,
    pub carbon: AtomId,
    pub atom: AtomId,
    pub kind: LeavingGroupKind,
    pub activation: Activation,
    /// The pKa of the conjugate acid of the group after it leaves.
    pub conjugate_acid: Pka,
    /// The carbons next to `carbon` that have a hydrogen.
    pub beta: Vec<BetaCarbon>,
}

pub enum Activation {
    /// The group leaves as written: a halide, a sulfonate, an oxonium.
    AsWritten,
    /// The group leaves only after it gains a hydrogen: OH, OR, NR2.
    AfterProtonation,
}

pub struct BetaCarbon {
    pub atom: AtomId,
    pub hydrogens: NonZeroU8,
    /// The substitution of the C=C that elimination forms here.
    pub alkene: AlkeneSubstitution,
    pub anti_hydrogen: AntiHydrogen,
}

pub enum AntiHydrogen { Present, Absent, Unknown }
```

- The β carbons belong to the leaving group. A β hydrogen with no
  leaving group cannot be expressed.
- `anti_hydrogen` says whether a hydrogen can be anti-periplanar to
  the leaving group. It is `Present` if the bond between the two
  carbons is not in a ring, or if the β carbon has two hydrogens. For
  a ring bond and one hydrogen, it comes from the stated stereo of the
  two carbons, and is `Unknown` if either is not stated.
- `LeavingGroup` only covers a saturated carbon. A leaving group on a
  C=O carbon or on an aromatic carbon is already a `SiteKind` of
  `reactive_sites`. Keep this division. State it in the docs of both.
- The current `SiteKind::LeavingGroup` scoring code is the start of
  this module. `reactive_sites` then uses `leaving_groups`.

#### π bonds (`pi.rs`)

```rust
pub fn alkenes(reactant: &Reactant) -> Vec<Alkene>;
pub fn dienes(reactant: &Reactant) -> Vec<Diene>;

pub struct Alkene {
    pub bond: BondId,
    pub substitution: AlkeneSubstitution,
    pub polarity: Polarity,           // ElectronRich, Neutral, ElectronPoor
}

pub enum AlkeneSubstitution {
    Unsubstituted, Mono, Geminal, Cis, Trans, Tri, Tetra,
    /// Two substituents, one on each carbon, with no stated geometry.
    Vicinal,
}

pub struct Diene {
    /// The four carbons, in order along the chain.
    pub atoms: [AtomId; 4],
    pub s_cis: SCis,                  // Locked, Reachable, Impossible
}
```

- `polarity` comes from the donors and acceptors that are conjugated
  with the bond, by the π charges of `Reactant::pi_systems`.
- `s_cis` is `Locked` for a diene in one ring (cyclopentadiene),
  `Impossible` for a diene that a ring holds s-trans, and `Reachable`
  for an open chain.
- Alkynes: `Carbon::Alkynyl` and `AcidClass::TerminalAlkyne` cover
  what the rules need. Add an `Alkyne` type only if a rule needs it.

#### Arene substituents (`arene.rs`)

```rust
pub fn substituents(reactant: &Reactant) -> Vec<Substituent>;

pub struct Substituent {
    pub ring_atom: AtomId,
    pub atom: AtomId,
    pub effect: RingEffect,   // StronglyActivating .. StronglyDeactivating
    pub directs: Directs,     // OrthoPara, Meta
}
```

- `effect` and `directs` are two fields because they are independent:
  a halogen is deactivating and directs ortho and para.
- This is a table by group. It names the reason for the positions that
  `reactive_sites` finds by Hückel. A test checks that the two agree
  on the monosubstituted benzenes. The halogen error in the `mm-algo`
  docs is fixed in this step or listed as a known difference.

#### Hard and soft sites

`ReactiveSite` gains `pub hardness: Hardness` (`Hard`, `Borderline`,
`Soft`). It comes from the element, the charge and the `SiteKind`.

#### Ring closure (`closure.rs`)

```rust
pub fn ring_closures(reactant: &Reactant, sites: &ReactiveSites) -> Vec<RingClosure>;

pub struct RingClosure {
    pub nucleophile: AtomId,
    pub electrophile: AtomId,
    /// The size of the ring that forms, from 3 to 7.
    pub size: u8,
    pub mode: Baldwin,        // Exo or Endo, with Tet, Trig or Dig
    pub favoured: bool,
}
```

#### Symmetry

```rust
/// Returns one item for each symmetry class of `atom_of(item)`.
pub fn distinct<T>(
    reactant: &Reactant,
    items: impl IntoIterator<Item = T>,
    atom_of: impl Fn(&T) -> AtomId,
) -> impl Iterator<Item = T>;
```

This is the only function that groups equivalent atoms. See decision 6.
Two atoms are in one class if an automorphism of the graph maps one to
the other. The docs must state that enantiotopic and diastereotopic
atoms are in one class, so that a later, finer grouping is an addition
and not a change of meaning.

#### Reagents and conditions (`reagent.rs`, `conditions.rs`)

```rust
pub fn reagent(molecule: &Molecule) -> Result<Reagent, UnknownHydrogens>;

pub struct Reagent { /* private */ }
impl Reagent {
    /// The reagent, if it is in the table of named reagents.
    pub fn known(&self) -> Option<KnownReagent>;
    pub fn roles(&self) -> &[ReagentRole];
    /// The atoms of the ions that take no part.
    pub fn spectators(&self) -> &[AtomId];
}

pub enum ReagentRole {
    Base { strength: Strength, bulky: bool },
    Nucleophile { strength: Strength, hardness: Hardness },
    BronstedAcid { strength: Strength },
    LewisAcid,
    HydrideDonor(HydrideStrength),
    Oxidant(OxidantKind),
    Reductant(ReductantKind),
    HalogenSource,
    RadicalInitiator,
}

pub enum Strength { Weak, Moderate, Strong }   // derives Ord

pub struct Conditions {
    pub solvent: Option<SolventClass>,   // Protic, PolarAprotic, Nonpolar
    pub temperature: Temperature,        // Cold, Ambient, Heated
    pub light: bool,
}
```

- A reagent can have several roles: hydroxide is a base and a
  nucleophile. Each variant holds only the data of its role.
- `KnownReagent` is an enum with one variant for each row of
  `data/reagents.rs` (NaBH4, LiAlH4, DIBAL, LDA, potassium
  tert-butoxide, PCC, mCPBA, OsO4, O3, Br2, NBS, AlCl3, and others),
  with a `name()`. A row is a SMILES and its roles. The reagent is
  compared with each row by `Molecule::is_same_molecule`, after the
  spectator ions are removed. The counter-ion is therefore ignored:
  LiBH4 and NaBH4 are the same reagent. This is a known limit.
- A molecule that is not in the table gets its roles from `acidity`
  and `reactive_sites`: a base from the conjugate acid pKa of its
  strongest base, a nucleophile from its strongest nucleophile, an
  acid from its lowest pKa. `bulky` comes from the substitution of the
  neighbours of the basic atom.
- `Strength` for a base and an acid is defined by pKa limits. Write
  the limits in the docs.
- `solvent_class(molecule) -> Option<SolventClass>` reads a table of
  the common solvents. For a molecule that is not in the table, it
  returns `Protic` if the molecule has an O–H or N–H, and `None` if
  not.
- `Conditions` implements `Default`: no solvent stated, ambient
  temperature, no light. The temperature is not a number, because the
  textbook rules use only "cold" and "heat".
- Whether the medium is acidic or basic is not a field. It follows
  from the reagents, and a field could disagree with them.

#### In `mm-algo`

- `GroupKind` gains: `AcylHalide`, `Anhydride`, `Thioester`,
  `Carbamate`, `Urea`, `Imine`, `Enamine`, `Oxime`, `Hydrazone`,
  `Epoxide`, `SulfonateEster`, `Sulfonamide`, `Sulfoxide`, `Sulfone`,
  `Isocyanate`, `Azide`, `BoronicAcid`, `Peroxide`, `Organometallic`.
  Update the rule on nested groups in the docs of `functional_groups`
  for each one.
- `oxidation_states(mol) -> Result<AtomMap<i8>, UnknownHydrogens>`:
  the formal oxidation state of each atom, by electronegativity.
- `relation(a, b) -> Result<Relation, UnknownHydrogens>` with
  `Relation::{Identical, Enantiomers, Diastereomers,
  ConstitutionalIsomers, Unrelated}`. It uses `is_same_molecule`,
  `without_stereo`, and the mirror image (every `Winding` inverted).
  Tautomers are `ConstitutionalIsomers`. A molecule with a stereocentre
  that is not stated is compared as written.
- `is_meso` is a short function on top: the molecule has stated
  stereocentres and is identical to its mirror image.

### How the facts reach the rules

The rule layer is a later plan. These properties of the facts keep
both rule representations possible. Check each new type against them.

1. **Each fact names its atoms and bonds by id.** A rule joins facts
   on those ids: the `carbon` of a `LeavingGroup` is a key of
   `carbons`, and a `BetaCarbon::atom` is the `atom` of an `Acid`.
2. **A class is an enum, and a strength is a number on a documented
   scale.** A rule matches on the class and compares the numbers. No
   fact contains the answer of a rule. There is no field such as
   `sn2_likely`.
3. **A number has a type that states its scale** (`Pka`). Scores of
   nucleophiles and electrophiles stay in separate lists, as now.
4. **Perception is a pure function of the molecule as written.**
   Conditions change the molecule or select among the facts. They are
   never an argument of a perception function. `Activation` is the
   one place where a fact states a condition, because the alternative
   is to perceive every protonated form.
5. **Every enum derives `Copy`, `Eq` and `Hash`**, and `Ord` where an
   order has chemical meaning, so that a fact can be a key in a rule
   table.
6. **No fact merges equivalent atoms.** See decision 6.

### Steps

Commit each step separately. While you work on a step, run only the
tests of the changed crates. Before the commit of each step, run the
three commands in "Rules".

1. **Create `mm-react` and move `reactive_sites`.** Add the crate.
   Move `reactivity.rs` and `tests/reactivity.rs`. Add `Reactant`, and
   change `reactive_sites` to take it. Update `mm react`,
   `crates/wasm/src/report.rs`, the `mm-algo` crate docs, the README
   crate map and the "Crate dependencies" section above. This is a
   breaking change to `mm-algo` (`refactor(algo)!`).
2. **`Pka` to `mm-algo`.** Move the type, add the constructor, export
   it again from `mm-standardise`.
3. **`acidity`.** The table with its sources, the function, the tests.
4. **`carbons`.**
5. **`leaving_groups`**, and `reactive_sites` on top of it.
6. **`reagent`, `solvent_class` and `Conditions`.**
7. **`mm-algo`: the new `GroupKind` variants, `oxidation_states`,
   `relation`, `is_meso`.** One commit for each.
8. **`alkenes`, `dienes`, `substituents`, `hardness`,
   `ring_closures`, `distinct`.** One commit for each. Each is
   independent. Do them in the order that the rule work needs.
9. **Surfaces.** `mm react` prints the acids and bases, the leaving
   groups and the carbon environment of each site. A second argument
   form, `mm react --reagent`, prints the roles of a reagent. Add the
   same data to the wasm report, the JS types and the demo page. Add a
   README example.
10. **Fill in "What was checked".**

Steps 1 to 6 are enough for rules about substitution, elimination,
acid–base reactions and addition to C=O. Steps 7 and 8 can wait for
the rule plan if that plan shows a different need.

### Acceptance tests

Tests are in `crates/react/tests/`, one file for each module. They
read SMILES and check behaviour. There is no RDKit reference for this
work, so the reference is the textbook.

- **Acidity order.** For a list of about 40 compounds, the strongest
  acid is on the expected atom, and the order of the pKa values is:
  sulfonic acid, carboxylic acid, phenol, thiol, β-diketone, water,
  alcohol, ketone α C–H, ester α C–H, terminal alkyne, amine N–H,
  alkane. Each value is within 2 units of the published value of the
  test compound.
- **Acid–base direction.** For pairs such as ethoxide with
  acetylacetone and ethoxide with acetone, the difference of the two
  pKa values has the expected sign.
- **Carbon environment.** One test for each `Substitution` and each
  member of `Adjacent`. Norbornane has two bridgehead carbons and
  spiro[4.4]nonane has none.
- **Leaving groups.** 2-Bromobutane has two β carbons, and their
  alkenes are `Mono` and `Vicinal`. Ethanol has a leaving group with
  `AfterProtonation`. Neomenthyl and menthyl chloride differ in
  `anti_hydrogen`.
- **Reagents.** Each row of the table is found from its SMILES with a
  sodium, lithium or potassium counter-ion and without one. Sodium
  ethoxide written as `CCO[Na]` and as `[Na+].[O-]CC` gives the same
  roles. tert-Butoxide is a bulky strong base. Butyllithium is a
  strong base and a nucleophile. Triethylamine, which is not in the
  table, is a moderate base.
- **Relation.** The pairs of tartaric acids give `Identical`,
  `Enantiomers` and `Diastereomers`. meso-Tartaric acid is meso.
  Butane and isobutane are `ConstitutionalIsomers`.
- **Symmetry.** `distinct` gives 2 classes for the carbons of propane
  and 4 for the carbons of 2-methylbutane. The two enantiotopic methyl
  groups of 2-methylbutane are one class, and a comment says why.
- **`reactive_sites` does not change.** The moved tests pass with no
  change to an expected value, except for the new `hardness` field.

### Not in this plan

- The rules, the mechanisms and the products. See "Reactions and
  graph editing" below for the graph edits that products need.
- Enantiotopic and diastereotopic atoms.
- A second pKa scale, and the effect of substituents on a pKa.
- Radicals. `Atom` has no radical count. `RadicalInitiator` is a role
  of a closed-shell reagent.
- Pericyclic reactions other than the `Diene` and `Alkene` facts.
- Transition metal catalysts.
- Three-dimensional effects, other than `anti_hydrogen` from stated
  stereo.

### Changes to the plan

The work was done on 2026-12-13. Each item gives the change and the
reason.

#### `Reactant` and the crate (steps 1 and 2)

- The name `Reactant` is kept.
- `Pka::new` returns `Option<Pka>`: `None` for a value that is not
  finite. The tables keep plain `f64` values and convert them once.

#### `acidity` (step 3)

- The order in the acceptance test is the order of the published
  values, not the order in this plan. Acetylacetone (9.0) is a stronger
  acid than phenol (9.95) and a thiol (10.5). An ester α C–H and a
  terminal alkyne have the same value (24), so the test checks an order
  that does not decrease.
- Water is 14.0 and H3O+ is 0.0, as in the 2024 Evans table, not 15.7
  and −1.7.
- `BetaDicarbonyl` is split into `BetaDiketone` (9.0), `BetaKetoEster`
  (10.7), `Malonate` (12.9) and `Malononitrile`. One value cannot be
  within 2 units of all of these compounds.
- There is one variant for each row of the table. `AcidClass` has 45
  variants and `BaseClass` has 35.
- `Acid::source` and `Base::source` name the compound and the table of
  each value.
- The sulfonic acid is not in the comparison with `ionisable_sites`.
  That table gives −1.0, because its scale starts near −1. The published
  value is −2.6.

#### `carbons` (step 4)

- A bridgehead is an end of a path of two or more bonds that two rings
  share. The definition in this plan also marks the shared atoms of
  fused rings, such as those of decalin, and Bredt's rule does not apply
  to them.
- `Adjacent::HETEROATOM` includes halogens and the atom of a leaving
  group. The carbon of a chloroalkane is therefore α to a heteroatom.
- `Adjacent` also has `NONE`, `union`, `is_empty`, `names` and the `|`
  operator.

#### `leaving_groups` (step 5)

- Each `LeavingGroupKind` names the species that leaves. Ethanol gives
  `Water` with `AfterProtonation`. An oxonium ion gives `Water` with
  `AsWritten`. `LeavingGroupKind::conjugate_acid` therefore depends on
  the kind only. The table of values is a `match` in that method.
- An alkyl diazonium ion is not a `LeavingGroup`, because there is no
  published pKa for N2H+. `reactive_sites` still scores it, and
  `ring_closures` uses the bond to its nitrogen.
- A β carbon must be saturated. A vinylic β carbon gives an allene and
  an aryl β carbon gives an aryne.
- A fluorine of a CF2 or CF3 group is not a leaving group. The first
  version listed them, as the scoring code before this work did. The
  review of the output on 726 molecules showed that 50 of 57 fluorides
  were of this kind.

#### `reagent`, `solvent_class` and `Conditions` (step 6)

- `KnownReagent` has 48 rows, and `smiles()` and `all()` so that a test
  can cover every row.
- Decision 7 is extended. A bond from a group 1 or group 2 metal other
  than Li and Mg to carbon is read as ionic. The implicit hydrogens of a
  metal are hydride ions, so `[NaH]` is read as `[Na+].[H-]`. `acidity`
  still uses the molecule as written.
- `Strength` has three sets of limits, in its docs. A base, by the pKa
  of its conjugate acid: strong from 14, moderate from 7, weak from 3,
  no role below 3. An acid, by its pKa: strong below 1, moderate below
  7, weak below 11, no role from 11. A nucleophile, by its
  `reactive_sites` score: strong from 0.7, moderate from 0.5, weak from
  0.4.
- The plan did not name the data of three roles. They are
  `HydrideStrength`, `OxidantKind` (`Mild`, `Strong`, `Epoxidation`,
  `Dihydroxylation`, `Ozonolysis`) and `ReductantKind`
  (`Hydrogenation`, `DissolvingMetal`, `OxygenAcceptor`).
- An aprotic solvent is polar if its dielectric constant is 15 or more.
  THF, diethyl ether and dichloromethane are therefore `Nonpolar`.

#### `mm-algo` (step 7)

- The ring oxygen of an epoxide is not also an ether. A nitrogen on a
  C=C that is not aromatic is an `Enamine`, not an `Amine`, in the same
  way that an enol is not an alcohol.
- `BoronicAcid` is the free acid only. A boronic ester is not found.
- `Peroxide` includes hydroperoxides, peracids and H2O2. A peracid is
  not also a carboxylic acid.
- A nitrogen can be in two groups: a semicarbazone nitrogen is in a
  hydrazone and a urea, and the nitrogen of an N-acyl sulfonamide is in
  an amide and a sulfonamide.
- `compound_class` has the class "organometallic compound".
- `oxidation_states` uses the Pauling values with no exception. The
  phosphorus of PH3 is +3, because hydrogen (2.20) is more
  electronegative than phosphorus (2.19). In an aromatic ring, the
  value of an atom next to a different element depends on the Kekulé
  form. An element with no Pauling value (He, Ne, Ar, Kr) adds nothing.
- `relation` and `is_meso` first remove each stated configuration that
  gives no stereoisomer (`Molecule::effective_stereo`). Without this,
  `C[C@H](C)O` is meso.
- `relation` returns `Unrelated` also when the total charge or the
  isotopes differ.
- `is_meso` returns `Result<bool, UnknownHydrogens>`.
- The mirror image is built in `mm-algo`. `mm-core` does not change.

#### The facts of step 8

- `Polarity` does not use π charges, because `PiSystems` does not
  give them. It uses the Hückel costs: the lowest nucleophile cost minus
  the lowest electrophile cost of the two carbons. From 0.75 is
  `ElectronRich`. Below −0.25 is `ElectronPoor`. The first limits were
  0.5 and −0.3. They made every alkene with two alkyl groups on one
  carbon electron-rich (0.717). The Hartree–Fock and Mayr data of the
  third review set the new limits.
- A bond whose smallest ring has more than 9 atoms can turn. Its diene
  is `Reachable` and its β hydrogen is `Present`.
- `AlkeneSubstitution` does not derive `Ord`, because `Vicinal` can be
  cis or trans. `count()` gives the number of substituents.
- A C=C in a ring of 7 atoms or fewer, with no stated geometry, is
  `Cis`.
- `Hardness` follows the tables of Pearson (*J. Am. Chem. Soc.* 1963,
  **85**, 3533). The score does not use it.
- `RingEffect` has six values. The table of substituents is keyed by
  the bonds of the first atom of the substituent, not by `GroupKind`,
  because alkyl, aryl and alkenyl groups are not functional groups. A
  carboxylate, a sulfonate, a nitroso group, CH2X, an alkynyl group and
  SR are not in the table.
- `Baldwin` is a struct of `BreakingBond` (`Exo`, `Endo`) and
  `ElectrophileGeometry` (`Tet`, `Trig`, `Dig`). Baldwin states no rule
  for 3-, 4- and 7-endo-tet. They are disfavoured, because their
  geometry is that of 5- and 6-endo-tet. The opening of an epoxide at
  the far carbon is endo. The rules for enolates (Baldwin and Lusch)
  are not applied. A carbocation, an aromatic carbon and a sulfur
  electrophile give no closure.

#### Surfaces (step 9)

- `mm react` prints one line for the acids or bases of one class and
  one pKa. Without this, each C–H of an alkane has its own line.
- The carbon list of `mm react` also has the carbon of each leaving
  group, so that the carbon of an alcohol is listed.
- Many enums of `mm-react` have a `name()`, so that the CLI and the
  wasm report use the same words.
- The wasm module has a new export, `mm_reagent` (`MiniMol.reagent()`
  in JavaScript). The demo page has a "reagent" tab.

#### Reference data and fixes of the third review

- **Ring closures.** A set of 64 literature cyclisations
  (`tests/data/closures_literature.tsv`): 54 that must be listed and 10
  that must not. Many citations were written from memory, because the
  papers were behind paywalls. The atom indices are checked; the
  bibliography is not. Five rules in the docs of `ring_closures` remove
  impossible closures. On the 726 molecules the closures fell from 1511
  to 899, and on the demo examples from 255 to 147. Five electrophiles
  that `reactive_sites` does not list are in the `MISSING` list.
- **Checks for wrong results.** The output of `leaving_groups`,
  `reagent` and `acidity` on the 726 molecules was reviewed. Five bugs
  were fixed: an aromatic nitrogen read as an amine leaving group, the
  fluorines of CF2 and CF3, sulfonium and ammonium groups read by bond
  count, an isocyanide and CO read as carbon bases, and base classes
  whose conjugate acid was not an acid. The reviewed output of 80
  molecules is a snapshot (`tests/data/perception.txt`).
- **Experimental pKa values** from OPERA (Mansouri et al., *J.
  Cheminform.* 2019, **11**, 60; CC0). 346 simple molecules. 208 are
  within 2 units (mean error 0.75). 138 are in `DIFFERENCES`, mostly
  substituent effects. The expected site of each row was recorded from
  mini-mol, so the site check only guards against a change.
- **Polarity.** RHF/6-31G* frontier orbitals of 135 alkenes from PySCF
  2.12.1 on MMFF94 geometries, and 40 N and 25 E values of Mayr.
  Spearman ρ 0.92 against the mean of the HOMO and the LUMO, 0.72
  against N, −0.63 against E. The class differences fell from 13 to 6.
- **3D geometry.** Conformers from RDKit (ETKDGv3, MMFF94), with
  GFN2-xTB on 11 borderline energies. 180 dienes and 331 β hydrogens.
  The rule for rings of more than 9 atoms comes from this check. The 18
  differences of `anti_hydrogen` are rings that cannot flip
  (4-tert-butylcyclohexyl, menthyl, decalins, cholestanes) and
  norbornanes, where the rule says `Present` and 3D says `Absent`.
- **Mayr's N and E.** 100 fitting rows and 63 validation rows in
  `tests/mayr.rs`, each with its paper. Mayr's database states no
  licence, so only these short tables are committed. The refit lowered
  the mean error from 4.61 to 3.33 on the fitting rows and from 5.97 to
  2.96 on the validation rows. No order in `tests/reactivity.rs`
  changed. The accepted changes: the site kinds and the Hückel
  parameters of a charged π system come from its net charge, so every
  resonance form and charge placement gives the same scores; +20 for a
  carbon of an anionic π system; a CH2 bonded to Si is an alkyl donor;
  an aromatic correction of −0.2 for a neutral acceptor; half the
  delocalisation penalty for an anion. A larger slope for cations was
  rejected, because it made the validation rows worse.
- **Expanded octets.** `mm-core` gives valence orbitals to S, Se and P
  with an expanded octet. The sulfur of sulfite is now a site (N ≈ 17.3
  against 16.83), and SO2 is not a nucleophile.

#### Open items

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
- The scores still have one value for each kind of lone pair (ρ 0.19
  for neutral lone pairs), no inductive effect, and poor values for
  Michael acceptors (validation error 6.9) and aromatic cations.
- `anti_hydrogen` does not know rings that cannot flip, or norbornane.
- `ring_closures` still lists many amide closures in peptides. An idea
  of an activated carbonyl is needed to separate them.
- Missing acid classes: sulfonamide N–H, tetrazole, hydroxamic acid,
  uracil N–H. The `bulky` rule counts ring carbons.
- `is_meso` is true for every molecule with stated stereo that is
  identical to its mirror image. cis- and trans-1,4-dimethylcyclohexane
  are therefore meso. RDKit agrees, but many textbooks do not call these
  molecules meso.
- The table of reagents has no row for a Grignard reagent, Dess–Martin
  periodinane, thionyl chloride or PBr3. A Grignard reagent gets its
  roles from its sites.
- Pyrazine and the other diazines get the pKa of pyridinium. Azoles
  other than imidazole are not bases. A carbanion other than an
  acetylide or cyanide gets the alkane value, 50.

### What was checked

The tests of `mm-react` are in `crates/react/tests/`, one file for each
module, with more in the doc tests. The tests of step 7 are
in `crates/algo/tests/`.

- **`reactive_sites` does not change.** The moved tests pass with no
  change to an expected value. After `leaving_groups` replaced the
  scoring of leaving groups, the output of the old and the new code was
  compared on 434 molecules (every SMILES in the tests of `mm-react`,
  `mm-algo` and `mm-standardise`, and 19 more with leaving groups). It
  is identical. 72 of the molecules have a leaving group.
- **Acidity.** 59 test compounds. For each, the strongest acid is on
  the expected atom, with the expected class. The largest difference
  from the published value of the test compound is 2.0: methane (48)
  against the alkane value (50), and ammonia (38) against the amine
  value (36). Next is chloroacetic acid, 1.9 (2.86 against 4.76). There
  are 26 cases for the strongest base and 11 pairs for the direction of
  an acid–base reaction.
- **Agreement with `ionisable_sites`.** 13 groups are in both tables.
  All agree to within one unit. The largest difference is the imide,
  8.3 against 9.0.
- **Sources of the pKa values.** The table of Ripin and Evans (ACS
  Organic Division, version of 16 April 2024), the table of Reich
  (equilibrium pKa in water, with the Bordwell data) and the
  compilation of R. Williams. The CRC Handbook was not used.
- **Carbons.** Norbornane and bicyclo[2.2.2]octane have 2 bridgeheads,
  adamantane 4, spiro[4.4]nonane and decalin 0.
- **Leaving groups.** Menthyl chloride gives `AntiHydrogen::Absent` and
  neomenthyl chloride `Present`. The cis and trans faces of the test
  SMILES were checked with 3D structures from RDKit.
- **Polarity**, as the nucleophile cost minus the electrophile cost:
  ethene, butadiene and styrene 0, propene 0.39, tetramethylethylene
  0.72 (`Neutral` with the limits of the third review), methyl vinyl
  ether 0.82, an enamine 1.29, acrylonitrile −0.51,
  methyl vinyl ketone −0.88, nitroethylene −1.22.
- **Substituents against `reactive_sites`.** 31 monosubstituted
  benzenes were compared by the Hückel localisation energy. The effect
  and the direction agree for 25. For the four halobenzenes the
  direction agrees, but the model makes the halogen activating.
  Benzonitrile gets ortho and para in the model. For benzamide, the
  direction differs by less than 0.001 β. These six are in the
  `DIFFERENCES` list of `tests/arene.rs`.
- **Symmetry.** Propane has 2 classes of carbon, 2-methylbutane 4 and
  toluene 5.
- **Ring closures.** 3- to 6-exo-tet, 5- and 6-exo-trig, 6-endo-trig,
  6-endo-dig and 5-exo-dig are favoured. 5-endo-trig, 4-exo-dig,
  3-exo-dig and the 6-endo-tet opening of an epoxide are disfavoured.
- **Reagents.** Each of the 48 rows is found from its SMILES. Each row
  with a negative charge is also found with Na+, Li+ or K+ as the
  counter-ion.
- **Surfaces.** The module was built with `build.sh` and loaded in
  Node through `mini-mol.js`. `describe` returns the new data, and
  `reagent` returns the expected name, roles and spectators for the 10
  examples of the demo page. The page, the JavaScript and the module
  are served without an error. The new tab was not checked in a
  browser.
- **Relation.** The three pairs of tartaric acids give `Identical`,
  `Enantiomers` and `Diastereomers`. meso-Tartaric acid is meso. Butane
  and isobutane are `ConstitutionalIsomers`.

#### Reference data added after the first review

These comparisons follow "How RDKit reference data works here" (RDKit
2026.09.3), or compare with a published table. Each difference is in
the `DIFFERENCES` list of its test, with the reason.

- **`oxidation_states` against `CalcOxidationNumbers`.** 915 molecules,
  11115 atoms, 34 differences. 24 come from a different Kekulé form: for
  each, the mini-mol values are the RDKit values of one of the Kekulé
  forms that RDKit enumerates. 10 are hydrogens written as atoms, where
  RDKit does not count the bond at the heavy atom, so its values do not
  add up to the charge.
- **`functional_groups` against 22 `fr_*` counters.** 825 molecules,
  18150 counts, 150 differences. 75 come from SMARTS of RDKit that use
  aliphatic atoms and miss a C=O, N or O in an aromatic ring. 26 are
  halogens that are not on carbon. The others are differences of
  definition and of the nested-group rule. The comparison found two
  bugs, now fixed: a group on a carbon next to an aromatic nitrogen
  depended on the Kekulé form, and the pyrylium ion had an aldehyde.
- **`relation` and `is_meso` against stereoisomers that RDKit
  enumerates.** 32 families, 545 pairs and 144 meso cases, no
  difference. The RDKit side removes each configuration that its CIP
  labeler does not label, which is the rule of mini-mol.
- **`carbons` against RDKit.** 866 molecules, 8203 carbons. The
  bridgeheads (129 in 54 molecules) agree with `CalcNumBridgeheadAtoms`
  in every molecule. The 6 differences come from the aromaticity model
  (piroxicam, meloxicam, porphine, a chlorophyll fragment, heme b,
  arsole).
- **Symmetry classes against `CanonicalRankAtoms(breakTies=False,
  includeChirality=False)`.** 794 molecules, 11155 atoms, 5 differences.
  Two come from the RDKit reader (perchlorate, a nitro group with five
  bonds to N). Pentalene has a higher symmetry in mini-mol, because its
  two Kekulé forms are one molecule. In two ring systems, the refinement
  of RDKit does not separate rings that mini-mol separates. The
  comparison found a bug, now fixed: `Reactant::symmetry` used the
  stated stereo, so the enantiotopic methyl groups of
  meso-2,3-butanediol were in two classes.
- **`alkenes`, β carbons and `dienes` against RDKit.** 839 molecules,
  312 C=C bonds, 1191 β carbons, 74 dienes. The β carbons agree with no
  difference. The other differences come from the aromaticity model,
  and from a trans C=C written in a ring of seven atoms, which mini-mol
  keeps as `Trans`.
- **The pKa values of leaving groups.** `LeavingGroupKind::conjugate_acid`
  reads the value of the matching base in `data/acidity.rs`, so the two
  tables cannot disagree. Before, the sulfide was −6.8 in one and −5.4
  in the other, and HI was −10.0 in one and −10.3 in the other.
- **An unattributed teaching chart of pKa values** ("values to know").
  21 rows, checked to 1 unit. 4 differences: water (14.0 against 15.7,
  by the convention of Evans 2024), the amide N–H (15.1 against 18), the
  amine N–H (36 against 38 to 40), and the α C–H of an aldehyde (16.7
  against 20; the chart gives one value for ketones and aldehydes).
- **`substituents` against Hammett constants** (Hansch, Leo and Taft,
  *Chem. Rev.* 1991, **91**, 165, Tables I and V). 43 substituents.
  `RingEffect` follows σp+ (σp where σp+ is not known), except for 36
  pairs from three causes: NHCHO has no σp+; the acetoxy group is a
  weaker donor than the alkyl groups; NMe3+, NH3+, CF3 and CCl3 have no
  π acceptor. `Directs::Meta` agrees with the Swain–Lupton R > 0 except
  for NMe3+ and NH3+, which direct meta by their field effect.
- **Hardness against Pearson** (*J. Am. Chem. Soc.* 1963, **85**, 3533,
  Table I, and the text for the bases). 50 species. 31 agree, 13 have
  no reactive site, and 6 differ (azide, sulfate, B(CH3)3, R3C+,
  trinitrobenzene, benzene).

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

Reaction prediction is a separate subject. The active plan above
(`mm-react`) finds the facts that prediction needs. The rules that use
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

### Other gaps, not planned

For the record, from a comparison with RDKit in December 2026:
conformer generation by distance geometry (ETKDG) and MMFF94;
stereoisomer enumeration; stereo beyond tetrahedral and double
bonds; radicals, dative bonds and wildcard atoms in `mm-core`; maximum
common substructure; SMARTS writing; pharmacophore features and shape
overlay; InChI; Python bindings; serialisation; parallel bulk
operations.
