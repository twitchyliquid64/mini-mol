# Reactions: representation, search, transforms and routes

This note is the plan for reactions in mini-mol. It covers the types, the
text formats, search in reactions, the application of a transform to
molecules, and the search for a synthesis route. It replaces the notes
under "Reactions and graph editing" in `PLAN.md`.

Status: design agreed in outline, no code yet. `smarts::parse_reaction`
(commit `74e914f`) is the only part that exists.

## Terms

The word "reaction" is used for three different things. Each one gets its
own type, and this note uses these names only.

| Term | Type | What it is | Text format |
|---|---|---|---|
| Reaction | `Reaction` | Molecules in three roles (reactant, agent, product) with atom maps. A record of one event. | Reaction SMILES |
| Reaction query | `ReactionQuery` | A pattern to find in reactions. | Reaction SMARTS |
| Transform | `Transform` | A rule that makes products from reactant molecules. | Reaction SMARTS, with more checks |

Other terms:

- **Species**: one molecule of a reaction, with its atom maps.
- **Role**: reactant, agent or product.
- **Atom map**: the number after the colon in `[C:1]`. Two atoms with the
  same map number, one in a reactant and one in a product, are the same
  atom before and after the reaction.
- **Template**: one `Query` of a reaction query or of a transform.
- **Stock**: the set of molecules that a route can start from.
- **Route**: a tree of reactions that makes a target molecule from
  molecules of the stock.

## Decisions

- **D1. Three types.** A reaction, a reaction query and a transform are
  separate types. A transform has invariants that a reaction query does
  not have (D8), and a reaction holds molecules, not patterns.
- **D2. A new crate, `mm-rxn`.** It depends on `core`, `algo`, `query`
  and `parse`. It cannot be part of `mm-react`: `mm-react` is reactivity
  perception, and its future prediction rules use `Transform`, so the
  transform machinery must be below it. `mm-react` gets a dependency on
  `mm-rxn` when those rules are written.
- **D3. Text stays in `mm-parse`, as syntax only.** `mm-parse` returns
  what was written (`ReactionSmarts`, and a new `ReactionSmiles`).
  `mm-rxn` converts these to `ReactionQuery`, `Transform` and `Reaction`
  and makes the checks. This is the relation that `Smiles` has to
  `Molecule`. `mm-rxn` is above `mm-parse` because it needs canonical
  SMILES for keys (D6) and SMARTS for built-in transforms.
- **D4. One `Molecule` for each species.** A side is a list of species,
  not one molecule with several components. Each species then has its
  own canonical SMILES. Two equal species in one role state a
  stoichiometry of two.
- **D5. Atom maps are beside the molecule.** A species holds a
  `Molecule` and an `AtomMap<Option<MapNumber>>`, as `Locants` does.
  `MapNumber` is a newtype of `NonZeroU32`. The class `:0` means no map.
- **D6. Strict maps.** A map number occurs at most once among the
  reactants and at most once among the products. The constructor returns
  an error otherwise. A reaction does not have to be balanced: an atom
  can have no map, and a reactant map can be absent from the products.
  A map on an agent is an error. Loosen this only if real data needs it.
- **D7. One template matches in one species.** This is the rule of RDKit
  and of the parser. A component group `(C.C)` is one template with two
  parts, and both parts match in one species. Daylight lets `C.C` match
  anywhere on its side. mini-mol does not: the RDKit rule gives a
  transform a fixed number of input molecules, and search and transforms
  then read a reaction SMARTS the same way.
- **D8. A transform is validated when it is built.** `Transform::new`
  fails if a map number occurs twice on a side, if a product template
  atom with no map does not state one element, or if a product bond does
  not state one order. `Transform::run` therefore has no error for a
  malformed transform.
- **D9. `Transform::run` returns reactions.** Each result is a `Reaction`
  with the input molecules as reactants, the made molecules as products,
  and atom maps that record the origin of each product atom. A route is
  then a tree of `Reaction`s, and one type serves the database, the
  transform and the route.
- **D10. Hydrogen counts of product atoms.** A product template atom
  that states a count gets that count. For any other atom whose bonds or
  charge the transform changes, the count is inferred again
  (`Hydrogens::Infer`). An atom that the transform does not change keeps
  its count. This is what RDKit does. Step 4 tests it against RDKit; if
  an atom with an unusual valence gives a wrong result, the alternative
  is to change the count by the change in bond order sum.
- **D11. No wildcard atom yet.** Attachment points (`[*:1]`) are needed
  for scaffolds, side chains and R-group decomposition. They are not
  needed for steps 1 to 6. The decision between a wildcard in `mm-core`
  and a separate fragment type is made in the plan for that work.

## Types

All in `mm-rxn`.

```rust
/// The number of an atom map. It is not zero.
pub struct MapNumber(NonZeroU32);

/// One molecule of a reaction, with its atom maps.
pub struct Species {
    molecule: Molecule,
    maps: AtomMap<Option<MapNumber>>,
}

pub enum Role { Reactant, Agent, Product }

/// Molecules in three roles. See D6 for the invariants.
pub struct Reaction {
    reactants: Vec<Species>,
    agents: Vec<Species>,
    products: Vec<Species>,
}

/// An atom of a reaction: a role, the position of a species in that
/// role, and an atom of that species.
pub struct ReactionAtom { role: Role, species: usize, atom: AtomId }
```

Every hydrogen count of a species is known. `Reaction::new` returns
`UnknownHydrogens` otherwise, so search and canonical SMILES cannot fail
later.

Derived values, not stored:

- `Reaction::correspondence()`: the pairs of a reactant atom and a
  product atom with the same map number.
- `Reaction::centre()`: the mapped atoms whose bonds, charge or hydrogen
  count differ between the two sides, and the bonds that are made,
  broken or changed in order. Search screens and route scoring use this
  later.
- `Reaction::reversed()`: reactants and products exchanged.
- `Reaction::key()`: the canonical reaction SMILES without atom maps.
  Two reactions with the same key have the same species in each role.

## Reaction SMILES

Syntax: `reactants>agents>products`, each part a SMILES that can be
empty.

Read (`mm_parse::smiles::parse_reaction` returns `ReactionSmiles`):

1. Split the input at the two `>`. More or fewer is an error.
2. Parse each part with the existing SMILES parser. A part is one
   `Smiles`, so a ring closure across a dot (`C1.C1`) is read correctly.
3. `Reaction::try_from(ReactionSmiles)` in `mm-rxn` splits each part
   into connected components with `mm_algo::components`, makes a
   `Species` of each, and makes the checks of D6.

Write:

1. `mm_parse::smiles::write_with_classes(&Molecule, &AtomMap<Option<u32>>)`
   is new. An atom with a class is always a bracket atom.
2. `Reaction::to_smiles()` writes each species in its stored order.
3. `Reaction::to_canonical_smiles()` writes each species in its
   canonical form and sorts the species of each role by that string. The
   map numbers are written as stored. They follow their atoms through
   `Canonical::map`.

Not in this plan:

- CXSMILES fragment groups (`|f:0.1|`). `[Na+].[Cl-]` is two species.
- Canonical numbering of the atom maps. Two reactions that differ only
  in map numbers have the same `key()` but different canonical SMILES.
- RXN and RDF files.

## Search in reactions

```rust
pub struct ReactionQuery { reactants: Vec<Query>, agents: Vec<Query>, products: Vec<Query> }

/// A reaction prepared for search: one `mm_query::Target` for each species.
pub struct ReactionTarget<'r> { .. }

pub struct ReactionMatch { .. }   // for each template: the species and the `Match`

impl ReactionQuery {
    pub fn has_match(&self, target: &ReactionTarget<'_>) -> bool;
    pub fn matches<'a>(&'a self, target: &'a ReactionTarget<'a>) -> impl Iterator<Item = ReactionMatch> + 'a;
}
```

`ReactionQuery::try_from(ReactionSmarts)` checks only that a class does
not occur twice on one side.

A reaction match satisfies all of these:

1. Each template matches in one species of its role (D7). The match is
   a match of `mm-query`, with no change to that matcher.
2. Two templates can match in the same species. They cannot share an
   atom.
3. If a class is on a reactant template atom and on a product template
   atom, the two matched atoms have the same map number. An atom with no
   map does not satisfy this. This is the Daylight rule.
4. A class on only one side of the query constrains nothing.
5. An agent template matches in an agent species. Classes on agent
   templates are ignored.

Algorithm: a backtracking join.

1. Order the templates: reactants, then products, then agents.
2. For the next template, iterate over the species of its role and over
   `Query::matches` in each.
3. Reject a match that shares an atom with an earlier match (rule 2).
4. For a reactant match, bind each class to the map number of its atom.
   For a product match, reject it if a class is bound to a different map
   number, or if its atom has no map.
5. When every template has a match, yield the `ReactionMatch`. Then
   backtrack for the next one.

This is exhaustive and has no index. It is correct first. Later
additions, not in this plan: a fingerprint screen for each role, and a
screen on the reaction centre.

What this gives:

- Reaction in reaction: `[C:1][OH]>>[C:1]Br` finds the reactions where
  that carbon changes from an alcohol to a bromide.
- Search by role: `>>c1ccccc1C(=O)N` finds the reactions that make an
  aryl amide. A query with one side empty is valid.
- Exact search: compare `Reaction::key()`.

A `ReactionLibrary` holds many reactions with an index from the
canonical SMILES of each product to the reactions that make it. Step 6
needs that index.

## Transforms

```rust
pub struct Transform { .. }          // reactant queries and a compiled edit for each product

impl Transform {
    pub fn new(smarts: &ReactionSmarts) -> Result<Transform, TransformError>;
    pub fn reactant_count(&self) -> usize;
    /// Every way that the reactant templates match the molecules, each as a reaction.
    pub fn run<'a>(&'a self, reactants: &'a [&'a Molecule]) -> Result<Outcomes<'a>, RunError>;
    /// The transform with its two sides exchanged, if that is also a valid transform.
    pub fn reversed(&self) -> Result<Transform, TransformError>;
}
```

`run` takes one molecule for each reactant template, in order. An
intramolecular reaction is written with a component group. `RunError`
covers a wrong number of molecules and unknown hydrogen counts.

Compilation. `Transform::new` reads the product templates once and makes
an edit list, as `standardise::rules::Compiled` does by hand today:

- for each mapped atom: the new element, charge, isotope and hydrogen
  count, each only if the product template states it;
- the atoms to add (product atoms with no map) and the atoms to remove
  (matched reactant atoms with no map in the products);
- the bonds to add, remove or change between template atoms;
- the stereo instruction for each mapped centre.

Application. For one set of matches:

1. Copy each input molecule into one `MoleculeBuilder` with
   `append_with`, with the atom and bond edits. Atoms of the input that
   the templates do not match are copied without change.
2. Add the new atoms and bonds.
3. Build with the hydrogen rule of D10. A set of matches whose build
   fails (no Kekulé form, a valence that cannot be) gives no outcome.
4. Split the result into connected components. Each is a product
   species. A removed atom takes its unmatched substituents with it only
   if they are no longer connected to a product atom; such components
   are dropped, as in RDKit.
5. Give map numbers to every atom that came from an input molecule, so
   that the outcome is a complete `Reaction` (D9).

`Outcomes` yields each distinct outcome once. Two outcomes are the same
if their products have the same canonical SMILES, which removes the
duplicates that symmetric matches give.

Stereo at a mapped centre follows RDKit:

| Reactant template | Product template | Result |
|---|---|---|
| no chirality | no chirality | kept, if `append_with` can keep it |
| chirality | same chirality | kept |
| chirality | opposite chirality | inverted |
| chirality | no chirality | removed |
| no chirality | chirality | set as stated |

The same table applies to double bond stereo. Step 4 confirms each row
against RDKit.

Small operations built on the same edit machinery: delete a
substructure, replace a substructure, and replace a core and return the
side chains. The last one needs attachment points (D11) and is not in
this plan.

`mm-standardise` keeps its own rule tables in this plan. To rewrite them
as transforms is later work, after the transform has the same results on
the standardise tests.

## Synthesis routes

A route search needs one abstraction: for a molecule, the ways to make
it in one step. Two sources give those steps, and the search does not
know which one it uses.

```rust
/// A source of the reactions that make a molecule in one step.
pub trait StepSource {
    fn steps(&self, product: &Molecule) -> Vec<Reaction>;
}
```

- `ReactionLibrary` implements it: the known reactions with that
  product, found through the product index.
- `TransformSet` implements it: each transform that is written in the
  retrosynthetic direction (product on the left), run on the molecule.
  The outcome is reversed, so the step is a forward reaction.
  `Transform::reversed` makes such a transform from a forward one when
  the reactant side states enough to build molecules.

```rust
/// The molecules that a route can start from, by canonical SMILES.
pub struct Stock { .. }

/// A tree: a molecule is in the stock, or a reaction makes it and each
/// reactant of that reaction has its own route.
pub enum Route {
    InStock(Molecule),
    Made { product: Molecule, by: Reaction, from: Vec<Route> },
}

pub struct RouteOptions { pub max_depth: usize, pub max_routes: usize }

pub fn routes(target: &Molecule, source: &impl StepSource, stock: &Stock, options: RouteOptions)
    -> impl Iterator<Item = Route>;
```

The search space is an AND-OR graph. A molecule is solved if it is in
the stock or if one of its steps is solved (OR). A step is solved if
every reactant is solved (AND). Agents do not need a route.

The first algorithm is a depth-first search with iterative deepening, so
the routes with the fewest steps come first. A table from canonical
SMILES to the result for that molecule at that depth prevents repeated
work, and a molecule that is already on the current path is not expanded
again. This is enough for a library of known reactions and for a small
transform set.

Later, not in this plan: a cost for each step and a best-first search, a
policy that orders the transforms, and a filter that rejects a step that
`mm-react` finds not feasible.

## Steps

Each step is one or more commits and ends with tests that pass.

1. **`mm-rxn` and `Reaction`.** `MapNumber`, `Species`, `Role`,
   `Reaction`, the checks of D6, `correspondence`, `centre`, `reversed`.
2. **Reaction SMILES.** `smiles::parse_reaction` and
   `smiles::write_with_classes` in `mm-parse`. `Reaction::try_from`,
   `to_smiles`, `to_canonical_smiles`, `key`. A test compares read and
   write with RDKit, with the pattern of `reaction_smarts_rdkit.rs`.
3. **Search.** `ReactionQuery`, `ReactionTarget`, `ReactionMatch`,
   `ReactionLibrary`. A test compares `has_match` with RDKit
   (`HasReactionSubstructMatch`) and lists the differences that D7
   causes.
4. **Transforms.** `Transform::new` and `run`, with hydrogens (D10) and
   stereo. A test compares the products with `RunReactants` of RDKit for
   a set of named reactions (amide coupling, SN2 with inversion, ester
   hydrolysis, Suzuki coupling, a ring closure with a component group).
5. **Small operations.** Delete and replace a substructure.
6. **Routes.** `StepSource`, `TransformSet`, `Stock`, `Route`, `routes`.
   A test finds a known route of two steps in a library and with
   transforms.
7. **Surfaces.** A CLI subcommand `mm rxn` (`match`, `run`, `route`),
   the wasm exports, a tab in the demo page, the crate map and an
   example in `README.md`.

## Open questions

- D10 is a choice between two rules. Step 4 settles it with data.
- The order of `Outcomes` and of `routes` must be deterministic. The
  order of the matcher gives that for one transform. State the order in
  the docs when it is known.
- RDKit ignores agents in a reaction SMARTS for a transform. This plan
  does the same in `Transform`, and uses agent templates only in search.
- A large `ReactionLibrary` needs a screen before the exhaustive search.
  Measure on a real set (for example the USPTO reactions) before a
  design is chosen.
