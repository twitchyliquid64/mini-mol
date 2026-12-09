# Extended stereo: allenes, atropisomers and coordination geometries

This note records what is known about adding three kinds of
stereochemistry that mini-mol cannot represent now. It is not a phase
plan yet. Write the plan when the work starts, and do CIP labels first
(see "Order of work").

## What mini-mol has now

`mm-core` stores two kinds of configuration (`crates/core/src/stereo.rs`):

- `Tetrahedral`: an atom with exactly four neighbours (atoms, an implicit
  hydrogen or a lone pair), stored sorted, with a `Winding`. It is on
  `AtomRef::stereo` and `Molecule::stereocentres`.
- `BondStereo`: the cis/trans `Geometry` of one neighbour at each end of
  a double bond. It is on `Bond::stereo`.

Both refer to atom ids and have one canonical form. The SMILES reader
reads `@TH1` and `@TH2` as `@` and `@@`, and does not interpret `@AL`,
`@SP`, `@TB` or `@OH` (`crates/parse/src/smiles.rs`). The SMARTS reader
rejects them.

## Why the work is large

The four-neighbour model and the two types are used in about 30 files in
10 crates. Each new kind of configuration needs work in each of these
places:

| Area | Files | Work for each new kind |
|---|---|---|
| Representation | `core/src/stereo.rs`, `core/src/molecule.rs` | A type with one canonical form. Validation in `MoleculeBuilder`. Copying in `MoleculeBuilder::append` and `Molecule::without_stereo`. |
| Possible stereo | `core/src/possible.rs` | Rules for when the element is a true stereo element, from the symmetry classes. |
| Canonical form | `core/src/canon.rs`, `core/src/view.rs`, `core/src/matching.rs` | The configuration as part of the canonical ranking and of molecule comparison. |
| SMILES | `parse/src/smiles.rs`, `parse/src/smiles/write.rs` | Read and write the notation. The writer must give a canonical string. |
| SMARTS and search | `parse/src/smarts.rs`, `query/src/query.rs`, `query/src/search.rs`, `query/src/from_molecule.rs` | Query primitives and the stereo test of a match. |
| Molfile | `parse/src/molfile/stereo.rs`, `parse/src/molfile/write.rs` | Perceive the configuration from 2D wedges or 3D coordinates. Write wedges. |
| 2D layout and drawing | `layout/src/wedges.rs`, `layout/src/quality.rs`, `layout/src/faults.rs`, `draw` | Choose the wedge bonds that show the configuration. Check that a layout agrees with it. |
| 3D | `space/src/stereo.rs`, `space/src/conformer.rs`, `space/src/hydrogens.rs` | Perceive the configuration from positions. `Conformer::new` refuses positions that disagree with it. |
| Structures and biology | `structure/src/read.rs`, `bio` | Compare with the components of the CCD. Most code here needs no change. |
| Labels | the CIP module (to be written) | The label of the new kind, such as Ra/Sa for axial chirality. |
| Surfaces | `mm/src/smiles.rs`, `wasm/src/report.rs` | Show the new kind. |

## Step 0: one extensible stereo type

Before the first new kind, replace the two separate stores with one
enum, for example:

```rust
pub enum Stereo {
    Tetrahedral(Tetrahedral),
    DoubleBond(BondStereo),
    // Added later, one at a time:
    // Allene(Allene),
    // Axial(Axial),
    // Coordination(Coordination),
}
```

This step adds no new chemistry. Each consumer must then handle the
enum explicitly, and the compiler lists each place to change when a
variant is added. Keep `stereocentres()` and `Bond::stereo()` as views,
so that callers that need only tetrahedral centres do not change. Do
this step alone, in its own commit, with no change of behaviour: the
full test suite and the snapshots must pass unchanged.

## Allenes (extended tetrahedral, `@AL1` and `@AL2`)

**Chemistry.** An allene `R1R2C=C=CR3R4` with R1 ≠ R2 and R3 ≠ R4 is
chiral. The four substituents are at the two ends, and the two planes are
perpendicular. The same applies to a cumulene with an odd number of
double bonds. A cumulene with an even number of double bonds has cis/trans
geometry, like a double bond.

**Representation.** OpenSMILES writes the configuration on the middle
atom, as in `NC(Br)=[C@AL1]=C(O)C`. The four neighbours are the atoms
bonded to the two end atoms, in the order of the string. Store it as a tetrahedral
configuration on the middle atom with four "remote" neighbours. Most of
the `Tetrahedral` code (sorting, winding, `winding_of`) can be reused.
A cumulene with an even number of double bonds can reuse `BondStereo`
across the whole cumulene.

**Possible stereo.** Each end atom must have two neighbours in different
symmetry classes (or one neighbour and one hydrogen).

**Perception.** In 3D, the winding of the four end substituents gives
the configuration, as for a tetrahedral centre. In 2D, by convention a
wedge on a bond at one end of the allene gives it.

**Effort.** Moderate. It is the smallest of the three kinds, and the
best kind to add first after step 0, because it tests the new enum with
little new chemistry.

## Atropisomers (axial chirality on a single bond)

**Chemistry.** Rotation about a single bond, usually between two aryl
rings, is hindered by large ortho substituents. The two rotamers are
mirror images and can be separated. Examples: BINOL, and drugs such as
sotorasib.

**Representation.** A configuration on a single bond: one reference
neighbour at each end and a direction of twist (the sign of the dihedral
angle). This is close to `BondStereo` on a single bond, but with a
dihedral of about ±90° and not 0° or 180°.

**Notation.** SMILES has no standard notation. CXSMILES has an extension
(`wU`/`wD` wedge marks on bonds), and RDKit reads atropisomers from
Molfile wedges. Input will therefore come mostly from Molfile wedges and
from 3D coordinates.

**Possible stereo.** This is a decision about the energy barrier, not
only about symmetry. A rule is needed for when rotation counts as
hindered: for example, a bond between two aromatic rings with at least
three ortho substituents, or a bond that a ring holds in place. RDKit's
rules are the reference to compare with. The rule must be in the
documentation, because users will disagree with some results.

**Effort.** Large. The representation is simple. The rule for "hindered"
and the 2D perception are the difficult parts.

## Coordination geometries (`@SP`, `@TB`, `@OH`)

**Chemistry.** Square-planar (4 neighbours, 3 configurations),
trigonal-bipyramidal (5 neighbours, 20 configurations) and octahedral
(6 neighbours, 30 configurations) centres. Examples: cisplatin and
transplatin (square-planar), and fac/mer and Δ/Λ isomers of octahedral
complexes.

**Representation.** A centre with 4 to 6 ordered neighbours and the
number of the permutation class in the OpenSMILES table. The canonical
form must map each class to one value for a sorted neighbour order. This
is a table of permutations, not a winding.

**Limits of the present model.** These centres are almost always metals.
`mm-standardise` disconnects metals, dative bonds are not represented,
and the elements stop at bismuth. Without better support for metal
complexes, this work has little use.

**Effort.** Large, with the least value now.

## Order of work

1. CIP labels for the present kinds (R/S, E/Z, and r/s for
   pseudo-asymmetric centres). The new kinds need CIP for their labels
   (Ra/Sa, P/M), so CIP comes first.
2. Step 0: the single `Stereo` enum, with no change of behaviour.
3. Allenes.
4. Atropisomers.
5. Coordination geometries, only if metal complexes become a goal.

## Test data to use

- The OpenSMILES specification examples for `@AL`, `@SP`, `@TB` and
  `@OH`.
- RDKit's handling of the same SMILES and Molfiles, as for the other
  RDKit comparisons in this repository (see "How RDKit reference data
  works here" in `PLAN.md`).
- For atropisomers: RDKit's atropisomer test files, and the CCD
  components that have axial chirality.
