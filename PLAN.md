# Plan: molecules in three dimensions

Where the work on 3D structure is going, and why it is shaped as it is.
Update the "Where we are" list as steps land.

## The approach

A `Molecule` stays a graph with no coordinates. Everything about where
atoms are lives in other crates, laid over a molecule by `AtomId`, the way
a `Layout` and a `Locants` are.

| Crate | Holds | Depends on |
|---|---|---|
| `mm-space` | Geometry over a molecule: points, conformers, measurement, rigid motion, stereo from coordinates; later neighbour search, clashes, superposition | `mm-core` |
| `mm-parse` | CCD ideal and model coordinates; later mmCIF `_atom_site` | adds `mm-space` |
| `mm-structure` | What an experimental file is beyond one conformer: chains, residues, models, occupancy, B-factors | core, space, parse |
| `mm-sim` | Force field assignment, energy and forces, integrators, the field of point charges | core, space, algo |
| `mm-qm` (later, a demonstration) | Hartree–Fock on nuclei and an electron count | core, space |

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

For `mm-structure` (step 3):

- `_atom_site` has no bonds. The reader takes a source of components (a
  CCD, or the residues `mm-bio` builds) and `_struct_conn`. Bonds guessed
  from distances are a separate entry point, named as a guess.
- Components carry stereo (read from their ideal coordinates), `append`
  keeps it, and the conformer check then says where the file's
  coordinates disagree: a wrong hand in the model is found, not absorbed.
- Alternate locations are chosen when reading (highest occupancy, or one
  named), so two copies of an atom never share a graph.
- Only observed atoms are in the molecule. Hydrogen counts come from the
  component where all heavy neighbours are there and are `None` if not.
  `Structure::missing()` lists the gaps.
- Residue-scoped atom names are a `Locants` with a label of residue and
  name.

For `mm-sim` (step 4): `ForceField::assign(AllAtom) ->
Result<Parameterised, Unparameterised { atoms }>`, so a missing parameter
is found before the first step; a `Potential` trait for energy and
forces; velocity Verlet. `field_at(conformer, &AtomMap<Charge>, point)`
uses the partial charges of `mm-algo`.

Drawing in 3D: `Positions` gives a flat buffer for WebAssembly; the scene
is built in JavaScript or `mm-draw`. 3D to 2D already has a way in:
`Layout::new(mol, |a| project(..))`.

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
3. [ ] `mm-structure` and the mmCIF reader.
4. [ ] Hydrogen placement, `AllAtom`, `mm-sim`.
5. [ ] Field of charges, 3D drawing, `mm-qm`.

One commit a step.
