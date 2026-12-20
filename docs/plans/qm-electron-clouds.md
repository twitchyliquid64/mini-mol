# Done plan: electron clouds (`mm-qm`)

## Goal

Calculate the electron density and the orbitals of any simple molecule,
and display them as surfaces. `mm-qm` started as restricted
Hartree–Fock in STO-3G with s and p functions only, in one piece. The
plan makes its parts replaceable, adds d functions and higher, and adds
the values on a lattice. The display is the last part.

## Steps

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

## Step 7: surfaces in the demo page

The user agreed the plan on 2026-12-15, with the WebGL overlay (step d)
first. Steps a to e and g are done (`63ae7d3`, `f0bf0ac`, `e65abba`, and the
commit that adds the potential). Step f is not needed: on 2026-12-15 the
user looked at the orbitals and said that the overlay looks fine.

### Goal

A new tab of the demo page, "orbitals". The user gives a small
molecule as SMILES and selects a basis set. The page shows the
molecule as balls and sticks, with the surface of the electron density
or the two lobes of one orbital. The user can turn and zoom the view,
select any orbital from a list with its energy, and change the level of
the surface.

### Facts that shape the plan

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

### Steps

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

### Decisions of the draft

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

### Acceptance

- Native tests of steps a and b pass.
- In a browser: water, ethene and benzene in STO-3G, and water in
  6-31G*, show the density and every orbital. The HOMO of ethene is a π
  orbital with one lobe above and one below the plane of the molecule.
- The plan records, for each of those molecules, the time of the SCF,
  of the lattice, of the mesh and of the transfer, and the change in
  the size of the module.

### Open questions

- The value of `MAX_FUNCTIONS`. It is 100. The SCF time increases as
  N⁴, so 100 functions take about 30 s (from benzene in 6-31G, 66
  functions, 5.7 s). The page has a stop button, so 100 stays until
  someone finds the wait too long. The basis sets of step 8 have more
  primitives for each function: formaldehyde in cc-pVTZ, 88 functions,
  takes 33 s.

### Changes to the plan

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

### What was checked in step 7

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

## Step 8: spherical functions

The user asked for step 8 on 2026-12-15.

### Decisions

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

### What was checked in step 8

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

## Step 9: unrestricted Hartree–Fock

The user asked for step 9 on 2026-12-15.

### Decisions

- **The multiplicity selects the method.** `System::with_multiplicity`
  sets it. The default is the lowest for the number of electrons: a
  singlet for an even number and a doublet for an odd number. A singlet
  uses the restricted method, and every other multiplicity uses the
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

### What was checked in step 9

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

### Limits

- No ROHF and no broken-symmetry singlet. A singlet biradical gets the
  restricted method.
- The SCF can still find an excited state if no candidate start leads
  to the ground state.
- The allyl radical in STO-3G has ⟨S²⟩ 1.05 against 0.75 for a pure
  doublet. Spin contamination of this size is normal for UHF and is
  shown in the report.

## Decisions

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

## What was checked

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

## Known limits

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
