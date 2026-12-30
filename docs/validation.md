# Validation against reference data

This note lists each comparison of mini-mol with an external reference:
RDKit, other programs, the CCD and PDB, and published tables. For each
comparison it gives the date, the commit, the test (if there is one),
the reference and the result.

The numbers are those of the date given. A committed test keeps each
comparison that has one, so the test is the current state. A one-off
check, with no test, was done by a program that is not committed. Its
numbers are only here and in the plan of its time.

The finished plans have more detail and the reasons for each
difference:

- Substructure search and 3D: `git show 2761c9c:PLAN.md`, "What has
  been checked".
- The cheminformatics layer: `git show 87c87b7:PLAN.md`, "What was
  checked" of each phase.
- Reactivity perception (`mm-react`): `git show 9c85817:PLAN.md`, "What
  was checked" and "Reference data and fixes of the third review".

For the pattern of the RDKit tests (a script and a TSV in
`tests/data/`, and a `DIFFERENCES` list), see "How RDKit reference data
works here" in `docs/development.md`. The RDKit version is 2026.09.3
unless another version is given.

## Parsing and the CCD

- **SMARTS** (2026-12-06, `4748831`). `crates/parse/tests/smarts_rdkit.rs`.
  The match counts of 154 patterns in 72 molecules agree with RDKit,
  except at the bond between the rings of azulene (aromaticity model).
- **Stereo of the CCD** (2026-12-07, one-off, step 1 of `2761c9c`). The
  whole CCD (52,302 components) with stereo from the coordinates,
  against the canonical SMILES of the file (CACTVS and OpenEye). 97,807
  SMILES are the same molecule, stereo included. 305 state the opposite
  configuration somewhere; in 263 of these components the other SMILES
  of the file agrees with mini-mol. 4,399 differ only in what is stated.
  49 components are not read (elements that mini-mol does not have).
- **Canonical SMILES** (2026-12-07, `9b9ee2d`).
  `crates/parse/tests/canonical.rs`. 294 molecules, 2,920 random
  SMILES: each molecule gives one canonical string, and two molecules
  give the same string only if they are the same molecule.
  `possible_stereo` agrees with `FindPotentialStereo` except for two
  guanidines.
- **Canonical SMILES against the CCD** (2026-12-09, one-off, phase 1 of
  `87c87b7`). components.cif of 2026-12-07, 52,244 pairs of component
  and SMILES descriptor. 48,488 are the same molecule with equal
  canonical SMILES. 0 are the same molecule with different canonical
  SMILES. 19 are different molecules with equal canonical SMILES, all
  in the stated limit of the contract.
- **Molfile and SDF** (2026-12-07, `e9a4ffe`).
  `crates/parse/tests/molfile_rdkit.rs`. 588 records of 196 molecules,
  with no coordinates, in 2D and in 3D. Each gives the same molecule as
  its source SMILES, with the stereo that RDKit perceives, except 3
  differences. Every hydrogen count agrees.
- **RDKit reads Molfiles from mini-mol** (one-off, phase 3 of
  `87c87b7`). 165 molecules: all 165 2D records give RDKit the source
  canonical SMILES. In 3D, 3 of 164 differ (cubane, and a C=N–H
  geometry in guanidine and arginine).
- **PubChem SDF** (one-off, phase 3 of `87c87b7`). CIDs 1 to 1,000 read
  with no error or warning. 993 give the same canonical SMILES as
  RDKit. 5 differ by a C=N–H geometry and 2 by phenylmercury.

## Aromaticity

- **Aromatic bonds against RDKit** (2026-12-14, one-off). The matches
  of `a:a` in `mm match` against `Bond.GetIsAromatic`, for the 726
  molecules of the descriptor tests. 375 molecules have an aromatic
  bond in one of the two programs. 11 differed, in 48 of 3,890 aromatic
  bonds, and each different bond was aromatic only in mini-mol: azulene
  (two forms), guaiazulene, porphine (two rows), heme b, borazine,
  arsole, riboflavin, piroxicam and meloxicam. In piroxicam and
  meloxicam, Hückel's rule counted the sulfone sulfur of the ring as an
  empty p orbital. This was an error. Since the same day, an atom that
  is not carbon and has a double bond only to atoms outside the ring
  system interrupts the loop, and 9 molecules differ. The correction
  removed the entries for the two molecules from the `DIFFERENCES` of
  four tests: the descriptors (16 molecules to 14), `functional_groups`
  (150 differences to 146), the carbons (6 molecules to 4) and the
  alkenes.

## Descriptors and standardisation

- **Descriptors** (2026-12-07, `2235d7d` and `3399aa5`).
  `crates/descriptors/tests/rdkit.rs`. 34 columns for 726 molecules.
  All agree within tolerance except 16 molecules: aromaticity (11),
  the RDKit reader (perchlorate, a nitro group), and octahedral or
  other stereo (SF6, PF6⁻, hypophosphorous acid).
- **Standardisation** (2026-12-07, `d32422f`).
  `crates/standardise/tests/rdkit.rs`. 6,374 results of 13 operations
  on 804 molecules. 42 differences: atom order (17), the RDKit reader
  (3), aromaticity (9), ties in the tautomer score (12) and one
  carbanion.
- **Tautomers** (2026-12-07, `4094582`).
  `crates/standardise/tests/tautomers.rs`. 287 of 293 tautomer sets
  are equal to those of RDKit. The other 6 contain the set of RDKit and
  more tautomers.

## 2D layout

- **Layout benchmark** (2026-11-16, `eaa02f3`).
  `crates/layout/tests/benchmark.rs`. 110 molecules against a baseline
  of `Quality` faults (`tests/data/baseline.tsv`). At the time, 99 had
  no fault. This is a check against itself, not against an external
  reference.

## 3D, simulation and quantum mechanics

- **Clashes** (one-off, step 2 of `2761c9c`). The 50 shapes of the
  amino acid and nucleotide fixtures. At 0.4 Å, 13 pairs, all between
  0.41 and 0.57 Å. None at 0.6 Å.
- **Structures from the PDB** (one-off, step 3 of `2761c9c`). 18
  entries, up to 294,856 atoms (4YBB, 0.45 s to make the structure).
  Crambin gives C202H317N55O64S6. Stereo departures in 2 entries only
  (4HHB, 5XNL).
- **UFF** (2026-12-05, `e880081`). `crates/sim/tests/data/`. 25 small
  molecules against RDKit: the energy within 1 part in 10⁶ and each
  force within 1 part in 10⁵ for 24. Acetamide differs by its amide
  bond order.
- **Hydrogen positions** (one-off, step 4 of `2761c9c`). On 12 CCD
  components, each hydrogen whose position its neighbours fix is within
  0.2 Å of the CCD position. Crambin after 300 steps of minimisation
  stays within 0.5 Å RMSD of the crystal.
- **Hartree–Fock** (2026-12-05, `2771a35`). `crates/qm/tests/reference.rs`.
  23 molecules, ions and atoms (H to Ar) against PySCF 2.15.0: the
  energy within 10⁻⁷ hartree, orbital energies and Mulliken charges
  within 10⁻⁵, the dipole within 10⁻⁴ D. Benzene gives −227.8912
  hartree.
- **Hartree–Fock in 6-31G and 6-31G\*** (2026-12-14, `a6e510d`).
  `crates/qm/tests/reference.rs`. The same 23 molecules against PySCF
  2.15.0 with Cartesian d functions and the same basis set tables: the
  same limits as STO-3G, and the electron density at one point within
  10⁻⁶ electrons per cubic bohr. The 6-31G* test has 21 of the 23
  molecules. A cube file of the density of water agrees with PySCF at
  each point within 1 part in 10⁴.
- **Hartree–Fock in cc-pVDZ, cc-pVTZ and def2-TZVP** (2026-12-15,
  `befd0a0`). `crates/qm/tests/reference.rs`. Spherical functions,
  against PySCF 2.15.0 with `cart=False` and the same basis set tables:
  the same limits as STO-3G, with a residual of 10⁻⁸ so that the orbital
  energies agree within 10⁻⁵. The tests have all 23 molecules in
  cc-pVDZ, 21 in def2-TZVP and 17 in cc-pVTZ. The others are left out for
  the time only.
- **MP2** (2026-12-15). `crates/qm/tests/mp2.rs`, against PySCF 2.15.0
  `mp.MP2` with all electrons and with the frozen core: the correlation
  energy and its same-spin and opposite-spin parts within 10⁻⁷ hartree,
  for 23 closed-shell and 11 open-shell molecules in STO-3G, 6-31G* and
  cc-pVDZ.
- **CCSD and CCSD(T)** (2026-12-30). `crates/qm/tests/ccsd.rs`, against
  PySCF 2.15.0 `cc.CCSD` and `ccsd_t` with all electrons and with the
  frozen core: the MP2 and CCSD correlation energies and the energy of
  the triples correction within 10⁻⁷ hartree. A singlet uses `cc.RCCSD`
  and the closed-shell form of the equations. Every other multiplicity
  uses `cc.UCCSD` and the spin-orbital form. The tests have all 23
  closed-shell and 11 open-shell molecules in STO-3G. In 6-31G* and
  cc-pVDZ they have the singlets with at most 70 basis functions and the
  other molecules with at most 24: 30 molecules in 6-31G* and 26 in
  cc-pVDZ. The others are left out for the time only. For benzene in
  cc-pVDZ with the frozen core (114 basis functions, not in the tests),
  the three energies agree with PySCF within 2 × 10⁻⁷ hartree with the
  default limits of the SCF.
- **Unrestricted Hartree–Fock** (2026-12-15, `b315980`).
  `crates/qm/tests/unrestricted.rs`, against PySCF 2.15.0 `UHF` with the
  lower energy of its `1e` and `minao` starts: 11 open-shell molecules
  (doublets, the N quartet, and the CH₂ and O₂ triplets) in STO-3G,
  6-31G* and cc-pVDZ. The energy, ⟨S²⟩, the orbital energies
  of each spin, the Mulliken charges and spin populations, the dipole,
  and the density and spin density at points agree.
- **Hartree–Fock gradients** (2026-12-19). `crates/qm/tests/gradient.rs`,
  against PySCF 2.15.0 `nuc_grad_method` for RHF and UHF: the derivative
  of the energy with respect to the position of each atom, for 23
  closed-shell and 11 open-shell molecules in STO-3G, 6-31G* and
  cc-pVDZ. The limit is 10⁻⁶ hartree/bohr, and the largest difference
  is 5 × 10⁻⁹. The gradient also agrees with finite differences of the
  energy within 2 × 10⁻⁷ hartree/bohr for water, NH₂ and a stretched H₂
  on the broken-symmetry solution.
- **Hartree–Fock minima** (2026-12-21). `crates/qm/tests/minimum.rs`,
  against the minima that geomeTRIC 1.1.1 finds with the energy and the
  gradient of PySCF 2.15.0, from the same start positions: 19
  closed-shell molecules (RHF) and 9 open-shell molecules (UHF) in STO-3G
  and 6-31G*. The crate minimises with FIRE and the analytic forces to
  1.7 × 10⁻³ kcal/mol/Å. The limits are 10⁻⁷ hartree for the energy at
  the minimum and 10⁻³ Å for each distance between two atoms. The
  largest differences are 3 × 10⁻⁸ hartree and 1.5 × 10⁻⁴ Å. In 6-31G*,
  where PySCF reads the basis set table of the crate, the largest
  difference of the energy is 3 × 10⁻¹⁰ hartree.
  The same test compares the 19 closed-shell molecules in STO-3G with
  PyQInt 1.6.0, a program with its own integrals, SCF procedure,
  gradient and minimiser. The largest differences are 5 × 10⁻⁸ hartree
  for the energy at the start and at the minimum, 2 × 10⁻⁸ hartree/bohr
  for the gradient at the start, and 1.0 × 10⁻⁴ Å for a distance at the
  minimum. No published table of minima was added: a search did not
  find one that could be read and checked.

## Stereo labels and isomers (`mm-algo`)

- **CIP labels** (2026-12-09, `790cee1`). `crates/algo/tests/cip_rdkit.rs`.
  257 molecules against the CIP labeler of RDKit, 3 differences. On
  the CIP validation suite, 294 of 300 compounds agree. The other 6 are
  the cumulene cases that RDKit also overrides.
- **`relation` and `is_meso`** (2026-12-13, `7a83f1f`).
  `crates/algo/tests/isomers_rdkit.rs`. 32 families of stereoisomers
  that RDKit enumerates, 545 pairs and 144 meso cases, no difference.

## Functional groups and oxidation states (`mm-algo`)

- **`functional_groups`** (2026-12-13, `d55a29b`).
  `crates/algo/tests/groups_rdkit.rs`. 22 `fr_*` counters of RDKit, 825
  molecules, 18,150 counts, 150 differences. 75 come from RDKit SMARTS
  that use aliphatic atoms. The comparison found two bugs, now fixed.
- **`oxidation_states`** (2026-12-13, `3740494`).
  `crates/algo/tests/oxidation_rdkit.rs`. `CalcOxidationNumbers`, 915
  molecules, 11,115 atoms, 34 differences: 24 from a different Kekulé
  form and 10 from hydrogens written as atoms.

## Reactivity perception (`mm-react`)

All on 2026-12-13 and 2026-12-14. The tests are in `crates/react/tests/`.

- **`reactive_sites` does not change** (`8b8a96c`, one-off). The old
  and new scoring of leaving groups give the same output on 434
  molecules.
- **Acidity** (`d009249`). `acidity.rs`. 59 test compounds: the
  strongest acid is on the expected atom, and each value is within 2.0
  units of the published value. The 13 groups that are also in
  `ionisable_sites` agree within 1 unit. Sources: Ripin and Evans (2024),
  Reich (with Bordwell), R. Williams.
- **A teaching chart of pKa values** (`97799c2`). 21 rows, within 1 unit
  except 4 (water, amide N–H, amine N–H, aldehyde α C–H).
- **Experimental pKa values from OPERA** (`d3337b9`). `pka_opera.rs`.
  Mansouri et al., *J. Cheminform.* 2019, **11**, 60 (CC0). 346
  molecules: 208 within 2 units (mean error 0.75), 138 in `DIFFERENCES`,
  mostly substituent effects. On 2026-12-14 the diazine, tetrazole and
  1,2,4-triazole classes removed 19 differences (119 remain). The values
  of tetrazole and 1,2,4-triazole come from the same data, so these rows
  agree by construction.
- **Carbons and bridgeheads** (`4737f61`). `carbons_rdkit.rs`. 866
  molecules, 8,203 carbons. The bridgeheads agree with
  `CalcNumBridgeheadAtoms` in every molecule. 6 differences from the
  aromaticity model.
- **Symmetry classes** (`43abccb`). `symmetry_rdkit.rs`.
  `CanonicalRankAtoms(breakTies=False)`, 794 molecules, 11,155 atoms, 5
  differences. The comparison found a bug, now fixed (`9f6ebb7`).
- **Alkenes, β carbons and dienes** (`792a7c0`). `alkenes_rdkit.rs`.
  839 molecules, 312 C=C bonds, 1,191 β carbons, 74 dienes. The β
  carbons agree with no difference.
- **s-cis and anti hydrogens from 3D conformers** (`d1c4999`).
  `dienes_conformers.rs`, `anti_hydrogen_conformers.rs`. RDKit ETKDGv3
  and MMFF94: 180 dienes and 331 β hydrogens. GFN2-xTB (tblite) checks
  11 borderline energies. The rule for rings of more than 9 atoms
  (`f9e9985`) comes from this check. 18 differences of `anti_hydrogen`
  remain (rings that cannot flip, norbornanes).
- **Substituents against Hammett constants** (`a200953`). `hammett.rs`.
  Hansch, Leo and Taft, *Chem. Rev.* 1991, **91**, 165. 43
  substituents. `RingEffect` follows σp+, except 36 pairs from three
  known causes.
- **Substituents against `reactive_sites`** (`fe04379`). `arene.rs`. 31
  monosubstituted benzenes. The effect and the direction agree for 25.
- **Hardness against Pearson** (`20b182e`). `hsab.rs`. *J. Am. Chem.
  Soc.* 1963, **85**, 3533. 50 species: 31 agree, 13 have no reactive
  site, 6 differ.
- **Polarity of alkenes** (`964f39a`). `polarity.rs`. RHF/6-31G*
  frontier orbitals of 135 alkenes from PySCF 2.12.1, and 40 N and 25 E
  values of Mayr. Spearman ρ 0.92 against the mean of the HOMO and the
  LUMO, 0.72 against N, −0.63 against E. The limits of `Polarity` were
  set from this data (`c43914c`).
- **Mayr's N and E** (`5d1cdfb`, `3d84f08`). `mayr.rs`. 100 fitting
  rows and 63 validation rows, each with its paper. The refit lowered
  the mean error from 4.61 to 3.33 (fitting) and from 5.97 to 2.96
  (validation). The open errors are in the docs of the score
  (`07f21c8`). On 2026-12-14 three ynones were added to the validation
  rows (tentative values from glutathione kinetics, *Angew. Chem. Int.
  Ed.* 2019, **58**, 17704). The carbon of a C≡C then lost its
  correction of +0.5 to the cost. The validation error of the Michael
  acceptors fell from 8.55 to 6.22, and of all 66 validation rows from
  3.39 to 3.03. Later on 2026-12-14, rules for amines, pyridines and
  phosphorus lowered the error of the neutral lone pairs from 3.24 to
  1.04 (fitting, ρ 0.19 to 0.93) and from 2.49 to 1.40 (validation), and
  of all rows to 3.05 (fitting) and 2.86 (validation).
- **Ring closures from the literature** (`d3b291e`).
  `closures_literature.rs`, `closures_noise.rs`. 64 literature
  cyclisations: 54 that must be listed and 10 that must not. Many
  citations were written from memory; the atom indices are checked, the
  bibliography is not. 5 closures were missing because `reactive_sites`
  did not list their electrophile. The 3 alkyne closures among them are
  listed since 2026-12-14. A conjugated ester and an alkyl nitrile
  remain. Also on 2026-12-14, two rules for acyl carbons removed the
  closures onto amide carbons, and the closures of amides and arenes
  onto acids and alkyl esters. The closures of the four large molecules
  of `closures_noise.rs` fell from 15, 27, 38 and 28 to 6, 0, 0 and 28.
  The 64 literature cyclisations did not change.
- **Review of the output on 726 molecules** (`160110d`).
  `perception_snapshots.rs` keeps the reviewed output of
  `leaving_groups`, `acidity` and `reagent` for 80 molecules
  (`tests/data/perception.txt`). The review fixed five bugs
  (`c3bb9a3`, `de9b7b5`, `d8f402e`, `d9aa19e`, `284bbfd`).
- **Sulfonamide pKa** (2026-12-14). The value of the sulfonamide class,
  9.95 for benzenesulfonamide, was checked against primary source.
- **Reagents** (`7dfd76f`). `reagent.rs`. Each of the 48 rows of the
  table is found from its SMILES, and each anion also with Na+, Li+ or
  K+. On 2026-12-14 six rows were added (three Grignard reagents,
  Dess–Martin periodinane, SOCl2, PBr3), so the table has 54 rows.

## Fingerprints and similarity

- **Similarity measures** (2026-12-14).
  `crates/similarity/tests/similarity_rdkit.rs`. 200 random pairs of bit
  vectors of sizes 64, 1024 and 2048, with empty and full vectors, and
  200 pairs of count vectors, sparse and folded. Tanimoto, Dice and
  Tversky (with random weights) agree with RDKit within 1e-12 for every
  pair. The bit vectors are read from the FPS hex text of RDKit and
  written back to the same text.
- **Morgan fingerprints** (2026-12-14).
  `crates/fingerprint/tests/morgan_rdkit.rs`, 726 molecules: the sparse
  counts of radius 0 to 3, the ECFP4 bits of sizes 2048 and 1024, the
  bits with count simulation, the sparse counts with chirality, and the
  bit information of 20 molecules. 707 molecules agree in every column.
  The 19 others: 9 for the aromaticity model, 2 that RDKit's
  sanitisation rewrites (perchlorate, pentavalent nitro), and 8 where
  the legacy stereo perception of RDKit gives a wrong R or S label to a
  centre. `properties.rs`: 10 orders of the atoms of each of 104
  molecules, and the molecules with hydrogen atoms, give the same
  counts.
- **ECFP4 on PubChem** (2026-12-14, one-off). The first 10,000
  compounds of `Compound_000000001_000500000.sdf.gz`. 4 are not read by
  mm-parse (lanthanides, technetium). 9,836 of the other 9,996 have
  every bit equal to RDKit. 101 differ because RDKit keeps a hydrogen
  atom that defines the stereo of an imine, and 59 because of the
  aromaticity model (51 with more aromatic bonds in mini-mol, 8 with
  more in RDKit). The first run found 23 more, where mm-parse gave
  implicit hydrogens to a metal atom (Hg, Cd, Pb²⁺, Sn²⁺). The fix in
  `mm-core` removed them. After the fix, the implicit hydrogen counts of
  all 401,828 atoms agree with RDKit.
- **Feature Morgan fingerprints** (2026-12-14). `morgan_rdkit.rs`: the
  feature invariant of each atom and the FCFP4 sparse counts of the 726
  molecules. They agree with RDKit for every molecule that is not in
  `DIFFERENCES` for the Morgan columns. The invariants differ for the 5
  molecules where RDKit does not make some atoms aromatic, and for
  pentavalent nitro.
- **Atom pairs and topological torsions** (2026-12-14).
  `crates/fingerprint/tests/pairs_rdkit.rs`, 726 molecules: the atom
  codes, and the sparse counts, folded counts and bits of both kinds.
  722 agree. The others are perchlorate and pentavalent nitro (RDKit's
  sanitisation) and borazine and arsole (aromaticity). With chirality,
  14 of the 199 molecules with stereo differ because of the legacy
  stereo labels of RDKit.
- **MACCS keys** (2026-12-14). `crates/fingerprint/tests/maccs_rdkit.rs`:
  the 167 keys of the 726 molecules against `MACCSkeys.GenMACCSKeys`.
  715 agree. Each of the 11 others is listed by key, with the
  aromaticity or sanitisation difference that causes it.
- **RDKit path fingerprint** (2026-12-14).
  `crates/fingerprint/tests/paths_rdkit.rs`, 726 molecules: the sparse
  counts with 1 bit for each feature, and the bits of size 2048 (FPS
  hex) with the defaults, with linear paths and with no bond order. 715
  agree. The others are the molecules with a different aromaticity or
  sanitisation. The unit test in `crates/fingerprint/src/random.rs`
  compares the random source of the extra bits with RDKit for 1,000
  seeds. All agree.
- **Bulk similarity, Butina and MaxMin** (2026-12-14).
  `crates/similarity/tests/bulk_rdkit.rs`, on the ECFP4 fingerprints of
  300 molecules from RDKit. The best 10 for 20 queries, the Butina
  clusters at 3 thresholds with and without reordering, and 2 MaxMin
  selections of 30 are equal to RDKit's.
- **`mm fingerprint --hex`** (2026-12-14). A unit test in
  `crates/mm/src/fingerprint.rs`: `mm fingerprint "CCO" morgan --hex`
  prints the text of `DataStructs.BitVectToFPSText` for the defaults of
  `GetMorganGenerator`.
## Reactions (`mm-rxn`)

- **Transforms** (2026-12-14). `crates/rxn/tests/transform_rdkit.rs`:
  the products of `Transform::run` against `RunReactants` for 79 cases
  of reaction SMARTS and reactants. 73 agree. The 6 others are listed
  with their reasons: the hydrogen count of an atom whose charge
  changes, the sanitisation of a nitro group, and four cases of stereo
  where RDKit puts an implicit hydrogen last or removes a geometry.
  `docs/reactions.md` has the details.

## Reaction prediction (`mm-predict`)

- **Hand cases** (2026-12-16). `crates/predict/tests/cases.rs`: the
  first prediction of 33 textbook flasks has the expected rule and
  product.
- **USPTO** (2026-12-16). `crates/predict/tests/uspto.rs`: 607
  reactions from the patent grants of Lowe (1976 to 2016, CC0), at most
  30 for each forward rule, selected by
  `crates/predict/tests/data/uspto_sample.py`. The recorded reagents meet
  the requirements of the rule in 468 rows. With the usual reagents of
  the rule added where they do not, the first prediction has the
  recorded product in 565 rows (93.1%), and one of the first three in
  607 (100%). 4 of the 565 are ties that the order of equal scores
  decides. The 42 other rows are listed with their reasons. The
  "Validation" section of `docs/plans/reaction-prediction.md` has the
  details.

## Inorganic reactions (`mm-predict`, `mm-react`)

- **Data** (2026-12-19). The standard reduction potentials of
  `crates/react/src/data/potentials.rs` are from Bratsch, J. Phys. Chem.
  Ref. Data 1989, 18, 1, Table 1. The solubility products of
  `crates/react/src/data/solubility.rs` are from OpenStax, *Chemistry
  2e*, Appendix J. Each row names its source. No row is from RDKit or
  another program.
- **Consistency of the data.** `crates/react/tests/redox.rs`: the order
  of the potentials is the activity series of school chemistry (K, Ca,
  Na, Mg, Al, Zn, Fe, Sn, Pb, H, Cu, Ag, Au). The unit tests of
  `crates/react/src/solubility.rs`: with the limit of 0.02 mol/L, each
  of the 41 salts of the table is on the side that the solubility
  guidelines of OpenStax, Table 4.1, give it.
- **Hand cases** (2026-12-19). `crates/predict/tests/inorganic.rs`: 73
  flasks of `tests/data/inorganic.tsv`. The first prediction of 40 has
  the expected rule, coefficients, products and states. 33 have no
  prediction, as expected.
- **USPTO** (2026-12-19). The counts of `crates/predict/tests/uspto.rs`
  are the same before and after the inorganic rules: 607 rows,
  recognised 315, top-1 568, top-3 607.

## The course of a flask (`mm-predict`)

- **Hand cases** (2026-12-19, measured at commit `1d39be4`; the next
  commit adds only the surfaces). `crates/predict/tests/course.rs`: the 9
  flasks of `tests/data/course.tsv` end with the expected contents (each
  amount within 10⁻⁶ mol), the expected number of rounds, and
  `complete`. Each element is conserved in the 8 flasks whose rounds use
  only balanced equations. The flask of zinc, copper(II) sulfate and
  2 mol of silver nitrate takes 2 rounds: round 1 gives the shares 0.857
  (silver) and 0.143 (copper), and in round 2 the copper reduces the
  silver ions that remain. The acetic acid, hydroxide and bromoethane
  flask gives ethyl acetate in round 2, from a template rule, so it does
  not conserve each element.
- **Hand cases of `predict`** (2026-12-19). `tests/data/inorganic.tsv` has
  115 flasks: the first prediction of 72 has the expected rule,
  coefficients, products and states, and 43 have no prediction, as
  expected. `crates/predict/tests/competition.rs` checks the
  competitions, the order of the rule families (C4) and the driving
  force (C6).
- **USPTO** (2026-12-19). The counts of `crates/predict/tests/uspto.rs`
  are the same after each step of the plan: 607 rows, recognised 315,
  top-1 568, top-3 607.

## Rates, ratios and equilibria (`mm-predict`)

- **Measured product ratios** (2026-12-20).
  `crates/predict/tests/selectivity.rs`: 29 ratios of
  `tests/data/selectivity.tsv` (isomers of nitrations, radical
  halogenations, relative rates of SN2 substrates and leaving groups, one
  E2 elimination). The log₁₀ of each predicted ratio is within 0.5 of the
  measured value. The terms of the aromatic substitution, the SN2
  substitution and the radical halogenation were fitted to these rows, so
  the test shows that the model can state the values, not that it predicts
  them. The neomenthyl chloride row was not used in a fit. The measured
  values were written from memory of the textbooks and were not checked
  against the papers.
- **Relative rates of nucleophiles** (2026-12-20).
  `crates/predict/tests/nucleophiles.rs`: the Swain–Scott n of 11
  nucleophiles against the score of the substitution of a methyl group,
  relative to the bromide ion. 6 rows are within 1.5 log units. 5 rows are
  not, and `DIFFERENCES` lists them with a reason: phenoxide, hydroxide,
  aniline, thiocyanate and hydrosulfide. The nucleophile term has a range
  about 3 times larger than the measured range in water. No value was
  fitted to this table.
- **Chirality** (2026-12-20). `crates/predict/tests/stereo.rs`: an SN2
  substitution inverts its carbon, a substitution through a carbocation
  removes the chirality, menthyl chloride gives only 2-menthene, and
  neomenthyl chloride gives 3-menthene first.
- **Equilibria** (2026-12-20). `crates/predict/tests/course.rs`: the
  course of acetic acid and ethanol with K = 4 ends at the closed-form
  amounts for 1:1 (2/3 mol) and 1:3 (0.903 mol), and the hydrolysis of the
  ester with 10 mol of water ends at 0.754 mol of the acid.
- **School cases** (2026-12-20). `tests/data/school.tsv` has 82 flasks, 11
  of them for the rules and changes of this date (SN1, the reactions of a
  Grignard reagent with an ester and an acid, pyrrole and thiophene with
  bromine, halide exchange, a tosylate).
- **USPTO** (2026-12-20). `crates/predict/tests/uspto.rs`: 607 rows,
  recognised 315, top-1 573 (was 568), top-3 606 (was 607). The row that
  left the first three is US03944672:3548. The rules select the rows of
  this sample, so the counts do not measure the coverage of the rules.
- **USPTO, reactions that no rule selects** (2026-12-20).
  `tests/data/uspto_unselected.tsv`: the first 1000 reactions of the
  shuffled source file that have one product and one to three mapped
  reactants (`uspto_sample.py --unselected`). `mm-parse` reads each
  molecule of the 1000 rows. The forward template of a rule gives the
  recorded product in 328 rows (33%). With only the recorded reagents, a
  prediction has the recorded product in 205 rows, and the first
  prediction has it in 194 rows (19%). If the flask also gets the usual
  reagents of a rule that covers the row, the first prediction has the
  product in 311 rows (95% of the 328) and one of the first three in 326.
  The amide coupling (54 rows), the N-acylation (42) and the ester
  hydrolysis (35) cover the most rows. The source file is in `.scratch/`,
  which git ignores.

## Precision of the first prediction (`mm-predict`)

The plan "Precision-first reaction prediction"
(`docs/plans/precision-first-prediction.md`) measures how often the
first prediction is right. A claim is a flask with a prediction. The precision is the number of right claims divided by the
number of claims.

- **Baseline** (2026-12-20). `crates/predict/tests/uspto.rs`, test
  `the_precision_of_the_first_prediction_does_not_change`, on the 1000
  rows of `tests/data/uspto_unselected.tsv`. The flask has the mapped
  molecules and the recorded reagents, no conditions, and the default
  options. No prediction: 620 rows. Right: 192. Wrong: 188. Precision
  0.505. Of the 188 wrong claims, 72 are proton transfers, 25 are ester
  hydrolyses, 16 are imine formations and 11 are amine alkylations. The
  test pins the counts for each rule in `PRECISION_BY_RULE`.
- **Held-out sample** (2026-12-20). `tests/data/uspto_heldout.tsv`:
  4000 reactions of the source file with the seed 20261220
  (`uspto_sample.py --unselected --seed 20261220 --count 4000`), with no
  identifier and no row (molecules, reagents, product) of
  `uspto_unselected.tsv` or `uspto.tsv`. `mm-parse` reads 3998 rows. Test
  `the_precision_on_the_held_out_sample_does_not_change`: no prediction
  2486, right 793, wrong 719, precision 0.524. The rules are changed only
  from the wrong rows of `uspto_unselected.tsv`. The test uses only the
  counts of this file.
- **First step of a longer record** (2026-12-20). A wrong claim is a
  "first step" if a prediction of the flask with the main product of the
  first prediction added has the recorded product. The first step counts
  as a right claim. `uspto_unselected.tsv`: right 192, first step 14,
  wrong 174 (was 188), precision 0.542 (was 0.505). Held-out: right 793,
  first step 46, wrong 673 (was 719), precision 0.555 (was 0.524). Of the
  14 first steps, 4 are Boc deprotections, 3 ester hydrolyses and 2 proton
  transfers.
- **Equilibria are not products** (2026-12-20). The precision test uses
  `Predicted::first_product`, the first prediction that is not a proton
  transfer, a neutralisation or an acid and a carbonate
  (`EQUILIBRIUM_RULES`). An equilibrium is not a claim.
  `uspto_unselected.tsv`: no product 695 (was 620), right 192, first step
  12 (was 14), wrong 101 (was 174), precision 0.669 (was 0.542).
  Held-out: no product 2730 (was 2486), right 793, first step 44 (was
  46), wrong 431 (was 673), precision 0.660 (was 0.555). No right claim
  is lost. Two first steps were proton transfers.
- **Template audit, SN2 nucleophile** (2026-12-20). 6 of the 8 wrong
  SN2 claims of `uspto_unselected.tsv` alkylated the oxygen anion of a
  nitro group. The nucleophile of the SN2 template now excludes the
  oxygen anion of a nitro group, an N-oxide, a sulfonate, a sulfate, a
  phosphate and an amino acid zwitterion. A first version also excluded
  each oxygen anion on a sulfur, and two rows of `uspto.tsv` with a
  thiosulfonate written as `S(=O)(=S)[O-]` left the first rank, so the
  exclusion is now `[O-]S(=O)=O`. `uspto_unselected.tsv`: wrong 95 (was
  101), no product 701 (was 695). Held-out: wrong 415 (was 431), no
  product 2746 (was 2730). The right counts, `uspto.tsv` and the coverage
  do not change.
- **Template audit, ester hydrolysis** (2026-12-20). 4 wrong claims of
  `uspto_unselected.tsv` had an alkyllithium as the only strong
  nucleophile, and 1 had sodium hydride with sodium iodide. The rule now
  needs a hard strong nucleophile (`Need::HardNucleophile`), such as
  hydroxide. `uspto_unselected.tsv`: wrong 88 (was 95), no product 708
  (was 701). Held-out: wrong 403 (was 415), first step 43 (was 44), no
  product 2759 (was 2746). 5 wrong claims with an alkoxide remain: the
  reagent roles of `mm-react` do not separate an alkoxide from hydroxide.
- **Template audit, imine formation** (2026-12-20). 7 wrong claims of
  `uspto_unselected.tsv` formed the imine of a 1,2- or a 1,3-dicarbonyl
  (one as its enol). The records form an enaminone or a ring (pyrazole,
  triazolopyrimidine, quinoxaline, a Povarov product). The template now
  excludes such a carbonyl. `uspto_unselected.tsv`: wrong 82 (was 88),
  no product 714 (was 708), right 192. Held-out: wrong 386 (was 403),
  right 791 (was 793), no product 2778 (was 2759). 5 wrong claims remain
  in which the record is a reductive amination with no reducing agent:
  the imine is its first step.
- **Template audit, amine alkylation** (2026-12-20). In 5 wrong claims of
  `uspto_unselected.tsv` the alkylated nitrogen was on an aromatic carbon
  next to a ring nitrogen. In 4 of them it was an NH2 group
  (2-aminopyridine, 2-aminobenzothiazole). The template now excludes such
  an NH2 group. Excluding each such nitrogen also removed a right claim
  and a covered row, so the exclusion is limited to NH2.
  `uspto_unselected.tsv`: wrong 81 (was 82), right 192. Held-out: wrong
  376 (was 386), right 789 (was 791). Three of the rows now get the
  imine of the α-halo ketone: see the next entry.
- **Template audit, imine formation of an α-halo carbonyl**
  (2026-12-20). After the change to the amine alkylation, 3 wrong claims
  of `uspto_unselected.tsv` formed the imine of an α-halo ketone or
  aldehyde with a 2-aminoazine. The records close an imidazo-fused ring.
  The template now excludes the carbonyl of an α-halo ketone or
  aldehyde. `uspto_unselected.tsv`: wrong 78 (was 81). Held-out: wrong
  371 (was 376). No right claim is lost.
- **Template audit, rules not changed** (2026-12-20). The rules with 3 or
  more wrong claims at the baseline that keep their templates:
  - N-acylation (10 wrong): most records are the first step of a ring
    closure that no rule gives (an o-aminophenol to a benzoxazole, an
    α-chloroacetamide to a morpholinone or an imidazopyridine, an amic
    acid to an imide). The amide forms in these flasks, so a tighter
    template removes right chemistry.
  - Boc deprotection (4 wrong), alkene hydrogenation (3), O-acylation
    (2), SN2 substitution (2): each wrong row has its own cause, or the
    record has more than one step (a metathesis or a Heck reaction before
    a hydrogenation).
  - Ester hydrolysis (15 wrong): 5 rows have an alkoxide as the base of
    another reaction. The reagent roles of `mm-react` give hydroxide and
    an alkoxide the same roles, so the rule cannot need hydroxide. This
    needs a new reagent role.
  - Imine formation (10 wrong): 5 rows are reductive aminations that
    record no reducing agent.
- **The tradeoff of precision and claims** (2026-12-20). Test
  `the_tradeoff_of_precision_and_claims` (ignored; run it by name with
  `--ignored`). The precision of each rule comes from
  `uspto_unselected.tsv`, and the table measures each policy on
  `uspto_heldout.tsv`, so the rows that choose a policy do not measure it.
  A rule with fewer than 10 claims on `uspto_unselected.tsv` stays. A
  first step counts as a right claim. "Ambiguous below" is the smallest
  share of the first product that makes a claim. A rule that leaves the
  rules can lower the precision: its flasks then claim the next
  prediction, which is often wrong. The threshold 0.9 shows this.

  All rows of `uspto_heldout.tsv` (3998 read):

  | rules dropped | ambiguous below | claims | right | precision |
  |---|---|---|---|---|
  | none | none | 1203 | 832 | 0.692 |
  | none | 0.6 | 1118 | 794 | 0.710 |
  | none | 0.75 | 1111 | 789 | 0.710 |
  | none | 0.9 | 1095 | 779 | 0.711 |
  | below 0.6 (imine formation) | none | 1100 | 799 | 0.726 |
  | below 0.6 (imine formation) | 0.6 | 1051 | 777 | 0.739 |
  | below 0.6 (imine formation) | 0.75 | 1044 | 772 | 0.739 |
  | below 0.6 (imine formation) | 0.9 | 1028 | 762 | 0.741 |
  | below 0.7 (amine alkylation, ester hydrolysis, imine formation) | none | 817 | 601 | 0.736 |
  | below 0.7 (amine alkylation, ester hydrolysis, imine formation) | 0.6 | 783 | 587 | 0.750 |
  | below 0.7 (amine alkylation, ester hydrolysis, imine formation) | 0.75 | 775 | 581 | 0.750 |
  | below 0.7 (amine alkylation, ester hydrolysis, imine formation) | 0.9 | 761 | 571 | 0.750 |
  | below 0.8 (amine alkylation, ester hydrolysis, imine formation) | none | 817 | 601 | 0.736 |
  | below 0.8 (amine alkylation, ester hydrolysis, imine formation) | 0.6 | 783 | 587 | 0.750 |
  | below 0.8 (amine alkylation, ester hydrolysis, imine formation) | 0.75 | 775 | 581 | 0.750 |
  | below 0.8 (amine alkylation, ester hydrolysis, imine formation) | 0.9 | 761 | 571 | 0.750 |
  | below 0.9 (Boc deprotection, N-acylation, Williamson ether synthesis, amine alkylation, ester hydrolysis, imine formation, sulfonamide formation) | none | 476 | 315 | 0.662 |
  | below 0.9 (Boc deprotection, N-acylation, Williamson ether synthesis, amine alkylation, ester hydrolysis, imine formation, sulfonamide formation) | 0.6 | 455 | 309 | 0.679 |
  | below 0.9 (Boc deprotection, N-acylation, Williamson ether synthesis, amine alkylation, ester hydrolysis, imine formation, sulfonamide formation) | 0.75 | 450 | 305 | 0.678 |
  | below 0.9 (Boc deprotection, N-acylation, Williamson ether synthesis, amine alkylation, ester hydrolysis, imine formation, sulfonamide formation) | 0.9 | 438 | 299 | 0.683 |

  Straightforward syntheses: one or two molecules in the flask, and a
  product of at most 40 heavy atoms:

  | rules dropped | ambiguous below | claims | right | precision |
  |---|---|---|---|---|
  | none | none | 1053 | 784 | 0.745 |
  | none | 0.6 | 986 | 750 | 0.761 |
  | none | 0.75 | 981 | 746 | 0.760 |
  | none | 0.9 | 966 | 736 | 0.762 |
  | below 0.6 (imine formation) | none | 969 | 752 | 0.776 |
  | below 0.6 (imine formation) | 0.6 | 932 | 733 | 0.786 |
  | below 0.6 (imine formation) | 0.75 | 927 | 729 | 0.786 |
  | below 0.6 (imine formation) | 0.9 | 912 | 719 | 0.788 |
  | below 0.7 (amine alkylation, ester hydrolysis, imine formation) | none | 716 | 568 | 0.793 |
  | below 0.7 (amine alkylation, ester hydrolysis, imine formation) | 0.6 | 689 | 555 | 0.806 |
  | below 0.7 (amine alkylation, ester hydrolysis, imine formation) | 0.75 | 683 | 550 | 0.805 |
  | below 0.7 (amine alkylation, ester hydrolysis, imine formation) | 0.9 | 670 | 540 | 0.806 |
  | below 0.8 (amine alkylation, ester hydrolysis, imine formation) | none | 716 | 568 | 0.793 |
  | below 0.8 (amine alkylation, ester hydrolysis, imine formation) | 0.6 | 689 | 555 | 0.806 |
  | below 0.8 (amine alkylation, ester hydrolysis, imine formation) | 0.75 | 683 | 550 | 0.805 |
  | below 0.8 (amine alkylation, ester hydrolysis, imine formation) | 0.9 | 670 | 540 | 0.806 |
  | below 0.9 (Boc deprotection, N-acylation, Williamson ether synthesis, amine alkylation, ester hydrolysis, imine formation, sulfonamide formation) | none | 406 | 289 | 0.712 |
  | below 0.9 (Boc deprotection, N-acylation, Williamson ether synthesis, amine alkylation, ester hydrolysis, imine formation, sulfonamide formation) | 0.6 | 388 | 284 | 0.732 |
  | below 0.9 (Boc deprotection, N-acylation, Williamson ether synthesis, amine alkylation, ester hydrolysis, imine formation, sulfonamide formation) | 0.75 | 384 | 281 | 0.732 |
  | below 0.9 (Boc deprotection, N-acylation, Williamson ether synthesis, amine alkylation, ester hydrolysis, imine formation, sulfonamide formation) | 0.9 | 372 | 275 | 0.739 |
- **The claim policy** (2026-12-20). The user chose the policy that adds
  the most precision for the fewest right claims. An imine formation is an
  equilibrium (`EQUILIBRIUM_RULES`), so the model lists it but does not
  claim it. `Predicted::claim` is the first product if its share is at
  least `Share::AMBIGUOUS`, now 0.6. Otherwise the flask makes no claim.
  The precision tests count the claim.
  - `uspto_unselected.tsv`: none 750, right 183, first step 5, wrong 62
    (before: 718, 192, 12, 78). Precision 0.752 (before: 0.723).
  - `uspto_heldout.tsv`: none 2947, right 750, first step 27, wrong 274
    (before: 2795, 789, 43, 371). Precision 0.739 (before: 0.692).
  - `uspto.tsv`: recognised 315, top-1 573, top-3 606. No change.

## Coverage of the reactions that no rule selects (`mm-predict`)

Each change below is kept only if it increases the right claims (with the
first steps) on `uspto_heldout.tsv` and does not lower the precision of
that file. The rules are fixed by reading the rows of
`uspto_unselected.tsv` only. The counts are right (with first steps),
wrong and precision.

- **The rows with no claim** (2026-12-20). Test `the_rows_with_no_claim`
  and `tests/data/uspto_coverage.py`. Of the 750 rows of
  `uspto_unselected.tsv` with no claim, 13 have the product in a later
  prediction, 126 have a template that gives the product in a flask that
  does not meet the needs of the rule, and 611 have no template. The 611
  rows are in 334 groups of changed bonds. The largest: C–Cl broken and
  C–N formed (47: aromatic substitution of a halo-azine, N-alkylation of
  an azole or an amide), C–O broken and C–N formed (40: epoxide opening,
  ester aminolysis), C–O broken (35: ether cleavage, ester hydrolysis of
  two groups), C–Cl broken and C–O formed (21), C–N broken (17:
  deprotection). Of the 126 rows with unmet needs, 33 are amide couplings
  with no recognised coupling agent and 19 are hydrogenations that name a
  catalyst and not hydrogen.
- **A hydrogenation catalyst stands for hydrogen** (2026-12-20). Pd, Pt,
  Ni or Rh metal, PtO₂ and Pd(OH)₂ have the role of a hydrogenation
  reductant, except in a flask with a phosphine or dba: there a palladium
  atom is a complex for a cross-coupling.
  - `uspto_unselected.tsv`: 188, 62, 0.752 → 200, 65, 0.755.
  - `uspto_heldout.tsv`: 777, 274, 0.739 → 816, 283, 0.742.
  - Without the ligand check: 817, 291, 0.737 on the held-out file. The
    wrong rows of the first file were Heck reactions with Pd₂(dba)₃
    written as two palladium atoms.
- **More coupling agents** (2026-12-20). Three changes, each measured
  alone on the held-out file:
  - HATU and HBTU in their N-oxide form, T3P and chloroformates are
    coupling agents: 816, 283, 0.742 → 822, 284, 0.743.
  - A deoxyhalogenation reagent (thionyl chloride, and the new oxalyl
    chloride and PCl₅) meets the need of a coupling agent, because the
    acid chloride forms in the flask: → 842, 285, 0.747.
  - HOBt and HOAt are coupling agents, as additives of a carbodiimide
    that the record leaves out: → 852, 284, 0.750.
  - `uspto_unselected.tsv`: 200, 65, 0.755 → 210, 65, 0.764.
- **Borane is a strong hydride donor** (2026-12-20). The patents write
  BH₃·THF and BH₃·SMe₂ as `B` and a separate solvent. Borane had only the
  role of a Lewis acid.
  - `uspto_unselected.tsv`: 210, 65, 0.764 → 214, 66, 0.764.
  - `uspto_heldout.tsv`: 852, 284, 0.750 → 862, 285, 0.752.
  - `uspto.tsv`: top-1 573 → 572. One record writes sodium borohydride
    as `B` and `[Na]`, so the aldehyde reduction now comes before its
    reductive amination. The recognised rows go from 315 to 356 with the
    changes of this section.
- **Nucleophilic aromatic substitution** (2026-12-20). A new rule: an
  amine replaces F or Cl on an aromatic carbon that is ortho or para to a
  ring nitrogen like that of pyridine, at the 2 position of an azole, or
  ortho or para to a nitro or cyano group. The new rate model
  `AromaticNucleophile` has the nucleophile term and the ring activation
  (−6, and +2 for each activating group). Both values are assumptions:
  the order puts an SNAr after an acylation or an SN2 reaction of the
  same amine, and a pyrimidine before a pyridine.
  - First version (every amine): held-out 968, 320, 0.752.
  - Without the weak nucleophiles of the wrong rows of the first file (a
    diarylamine NH, an NH on the carbon next to a ring nitrogen,
    cyanamide):
  - `uspto_unselected.tsv`: 214, 66, 0.764 → 241, 71, 0.772.
  - `uspto_heldout.tsv`: 862, 285, 0.752 → 964, 315, 0.754.
  - `uspto.tsv`: no change (top-1 572, top-3 606).
- **SNAr by an alkoxide** (2026-12-20). A second SNAr rule: the anion of
  an alcohol or a phenol replaces F or Cl on the same activated carbons.
  It needs a moderate or strong base.
  - `uspto_unselected.tsv`: 241, 71, 0.772 → 247, 72, 0.774.
  - `uspto_heldout.tsv`: 964, 315, 0.754 → 989, 322, 0.754.
- **Williamson ether synthesis with any leaving group** (2026-12-20).
  The alkyl group can have Cl or a sulfonate as the leaving group, not
  only Br or I.
  - `uspto_unselected.tsv`: 247, 72, 0.774 → 254, 73, 0.777.
  - `uspto_heldout.tsv`: 989, 322, 0.754 → 1000, 323, 0.756.
- **Epoxide opening by an amine** (2026-12-20). A new rule: an amine
  attacks the CH₂ of a terminal epoxide and gives an amino alcohol.
  - `uspto_unselected.tsv`: 254, 73, 0.777 → 258, 74, 0.777.
  - `uspto_heldout.tsv`: 1000, 323, 0.756 → 1014, 323, 0.758.
- **Urea from an isocyanate** (2026-12-20). A new rule: an amine adds to
  the C=N of an isocyanate. The new wrong rows of the first file are
  records of more than one step: a ring closure after the urea forms, or
  the removal of a trimethylsilyl group in the work-up.
  - `uspto_unselected.tsv`: 258, 74, 0.777 → 267, 77, 0.776.
  - `uspto_heldout.tsv`: 1014, 323, 0.758 → 1039, 327, 0.761.
- **N-alkylation of a pyrrole** (2026-12-20). A new rule: a base takes
  the NH proton of a pyrrole, an indole or a carbazole, and the anion is
  the nucleophile of an SN2 reaction.
  - First version (any NH of a five-membered aromatic ring): held-out
    right 1039 → 1057, wrong 327 → 337, precision 0.761 → 0.758. A
    pyrazole, an imidazole or a triazole has two nitrogens that can
    react, and the rule cannot choose between them. A second rule for the
    other nitrogen did not give a competition. The rule now excludes a
    ring with a second heteroatom.
  - `uspto_unselected.tsv`: 267, 77, 0.776 → 269, 77, 0.777.
  - `uspto_heldout.tsv`: 1039, 327, 0.7606 → 1046, 328, 0.7613.
- **Only hydroxide hydrolyses an ester** (2026-12-20). Five of the 77
  wrong claims of the first file were an ester hydrolysis in a flask with
  an alkoxide (NaOMe, NaOEt) and no hydroxide: a Claisen condensation, a
  Michael addition or a ring synthesis with an amidine. An alkoxide
  exchanges the alkoxy group of an ester and does not hydrolyse it. The
  new reagent role `Hydroxide` comes from the structure: a reagent with
  a hydroxide ion, so LiOH·H₂O and Ba(OH)₂ also have it. The new
  `Need::Hydroxide` replaces `Need::HardNucleophile`, which only this
  rule used.
  - `uspto_unselected.tsv`: 269, 77, 0.777 → 268, 72, 0.788.
  - `uspto_heldout.tsv`: 1046, 328, 0.761 → 1046, 314, 0.769.
  - `uspto.tsv`: recognised 356 → 355 (a record with Cs₂CO₃ in
    methanol); top-1 and top-3 do not change.
- **Rejected fixes of wrong claims** (2026-12-20). Each was measured on
  its own and reverted:
  - SN1 only at a carbon that is not next to a C=O, C=N or C≡N: held-out
    right 1046 → 1045, wrong 314 → 314.
  - No amine alkylation of a diarylamine NH: held-out right −5, wrong −2.
  - tert-Butyl ester deprotection by a strong acid (a new rule like the
    Boc deprotection): held-out right 1072 → 1084, wrong 309 → 314,
    precision 0.776 → 0.775. The first file has no new wrong row that
    shows the cause.
  - Aminolysis of an activated ester (an NHS ester, an aryl ester, an
    aryl carbamate or carbonate): held-out right 1072 → 1085, wrong
    309 → 314. Without the esters of a carboxylic acid and a plain
    phenol: right 1085, wrong 313, precision 0.77625 → 0.77611. The
    wrong claims are as frequent as the right claims in the rest of the
    file, so the rule does not raise the precision.
  - Not tried: an amine hydrochloride written as one entry (`Cl.NO`)
    gives free HCl to the HX rules (2 wrong claims of the first file). A
    fix needs a model of the salt in the whole flask.
- **Carbonate is not an SN2 nucleophile** (2026-12-20). The anion
  pattern of the SN2 rule no longer takes the oxygen of carbonate or of
  hydrogen carbonate. A wrong claim of the first file made methyl
  3-(carbonatomethyl)benzoate from K₂CO₃ and a benzyl bromide.
  - `uspto_unselected.tsv`: 268, 72, 0.788 → 268, 71, 0.791.
  - `uspto_heldout.tsv`: 1046, 314, 0.769 → 1046, 312, 0.770.
- **Hydrogenolysis of a benzyl group** (2026-12-20). Three new rules
  that need hydrogenation (H₂ or a heterogeneous catalyst): the Cbz
  deprotection, the hydrogenolysis of a benzyl ester and of a benzyl
  ether. Their reference rate is −1, so that the reduction of a nitro
  group or of an alkene in the same molecule comes first. This value is
  an assumption, and it is not fitted.
  - With no reference rate: held-out 1065, 306, 0.777, and the sample
    top-1 572 → 569 (three nitro reductions with a benzyl ester or ether).
  - `uspto_unselected.tsv`: 268, 71, 0.791 → 274, 70, 0.797.
  - `uspto_heldout.tsv`: 1046, 312, 0.770 → 1072, 309, 0.776.
  - `uspto.tsv`: no change.

## Statistics for side reactions (`mm-predict`)

A rate for each rule, and the probability of a listed product, from the
counts of patent reactions. A row is informative if its flask lets the
recorded product compete with an outcome of another rule. The tests are
in `crates/predict/tests/fit.rs`.

- **Informative rows of the first file** (2026-12-25). Test
  `the_rule_pairs_of_the_informative_rows`, on `uspto_unselected.tsv`:
  1000 rows, 284 with the recorded product in a prediction, 22
  informative (0.022 of the rows). No row has the recorded product from
  two rules. No rule has 20 informative rows. The largest pair is the
  N-acylation before the O-acylation (5 rows). A sample with 600
  informative rows needs about 27000 rows, so the fit file has the
  largest size of the plan, 20000 rows.
- **The fit file** (2026-12-25). `tests/data/uspto_fit.tsv`: 20000
  reactions with the seed 20261225, with no identifier and no row of
  `uspto.tsv`, `uspto_unselected.tsv` or `uspto_heldout.tsv`. `mm-parse`
  reads 19984 rows. 5665 rows have the recorded product in a prediction,
  and 475 are informative. No row has it from two rules. 16 rules have 20
  or more informative rows: N-acylation 126, amide coupling 125,
  O-acylation 84, amine alkylation 79, nucleophilic aromatic substitution
  67, Steglich esterification 59, Boc deprotection 39, SN2 substitution
  33, reductive amination 32, E2 elimination 31, nucleophilic aromatic
  substitution by an alkoxide 31, carbonyl reduction 30, Williamson ether
  synthesis 27, ester hydrolysis 27, ester reduction 24 and addition of
  HCl 20. Gate A needs 200 informative rows and 5 such rules, so it
  passes.
- **The fit and its penalty** (2026-12-25). Test
  `the_fitted_rates_of_the_rules`: the log-likelihood of the 475
  informative rows, in five folds, each with the rates that the other
  folds give. With no fit −700.016. With the standard deviation of the
  penalty 0.5: −443.653, 1: −353.908, 2: −312.738, 4: −306.199. The fit
  uses 4. `tests/data/uspto_fit.txt` has the fitted rates of 16 rules.
  This version has a fitted rate for each of the 16 rules. The textbook
  tests refuse nine of them (next item).
- **Gate B: the textbook tests** (2026-12-25). A rule whose fitted rate
  breaks a textbook test has the fitted rate 0, and the others are fitted
  again. Each step has the sums for the standard deviations 0.5, 1, 2 and
  4, and each step chooses 4.
  - The SN2 substitution and the E2 elimination (`cases.tsv`,
    `selectivity.tsv`, `course.tsv`): −490.866, −405.607, −366.743,
    −360.701.
  - The amine alkylation (`nucleophiles.tsv`), and the N-acylation, the
    O-acylation, the amide coupling and the reductive amination
    (`inorganic.rs`: an outcome on a textbook row came within 1 unit of a
    reaction of ions in water, or above it): −505.650, −419.895,
    −392.580, −385.768.
  - The carbonyl reduction and the ester reduction (`cases.tsv`):
    −564.964, −493.885, −468.205, −461.220.
  - The seven fitted rates that remain are in `uspto_fit.txt`: Boc
    deprotection −7.33, Steglich esterification +5.16, Williamson ether
    synthesis +7.67, addition of HCl −0.09, ester hydrolysis −5.02,
    nucleophilic aromatic substitution +2.91, and by an alkoxide +6.19.
- **Gate C: the held-out file** (2026-12-25). The gate passes with the
  first fit that passes gate B (sd 4). The counts are none, right, first
  step, wrong and precision.
  - `uspto_heldout.tsv`: 2617, 1036, 36, 309, 0.776 → 2609, 1050, 39,
    300, 0.784.
  - `uspto_unselected.tsv`: 656, 266, 8, 70, 0.797 → 650, 273, 9, 68,
    0.806.
  - `uspto.tsv`: top-1 572 → 575, top-3 606. Four rows with a Boc
    deprotection or an ester hydrolysis as a side reaction are now right.
    One reductive amination now comes after an aromatic substitution.
- **The listed fraction** (2026-12-25). Test
  `the_listed_fraction_of_the_rules`, on `uspto_fit.tsv`: 7486 rows have
  a first product, and 5858 of them are listed (0.78). 39 rules have a
  value, in the second block of `uspto_fit.txt`, from 0.17 (addition of
  HCl) to 0.91 (reductive amination).
- **Gate D: the calibration, failed** (2026-12-25). Test
  `the_probability_is_calibrated_on_the_held_out_sample`. The bin, the
  rows, the mean probability and the fraction of right rows on
  `uspto_heldout.tsv`: 0.0–0.2: 10, 0.127, 0.000. 0.2–0.4: 37, 0.354,
  0.378. 0.4–0.6: 60, 0.438, 0.800. 0.6–0.8: 616, 0.735, 0.744. 0.8–1.0:
  727, 0.841, 0.839. The gate permits a difference of 0.10 in a bin with
  30 or more rows, and the third bin has 0.362.
  - The cause, from a one-off check on `uspto_fit.tsv`: `is_first_step`
    adds the first product to the flask and keeps the molecules. If the
    recorded product is a lower outcome of the first flask, the second
    flask also lists it, and the row counts as right. Most rows of the
    third bin are two sites of one rule with nearly equal shares.
  - On `uspto_fit.tsv`, the fraction of right rows in the five bins is
    0.094, 0.401, 0.766, 0.730, 0.856 with the definition of the plan,
    and 0.047, 0.247, 0.538, 0.721, 0.854 if such a row is not a first
    step. The mean probabilities are 0.139, 0.345, 0.449, 0.738, 0.842.
    The held-out file was not measured with the second definition.
  - The precision of the claims has the same error, but it is small,
    because a claim has a share of 0.6 or more: 59 of 7013 claims of
    `uspto_fit.tsv` and 1 of 342 claims of `uspto_unselected.tsv`.
- **The first step, corrected** (2026-12-25). A row is a first step only
  if no prediction of its first flask, with any share, has the recorded
  product. The user approved this correction after gate D failed. The
  precision values above this item use the old definition.
  - `uspto_heldout.tsv` (none, right, first step, wrong, precision):
    before the fitted rates 2617, 1036, 23, 322, 0.767, and with them
    2609, 1050, 26, 313, 0.775. Gate C also passes with this definition.
  - `uspto_unselected.tsv`: before the fitted rates 656, 266, 7, 71,
    0.794, and with them 650, 273, 8, 69, 0.803.
  - The listed fractions: 5857 of 7486 rows. Only the oxidation to a
    ketone changes (0.90 to 0.87).
- **Gate D, measured again: failed** (2026-12-25). With the corrected
  definition on `uspto_heldout.tsv`: 0.0–0.2: 10 rows, 0.127, 0.000.
  0.2–0.4: 37, 0.354, 0.243. 0.4–0.6: 60, 0.438, 0.500. 0.6–0.8: 616,
  0.735, 0.732. 0.8–1.0: 727, 0.841, 0.839. The second bin has the
  difference 0.111, and the limit is 0.10. The bin has 37 rows, so the
  standard error of its fraction is about 0.08. One more right row gives
  the difference 0.084.
- **Gate D: the decision** (2026-12-25). The user accepted the failed
  gate and approved the rest of the plan. The gate stays failed. The
  documentation states that a probability below 0.4 is about 0.1 too
  high.
- **A smallest probability of a claim** (2026-12-25). Ignored test
  `the_tradeoff_of_the_probability_and_claims`, on `uspto_heldout.tsv`.
  "Any" is the current policy (a share of 0.6 or more). The other rows
  also need the given probability. `claim` does not change, and the user
  decides later whether it uses the probability.

  | rows | probability | claims | right | precision |
  |---|---|---|---|---|
  | all | any | 1389 | 1076 | 0.775 |
  | all | 0.7 | 1288 | 1026 | 0.797 |
  | all | 0.8 | 727 | 610 | 0.839 |
  | all | 0.9 | 92 | 81 | 0.880 |
  | straightforward syntheses | any | 1245 | 1011 | 0.812 |
  | straightforward syntheses | 0.7 | 1165 | 964 | 0.827 |
  | straightforward syntheses | 0.8 | 662 | 573 | 0.866 |
  | straightforward syntheses | 0.9 | 87 | 78 | 0.897 |
- **The claim policy with the probability** (2026-12-25). The user chose
  the smallest probability 0.7 from the table above. `Predicted::claim`
  needs a share of 0.6 and a probability of 0.7 (`Probability::LEAST_CLAIM`).
  A template rule with no probability gives no claim: such rules had 9
  right and 10 wrong claims on the held-out file. A generator rule needs
  only the share. The patent files have no claim of a generator rule. The
  counts are none, right, first step, wrong and precision.
  - `uspto_heldout.tsv`: 2609, 1050, 26, 313, 0.775 → 2710, 1009, 17,
    262, 0.797.
  - `uspto_unselected.tsv`: 650, 273, 8, 69, 0.803 → 674, 263, 6, 57,
    0.825.

## Comparison with a learned model (`mm-predict`)

A one-off comparison with the Molecular Transformer (Schwaller et al.,
*ACS Cent. Sci.* 2019, **5**, 1572), a neural network trained on patent
reactions from the same source as the files of `mm-predict`. No code of
mini-mol uses the model. The licence of its weights is not stated, so the
weights and the output are not in git. The script is
`crates/predict/tests/data/uspto_transformer.py`.

- **The gate** (2026-12-25). The checkpoint
  `MIT_mixed_augm_model_average_20.pt` in a new forward pass with a beam
  of 5. Top-1 on 1500 random rows of the test split of the model: 0.885 ±
  0.008. The paper gives 0.886, so the new forward pass is correct.
- **The method.** Both programs get the molecules and the reagents of a
  row. The model gets them as one mixture with no stereo. A product is
  right if it is the recorded product with no stereo. A row is clean if
  its product is not in the training split or the validation split of the
  model. The rows that are not clean favour the model.
- **The held-out file, counts only** (2026-12-25). `uspto_heldout.tsv`,
  3998 rows. The first steps of `mm-predict` are in brackets, because the
  model has no such count.

  | rows | measure | `mm-predict` | model |
  |---|---|---|---|
  | all, 3998 | right, of all rows | 0.252 | 0.707 |
  | all, 1288 claims | right, of the claims | 0.783 (0.797) | 0.822 |
  | clean, 2063 | right, of all rows | 0.179 | 0.502 |
  | clean, 584 claims | right, of the claims | 0.632 (0.654) | 0.647 |
  | clean, test split, 144 | right, of all rows | 0.271 | 0.847 |
  | clean, test split, 46 claims | right, of the claims | 0.848 (0.848) | 0.891 |

- **The surest rows of the model.** The same number of rows as the
  claims, with the largest probability of the model: 0.914 right of 1288
  rows, and 0.795 of 584 clean rows. The least probability in both sets
  is 1.000 to three decimals, so the model is too sure on clean rows.
- **The claims, by who is right.** On the 1288 claims, the model is wrong
  for 180 of the 262 wrong claims, and for 37 of the 1009 right claims. On
  the 584 clean claims it is wrong for 171 of 202, and for 24 of 345.
- **The reading.**
  - On the clean claims the test finds no significant difference in
    precision. The model is right for 9 more rows, which is 1.2 standard
    errors, or for 4 fewer if a first step is right. A wrong claim is usually a row
    that the model also gets wrong. This agrees with a limit from the
    records, but does not prove it.
  - If each wrong claim that the model gets right became right, the
    precision would be 0.860 on all claims and 0.707 on the clean claims.
  - The large difference is coverage. `mm-predict` makes no claim for
    2710 rows, and the model is right for 1767 of them (658 of 1479 clean
    rows).
  - The precision of `mm-predict` also decreases on clean rows, from 0.797
    to 0.654, and it has no training split. The clean rows are therefore
    a harder set, and the decrease of the model is not only a loss of
    memorised rows.
- **The missing rules** (2026-12-25). `uspto_unselected.tsv`: the model is
  right for 438 of the 674 rows with no claim. 317 of them have no rule,
  99 have a rule with an unmet need (24 are an amide coupling with no
  coupling agent), and 22 are listed with no claim. The 317 rows are in
  144 groups of changed bonds. The 15 largest groups have 144 rows:

  | rows | changed bonds |
  |---|---|
  | 19 | broken C-O; formed C-N |
  | 18 | broken C-Cl; formed C-N |
  | 18 | broken C-O |
  | 14 | broken C-O; formed C-O |
  | 10 | broken C-N |
  | 9 | broken C-S; formed C-N |
  | 8 | broken Br-C; formed C-C |
  | 8 | broken Br-C; formed C-O |
  | 7 | broken C-O; broken Cl-S; formed C-Cl |
  | 6 | broken Br-C; formed C-N |
  | 6 | broken Br-N; formed Br-C |
  | 6 | broken C-Cl; formed C-O |
  | 6 | broken C=O; formed C=C |
  | 5 | broken C-O; broken C=O; formed C-N |
  | 4 | C=C to -; formed C-N |

## More reaction rules (`mm-predict`)

Each change below is kept only if it raises the right claims (with the
first steps) of `uspto_heldout.tsv` and does not lower its precision. The
draft templates are designed from the rows of `uspto_unselected.tsv`. The
counts of `uspto_fit.tsv` are the rows whose recorded product the template
gives from the molecules (test `the_rows_that_draft_templates_cover`). A
new rule needs 20 of them. The start on the held-out file is 1026 right of
1288 claims (0.7966). The counts are right (with first steps), claims and
precision.

- **Suzuki coupling of an aryl chloride** (2026-12-25). `uspto_fit.tsv`: 83
  rows. The halogen term puts an aryl chloride after an aryl bromide.
  - `uspto_heldout.tsv`: 1026, 1288, 0.7966 → 1032, 1294, 0.7975.
- **Nucleophilic aromatic substitution of a sulfur group** (2026-12-25).
  `uspto_fit.tsv`: 27 rows with a sulfoxide or a sulfone, and 10 with a
  methylthio group. The versions, measured on `uspto_heldout.tsv`:
  - All three groups: 1032, 1294, 0.7975 → 1037, 1301, 0.7971. Failed.
  - All three, with a leaving-group term (−2 for the methylthio group, +1
    for the others): 1038, 1303, 0.7966. Failed.
  - Any sulfoxide or sulfone, with the term: 1037, 1302, 0.7965. Failed.
  - An alkyl sulfoxide or sulfone, with the term: 1037, 1300, 0.7977.
    With no term: 1037, 1299, 0.7983. This version is kept. The
    methylthio group is not in the rule.
- **Williamson ether synthesis with a secondary halide** (2026-12-25).
  `uspto_fit.tsv`: 30 rows. The carbon of the leaving group can be a CH₂
  or a CH, and it is inverted.
  - `uspto_heldout.tsv`: 1037, 1299, 0.7983 → 1046, 1307, 0.8003.
  - `uspto.tsv`: top-1 575 → 574. The record of an esterification has no
    base. The test adds DMAP, which also enables the ether synthesis at
    the α-chloro acid.
- **Williamson ether synthesis from an alcohol** (2026-12-25). A new rule
  that needs a strong base. `uspto_fit.tsv`: 97 rows. The carbon of the
  leaving group is a CH₃ or a CH₂.
  - With each such carbon, listed fraction 0.82 (71 of 86):
    `uspto_heldout.tsv` 1046, 1307, 0.8003 → 1056, 1320, 0.8000. Failed.
  - Without a carbon next to a C=O, listed fraction 0.85 (64 of 74): 1056,
    1319, 0.8006. This version is kept. The counts of `uspto_fit.tsv` chose
    it from six versions.
- **Bromination by N-bromosuccinimide** (2026-12-25). Two new rules. The
  template takes each N-bromo imide. `uspto_fit.tsv`: 51 rows at an
  aromatic CH, and 56 at a benzylic or an allylic carbon.
  - The ring rule alone, on each activated ring and each five-membered
    ring: listed fraction 0.63 (46 of 76), so it makes no claim. A
    flask with a radical initiator gives the benzylic bromide. The second
    rule, `benzylic bromination by an N-bromo imide`, was not in the plan. It
    needs the new `Need::RadicalInitiator`. Its reference rate +3 is an
    assumption: it puts the radical chain before the ring.
  - Both rules, first version: `uspto_heldout.tsv` 1056, 1319, 0.8006 →
    1067, 1337, 0.7981. Failed.
  - The claims on `uspto_fit.tsv` chose the patterns. Ring: an OH or an NH
    group ortho or para, or a five-membered ring (31 right of 34 claims; an
    alkoxy group alone has 9 of 14). Benzylic: a methyl group (33 of 35; a
    CH₂ has 1 of 6). `uspto_heldout.tsv`: 1064, 1328, 0.8012. This version
    is kept.
- **Mitsunobu reaction** (2026-12-25). A new rule. The acid is a phenol, a carboxylic
  acid, an imide, an NH sulfonamide or the NH of an azole. The rule needs a
  phosphine and the new role `Azodicarboxylate`, and it inverts the carbon.
  A tertiary alcohol is not in the pattern. `uspto_fit.tsv`: 93 rows with a
  phenol, and the
  listed fraction is 0.92 (89 of 95).
  - `uspto_heldout.tsv`: 1064, 1328, 0.8012 → 1086, 1351, 0.8038.
- **Acid chloride formation** (2026-12-25). A new rule. The chlorine comes from a
  molecule of the flask: thionyl chloride, oxalyl chloride or a chloride of
  phosphorus. The amide coupling keeps its claims, because it has these
  reagents only as reagents. `uspto_fit.tsv`: 80 rows, and the
  listed fraction is 0.83 (80 of 96).
  - `uspto_heldout.tsv`: 1086, 1351, 0.8038 → 1108, 1375, 0.8058.
- **Sulfonate ester formation** (2026-12-25). A new rule. First version, any OH and
  no base: 143 right of 197 claims on `uspto_fit.tsv`. The kept version needs
  a base and has a primary or a secondary alcohol: 115 of 135. A phenol has
  the listed fraction 0.63. `uspto_fit.tsv`: 130 rows for a sulfonyl chloride and
  28 for an anhydride, and the
  listed fraction is 0.85 (117 of 136).
  - `uspto_heldout.tsv`: 1108, 1375, 0.8058 → 1132, 1402, 0.8074.
- **Knoevenagel condensation** (2026-12-25). A new rule. The kept pattern has a
  nitroalkane and the CH₂ of a ring between a lactam C=O and an aromatic
  carbon or a sulfur (oxindole, rhodanine): 50 right of 58 claims on
  `uspto_fit.tsv`. A CH₂ between two acceptors has the listed fraction 0.34 and
  is not in the rule. `uspto_fit.tsv`: 50 rows, and the
  listed fraction is 0.83 (50 of 60).
  - `uspto_heldout.tsv`: 1132, 1402, 0.8074 → 1140, 1410, 0.8085.
- **Wittig reaction** (2026-12-25). A new rule. A phosphonium salt or an
  ylide with three aryl groups. The rule does not need a base, because an
  ylide needs none. `uspto_fit.tsv`: 39 rows, and the
  listed fraction is 0.76 (38 of 50).
  - `uspto_heldout.tsv`: 1140, 1410, 0.8085 → 1155, 1426, 0.8100.
- **Horner–Wadsworth–Emmons reaction** (2026-12-25). A new rule. The rule needs a moderate
  base. `uspto_fit.tsv`: 20 rows, and the
  listed fraction is 0.83 (18 of 21).
  - `uspto_heldout.tsv`: 1155, 1426, 0.8100 → 1160, 1431, 0.8106.
- **Aryl methyl ether cleavage, not kept** (2026-12-25). `uspto_fit.tsv`: 79
  first products with BBr₃, BCl₃, AlCl₃ or HBr, the listed fraction 0.81, and
  61 right of 70 claims. On the rows of `uspto_heldout.tsv` that the template
  matches, the rule has 14 right of 20 claims, and there is no claim without
  it. The precision would decrease, so the gate fails. A narrower pattern with
  no oxygen on the ortho carbon has 58 right of 67 claims on `uspto_fit.tsv`,
  which is not better, so it was not measured on the held-out file.
- **MOM or THP ether cleavage, not kept** (2026-12-25). `uspto_fit.tsv`: 19
  rows for MOM and 20 for THP. The listed fraction is 0.34 to 0.43 for four
  versions of the rule, so the rule makes no claim. The acid of a
  record is often the work-up of another reaction.
- **Heck reaction, skipped** (2026-12-25). `uspto_fit.tsv`: 15 rows, and 16
  rows with a wider alkene. A new rule needs 20.
- **The second fit of the rates and the listed fractions** (2026-12-25). One
  run of `the_fitted_rates_of_the_rules` and then one run of
  `the_listed_fraction_of_the_rules`, after all the new rules. The
  cross-validation now chooses the standard deviation 2 (was 4), so each
  fitted rate moves towards 0, and the largest change is −1.38. The mean listed
  fraction is 0.79 (6470 of 8167; was 0.78). The textbook tests pass.
  - `uspto_heldout.tsv`: 1160, 1431, 0.8106 → 1163, 1434, 0.8110.
- **The test file, counts only** (2026-12-25). `uspto_heldout.tsv` decided
  each change, so its precision can be too high. `tests/data/uspto_test.tsv`
  is a new file of 4000 reactions with the seed 20261226 and no identifier
  and no row of the other four files. `mm-parse` reads 3994 rows. No rule and
  no fit uses it. It was measured one time, with the rules before the plan
  (`f0fdcb5`) and after it (`6c45818`). The ignored test
  `the_precision_on_the_test_file` measures it again at the end of a later
  plan.

  | file | rules | no claim | right | first step | wrong | precision |
  |---|---|---|---|---|---|---|
  | `uspto_test.tsv` | before | 2686 | 1018 | 20 | 270 | 0.794 |
  | `uspto_test.tsv` | after | 2558 | 1137 | 20 | 279 | 0.806 |
  | `uspto_heldout.tsv` | before | 2710 | 1009 | 17 | 262 | 0.797 |
  | `uspto_heldout.tsv` | after | 2564 | 1144 | 19 | 271 | 0.811 |

  The plan gives 119 more right claims (with the first steps) and 9 more
  wrong claims on the test file. The gain is a little smaller than on the
  held-out file (137 more right, 9 more wrong), as expected.
- **The comparison with the learned model, again** (2026-12-25). The method
  and the model are those of "Comparison with a learned model". The first
  steps of `mm-predict` are in brackets.

  | file | rows | measure | `mm-predict` | model |
  |---|---|---|---|---|
  | held-out | all, 3998 | right, of all rows | 0.286 | 0.707 |
  | held-out | all, 1434 claims | right, of the claims | 0.798 (0.811) | 0.832 |
  | held-out | clean, 2063 | right, of all rows | 0.200 | 0.502 |
  | held-out | clean, 635 claims | right, of the claims | 0.650 (0.674) | 0.658 |
  | test | all, 3994 | right, of all rows | 0.285 | 0.712 |
  | test | all, 1436 claims | right, of the claims | 0.792 (0.806) | 0.836 |
  | test | clean, 2052 | right, of all rows | 0.216 | 0.507 |
  | test | clean, 664 claims | right, of the claims | 0.669 (0.693) | 0.670 |

  - On the clean claims of the test file, `mm-predict` is right for 444 rows
    and the model for 445. With the first steps, `mm-predict` has 460.
  - Coverage is still the largest difference. `mm-predict` makes no claim for
    2558 rows of the test file, and the model is right for 1642 of them.
  - The model is wrong for 194 of the 279 wrong claims.
- **A larger sample for two more rules** (2026-12-26). The held-out file has
  about six claims of such a rule, so the gate alone is almost chance.
  The patterns were chosen on `uspto_fit.tsv`. The fixed rules were then
  measured on 250000 new reactions
  (`uspto_sample.py --unselected --seed 20261227 --count 250000`, with an
  `--exclude` for each of the five files). The sample is not in git. A text
  filter kept the rows with an N–Cl bond or a hydrazine. The condition,
  set before the measurement, was a precision of 0.811 or more, the precision of
  all the claims on the held-out file.
- **Phthalimide cleavage by hydrazine** (2026-12-26). A new rule, with the new
  reagent role `Hydrazine`. `uspto_fit.tsv`: 23 rows.
  - With any moderate nucleophile, the listed fraction is 0.44 (25 of 64). With
    hydrazine only, it is 0.75 (19 of 26), and 19 of 26 claims are right.
  - The larger sample: 355 right of 402 claims (0.883). With one row for each
    patent: 237 of 270 (0.878).
  - `uspto_heldout.tsv`: 1163, 1434, 0.8110 → 1168, 1440, 0.8111.
- **Chlorination by an N-chloro imide, not kept** (2026-12-26).
  `uspto_fit.tsv`: 25 rows. With the pattern of the bromination, 20 of
  25 claims are right.
  - The larger sample: 196 right of 253 claims (0.775). The recorded product
    is listed for 245 of 283 rows. So at least 19 of the 57 wrong claims list
    the recorded product but put another product first, such as another
    position on the ring.
  - On one half of the patents, a six-membered ring only has 32 right of 46
    claims, and a five-membered ring only has 74 of 93. Both are below 0.811.
  - The rule was not measured on the held-out file.
- **The larger sample for three earlier rules** (2026-12-26). The same 250000
  reactions, divided by patent into two halves. Half A chose the pattern
  and gave the listed fraction. Half B measured the fixed rule one time. The
  condition was again a precision of 0.811 or more. The table has the claims
  that each rule adds (right of all), so a claim that another rule loses
  counts against it. `MM_ROWS` gives the file of a half to the tests of
  `fit.rs`.

  | rule | half A | half B | half B, one row for each patent | held-out |
  |---|---|---|---|---|
  | Heck reaction | 87 of 102 | 99 of 108 | 66 of 75 | 3 of 3 |
  | iodination by an N-iodo imide | 80 of 90 | 93 of 103 | 79 of 88 | 2 of 4 |
  | aryl methyl ether cleavage | 483 of 590 | 468 of 549 | 332 of 391 | 14 of 20 |

  Half A and the column with one row for each patent count the claims of the
  rule alone.
  - **Heck reaction, kept.** The alkene is `[CH2]=[CH]` with an aryl, a C=O or
    a C≡N group. With any alkene that has a hydrogen, the listed fraction on
    half A is 0.63 (124 of 201), and there is no claim. `uspto_fit.tsv` has
    only 10 first products of the rule, so the listed fraction 0.83 is
    from half A. `uspto_heldout.tsv`: 1168, 1440, 0.8111 → 1171, 1443, 0.8115.
  - **Iodination, not kept.** The pattern is that of the bromination. It meets
    the condition on half B, but it lowers the held-out precision.
  - **Aryl methyl ether cleavage, not kept.** The template is
    `[c:1][O:2][CH3:3]>>[c:1][O:2].[C:3]` with BBr₃, BCl₃, AlCl₃ or HBr, and the
    reference rate −3 (an assumption). It meets the condition on half B, but
    it lowers the held-out precision, as before.
  - The two rules fail on 4 and 20 held-out rows. The larger sample has 103
    and 549. The gate is not changed here.
- **The gate of a rare rule** (2026-12-26). `PLAN.md` has the conditions. They
  were committed (`d3bf553`) before the sample existed. The sample is 250000
  new reactions (seed 20261228), with an `--exclude` for the five files and for
  the sample with the seed 20261227. It is not in git. The two rules are the
  versions that the first sample measured, with no change. The limit is 0.8115,
  the precision of `uspto_heldout.tsv` without the two rules. The claims are
  those that a rule adds.

  | rule | rows | right of claims | precision | lower limit, 95% |
  |---|---|---|---|---|
  | aryl methyl ether cleavage | all | 921 of 1068 | 0.862 | 0.844 |
  | aryl methyl ether cleavage | one for each patent | 632 of 721 | 0.877 | 0.855 |
  | iodination by an N-iodo imide | all | 161 of 183 | 0.880 | 0.835 |
  | iodination by an N-iodo imide | one for each patent | 131 of 148 | 0.885 | 0.835 |

  - Both rules are kept. The new reagent role `EtherCleavage` is for BBr₃,
    BCl₃, BI₃, AlCl₃ and HBr. The listed fraction of the iodination is from half A
    of the first sample.
  - `uspto_heldout.tsv`, which does not decide here: 1171, 1443, 0.8115 →
    1187, 1467, 0.8091. This is 16 right of 24 added claims.

## Retrosynthetic steps of the new rules (`mm-predict`)

A one-off check (2026-12-26) of the retrosynthetic transforms of five rules on
the 1000 products of `uspto_unselected.tsv`. A step is confirmed if
`PredictedCost` gives it a cost: the forward rule makes the product, with its
stereo, from the reactants of the step.

| rule | steps | confirmed |
|---|---|---|
| Williamson ether synthesis from an alcohol | 65 | 65 |
| Mitsunobu reaction | 32 | 32 |
| Wittig reaction | 39 | 32 |
| Horner–Wadsworth–Emmons reaction | 36 | 33 |
| Heck reaction | 26 | 24 |

The printed rejected steps all have a product with a geometry that the rule
does not make: a Z alkene, or for the Wittig reaction any stated geometry. This
check shows that the two directions agree. It does not show that a chemist
would choose the step.

## Phosphonium salts (`mm-predict`)

A one-off measurement (2026-12-26) of the rule "phosphonium salt formation".
`uspto_sample.py` does not take a product that is a salt, so its samples have
no such reaction. A separate script took each reaction of the source file with a
mapped neutral phosphorus in a reactant. It removed the halide ions from the
products, and it used only a reaction with one product after that. The rows were divided by patent into two halves. The pattern was
fixed before the measurement. The halves have all the reactions of a
phosphine, so a wrong claim on another reaction is counted.

| rows | right of claims | precision | lower limit, 95% |
|---|---|---|---|
| half A | 255 of 296 | 0.861 | not a gate |
| half B | 193 of 240 | 0.804 | 0.759 |
| half B, one for each patent | 144 of 174 | 0.828 | 0.776 |

The limit is 0.809, the precision of `uspto_heldout.tsv`. The rule failed the
gate of a rare rule. It has no listed fraction, so it makes no claim. The route
search uses it with the mean listed fraction. The source file has no more rows
for a second version.

## Lactams from a released amine (`mm-predict`)

A one-off count (2026-12-26) of deprotections that release an amine in a
molecule with a methyl or a primary alkyl ester. The rows are from two samples of
250000 reactions that are not in git. "5" and "6" are the size of the lactam
that the amine can close. The patterns are those of the rule "phthalimide
cleavage to a lactam". Rows with another product are left out.

| protecting group | ring | lactam | amine with the ester |
|---|---|---|---|
| phthalimide | 5 | 2 | 1 |
| phthalimide | 6 | 2 | 1 |
| phthalimide | none | 0 | 25 |
| Boc | 5 | 8 | 5 |
| Boc | 6 | 36 | 43 |
| Cbz | 5 | 5 | 4 |
| Cbz | 6 | 11 | 12 |

- Hydrazine rarely attacks an ester that the amine cannot reach: 25 of 26
  such rows keep it. The rule therefore has no attack of hydrazine on an ester.
- The lactam and the amine are about equally frequent (64 and 66 rows). The
  rule has no term in its score, so the two have equal shares. The flask makes
  no claim, and the route step costs about ln 2 more.
- The rule removes claims. On the two samples it removes 5, of which 1 is
  right. On `uspto_heldout.tsv` it removes 1 right claim: 1187 of 1467 →
  1186 of 1466 (0.8091 → 0.8090). This does not pass the gate of a common
  rule, which asks for more right claims. The rule is kept because its purpose
  is to make no claim if the result is uncertain. The phthalimide counts are
  small.

## Reactions that make a salt (`mm-predict`)

`uspto_sample.py` did not take a reaction whose product is a salt. In a random
150000 reactions of the source file, about 6900 make one salt with one organic
part (5%). Most are amine hydrochlorides. The option `--salts` takes these
reactions. The product of the row is the organic part, with each charge removed
that a proton can remove. The other samples do not change: the script still
gives `uspto_unselected.tsv` byte for byte.

`uspto_salts.tsv` has 4000 such reactions (2026-12-26): none 2467, right 1159,
first step 27, wrong 338, precision 0.778. Two larger samples with other seeds
show how much this value changes between samples. This table does not count a
first step as right.

| sample | rows | right of claims | fraction |
|---|---|---|---|
| `uspto_salts.tsv` | 4000 | 1159 of 1524 | 0.761 |
| seed 77, not in git | 8000 | 2431 of 3035 | 0.801 |
| seed 78, not in git | 9000 | 2705 of 3426 | 0.790 |
| the three together | 21000 | 6295 of 7985 | 0.788 |
| `uspto_heldout.tsv` | 4000 | 1167 of 1466 | 0.796 |

The rules are therefore about as precise on these reactions as on the others.
The file in git is a sample with a low value. Compare a change with the earlier
count of the same file, and not with `uspto_heldout.tsv`.

## Lactams from a Boc or a Cbz amine (`mm-predict`)

The table of "Lactams from a released amine" leaves out the reactions that make
a salt, so it shows too few amines from a Boc deprotection. A first version of
two rules (2026-12-26), with no need of a base, used that table. It removed 8 claims
on `uspto_salts.tsv`, and 7 of them were right. It is not kept.

The second version used the reactions of the source file with a Boc or a Cbz
group and an ester: 4495 that make one product and 1128 that make a salt. They
are not in an earlier sample. The rows were divided by patent. Half A has these
results for a primary amine that can close a ring of 5 or 6 atoms:

| group | base | lactam | amine | amine as a salt | other |
|---|---|---|---|---|---|
| Boc | no | 4 | 12 | 63 | 4 |
| Boc | yes | 6 | 1 | 0 | 5 |
| Cbz | no | 5 | 4 | 13 | 9 |
| Cbz | yes | 0 | 2 | 0 | 0 |

An acid makes the amine an ammonium ion, which does not attack the ester. The
second version of the Boc rule therefore needs a base. A secondary amine is not in
the pattern: with no base, 21 of 26 stay an amine in the earlier samples.

The claims that each rule removes:

| rule | sample | removed | of these, right |
|---|---|---|---|
| Boc | half B | 3 | 1 |
| Boc | half A and the two samples of 250000 | 41 | 14 |
| Cbz | half B | 13 | 12 |

- **Boc deprotection to a lactam, kept.** The removed claims are right less
  often than the others (15 of 44). Half B alone has too few to decide, and the other
  samples helped to choose the pattern.
- **Cbz deprotection to a lactam, not kept.** It removes right claims.
- The usual reagents of a Boc deprotection in a route have no base, so the cost
  of that step does not change.

## Saponification (`mm-predict`)

The rule "saponification" (2026-12-26), the hydrolysis by hydroxide of an ester
of a larger alcohol, such as a fat. The sample is 250000 new reactions
(`uspto_sample.py --unselected --seed 20261290 --count 250000`, with an
`--exclude` for each of the six files in git). It is not in git.

The first version widened "ester hydrolysis" from the methyl and the ethyl
esters to each primary and secondary alkyl ester that is not in a ring and has
no second heteroatom on the carbon of the alcohol. The pattern was chosen on
`uspto_fit.tsv`, where it added 31 right and 8 wrong claims and removed 2 right
and 5 wrong claims. The sample measured the fixed version one time:

| version | claims added | right of the added claims | lower limit, 95% |
|---|---|---|---|
| wider "ester hydrolysis" | 394 | 326 | 0.794 |

The limit is 0.810, the precision of `uspto_heldout.tsv`, so the version is not
kept. `uspto_heldout.tsv`: 1167, 1465 → 1170, 1477, and the precision fell from
0.810 to 0.807. In the wrong claims of the sample, the hydroxide is often only
for the work-up, or the flask has a later step. An acetate, a benzoate, an
allyl or a benzyl ester is often a protecting group that stays.

The kept version is a separate rule, "saponification", with the same pattern
less the methyl and the ethyl esters. It has no listed fraction, so it makes no
claim. Its reference rate is 0.8 log units below the total rate of "ester
hydrolysis", so a methyl or an ethyl ester in the same flask reacts first. The
claims on the rows that its template matches, without and with the rule
(`the_effect_of_some_rules_on_the_held_out_sample`), with the first steps as
right claims: `uspto_heldout.tsv` 1 of 1 → 0 of 0, the sample 36 of 122 → 65
of 101.

- On the sample, the rule removes 21 claims, which are mostly wrong. It also
  makes 29 wrong claims of "ester hydrolysis" into first steps: the record also
  hydrolyses the larger ester.
- `uspto_heldout.tsv`: 1167, 1465 → 1166, 1464 (0.8096 → 0.8094). The one
  removed claim was right. This does not pass the gate of a common rule. The
  rule is kept because it makes no claim and adds the textbook hydrolysis of a
  fat by sodium hydroxide.

## Phosphate esters (`mm-predict`)

Two rules for the phosphate esters of phospholipids (2026-12-26): "phosphate
ester formation" (an alcohol, a phenol or water and a phosphoryl chloride, with
a base) and "phosphodiester coupling" (a P–OH group and an alcohol, with a
coupling agent such as DCC). Neither has a listed fraction, so neither makes a
claim. The table has the claims on the rows that the template of a rule
matches, without and with the rule
(`the_effect_of_some_rules_on_the_held_out_sample`). The sample is that of
"Saponification".

| rule | `uspto_heldout.tsv` | the sample |
|---|---|---|
| phosphate ester formation | 0 of 1 → 0 of 1 | 0 of 7 → 0 of 2 |
| phosphodiester coupling | no row | 1 of 2 → 1 of 1 |

- The rules remove 6 claims on the sample, and 5 of them are wrong. They do not
  change `uspto_heldout.tsv`.
- The sample has too few such reactions for the gate of a rare rule. A listed
  fraction needs a sample with a filter for phosphorus, as for the phosphonium
  salts.
