// The types of mini-mol.js and of its reports.
//
// Atoms, bonds, rings and ring systems have a zero-based index. The index
// of an atom is its position in the SMILES. The `label` of an atom is its
// element symbol and its one-based position, as `mm` writes it: `N#2`.
// Each part of a report that refers to atoms lists them in `atoms`.

export function load(
  source?: string | URL | Response | Promise<Response> | BufferSource | WebAssembly.Module,
): Promise<MiniMol>;

export class MiniMol {
  /**
   * Returns a report on the molecule of `input`, such as `CCO ethanol`.
   * The input can also be the text of a V2000 Molfile, or a sequence
   * after the prefix `peptide:`, `cyclo:`, `dna:` or `rna:`, such as
   * `peptide:YGGFL`.
   */
  describe(input: string): Report;
  /**
   * Returns a V2000 Molfile of the molecule of `input`, in 2D, with the
   * coordinates of the drawing of `describe`.
   */
  molfile(input: string): string;
  /**
   * Returns the matches of the SMARTS `pattern` in the molecule of
   * `input`. With `all`, the matches are every map from the pattern atoms
   * to the molecule atoms, not one for each set of atoms. With `stereo`,
   * the chirality and double bond geometry of the pattern are tested.
   */
  find(pattern: string, input: string, options?: { all?: boolean; stereo?: boolean }): Found;
  /**
   * Runs the transform of the reaction SMARTS `pattern` on `reactants`,
   * one SMILES for each reactant template, and returns each outcome.
   */
  transform(pattern: string, reactants: string[]): Transformed;
  /**
   * Returns the number of matches of the reaction SMARTS `pattern` in the
   * reaction SMILES `reaction`, with the canonical form and the centre of
   * the reaction.
   */
  reactionSearch(pattern: string, reaction: string): ReactionFound;
  /**
   * Returns the possible products of `molecules` with the reagents of
   * `options.reagents`, in order of likelihood.
   *
   * The rules include inorganic reactions: a metal with an acid, with
   * water or with the salt of another metal, a halogen with a halide, a
   * precipitation, an acid with a hydroxide, an oxide, a carbonate or a
   * sulfite, and a combustion (with the condition `"ignition"`).
   * Write a salt as its ions, such as `[Ag+].[O-][N+](=O)[O-]`, and a metal
   * as one atom, such as `[Zn]`. Write an acid as a molecule, such as
   * `Cl`, or as its ions, such as `[H+].[Cl-]`. A flask with no favourable reaction,
   * such as copper and hydrochloric acid, has no predictions.
   */
  predict(
    molecules: string[],
    options?: {
      /** The SMILES of the reagents. */
      reagents?: string[];
      /** The conditions of the flask. A rule that needs heat, light or ignition runs only with it. */
      conditions?: ("heat" | "light" | "ignition")[];
      /** The solvent: a name such as `"ethanol"` or `"DMSO"`, or a SMILES. A molecule that is not a known solvent has no effect. */
      solvent?: string;
      /** The smallest share of a prediction to return. 0.01 if not given. */
      minShare?: number;
    },
  ): Predicted;
  /**
   * Follows the molecules of a flask, each with an amount in moles,
   * through rounds of `predict` until nothing more reacts. In each round,
   * the predictions of a competition divide the material by their shares
   * and run until one of their reactants is used up. A salt in water is
   * in the flask as its ions, a gas that forms leaves the flask, and a
   * proton transfer does not run. Write an amount before a SMILES with a
   * colon: `2:Cl` is 2 mol of HCl, and `Cl` is 1 mol.
   */
  course(
    molecules: string[],
    options?: {
      /** The SMILES of the reagents. A reagent is not used up. */
      reagents?: string[];
      /** The conditions of the flask. A rule that needs heat, light or ignition runs only with it. */
      conditions?: ("heat" | "light" | "ignition")[];
      /** The solvent: a name such as `"ethanol"` or `"DMSO"`, or a SMILES. A molecule that is not a known solvent has no effect. */
      solvent?: string;
      /** The largest number of rounds. 8 if not given. */
      maxRounds?: number;
    },
  ): FlaskCourse;
  /**
   * Returns the synthesis routes to the molecule of `target` that a set
   * of common reactions gives, with a drawing of each route.
   */
  route(
    target: string,
    options?: {
      /** The SMILES of a molecule that each route must start from. */
      start?: string;
      /** The SMILES of the other starting materials. */
      stock?: string[];
      /** The largest number of steps from the target to a starting material. 3 if not given. */
      maxDepth?: number;
      /** A molecule with at most this many heavy atoms is a starting material too. 6 if not given. */
      small?: number;
      /** Draw each reagent as a structure, if it has one, and not as its name. */
      drawReagents?: boolean;
    },
  ): Routes;
  /**
   * Returns the standard forms and the tautomers of the molecule of
   * `input`, with the rules of RDKit.
   */
  standardise(input: string): Standardised;
  /**
   * Returns the Murcko scaffold, the generic framework, and the RECAP and
   * BRICS fragments of the molecule of `input`, with the rules of RDKit.
   */
  fragments(input: string): Fragments;
  /**
   * Returns the R group of each molecule at each attachment point of
   * `core`. In the core, a wildcard atom with a label is an attachment
   * point: `[1*]c1ccccc1`. With `onlyAtLabels`, a molecule with a
   * substituent on a core atom that has no attachment point has no R
   * groups.
   */
  rGroups(core: string, molecules: string[], options?: { onlyAtLabels?: boolean }): RGroups;
  /**
   * Returns the roles of the molecule of `input` as a reagent: its name if
   * it is in the table of named reagents, its roles and its spectator
   * ions.
   */
  reagent(input: string): ReagentReport;
  /**
   * Returns the fingerprint of `kind` (`morgan` by default) of the
   * molecule of `input`, with the default options of RDKit, and the
   * environments of each bit. Throws a RangeError if `kind` is not a
   * `Kind`.
   */
  fingerprint(input: string, kind?: Kind): Fingerprint;
  /**
   * Returns the similarity of the molecules of `first` and `second` for
   * each kind of fingerprint.
   */
  similarity(first: string, second: string): Similarity;
  /**
   * Returns the 3D structure of the first component in `cif`, a CIF file
   * of the PDB Chemical Component Dictionary.
   */
  shape(cif: string): Shape;
  /**
   * Starts an energy minimisation of the molecule of `input` with the
   * Universal Force Field. The first positions come from its 2D drawing.
   * The minimisation converges when the largest force on any atom is at
   * or below `tolerance`, in kcal/mol/Å (0.01 by default).
   * `electrostatics` selects the electrostatic term (`"screened"` by
   * default). Throws a RangeError if it is not an `Electrostatics`.
   */
  relax(input: string, options?: { tolerance?: number; electrostatics?: Electrostatics }): Relaxation;
  /**
   * Runs a Hartree–Fock calculation of the molecule of `input` in
   * `basis` (`"sto-3g"` by default), with the spin `multiplicity` (the
   * lowest by default). A singlet uses the restricted method, unless
   * `unrestricted` is true, and every other multiplicity uses the
   * unrestricted method. The positions come
   * from a 3D guess minimised by the Universal Force Field. Throws a RangeError
   * if `basis` is not a `BasisSet` or `multiplicity` is not a positive
   * integer, and an `OrbitalsError` if the calculation cannot run. With
   * `mp2`, the report also has the MP2 correlation energy, with the core
   * electrons frozen or with all electrons. With `ccsd` or `ccsdT`, it
   * has the correlation energy of CCSD or of CCSD(T). The calculation
   * takes at most one of the three, and throws a RangeError for more.
   */
  orbitals(
    input: string,
    options?: { basis?: BasisSet; multiplicity?: number; mp2?: Core; ccsd?: Core; ccsdT?: Core; unrestricted?: boolean },
  ): Calculation;
}

/** A basis set of a Hartree–Fock calculation, from the smallest. */
export type BasisSet = "sto-3g" | "6-31g" | "6-31g*" | "cc-pvdz" | "def2-tzvp" | "cc-pvtz";

/**
 * The electrons that a correlation method correlates: all electrons except
 * the core electrons of each atom, or all electrons.
 */
export type Core = "frozen" | "all";

/** The names of the basis sets, from the smallest. */
export const BASIS_SETS: BasisSet[];

/** The default level of a surface of the density, in electrons per cubic bohr. */
export const DENSITY_LEVEL: 0.002;

/** The default level of a surface of the spin density, in electrons per cubic bohr. */
export const SPIN_DENSITY_LEVEL: 0.005;

/** The default level of a surface of an orbital, in bohr^−3/2. */
export const ORBITAL_LEVEL: 0.05;

/** The default distance between the points of the lattice of a surface, in ångströms. */
export const DEFAULT_SPACING: 0.2;

/** The error when a valid SMILES string gives no calculation of orbitals. */
export class OrbitalsError extends Error {
  /** The SMILES, trimmed. */
  input: string;
}

/**
 * A Hartree–Fock calculation. Call `free` at the end: the calculation
 * holds memory in the module until then.
 */
export class Calculation implements OrbitalsReport {
  input: string;
  name: string | null;
  formula: string;
  charge: number;
  basis: string;
  functions: number;
  energy: number;
  converged: boolean;
  rounds: number;
  method: "restricted" | "unrestricted";
  multiplicity: number;
  spinSquared: number;
  occupied: number;
  orbitals: number[];
  beta: { occupied: number; orbitals: number[] } | null;
  mp2: Mp2 | null;
  coupledCluster: CoupledCluster | null;
  dipole: number | null;
  atoms: OrbitalAtom[];
  bonds: { a: number; b: number; order: 1 | 2 | 3; aromatic: boolean }[];
  /**
   * Returns the surfaces where `field` (`"density"`, `"spin density"` or
   * the index of an orbital of `spin`) has the value `level`, on a
   * lattice with `spacing` Å between its points. With `potential`, the
   * surface of the density also has the electrostatic potential at each
   * vertex. Throws a RangeError if a value is not valid, or if
   * `potential` is true for a field other than the density.
   */
  surface(
    field?: "density" | "spin density" | number,
    options?: { level?: number; spacing?: number; potential?: boolean; spin?: "alpha" | "beta" },
  ): Surface;
  /** Frees the calculation's memory. A second call does nothing. */
  free(): void;
  [Symbol.dispose](): void;
}

/**
 * A molecule after a Hartree–Fock calculation, with every hydrogen as an
 * atom. Lengths are in ångströms and energies in hartree.
 */
export interface OrbitalsReport {
  /** The SMILES, trimmed. */
  input: string;
  /** The title after the SMILES, if there was one. */
  name: string | null;
  /** The formula, with every hydrogen. */
  formula: string;
  /** The total charge of the molecule. */
  charge: number;
  /** The name of the basis set: `STO-3G`. */
  basis: string;
  /** The number of basis functions, which is also the number of orbitals. */
  functions: number;
  /** The total energy. */
  energy: number;
  /** `false` if the SCF stopped before it converged. */
  converged: boolean;
  /** The number of rounds of the SCF. */
  rounds: number;
  /**
   * `"restricted"` for a singlet: two electrons in each orbital.
   * `"unrestricted"` for every other multiplicity, and for a singlet with
   * the option `unrestricted`: the alpha and beta electrons have their own
   * orbitals.
   */
  method: "restricted" | "unrestricted";
  /** The spin multiplicity, 2S + 1: 1 for a singlet, 2 for a doublet. */
  multiplicity: number;
  /**
   * ⟨S²⟩. The exact value is S(S + 1): 0, 0.75 and 2 for a singlet, a
   * doublet and a triplet. A larger value shows spin contamination.
   */
  spinSquared: number;
  /**
   * The number of occupied orbitals of the alpha electrons. The HOMO is
   * `occupied - 1`. In the restricted method each holds two electrons.
   */
  occupied: number;
  /** The energy of each orbital of the alpha electrons, from the lowest. */
  orbitals: number[];
  /**
   * The occupied orbitals and the orbital energies of the beta electrons
   * for the unrestricted method, or null for the restricted method.
   */
  beta: { occupied: number; orbitals: number[] } | null;
  /** The MP2 results, or null if the calculation has no MP2. */
  mp2: Mp2 | null;
  /**
   * The results of CCSD or CCSD(T), or null if the calculation does not
   * use the coupled-cluster method.
   */
  coupledCluster: CoupledCluster | null;
  /** The dipole moment in debye, or null for an ion. */
  dipole: number | null;
  atoms: OrbitalAtom[];
  bonds: { a: number; b: number; order: 1 | 2 | 3; aromatic: boolean }[];
}

/** An atom of a Hartree–Fock calculation. */
export interface OrbitalAtom {
  index: number;
  symbol: string;
  x: number;
  y: number;
  z: number;
  /** The van der Waals radius, in ångströms. */
  radius: number;
  /** The CSS colour of the element. */
  colour: string;
  /** The Mulliken charge, in elementary charges. */
  charge: number;
  /** The CSS colour of the Mulliken charge: red for negative, blue for positive. */
  chargeColour: string;
  /** `true` for a hydrogen that the SMILES does not state as an atom. */
  added: boolean;
  /**
   * The Mulliken spin population: the alpha electrons minus the beta
   * electrons on the atom. It is 0 in the restricted method.
   */
  spin: number;
}

/**
 * The results of second-order Møller–Plesset perturbation theory (MP2).
 * Energies are in hartree.
 */
export interface Mp2 {
  /** The MP2 energy: the Hartree–Fock energy plus the correlation energy. */
  energy: number;
  /** The correlation energy. It is negative. */
  correlation: number;
  /** The part of the correlation energy from electrons of the same spin. */
  sameSpin: number;
  /** The part of the correlation energy from electrons of opposite spins. */
  oppositeSpin: number;
  /** The correlation energy of SCS-MP2: 6/5 of the opposite-spin part plus 1/3 of the same-spin part. */
  scaled: number;
  /** The number of frozen core orbitals of each spin. */
  frozen: number;
}

/**
 * The results of the coupled-cluster method: CCSD, or CCSD(T) with the
 * perturbative triples correction. Energies are in hartree.
 */
export interface CoupledCluster {
  /** The coupled-cluster energy: the Hartree–Fock energy plus the correlation energy. */
  energy: number;
  /** The correlation energy: `ccsd`, plus `triples` if it is not null. It is negative. */
  correlation: number;
  /** The MP2 correlation energy, from the first iteration. */
  mp2: number;
  /** The CCSD correlation energy. */
  ccsd: number;
  /** The energy of the perturbative triples correction, or null for CCSD. */
  triples: number | null;
  /**
   * The T1 diagnostic. A value above about 0.02 for a closed-shell
   * molecule shows that the result is less reliable.
   */
  t1Diagnostic: number;
  /** The number of iterations of the amplitudes. */
  rounds: number;
  /** The number of frozen core orbitals of each spin. */
  frozen: number;
}

/** The surfaces of a field at one level. */
export interface Surface {
  field: "density" | "spin density" | "orbital";
  /** The index of the orbital, or null for the other fields. */
  orbital: number | null;
  /** The spin of the orbital, or null for the other fields. */
  spin: "alpha" | "beta" | null;
  level: number;
  /** The distance between the points of the lattice, in ångströms. */
  spacing: number;
  /** The number of points of the lattice. */
  points: number;
  /**
   * The largest magnitude of the potential at a vertex, in kcal/mol, or
   * null if the surface has no potential.
   */
  strongest: number | null;
  /**
   * One mesh for the density. Two for an orbital and for the spin
   * density: positive, then negative.
   */
  meshes: SurfaceMesh[];
}

/**
 * A triangle mesh. A mesh can have no triangles. The normals and the
 * front of each triangle point out of the surface.
 */
export interface SurfaceMesh {
  /** The sign of the values inside the surface. */
  sign: 1 | -1;
  /** x, y and z of each vertex, in ångströms. */
  positions: Float32Array;
  /** A unit vector at each vertex, out of the surface. */
  normals: Float32Array;
  /** Three indices of vertices for each triangle, counter-clockwise from the outside. */
  triangles: Uint32Array;
  /**
   * The electrostatic potential at each vertex, in kcal/mol for a unit
   * positive charge, or null if it was not requested.
   */
  potential: Float32Array | null;
}

/**
 * The electrostatic term that a relaxation adds to the Universal Force
 * Field: the energy between the Gasteiger partial charges of the atoms.
 * `"none"`: no term. `"vacuum"`: Coulomb's law in vacuum. `"screened"`:
 * Coulomb's law with a relative permittivity of 4 multiplied by the
 * distance in ångströms, which is a simple model of a solvent.
 */
export type Electrostatics = "none" | "vacuum" | "screened";

/** The error when a valid SMILES string gives no relaxation. */
export class RelaxError extends Error {
  /** The SMILES, trimmed. */
  input: string;
}

/**
 * An energy minimisation in progress. Call `free` at the end: the
 * relaxation holds memory in the module until then.
 */
export class Relaxation implements RelaxReport {
  input: string;
  name: string | null;
  formula: string;
  atoms: RelaxAtom[];
  bonds: { a: number; b: number; order: 1 | 2 | 3; aromatic: boolean }[];
  electrostatics: Electrostatics;
  /** The latest frame. */
  frame: Frame;
  /** Takes up to `steps` steps (100 by default) and returns the new frame. */
  step(steps?: number): Frame;
  /**
   * Changes the tolerance, in kcal/mol/Å, and returns the frame with the
   * state for it. A relaxation that has converged runs again if the
   * largest force is above the new tolerance.
   */
  setTolerance(tolerance: number): Frame;
  /**
   * The current positions as the text of a file: an SDF record with the
   * bonds, or an XYZ frame.
   */
  export(format: "sdf" | "xyz"): string;
  /** Frees the relaxation's memory. A second call does nothing. */
  free(): void;
  [Symbol.dispose](): void;
}

/**
 * A molecule for energy minimisation, with every hydrogen as an atom.
 * Lengths are in ångströms and energies in kcal/mol.
 */
export interface RelaxReport {
  /** The SMILES, trimmed. */
  input: string;
  /** The title after the SMILES, if there was one. */
  name: string | null;
  /** The formula, with every hydrogen: `C6H12`. */
  formula: string;
  /** The atoms of the SMILES in order, then the added hydrogens. */
  atoms: RelaxAtom[];
  bonds: { a: number; b: number; order: 1 | 2 | 3; aromatic: boolean }[];
  /** The electrostatic term of the energy. */
  electrostatics: Electrostatics;
  /** Frame 0: the first positions, before any step. */
  frame: Frame;
}

export interface RelaxAtom {
  index: number;
  symbol: string;
  /** The atom's van der Waals radius. */
  radius: number;
  /** The colour models give its element, as CSS. */
  colour: string;
  /** Its atom type in the Universal Force Field: `C_3`, `O_R`. */
  type: string;
  /**
   * Its Gasteiger partial charge, in elementary charges. The value is
   * present also when the relaxation has no electrostatic term.
   */
  charge: number;
  /** True for a hydrogen that the SMILES did not write as an atom. */
  added: boolean;
}

/** The state of a relaxation after a number of steps. */
export interface Frame {
  steps: number;
  /** The energy, in kcal/mol; null if it is not finite. */
  energy: number | null;
  /** The largest force on any atom, in kcal/mol/Å. */
  force: number | null;
  /** The tolerance, in kcal/mol/Å. */
  tolerance: number;
  /**
   * `converged` when the largest force is at most `tolerance`.
   * `diverged` when the energy or a position is not finite. In either
   * state, a step changes nothing.
   */
  state: "running" | "converged" | "diverged";
  /**
   * False if a stereocentre or a double bond no longer has the
   * configuration that the SMILES specifies.
   */
  stereoKept: boolean;
  /**
   * x, y and z of each atom in turn. A Float64Array when the frame comes
   * from the worker.
   */
  positions: number[] | Float64Array;
}

export class ShapeError extends Error {}

/** The default convergence tolerance of a relaxation, in kcal/mol/Å. */
export const DEFAULT_TOLERANCE: 0.01;

/** The default electrostatic term of a relaxation. */
export const DEFAULT_ELECTROSTATICS: "screened";

/**
 * A molecule in three dimensions. Lengths are in ångströms. The atoms are
 * rotated so that a view along z shows the largest projection. x points
 * right, y points up and z points towards the viewer.
 */
export interface Shape {
  ok: true;
  /** The component's id: `ATP`. */
  id: string;
  name: string | null;
  /** `C10H16N5O13P3` */
  formula: string;
  /**
   * The set of coordinates of the component. `ideal`: calculated from
   * ideal geometry. `model`: taken from one experimental structure.
   */
  coordinates: "ideal" | "model";
  /**
   * The number of implicit hydrogens that were added as atoms with positions.
   */
  hydrogensAdded: number;
  atoms: {
    index: number;
    /**
     * The atom name in the component, such as `CA`. Null for an added
     * hydrogen.
     */
    name: string | null;
    symbol: string;
    x: number;
    y: number;
    z: number;
    /** The atom's van der Waals radius. */
    radius: number;
    /** The colour models give its element, as CSS. */
    colour: string;
    formalCharge: number;
    /**
     * Its Gasteiger partial charge, in elementary charges. Null if a
     * hydrogen has no position.
     */
    charge: number | null;
    /**
     * The colour of the charge: red for negative, blue for positive, white for
     * zero.
     */
    chargeColour: string | null;
  }[];
  bonds: { a: number; b: number; order: 1 | 2 | 3; aromatic: boolean }[];
  /** The extent of the atom centres along x, y and z. */
  size: [number, number, number];
  /** The solvent-accessible surface area for a water probe, in Å². */
  surfaceArea: number;
  /** The net formal charge of the molecule. */
  charge: number;
  /**
   * The dipole moment of the partial charges, in debye, from the centre of
   * the atoms. Null if there are no partial charges.
   */
  dipole: number | null;
  /**
   * The energy from the Universal Force Field, in kcal/mol. Null if the
   * force field has no parameters for an atom.
   */
  energy: number | null;
  /**
   * The electrostatic potential of the partial charges. Null if the partial
   * charges are not known.
   */
  field: {
    /**
     * The probe radius. The dots are this distance outside the van der Waals
     * radii.
     */
    probe: number;
    /** The largest absolute potential at any dot. */
    strongest: number;
    dots: {
      x: number;
      y: number;
      z: number;
      /** The atom whose surface the dot is on. */
      atom: number;
      /**
       * The energy of a unit positive charge at the dot, in kcal/mol. It
       * is negative where the molecule attracts a positive charge.
       */
      potential: number;
      /**
       * The colour of the potential, scaled to `strongest`: red for negative,
       * blue for positive.
       */
      colour: string;
    }[];
  } | null;
}

/** The matches of a SMARTS pattern in a molecule. */
export interface Found {
  /**
   * Each match: the molecule's atoms in the order of the pattern's atoms,
   * and its bonds in the order of the pattern's bonds. At most 1000.
   */
  matches: { atoms: number[]; bonds: number[] }[];
  /**
   * Whether there are more than 1000 matches. Only the first 1000 are listed.
   */
  truncated: boolean;
}

/** The outcomes of a transform. */
export interface Transformed {
  /** Each outcome, in the order of the matches. At most 100. */
  outcomes: {
    /** The canonical SMILES and a drawing of each product. */
    products: { smiles: string; svg: string }[];
    /**
     * The reaction SMILES of the outcome. Each atom that comes from a
     * reactant has an atom map.
     */
    reaction: string;
    /**
     * A drawing of the reaction: the reactants, an arrow and the products,
     * with the atoms and bonds that the reaction changes highlighted.
     */
    scheme: string;
  }[];
  /** Whether there are more than 100 outcomes. Only the first 100 are listed. */
  truncated: boolean;
}

/** The state of a species: a solid, a liquid, a gas, or in water. */
export type SpeciesState = "s" | "l" | "g" | "aq";

/** One prediction of `Predicted`. */
export type Prediction = Predicted["predictions"][number];

/** The course of a flask with amounts. */
export interface FlaskCourse {
  /** The name of the solvent of the flask, or `null` if no known solvent is stated. */
  solvent: string | null;
  /** The rounds in which something reacts, in order. */
  rounds: {
    /**
     * The predictions of the round that run, each with its `extent`: the
     * number of moles of the reaction that runs. The share and the
     * competition are those of the round.
     */
    predictions: (Prediction & { extent: number })[];
  }[];
  /** The contents at the end, the largest amount first. */
  contents: {
    /** The canonical SMILES. */
    smiles: string;
    /** The amount in moles. */
    amount: number;
    /** The state at 25 °C, or `null` if the model does not know it. */
    state: SpeciesState | null;
    /** Whether the molecule is a gas that formed and left the flask. */
    left: boolean;
    /** A drawing of the molecule. */
    svg: string;
  }[];
  /** Whether nothing more reacts. `false` if the course stopped at `maxRounds`. */
  complete: boolean;
}

/** The predicted products of a flask. */
export interface Predicted {
  /** The name of the solvent of the flask, or `null` if no known solvent is stated. */
  solvent: string | null;
  /**
   * At most 20 predictions: the predictions that form a product, the
   * highest score first, and then the equilibria.
   */
  predictions: {
    /** The name of the rule, for example `amide coupling`. */
    rule: string;
    /**
     * The fraction of the product that this outcome gives among the
     * outcomes of its competition, from 0 to 1. It is not a yield: 1
     * means that no other outcome uses a molecule of this one.
     */
    share: number;
    /** The index of the competition of the outcome in `competitions`. */
    competition: number;
    /**
     * The sum of the terms: an estimate of the log10 of the rate. All rules
     * have one scale, and the reference reactions of all rules count as
     * equally fast. A rule with no model of its rate has the term
     * `"no rate model"` with the value 0. Some rules have the term
     * `"fitted to patent reactions"`: a constant that makes the shares
     * agree with the recorded products of patents. A redox reaction in water has
     * the term `"cell potential"`, and a precipitation has the term
     * `"solubility"`, and an acid with a base has `"pKa difference"`.
     * Each is a driving force: 0.1 times a log10 of an equilibrium
     * constant or of a ratio. A reaction in water also has a fixed term:
     * `"ionic reaction"` (+8) if no reactant is a solid, or
     * `"surface reaction"` (+4) if a reactant is a solid, such as a metal.
     */
    score: number;
    /** The terms of the score, for example `{ factor: "steric hindrance", value: -0.78 }`. */
    terms: { factor: string; value: number }[];
    /**
     * The canonical SMILES of each reactant, its coefficient in the
     * reaction, and its state at 25 °C: a solid, a liquid, a gas, in water,
     * or `null` if the model does not know the state.
     */
    reactants: { smiles: string; coefficient: number; state: SpeciesState | null }[];
    /** The canonical SMILES, the coefficient, the state and a drawing of each product. */
    products: { smiles: string; coefficient: number; state: SpeciesState | null; svg: string }[];
    /**
     * Whether the reaction is a balanced equation, with each reactant and
     * each product. The rules for inorganic reactions give one: a metal
     * with an acid, a precipitation, a neutralisation, a combustion. The
     * other rules give
     * the main products, and each coefficient is 1.
     */
    balanced: boolean;
    /**
     * Whether the reaction is an equilibrium and not the product of the
     * flask: a proton transfer, a neutralisation, an acid and a carbonate,
     * or an imine formation.
     */
    equilibrium: boolean;
    /**
     * The index of the reagent that the reaction consumes with the solvent,
     * or `null`. Such a reaction is the loss of the reagent. It is a
     * competition by itself and comes after the other predictions.
     */
    lostReagent: number | null;
    /**
     * The reaction as text, for example
     * `2 [Na](s) + 2 O(l) -> 2 [Na+](aq) + 2 [OH-](aq) + [H][H](g)`.
     */
    equation: string;
    /**
     * The reaction SMILES, with an atom map on each atom from a reactant.
     * A species with the coefficient n is written n times.
     */
    reaction: string;
    /**
     * A drawing of the reaction, with the changed atoms and bonds
     * highlighted. A coefficient of more than 1 is before its species. In
     * a balanced equation, the state is after each species.
     */
    scheme: string;
    /**
     * The probability from 0 to 1 that this is the recorded product of a
     * patent reaction with this flask: the share times the probability of a
     * listed product. It is not a yield. A value below 0.4 is about 0.1 too
     * high. `null` for an equilibrium, for an inorganic reaction and for a
     * rule with too few patent reactions.
     */
    probability: number | null;
  }[];
  /**
   * The competitions, in the order of their first prediction. Two
   * outcomes compete if they use a common molecule of the flask, directly
   * or through other outcomes. The shares of each competition sum to 1.
   * `molecules` has the indices of the molecules of the competition, in
   * rising order. `unlisted` is the probability of a product that no rule
   * lists, or `null` if the rule of the first product has no value.
   */
  competitions: { molecules: number[]; unlisted: number | null }[];
  /**
   * `null`, or, if the first prediction that forms a product has a share
   * below 0.6, that share and the first two such predictions: each with
   * its rule and the SMILES of its main product. An ambiguous flask makes
   * no claim.
   */
  ambiguous: { share: number; products: { rule: string; smiles: string | null }[] } | null;
  /**
   * Whether the model claims the first prediction that forms a product: its
   * share is at least 0.6 and its probability at least 0.7. A product of an
   * inorganic reaction needs only the share.
   */
  claimed: boolean;
  /** Whether there are more than 20 predictions. Only the first 20 are listed. */
  truncated: boolean;
  /**
   * The rules that match the molecules but need a reagent or a condition
   * that the flask does not have. `conditions` has the missing conditions.
   * `asReagents` has the indices in `molecules` of the molecules that meet
   * a need if they are given as reagents.
   */
  unmet: {
    rule: string;
    needs: string[];
    conditions: ("heat" | "light" | "ignition")[];
    asReagents: number[];
  }[];
  /**
   * The indices in `reagents` of the reagents with no role. Such a reagent
   * selects no rule and does not react: give a reactant such as HBr or Br2
   * in `molecules`.
   */
  inertReagents: number[];
  /**
   * The reagents that a rule consumes as a reactant if they are given in
   * `molecules`, such as HBr for the addition of HBr. `reagent` is the
   * index in `reagents`.
   */
  reactantReagents: { reagent: number; rules: string[] }[];
}

/** The synthesis routes to a target molecule. */
export interface Routes {
  /** The canonical SMILES of the target. */
  target: string;
  /** At most 10 routes, with the cheapest first. */
  routes: {
    /** The largest number of steps from the target to a starting material. */
    depth: number;
    /**
     * The sum of the costs of the steps. A step costs `1 − ln(p)`, for the
     * predicted probability p of its product: 1 if the product is
     * certain.
     */
    cost: number;
    /**
     * The reactions in the order in which they are done: the name of the
     * reaction and its reaction SMILES.
     */
    reactions: { name: string | null; reaction: string }[];
    /** The canonical SMILES of each starting material, in the order of the tree. */
    starting: string[];
    /**
     * SVG drawings of the route. The last one ends at the target. Each
     * drawing before it makes a reactant of a later drawing.
     */
    schemes: string[];
  }[];
}

/** The matches of a reaction SMARTS in a reaction. */
export interface ReactionFound {
  /** The number of matches. */
  matches: number;
  /** The canonical reaction SMILES, with atom maps. */
  canonical: string;
  /** The canonical reaction SMILES without atom maps. */
  key: string;
  /** The atom maps of the atoms that the reaction changes. */
  centre: number[];
}

/** The kinds of fingerprint, in the order of `KINDS`. */
export type Kind = "morgan" | "feature-morgan" | "atom-pairs" | "torsions" | "maccs" | "paths";

/** The kinds of fingerprint. */
export const KINDS: Kind[];

/** A fingerprint of a molecule. */
export interface Fingerprint {
  kind: Kind;
  /** The number of bits: 2048, or 167 for the MACCS keys. */
  size: number;
  /** The bits that are set, in increasing order. */
  bits: number[];
  /**
   * Each bit that is set, with the environments that set it. `null` for
   * the MACCS keys, which have no environments.
   */
  info: { bit: number; environments: Environment[] }[] | null;
}

/**
 * An environment that sets a bit: its atoms and bonds. An atom pair has
 * no bonds. A Morgan environment also has its central atom and its radius
 * in bonds.
 */
export interface Environment {
  atoms: number[];
  bonds: number[];
  centre?: number;
  radius?: number;
}

/** The similarity of two molecules for each kind of fingerprint. */
export interface Similarity {
  kinds: {
    kind: Kind;
    tanimoto: number;
    dice: number;
    /**
     * The Tversky similarity with the weights 1 and 0: the fraction of the
     * bits of the first molecule that the second also has.
     */
    tversky: number;
  }[];
}

/** The roles of a reagent. */
export interface ReagentReport {
  /** The SMILES, trimmed. */
  input: string;
  /**
   * The name of the reagent, if it is in the table of named reagents:
   * `sodium borohydride`, `LDA`. The counter-ion is ignored.
   */
  known: string | null;
  /** The roles. A reagent can have several, or none. */
  roles: ReagentRole[];
  /** The atoms of the ions that take no part, in atom order. */
  spectators: { atom: number; label: string }[];
  /** A drawing of the molecule. */
  svg: string;
}

/** A strength, from weak to strong. */
export type Strength = "weak" | "moderate" | "strong";

/** A class of the hard and soft acid–base model. */
export type Hardness = "hard" | "borderline" | "soft";

/** A role of a reagent, with the details of its kind. */
export type ReagentRole =
  /** `bulky`: the basic atom is hindered. */
  | { name: "base"; strength: Strength; bulky: boolean }
  | { name: "nucleophile"; strength: Strength; hardness: Hardness }
  | { name: "Brønsted acid"; strength: Strength }
  | { name: "Lewis acid" }
  /**
   * `weak` reduces an iminium ion, `moderate` an aldehyde and a ketone,
   * `strong` an ester and an amide too.
   */
  | { name: "hydride donor"; strength: Strength }
  | { name: "oxidant"; kind: "mild" | "strong" | "epoxidation" | "dihydroxylation" | "ozonolysis" }
  | { name: "reductant"; kind: "hydrogenation" | "dissolving metal" | "oxygen acceptor" }
  | { name: "halogen source" }
  | { name: "radical initiator" }
  | { name: "deoxyhalogenation" }
  | { name: "hydroxide" }
  | { name: "coupling agent" }
  | { name: "metal catalyst"; metal: "palladium" | "copper" };

/** The standard forms and the tautomers of a molecule. */
export interface Standardised {
  /** The SMILES, trimmed. */
  input: string;
  /** The canonical SMILES of the super parent. */
  standardised: string;
  /**
   * The molecule after each operation that gives the super parent, as
   * canonical SMILES. The first step is `input` and the last is
   * `super_parent`.
   */
  steps: { name: string; smiles: string }[];
  /** The tautomers of the input molecule. */
  tautomers: {
    /** The number of tautomers found. */
    count: number;
    /** Whether the search finished. If not, it stopped at a limit. */
    complete: boolean;
    /**
     * At most 50 tautomers. The canonical tautomer is first. The others
     * follow, highest score first.
     */
    list: { smiles: string; score: number; svg: string }[];
  };
}

/** A molecule as its canonical SMILES, with a drawing. */
export interface Drawn {
  smiles: string;
  svg: string;
}

/**
 * The scaffold and the fragments of a molecule. A wildcard atom in a
 * fragment is an attachment point: the place where a bond was cut.
 */
export interface Fragments {
  /** The SMILES, trimmed. */
  input: string;
  /** The Murcko scaffold. `null` if the molecule has no ring. */
  scaffold: Drawn | null;
  /**
   * The generic framework of the scaffold: each atom is a carbon atom and
   * each bond is a single bond. `null` if there is no scaffold, or if an
   * atom of the scaffold has more than four neighbours.
   */
  framework: Drawn | null;
  /**
   * The RECAP fragments that no rule can cut. Empty if no rule cuts the
   * molecule.
   */
  recap: Drawn[];
  /**
   * The BRICS fragments. The label of a wildcard atom is the kind of the
   * atom that it is bonded to. A molecule with no BRICS bond is the only
   * member.
   */
  brics: Drawn[];
}

/** The R groups of a series of molecules that have one core. */
export interface RGroups {
  /** The core, with a wildcard atom for each label. */
  core: Drawn;
  /** The labels: those of the given core, then each new label. */
  labels: number[];
  /** One row for each molecule, in the order of the input. */
  rows: {
    /** The canonical SMILES of the molecule. */
    smiles: string;
    /**
     * The R group at each label, in the order of `labels`. A member is
     * `null` if the molecule has nothing at that label. The group `[1*H]`
     * is a hydrogen. `groups` is `null` if the molecule does not have the
     * core.
     */
    groups: (Drawn | null)[] | null;
  }[];
}

/** The error when a SMARTS pattern cannot be read. */
export class SmartsError extends Error {
  /** The pattern, trimmed. */
  input: string;
  /** The byte offset of the error in `input`, in UTF-8. */
  offset: number;
  /** The column of the error in `input`, in characters. */
  column: number;
  /**
   * The message, then the pattern on the next line, then a caret under
   * the position of the error.
   */
  pointed: string;
  /** The input that could not be read: `"smarts"`. See {@link Part}. */
  part?: Part;
}

/** The error when a Molfile cannot be read. */
export class MolfileError extends Error {
  /** The Molfile that could not be read. */
  input: string;
  /** The line of `input` with the problem, counted from 1. */
  line: number;
}

export class SmilesError extends Error {
  /** The SMILES that could not be read, trimmed. */
  input: string;
  /** The byte offset of the error in `input`, in UTF-8. */
  offset: number;
  /** The column of the error in `input`, in characters. */
  column: number;
  /**
   * The message, then the SMILES on the next line, then a caret under
   * the position of the error.
   */
  pointed: string;
  /** The input that could not be read. See {@link Part}. */
  part?: Part;
}

/**
 * The input of a function that could not be read: `smiles` or `smarts`
 * for `find`, `transform` and `reactionSearch`, `first` or `second` for
 * `similarity`, `molecules` or `reagents` for `predict`, and `target`,
 * `start` or `stock` for `route`. Errors other than SMILES and SMARTS
 * errors use `transform`, `query` and `reaction` too.
 */
export type Part =
  | "smiles"
  | "smarts"
  | "transform"
  | "query"
  | "reaction"
  | "first"
  | "second"
  | "molecules"
  | "reagents"
  | "target"
  | "start"
  | "stock";

export interface Report {
  ok: true;
  /** The input, trimmed. */
  input: string;
  /** The title after the SMILES, if there was one. */
  name: string | null;
  /** The molecule written back as SMILES. */
  smiles: string;
  /**
   * The canonical SMILES. Each molecule has one canonical SMILES, whichever
   * way the input writes it. It is the canonical SMILES of mini-mol, not
   * that of RDKit.
   */
  canonical: string;
  formula: {
    /** `C8H10N4O2` */
    text: string;
    /** In g/mol. */
    weight: number;
    charge: number;
    elements: { symbol: string; name: string; count: number }[];
  };
  counts: {
    atoms: number;
    implicitHydrogens: number;
    bonds: number;
    rings: number;
    ringSystems: number;
    /** The number of connected components (the parts that `.` separates). */
    parts: number;
  };
  /**
   * The descriptors of mm-descriptors, with the definitions and values of
   * RDKit. Each key is the name of the function that calculates the value,
   * in the order of `Descriptors::entries`. TPSA counts nitrogen and oxygen
   * only. QED uses the mean weights.
   */
  descriptors: Descriptors;
  classification: Classification;
  /** Functional groups, in order of the first atom of each. */
  groups: { kind: string; atoms: number[] }[];
  /**
   * The atoms that are likely to react as nucleophiles and as
   * electrophiles, in atom order. Each list has its own scale, so a score
   * compares sites only within one list. A score is not a reaction rate.
   */
  reactivity: {
    nucleophiles: ReactiveSite[];
    electrophiles: ReactiveSite[];
    /** The atoms of π systems that are too large to score. */
    unscored: number[];
    /** The atoms that can lose a hydrogen, in atom order. */
    acids: Acid[];
    /** The atoms that can gain a hydrogen, in atom order. */
    bases: Base[];
    /**
     * The groups that can leave from a saturated carbon, in order of the
     * carbon and then of the bond.
     */
    leavingGroups: LeavingGroup[];
    /** The environment of each carbon, in atom order. */
    carbons: CarbonEnvironment[];
    /** The C=C bonds that are not in an aromatic ring, and the conjugated dienes. */
    piBonds: {
      /** In order of bond. */
      alkenes: Alkene[];
      dienes: Diene[];
    };
    /**
     * The substituents on the carbons of aromatic rings, in order of ring
     * atom.
     */
    aromaticSubstituents: AromaticSubstituent[];
    /**
     * The rings of 3 to 7 atoms that a nucleophile can close by a bond to an
     * electrophile of the same molecule, in order of nucleophile and then of
     * electrophile.
     */
    ringClosures: RingClosure[];
  };
  atoms: Atom[];
  bonds: Bond[];
  stereo: {
    centres: {
      centre: number;
      label: string;
      /**
       * The neighbours in order. Each entry is an atom index, `H` or `lone
       * pair`.
       */
      neighbours: (number | "H" | "lone pair")[];
      /** The direction of the last three neighbours, viewed from the first. */
      winding: "clockwise" | "anticlockwise";
      /** `seen from C#3: O#5, Cl#6, H run clockwise` */
      text: string;
      atoms: number[];
    }[];
    doubleBonds: {
      bond: number;
      label: string;
      /**
       * One neighbour of each end atom. `geometry` describes these two atoms.
       */
      references: [number, number];
      geometry: "cis" | "trans";
      text: string;
      atoms: number[];
    }[];
    /**
     * The number of `@`, `/` and `\` marks that do not specify a
     * configuration.
     */
    marksNotInterpreted: number;
    /**
     * True if the molecule is a meso compound: it has stated stereocentres
     * and it is the same molecule as its mirror image.
     */
    meso: boolean;
  };
  /**
   * The atoms and double bonds that can have a configuration, whether or
   * not the SMILES states one.
   */
  possibleStereo: {
    centres: { atom: number; label: string; stated: boolean }[];
    doubleBonds: { bond: number; label: string; stated: boolean }[];
    /**
     * The centres and the double bond ends that have no stated configuration.
     */
    atoms: number[];
  };
  rings: {
    index: number;
    size: number;
    atoms: number[];
    bonds: number[];
    ringSystem: number;
    writtenAromatic: boolean;
    huckel: Huckel;
    piElectrons: number | null;
    /** `writtenAromatic` and `huckel` together, as text for a person. */
    aromaticity: string;
  }[];
  ringSystems: {
    index: number;
    atoms: number[];
    bonds: number[];
    rings: number[];
    huckel: Huckel;
    piElectrons: number | null;
    /**
     * The parent that gives the numbering, such as `purine`. Null if there is
     * none.
     */
    numberedAs: string | null;
  }[];
  /** Every set of atom names of the molecule. */
  locants: Numbering[];
  drawing: {
    /** A skeletal formula as SVG, with no background. */
    svg: string;
    /** The length of a bond in the SVG, in SVG units. */
    bondLength: number;
  };
}

export type Huckel = "aromatic" | "not aromatic" | "unknown";

export interface Descriptors {
  /**
   * In g/mol, from RDKit's average atomic weights. `null` if the molecule has
   * an isotope with no known mass.
   */
  molecular_weight: number | null;
  /**
   * The monoisotopic mass, less the mass of the electrons that a charge
   * removes. `null` if `molecular_weight` is `null`.
   */
  exact_mass: number | null;
  heavy_atoms: number;
  /** Atoms that are not carbon or hydrogen. */
  heteroatoms: number;
  formal_charge: number;
  hbond_donors: number;
  hbond_acceptors: number;
  /**
   * Nitrogen and oxygen atoms with hydrogens, as in Lipinski's rule of five.
   */
  lipinski_donors: number;
  /** Nitrogen and oxygen atoms, as in Lipinski's rule of five. */
  lipinski_acceptors: number;
  /** The number of rules of five that the molecule breaks, from 0 to 4. */
  lipinski_violations: number;
  rotatable_bonds: number;
  /** The topological polar surface area, in Å². */
  tpsa: number;
  /** The Wildman-Crippen log P. */
  crippen_log_p: number;
  /** The Wildman-Crippen molar refractivity. */
  crippen_mr: number;
  /** The fraction of carbon atoms that are sp3. */
  fraction_sp3: number;
  /** The relevant cycles. */
  rings: number;
  aromatic_rings: number;
  aromatic_heterocycles: number;
  aromatic_carbocycles: number;
  aliphatic_rings: number;
  aliphatic_heterocycles: number;
  aliphatic_carbocycles: number;
  saturated_rings: number;
  saturated_heterocycles: number;
  saturated_carbocycles: number;
  heterocycles: number;
  /** Tetrahedral atoms that can be stereocentres, stated or not. */
  stereocentres: number;
  unspecified_stereocentres: number;
  /**
   * The quantitative estimate of drug-likeness, from 0 to 1. `null` if the
   * molecular weight is unknown.
   */
  qed: number | null;
}

export interface ReactiveSite {
  atom: number;
  /**
   * The reason for the site: `lone pair`, `carbonyl carbon`, `conjugate
   * acceptor`.
   */
  kind: string;
  /** From 0 to 1. */
  score: number;
  hardness: Hardness;
}

/**
 * An atom that can lose a hydrogen. The pKa is the aqueous value of one
 * published compound of the class.
 */
export interface Acid {
  atom: number;
  /** `carboxylic acid`, `alcohol`, `α to ketone`. */
  class: string;
  pka: number;
  /** The compound and the table that the pKa comes from. */
  source: string;
}

/** An atom that can gain a hydrogen. */
export interface Base {
  atom: number;
  /** `alkoxide`, `amine`, `ketone C=O`. */
  class: string;
  /** The pKa of the conjugate acid. A higher value means a stronger base. */
  conjugateAcid: number;
  /** The compound and the table that the pKa comes from. */
  source: string;
}

/** A group that can leave from a saturated carbon. */
export interface LeavingGroup {
  /** The atom of the group that is bonded to the carbon. */
  atom: number;
  /** The saturated carbon that the group leaves from. */
  carbon: number;
  /** The bond that breaks. */
  bond: number;
  /** What the group becomes when it leaves: `bromide`, `water`, `sulfonate`. */
  kind: string;
  /** Whether the group leaves as written or only after it gains a hydrogen. */
  activation: "as written" | "after protonation";
  /**
   * The pKa of the conjugate acid of the group after it leaves. A lower
   * value means a better leaving group.
   */
  conjugateAcid: number;
  /** The carbons next to `carbon` that have a hydrogen, in atom order. */
  beta: {
    atom: number;
    hydrogens: number;
    /** The substitution of the C=C that an elimination toward this carbon forms. */
    alkene:
      | "unsubstituted"
      | "monosubstituted"
      | "geminal"
      | "cis"
      | "trans"
      | "vicinal"
      | "trisubstituted"
      | "tetrasubstituted";
    /** Whether a hydrogen can be anti-periplanar to the leaving group. */
    antiHydrogen: "present" | "absent" | "unknown";
  }[];
}

/** A C=C bond that is not in an aromatic ring. */
export interface Alkene {
  bond: number;
  /** The two carbons of the bond. */
  atoms: [number, number];
  /** `C#1=C#2` */
  label: string;
  /** The number and the positions of the substituents on the two carbons. */
  substitution:
    | "unsubstituted"
    | "monosubstituted"
    | "geminal"
    | "cis"
    | "trans"
    | "vicinal"
    | "trisubstituted"
    | "tetrasubstituted";
  /**
   * Whether the groups conjugated with the bond make it rich or poor in
   * electrons.
   */
  polarity: "electron-poor" | "neutral" | "electron-rich";
}

/** Two C=C bonds joined by a single bond between carbons. */
export interface Diene {
  /**
   * The four carbons, in order along the chain. The second and the third
   * are bonded by the single bond.
   */
  atoms: [number, number, number, number];
  /**
   * Whether the diene can take the s-cis conformation that the Diels–Alder
   * reaction needs.
   */
  sCis: "locked s-cis" | "can turn to s-cis" | "held s-trans";
}

/**
 * A substituent on a carbon of an aromatic ring, with its textbook effect on
 * electrophilic aromatic substitution.
 */
export interface AromaticSubstituent {
  /** The carbon of the aromatic ring. */
  ringAtom: number;
  /** The first atom of the substituent, bonded to `ringAtom`. */
  atom: number;
  /** `ringAtom`, then `atom`. */
  atoms: [number, number];
  /** The effect on the rate, relative to benzene. */
  effect:
    | "strongly activating"
    | "moderately activating"
    | "weakly activating"
    | "weakly deactivating"
    | "moderately deactivating"
    | "strongly deactivating";
  /** The ring positions where the substituent directs an electrophile. */
  directs: "ortho, para" | "meta";
}

/** A ring that a nucleophile can close by a bond to an electrophile. */
export interface RingClosure {
  nucleophile: number;
  electrophile: number;
  /** The nucleophile, then the electrophile. */
  atoms: [number, number];
  /** The size of the ring that forms, from 3 to 7. */
  size: number;
  /** The class by Baldwin's rules, with the size: `5-exo-tet`. */
  mode: string;
  /** Whether Baldwin's rules state that the closure is favoured. */
  favoured: boolean;
}

/** The environment of a carbon. */
export interface CarbonEnvironment {
  atom: number;
  class: "saturated" | "vinylic" | "aryl" | "alkynyl" | "heteroatom";
  /** The number of carbon neighbours of a saturated carbon, or `null`. */
  substitution: "methyl" | "primary" | "secondary" | "tertiary" | "quaternary" | null;
  /**
   * The groups next to a saturated carbon: `allylic`, `benzylic`,
   * `propargylic`, `α to C=O`, `α to a heteroatom`.
   */
  adjacent: string[];
  /** Whether a saturated carbon is a bridgehead of a bridged ring system. */
  bridgehead: boolean;
}

export interface Atom {
  index: number;
  /** `N#2` */
  label: string;
  symbol: string;
  /** The element's name: `nitrogen`. */
  element: string;
  atomicNumber: number;
  atomicWeight: number;
  electronegativity: number | null;
  charge: number;
  /** Its Gasteiger partial charge, in elementary charges. */
  partialCharge: number;
  /**
   * Its formal oxidation state: its charge if the two electrons of each bond
   * go to the more electronegative atom, by Pauling's values.
   */
  oxidationState: number;
  /** A mass number, if one is stated. */
  isotope: number | null;
  /** The number of implicit hydrogens. */
  hydrogens: number | null;
  /** The number of atoms that it is bonded to. */
  degree: number;
  /** The sum of its bond orders and its implicit hydrogens. */
  bondSum: number;
  hybridisation: "s" | "sp" | "sp2" | "sp3" | null;
  lonePairs: number | null;
  /** `sp2 (σ, σ, lone pair) p (π)` */
  orbitals: string | null;
  /**
   * The electron configuration of the atom as an ion with its formal charge:
   * `[Ar] 3d6`.
   */
  configuration: string | null;
  aromatic: boolean;
  inRing: boolean;
  rings: number[];
  /** The index of its connected component. */
  part: number;
  neighbours: number[];
  stereocentre: boolean;
  /**
   * The CIP label of the stated configuration: `R`, `S`, `r` or `s`. It is
   * null if the atom has no stated configuration, or if the CIP rules cannot
   * rank its neighbours.
   */
  cip: "R" | "S" | "r" | "s" | null;
  /**
   * Atoms with the same class are equivalent by a symmetry of the
   * molecule, stereo included. The class is the lowest canonical rank of
   * its atoms.
   */
  symmetryClass: number;
  /** The full names of the atom: `purine.N9`, `S2.OG`. */
  names: string[];
  /** The atom as the SMILES writes it. */
  written: {
    /** The byte offset of the atom in `input`, in UTF-8. */
    offset: number;
    /** Its class, as in `[CH3:1]`. */
    class: number | null;
    /** `@`, `@@` or an extended form. */
    chirality: string | null;
  };
  /** The position of the atom in the SVG, in SVG units. */
  x: number;
  y: number;
}

export interface Bond {
  index: number;
  atoms: [number, number];
  /** `C#1=O#2` */
  label: string;
  order: 1 | 2 | 3;
  aromatic: boolean;
  inRing: boolean;
  ringSystem: number | null;
  stereo: {
    geometry: "cis" | "trans";
    /**
     * The CIP label: `E`, `Z`, `seqCis` or `seqTrans`. It is null if the CIP
     * rules cannot rank the neighbours of an end atom.
     */
    cip: "E" | "Z" | "seqCis" | "seqTrans" | null;
    references: [number, number];
  } | null;
  /** The wedge that shows a tetrahedral centre at one end of the bond. */
  wedge: { style: "solid" | "hashed"; narrow: number } | null;
  written: {
    direction: "/" | "\\" | null;
    ringClosure: number | null;
  };
}

export interface Numbering {
  /**
   * `ring`: a ring system numbered as its parent. `residue` or `nucleotide`:
   * the atom names of a unit of a chain.
   */
  kind: "ring" | "residue" | "nucleotide";
  /** `purine`, `pyridine(2)`, `S2` */
  name: string;
  ringSystem: number | null;
  atoms: number[];
  entries: {
    /** `9`, `OG` */
    locant: string;
    /** `purine.N9`, `S2.OG`: the name that `mm locate` prints. */
    name: string;
    atom: number;
    label: string;
  }[];
}

export type Classification =
  | (Classified<"amino acid" | "amino acid residue"> & { is: string; residue: Residue })
  | (Classified<"peptide"> & { sequence: string; cyclic: boolean; residues: Residue[] })
  | (Classified<"nucleic acid"> & {
      type: "DNA" | "RNA";
      sequence: string;
      cyclic: boolean;
      complement: string;
      reverseComplement: string;
      rna: string;
      /**
       * The translation with the standard genetic code, from the first base.
       * Null if there are fewer than three bases.
       */
      translation: string | null;
      nucleotides: Nucleotide[];
    })
  | (Classified<"saccharide"> & {
      /** The name of the saccharide, if it has one. */
      is?: string;
      units: Monosaccharide[];
      links: {
        /** Indices into `units`. */
        from: number;
        fromCarbon: number;
        to: number;
        toCarbon: number;
        oxygen: number;
        text: string;
        atoms: number[];
      }[];
    })
  | (Classified<"fatty acid"> & { is: string; chains: [FattyAcid] })
  | (Classified<"glyceride"> & { glycerol: number[]; chains: FattyAcid[] })
  | (Classified<"phospholipid"> & {
      is: string | null;
      head: string;
      glycerol: number[];
      phosphorus: number;
      chains: FattyAcid[];
    })
  | Classified<"steroid">
  | {
      kind: "other";
      summary: string;
      /**
       * The compound class from its functional groups, such as `alcohol`. Null
       * if there is none.
       */
      class: string | null;
    };

interface Classified<Kind> {
  kind: Kind;
  /** A description for a person: `cyclic peptide, 5 residues`. */
  summary: string;
  atoms: number[];
}

export interface Residue {
  /** `X` if it is not one of the twenty. */
  letter: string;
  /** `D-phosphoserine, a form of serine (Ser, S)` */
  name: string;
  /** `phosphoserine` */
  form: string;
  aminoAcid: { name: string; code: string; letter: string } | null;
  variant: string | null;
  chirality: Hand;
  nEnd: string;
  cEnd: string;
  nMethyl: boolean;
  modified: boolean;
  capped: boolean;
  sideChainCharge: number;
  nitrogen: number;
  alpha: number;
  carbonyl: number;
  sideChain: number[];
  atoms: number[];
}

export interface Nucleotide {
  /** `N` if its base is not one of the five. */
  letter: string;
  base: string | null;
  sugar: "ribose" | "deoxyribose";
  anomeric: number;
  baseAtoms: number[];
  atoms: number[];
}

export interface Monosaccharide {
  /** `α-D-glucopyranose` */
  name: string;
  /** `aldohexose` */
  class: string;
  sugar: string | null;
  carbonyl: "aldose" | "ketose";
  form: "open" | "furanose" | "pyranose";
  chirality: Hand;
  anomer: "α" | "β" | null;
  /** The numbers of the carbons with no oxygen. */
  deoxy: number[];
  /** The carbon atoms, from carbon 1. */
  carbons: number[];
  oxygens: (number | null)[];
  anomeric: number;
  atoms: number[];
}

export interface FattyAcid {
  name: string | null;
  /** `18:1 (9Z)` */
  shorthand: string;
  text: string;
  /** The carbon atoms, from the carbon of the acid group. */
  carbons: number[];
  doubleBonds: { position: number; geometry: "cis" | "trans" | null }[];
  atoms: number[];
}

export type Hand = "L" | "D" | "unstated" | "achiral";
