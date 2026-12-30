// mini-mol in JavaScript: loads the WebAssembly module built from
// crates/wasm and wraps what it exports.
//
//   import { load } from "./mini-mol.js";
//
//   const mm = await load();
//   const caffeine = mm.describe("Cn1cnc2c1c(=O)n(C)c(=O)n2C caffeine");
//   caffeine.formula.text;          // "C8H10N4O2"
//   caffeine.classification.summary // "other"
//   caffeine.drawing.svg;           // "<svg ..."
//
//   const alcohols = mm.find("[OX2H][CX4]", "OCC(O)CO glycerol");
//   alcohols.matches[0].atoms;      // [0, 1]: the atoms of the molecule
//
//   mm.molfile("CC(=O)O acetic acid"); // a V2000 Molfile in 2D
//
//   const lialh4 = mm.reagent("[Li+].[AlH4-]");
//   lialh4.known;                   // "lithium aluminium hydride"
//   lialh4.roles[0];                // { name: "hydride donor", strength: "strong" }
//
//   const ecfp = mm.fingerprint("CCO", "morgan");
//   ecfp.bits;                      // [80, 222, 294, 807, 1057, 1410]
//   ecfp.info[0].environments[0];   // { atoms: [1], bonds: [], centre: 1, radius: 0 }
//
//   mm.similarity("CCO", "CCN").kinds[0].tanimoto; // 0.333...: Morgan
//
//   const bromide = mm.transform("[C:1][OH]>>[C:1]Br", ["CCO"]);
//   bromide.outcomes[0].products[0].smiles; // "CCBr"
//   mm.reactionSearch("[C:1][OH]>>[C:1]Br", "[CH3:1]O.Br>>[CH3:1]Br.O").matches; // 1
//
//   const found = mm.route("CC(=O)NCc1ccccc1", { start: "CC(=O)O", stock: ["NCc1ccccc1"] });
//   found.routes[0].reactions[0].name; // "amide coupling"
//   const predicted = mm.predict(["NCC(C)N", "CC(=O)O"], { reagents: ["CCN=C=NCCCN(C)C"] });
//   predicted.predictions[0].share; // about 0.86
//   const flask = mm.course(["[Zn]", "3:Cl"]);
//   flask.contents[0];              // { smiles: "[Cl-]", amount: 2, state: "aq", ... }
//
//   const atp = mm.shape(await (await fetch("ATP.cif")).text());
//   atp.atoms[0];                   // { name: "PG", symbol: "P", x: ..., ... }
//
//   const relaxation = mm.relax("C1CCCCC1 cyclohexane", { tolerance: 0.01 });
//   while (relaxation.frame.state === "running") relaxation.step(100);
//   relaxation.frame.energy;        // kcal/mol, at the minimum
//   relaxation.export("sdf");       // the positions as an SDF record
//   relaxation.free();
//
// A relaxation can take seconds. On a web page, run it in a worker with
// `Relaxer` from relaxer.js, so that the page does not stop responding.
//
//   const water = mm.orbitals("O water", { basis: "6-31g*" });
//   water.energy;                   // -76.0..., in hartree
//   const homo = water.surface(water.occupied - 1, { level: 0.05 });
//   homo.meshes[0].triangles;       // a Uint32Array: three vertices each
//   water.free();
//
// A calculation of orbitals can also take seconds. On a web page, run it
// in a worker with `OrbitalsWorker` from orbitals.js.
//
// mini-mol.d.ts declares the type of each report. This file runs in a
// browser and in Node. In Node, give `load` the bytes of the module.

/** The default URL of the module, in the directory of this file. */
const BESIDE = new URL("mini_mol.wasm", import.meta.url);

/**
 * The default convergence tolerance of a relaxation, in kcal/mol/Å: the
 * largest force on any atom at which it converges.
 */
export const DEFAULT_TOLERANCE = 0.01;

/** The default electrostatic term of a relaxation. */
export const DEFAULT_ELECTROSTATICS = "screened";

/**
 * The kinds of fingerprint, in the order of their codes in
 * `mm_fingerprint`.
 */
export const KINDS = ["morgan", "feature-morgan", "atom-pairs", "torsions", "maccs", "paths"];

/** The codes of the electrostatic terms of `mm_relax_start`. */
const ELECTROSTATICS = { none: 0, vacuum: 1, screened: 2 };

/** The codes of the basis sets of `mm_qm_start`. */
const BASES = { "sto-3g": 0, "6-31g": 1, "6-31g*": 2, "cc-pvdz": 3, "def2-tzvp": 4, "cc-pvtz": 5 };

/** The names of the basis sets that `MiniMol.orbitals` accepts. */
export const BASIS_SETS = Object.keys(BASES);

/**
 * The default level of the surface of the density, in electrons per
 * cubic bohr. It gives a surface near the van der Waals surface.
 */
export const DENSITY_LEVEL = 0.002;

/**
 * The default level of the surface of the spin density, in electrons per
 * cubic bohr.
 */
export const SPIN_DENSITY_LEVEL = 0.005;

/**
 * The codes of the correlation methods of `mm_qm_start`, for each option
 * of `orbitals` and each of its values.
 */
const CORRELATION = {
  mp2: { frozen: 1, all: 2 },
  ccsd: { frozen: 3, all: 4 },
  ccsdT: { frozen: 5, all: 6 },
};

/** The codes of the spins of the orbitals of `mm_qm_surface`. */
const SPINS = { alpha: 0, beta: 1 };

/** The default level of the surface of an orbital, in bohr^−3/2. */
export const ORBITAL_LEVEL = 0.05;

/** The default distance between the points of the lattice of a surface, in ångströms. */
export const DEFAULT_SPACING = 0.2;

/** The codes of the file formats of `mm_relax_export`. */
const EXPORTS = { sdf: 0, xyz: 1 };

/** The size in bytes of the length prefix of a result. */
const HEADER = 4;

/** The error when a SMILES string cannot be read. */
export class SmilesError extends Error {
  /**
   * @param {string} input The SMILES that could not be read.
   * @param {{message: string, offset: number, column: number, pointed: string}} error
   */
  constructor(input, error) {
    super(error.message);
    this.name = "SmilesError";
    /** The SMILES that could not be read, trimmed. */
    this.input = input;
    /** The byte offset of the error in `input`, in UTF-8. */
    this.offset = error.offset;
    /** The column of the error in `input`, in characters. */
    this.column = error.column;
    /**
     * The message, then the SMILES on the next line, then a caret under
     * the position of the error.
     */
    this.pointed = error.pointed;
  }
}

/** The error when a SMARTS pattern cannot be read. */
export class SmartsError extends Error {
  /**
   * @param {string} input The pattern that could not be read.
   * @param {{message: string, offset: number, column: number, pointed: string}} error
   */
  constructor(input, error) {
    super(error.message);
    this.name = "SmartsError";
    /** The pattern that could not be read, trimmed. */
    this.input = input;
    /** The byte offset of the error in `input`, in UTF-8. */
    this.offset = error.offset;
    /** The column of the error in `input`, in characters. */
    this.column = error.column;
    /**
     * The message, then the pattern on the next line, then a caret under
     * the position of the error.
     */
    this.pointed = error.pointed;
  }
}

/** The error when a Molfile cannot be read. */
export class MolfileError extends Error {
  /**
   * @param {string} input The Molfile that could not be read.
   * @param {{message: string, line: number}} error
   */
  constructor(input, error) {
    super(`line ${error.line}: ${error.message}`);
    this.name = "MolfileError";
    /** The Molfile that could not be read. */
    this.input = input;
    /** The line of `input` with the problem, counted from 1. */
    this.line = error.line;
  }
}

/** The error when a CIF file has no component with 3D coordinates. */
export class ShapeError extends Error {
  /** @param {string} message */
  constructor(message) {
    super(message);
    this.name = "ShapeError";
  }
}

/** The error when a valid SMILES string gives no relaxation. */
export class RelaxError extends Error {
  /**
   * @param {string} input The SMILES of the molecule, trimmed.
   * @param {string} message
   */
  constructor(input, message) {
    super(message);
    this.name = "RelaxError";
    /** The SMILES of the molecule, trimmed. */
    this.input = input;
  }
}

/**
 * Makes the error for a report of `mm_relax_start` that has `ok` false:
 * a `SmilesError` if the input is not SMILES, otherwise a `RelaxError`.
 */
export function relaxError(report) {
  return "offset" in report.error
    ? new SmilesError(report.input, report.error)
    : new RelaxError(report.input, report.error.message);
}

/** The error when a valid SMILES string gives no calculation of orbitals. */
export class OrbitalsError extends Error {
  /**
   * @param {string} input The SMILES of the molecule, trimmed.
   * @param {string} message
   */
  constructor(input, message) {
    super(message);
    this.name = "OrbitalsError";
    /** The SMILES of the molecule, trimmed. */
    this.input = input;
  }
}

/**
 * Makes the error for a report of `mm_qm_start` that has `ok` false: a
 * `SmilesError` if the input is not SMILES, otherwise an `OrbitalsError`.
 */
export function orbitalsError(report) {
  return "offset" in report.error
    ? new SmilesError(report.input, report.error)
    : new OrbitalsError(report.input ?? "", report.error.message);
}

/**
 * A Hartree–Fock calculation of a molecule. Make one with
 * `MiniMol.orbitals`. `surface` returns the surface of the density or of
 * one orbital. Call `free` at the end: the calculation holds memory in
 * the module until then.
 */
export class Calculation {
  #surface;
  #free;
  #handle;

  /** @internal Use `MiniMol.orbitals`. */
  constructor(report, { surface, free }) {
    this.#handle = report.handle;
    this.#surface = surface;
    this.#free = free;
    const { ok, handle, ...rest } = report;
    Object.assign(this, rest);
  }

  /**
   * Returns the surfaces where `field` has the value `level`. The density
   * gives one mesh. An orbital and the spin density give two: the
   * positive values, then the negative values.
   *
   * @param {"density" | "spin density" | number} field `"density"`,
   *   `"spin density"` (the alpha density minus the beta density), or
   *   the index of an orbital in `orbitals`.
   * @param {{ level?: number, spacing?: number, potential?: boolean, spin?: "alpha" | "beta" }} [options]
   *   `level`: the value on the surface. The default is 0.002 electrons
   *   per cubic bohr for the density, 0.005 for the spin density, and
   *   0.05 bohr^−3/2 for an orbital. `spacing`: the distance between the
   *   points of the lattice, in ångströms, at least 0.1. The default is
   *   0.2. `potential`: for the density, also calculate the electrostatic
   *   potential at each vertex. `spin`: for an orbital, `"alpha"` (the
   *   default, `orbitals`) or `"beta"` (`beta.orbitals`). The two spins
   *   have the same orbitals in the restricted method.
   * @returns {import("./mini-mol.d.ts").Surface}
   * @throws {RangeError} If there is no such orbital or spin, the level
   *   is not positive, the spacing is less than 0.1, or `potential` is
   *   true for a field other than the density.
   */
  surface(field = "density", { level, spacing = DEFAULT_SPACING, potential = false, spin = "alpha" } = {}) {
    const density = field === "density";
    const spinDensity = field === "spin density";
    if (!density && !spinDensity && !Number.isInteger(field)) {
      throw new RangeError(`the field must be "density", "spin density" or the index of an orbital, not ${field}`);
    }
    if (potential && !density) {
      throw new RangeError("the potential is only for the surface of the density");
    }
    const spinCode = SPINS[spin];
    if (spinCode === undefined) {
      throw new RangeError(`the spin must be "alpha" or "beta", not ${spin}`);
    }
    level ??= density ? DENSITY_LEVEL : spinDensity ? SPIN_DENSITY_LEVEL : ORBITAL_LEVEL;
    const code = density ? (potential ? -2 : -1) : spinDensity ? -3 : field;
    const report = this.#surface(this.#live(), code, spinCode, level, spacing);
    if (!report.ok) {
      throw new RangeError(report.error.message);
    }
    const { ok, meshes, ...rest } = report;
    return {
      ...rest,
      meshes: meshes.map((mesh) => ({
        sign: mesh.sign,
        positions: new Float32Array(mesh.positions),
        normals: new Float32Array(mesh.normals),
        triangles: new Uint32Array(mesh.triangles),
        potential: mesh.potential === null ? null : new Float32Array(mesh.potential),
      })),
    };
  }

  /** Frees the calculation's memory. A second call does nothing. */
  free() {
    if (this.#handle !== null) {
      this.#free(this.#handle);
      this.#handle = null;
    }
  }

  /** Returns the handle, or throws if the calculation is freed. */
  #live() {
    if (this.#handle === null) {
      throw new Error("the calculation is freed");
    }
    return this.#handle;
  }

  [Symbol.dispose]() {
    this.free();
  }
}

/**
 * An energy minimisation of a molecule in progress. Make one with
 * `MiniMol.relax`. Each call to `step` moves the atoms towards the
 * nearest energy minimum. Call `free` at the end: the relaxation holds
 * memory in the module until then.
 */
export class Relaxation {
  #calls;
  #handle;

  /** @internal Use `MiniMol.relax`. */
  constructor(report, calls) {
    this.#handle = report.handle;
    this.#calls = calls;
    /** The SMILES, trimmed. */
    this.input = report.input;
    /** The title after the SMILES, if there was one. */
    this.name = report.name;
    /** The formula, with every hydrogen. */
    this.formula = report.formula;
    /** Every atom. The added hydrogens are at the end of the list. */
    this.atoms = report.atoms;
    this.bonds = report.bonds;
    /** The electrostatic term: `"none"`, `"vacuum"` or `"screened"`. */
    this.electrostatics = report.electrostatics;
    /** The latest frame. */
    this.frame = report.frame;
  }

  /**
   * Takes up to `steps` steps and returns the new frame. Takes none once
   * the state is no longer `"running"`.
   *
   * @param {number} [steps]
   * @returns {import("./mini-mol.d.ts").Frame}
   */
  step(steps = 100) {
    return this.#update(this.#calls.step(this.#live(), steps));
  }

  /**
   * Changes the tolerance and returns the frame, with the state for the
   * new tolerance. A relaxation that has converged runs again if the
   * largest force is above the new tolerance.
   *
   * @param {number} tolerance In kcal/mol/Å.
   * @returns {import("./mini-mol.d.ts").Frame}
   * @throws {RelaxError} If `tolerance` is not a positive number.
   */
  setTolerance(tolerance) {
    const report = this.#calls.setTolerance(this.#live(), tolerance);
    if (!report.ok) {
      throw new RelaxError(this.input, report.error.message);
    }
    return this.#update(report);
  }

  /**
   * Returns the current positions of the atoms as the text of a file, with
   * the title of the SMILES.
   *
   * @param {"sdf" | "xyz"} format `"sdf"`: an SDF record with the bonds.
   *   `"xyz"`: an XYZ frame with only the elements and the positions.
   * @returns {string}
   * @throws {RangeError} If `format` is not `"sdf"` or `"xyz"`.
   */
  export(format) {
    const code = EXPORTS[format];
    if (code === undefined) {
      throw new RangeError(`the format must be "sdf" or "xyz", not ${format}`);
    }
    const report = this.#calls.export(this.#live(), code);
    if (!report.ok) {
      throw new Error(report.error.message);
    }
    return report.text;
  }

  /** Frees the relaxation's memory. A second call does nothing. */
  free() {
    if (this.#handle !== null) {
      this.#calls.free(this.#handle);
      this.#handle = null;
    }
  }

  /** Returns the handle, or throws if the relaxation is freed. */
  #live() {
    if (this.#handle === null) {
      throw new Error("the relaxation is freed");
    }
    return this.#handle;
  }

  /** Keeps the frame of a report from the module, and returns it. */
  #update(report) {
    if (!report.ok) {
      throw new Error(report.error.message);
    }
    this.frame = report.frame;
    return this.frame;
  }

  [Symbol.dispose]() {
    this.free();
  }
}

/** A loaded module. Use `load` to make one. */
export class MiniMol {
  #exports;
  #encoder = new TextEncoder();
  #decoder = new TextDecoder();

  /** @param {WebAssembly.Instance} instance */
  constructor(instance) {
    this.#exports = instance.exports;
  }

  /**
   * Reads a SMILES string, with or without a title after it, and returns
   * a report on the molecule: its formula, atoms, bonds, stereo and rings,
   * its classification, the names of its atoms, and a drawing.
   *
   * The input can also be a V2000 Molfile. The report then describes the
   * molecule of the file, and its `input` is the SMILES of that molecule
   * with the title of the file after it.
   *
   * The input can also be a sequence after a prefix: `peptide:`,
   * `cyclo:` (a cyclic peptide), `dna:` or `rna:`, as in
   * `peptide:YGGFL Leu-enkephalin`. The report then describes the built
   * molecule, and its `input` is the SMILES of that molecule with the
   * title after it. An error in the sequence is a `SmilesError`, with its
   * position in the input.
   *
   * @param {string} input The SMILES, as `mm` takes it: `CCO ethanol`, the
   *   text of a Molfile, or a sequence after its prefix.
   * @returns {import("./mini-mol.d.ts").Report}
   * @throws {SmilesError} If `input` is not SMILES or a valid sequence.
   * @throws {MolfileError} If `input` is a Molfile that cannot be read.
   */
  describe(input) {
    const report = this.#call("mm_describe", input);
    if (!report.ok) {
      throw "line" in report.error
        ? new MolfileError(report.input, report.error)
        : new SmilesError(report.input, report.error);
    }
    return report;
  }

  /**
   * Reads a SMILES string, with or without a title after it, and writes a
   * V2000 Molfile of the molecule in 2D, with the coordinates of the
   * drawing that `describe` makes. The title of the SMILES is the title of
   * the file.
   *
   * @param {string} input The SMILES: `CC(=O)O acetic acid`.
   * @returns {string} The text of the Molfile.
   * @throws {SmilesError} If `input` is not SMILES.
   * @throws {Error} If the molecule has more than 999 atoms or bonds.
   */
  molfile(input) {
    const report = this.#call("mm_molfile", input);
    if (!report.ok) {
      throw "offset" in report.error
        ? new SmilesError(report.input, report.error)
        : new Error(report.error.message);
    }
    return report.molfile;
  }

  /**
   * Finds a SMARTS pattern in the molecule of a SMILES string. The
   * aromaticity of the molecule comes from Hückel's rule, so a molecule
   * written with alternating single and double bonds matches an aromatic
   * pattern.
   *
   * @param {string} pattern The SMARTS: `[OX2H][CX4]`.
   * @param {string} input The SMILES, as `mm` takes it: `OCC(O)CO glycerol`.
   * @param {{ all?: boolean, stereo?: boolean }} [options]
   *   `all`: list every map from the pattern's atoms to the molecule's,
   *   not one for each set of atoms. `stereo`: also test the chirality
   *   and double bond geometry that the pattern specifies.
   * @returns {import("./mini-mol.d.ts").Found}
   * @throws {SmartsError} If `pattern` is not SMARTS. Its `part` is
   *   `"smarts"`.
   * @throws {SmilesError} If `input` is not SMILES. Its `part` is
   *   `"smiles"`.
   */
  find(pattern, input, { all = false, stereo = false } = {}) {
    const flags = (all ? 1 : 0) | (stereo ? 2 : 0);
    const found = this.#call("mm_find", [pattern, input], flags);
    if (!found.ok) throw MiniMol.#reportError(found);
    return found;
  }

  /**
   * Runs a transform, written as a reaction SMARTS, on molecules. The
   * rules are those of RDKit's `RunReactants`: an atom with a class such
   * as `:1` on both sides is kept and changed, a reactant template atom
   * with no class on the product side is removed, and a product template
   * atom with no class on the reactant side is added.
   *
   * @param {string} pattern The reaction SMARTS: `[C:1][OH]>>[C:1]Br`.
   * @param {string[]} reactants One SMILES for each reactant template, in
   *   the order of the templates.
   * @returns {import("./mini-mol.d.ts").Transformed}
   * @throws {SmartsError} If `pattern` is not a reaction SMARTS.
   * @throws {SmilesError} If a reactant is not SMILES.
   * @throws {Error} If the pattern is not a valid transform, or if the
   *   number of reactants is not the number of reactant templates.
   */
  transform(pattern, reactants) {
    const report = this.#call("mm_transform", [pattern, reactants.join("\n")]);
    if (!report.ok) throw MiniMol.#reportError(report);
    return report;
  }

  /**
   * Finds a reaction SMARTS in a reaction SMILES. Each template of the
   * pattern must match in one molecule of its role. If a class such as
   * `:1` is on both sides of the pattern, the two atoms that it matches
   * must have the same atom map in the reaction.
   *
   * @param {string} pattern The reaction SMARTS: `[C:1][OH]>>[C:1]Br`.
   * @param {string} reaction The reaction SMILES:
   *   `[CH3:1]O.Br>>[CH3:1]Br.O`.
   * @returns {import("./mini-mol.d.ts").ReactionFound}
   * @throws {SmartsError} If `pattern` is not a reaction SMARTS.
   * @throws {SmilesError} If `reaction` is not a reaction SMILES.
   * @throws {Error} If a class or an atom map occurs two times on one
   *   side.
   */
  reactionSearch(pattern, reaction) {
    const report = this.#call("mm_reaction_search", [pattern, reaction]);
    if (!report.ok) throw MiniMol.#reportError(report);
    return report;
  }

  /**
   * Returns the text of the conditions for the module: one condition on
   * each line, and a line for the solvent if `solvent` is not empty.
   *
   * @param {string[]} conditions
   * @param {string} solvent
   * @returns {string}
   */
  static #conditionLines(conditions, solvent) {
    const stated = solvent.trim();
    return [...conditions, ...(stated ? [`solvent ${stated}`] : [])].join("\n");
  }

  /**
   * Predicts the products of the molecules of a flask, in order of
   * likelihood. The rules are the forward rules of common reactions. A
   * rule runs only if the reagents have the roles that it needs, such as a
   * hydride donor for a reduction. Each prediction has a share and the
   * terms of its score. The terms show why the share is large or small.
   * A share is a fraction inside one competition: the outcomes that use
   * a common molecule of the flask. `competitions` lists them.
   *
   * The rules include inorganic reactions: a metal with an acid, with
   * water or with the salt of another metal, a halogen with a halide, a
   * precipitation, an acid with a hydroxide, an oxide, a carbonate or a
   * sulfite, and a combustion. Each of these gives a balanced
   * equation (`balanced` is `true`), with the coefficient and the state
   * of each species.
   *
   * @param {string[]} molecules The SMILES of the molecules that can react,
   *   in any order.
   * @param {{ reagents?: string[], conditions?: ("heat" | "light" | "ignition")[], solvent?: string, minShare?: number }} [options]
   *   `reagents`: the SMILES of the reagents. `conditions`: the
   *   conditions of the flask. A rule that needs heat, light or ignition
   *   runs only with it. `solvent`: the name of the solvent, such as
   *   `"ethanol"` or `"DMSO"`, or its SMILES. `minShare`: the smallest
   *   share of a prediction to return, 0.01 if not given.
   * @returns {import("./mini-mol.d.ts").Predicted}
   * @throws {SmilesError} If a molecule or a reagent is not SMILES. The
   *   error has a `part` member: `"molecules"` or `"reagents"`. A solvent
   *   that is not a name and not SMILES throws an `Error`.
   */
  predict(molecules, { reagents = [], conditions = [], solvent = "", minShare = 0.01 } = {}) {
    const texts = [molecules.join("\n"), reagents.join("\n"), MiniMol.#conditionLines(conditions, solvent)];
    const report = this.#call("mm_predict", texts, minShare);
    if (!report.ok) throw MiniMol.#reportError(report);
    return report;
  }

  /**
   * Follows the molecules of a flask, each with an amount in moles,
   * through rounds of `predict` until nothing more reacts. In each round,
   * the predictions of a competition divide the material by their shares
   * and run until one of their reactants is used up. A salt in water is
   * in the flask as its ions, a gas that forms leaves the flask, and a
   * proton transfer does not run.
   *
   * @param {string[]} molecules The SMILES of the molecules, each with an
   *   optional amount in moles and a colon before it: `2:Cl` is 2 mol of
   *   HCl, and `Cl` is 1 mol.
   * @param {{ reagents?: string[], conditions?: ("heat" | "light" | "ignition")[], solvent?: string, maxRounds?: number }} [options]
   *   `reagents`: the SMILES of the reagents, which are not used up.
   *   `conditions`: the conditions of the flask. `solvent`: the name or
   *   the SMILES of the solvent. `maxRounds`: the largest number of
   *   rounds, 8 if not given.
   * @returns {import("./mini-mol.d.ts").FlaskCourse}
   * @throws {SmilesError} If a molecule or a reagent is not SMILES. An
   *   amount that is not a number throws an `Error`. Each error has a
   *   `part` member: `"molecules"` or `"reagents"`.
   */
  course(molecules, { reagents = [], conditions = [], solvent = "", maxRounds = 8 } = {}) {
    const texts = [molecules.join("\n"), reagents.join("\n"), MiniMol.#conditionLines(conditions, solvent)];
    const report = this.#call("mm_course", texts, maxRounds);
    if (!report.ok) throw MiniMol.#reportError(report);
    return report;
  }

  /**
   * Finds synthesis routes to a target molecule with a set of common
   * reactions, such as amide coupling and Suzuki coupling, and draws each
   * route as reaction schemes. The search works back from the target
   * until each branch reaches a starting material. The cost of a step is
   * `1 − ln(p)` for the predicted probability p of its product, so a step
   * with a competing site costs more. The cheapest routes come first.
   *
   * @param {string} target The SMILES of the target.
   * @param {{ start?: string, stock?: string[], maxDepth?: number, small?: number, drawReagents?: boolean }} [options]
   *   `start`: the SMILES of a molecule that each route must start from.
   *   `stock`: the SMILES of the other starting materials. `maxDepth`: the
   *   largest number of steps from the target to a starting material, 3
   *   if not given. `small`: a molecule with at most this many heavy
   *   atoms is a starting material too, 6 if not given. `drawReagents`:
   *   draw each reagent as a structure above the arrow, if it has one,
   *   and not as its name. Large catalysts such as Pd(PPh3)4 are always
   *   names.
   * @returns {import("./mini-mol.d.ts").Routes}
   * @throws {SmilesError} If the target, the start or a molecule of the
   *   stock is not SMILES. The error has a `part` member: `"target"`,
   *   `"start"` or `"stock"`.
   * @throws {Error} If there is no target. The error has the `part`
   *   `"target"`.
   */
  route(target, { start = "", stock = [], maxDepth = 3, small = 6, drawReagents = false } = {}) {
    const flags = drawReagents ? 1 : 0;
    const report = this.#call("mm_route", [target, start, stock.join("\n")], maxDepth, small, flags);
    if (!report.ok) throw MiniMol.#reportError(report);
    return report;
  }

  /**
   * Returns the error for a failed report. The error is a `SmartsError`
   * if the SMARTS is wrong, a `SmilesError` if the report gives the
   * position of the error in a SMILES, and an `Error` otherwise. If the
   * report names the input that is wrong, the `part` member of the error
   * has that name.
   */
  static #reportError(report) {
    const positioned = typeof report.error === "object" && "offset" in report.error;
    const error = report.part === "smarts"
      ? new SmartsError(report.input, report.error)
      : positioned
        ? new SmilesError(report.input, report.error)
        : new Error(report.error.message);
    if (report.part !== undefined) error.part = report.part;
    return error;
  }

  /**
   * Standardises the molecule of a SMILES string with RDKit's rules, and
   * lists its tautomers. The result has the super parent, the molecule
   * after each operation that gives the super parent, and the tautomers
   * of the input with their scores and a drawing of each. A molecule
   * with many tautomers can take some seconds.
   *
   * @param {string} input The SMILES, as `mm` takes it: `[Na+].[O-]c1ccccn1`.
   * @returns {import("./mini-mol.d.ts").Standardised}
   * @throws {SmilesError} If `input` is not SMILES.
   */
  standardise(input) {
    const report = this.#call("mm_standardise", input);
    if (!report.ok) {
      throw new SmilesError(report.input, report.error);
    }
    return report;
  }

  /**
   * Takes a molecule apart: its Murcko scaffold, the generic framework
   * of the scaffold, and its RECAP and BRICS fragments, each as canonical
   * SMILES with a drawing. A wildcard atom in a fragment is an attachment
   * point: the place where a bond was cut. The rules are those of RDKit.
   *
   * @param {string} input The SMILES, as `mm` takes it: `CC(=O)Nc1ccc(O)cc1`.
   * @returns {import("./mini-mol.d.ts").Fragments}
   * @throws {SmilesError} If `input` is not SMILES.
   */
  fragments(input) {
    const report = this.#call("mm_fragments", input);
    if (!report.ok) {
      throw new SmilesError(report.input, report.error);
    }
    return report;
  }

  /**
   * Finds a core in each molecule of a series and returns the R group of
   * each molecule at each attachment point of the core. In the core, a
   * wildcard atom with a label is an attachment point: `[1*]c1ccccc1`. A
   * substituent on a core atom with no attachment point gets a new label.
   *
   * @param {string} core The SMILES of the core.
   * @param {string[]} molecules The SMILES of the molecules.
   * @param {{ onlyAtLabels?: boolean }} [options]
   *   `onlyAtLabels`: give no R groups to a molecule with a substituent
   *   on a core atom that has no attachment point.
   * @returns {import("./mini-mol.d.ts").RGroups}
   * @throws {SmilesError} If the core or a molecule is not SMILES. The
   *   error has a `part` member: `"core"` or `"molecules"`.
   * @throws {Error} If the core has only attachment points, or has one
   *   label two times. The error has the `part` `"core"`.
   */
  rGroups(core, molecules, { onlyAtLabels = false } = {}) {
    const report = this.#call("mm_r_groups", [core, molecules.join("\n")], onlyAtLabels ? 1 : 0);
    if (!report.ok) throw MiniMol.#reportError(report);
    return report;
  }

  /**
   * Finds the roles of a reagent: its name if it is in the table of named
   * reagents, its roles (base, nucleophile, Brønsted acid, hydride donor,
   * oxidant and others) and its spectator ions.
   *
   * @param {string} input The SMILES, as `mm` takes it: `CC(C)(C)[O-].[K+]`.
   * @returns {import("./mini-mol.d.ts").ReagentReport}
   * @throws {SmilesError} If `input` is not SMILES.
   */
  reagent(input) {
    const report = this.#call("mm_reagent", input);
    if (!report.ok) {
      throw new SmilesError(report.input, report.error);
    }
    return report;
  }

  /**
   * Calculates a fingerprint of the molecule of a SMILES string, with the
   * default options of RDKit, and the atoms of the environments that set
   * each bit. The bits are equal to those of RDKit, except where the
   * aromaticity of Hückel's rule and RDKit's differ.
   *
   * @param {string} input The SMILES, as `mm` takes it: `CCO ethanol`.
   * @param {import("./mini-mol.d.ts").Kind} [kind] The kind: `morgan` by
   *   default.
   * @returns {import("./mini-mol.d.ts").Fingerprint}
   * @throws {SmilesError} If `input` is not SMILES.
   * @throws {RangeError} If `kind` is not one of `KINDS`.
   */
  fingerprint(input, kind = "morgan") {
    const code = KINDS.indexOf(kind);
    if (code < 0) {
      throw new RangeError(`${kind} is not a kind of fingerprint: use one of ${KINDS.join(", ")}`);
    }
    const report = this.#call("mm_fingerprint", input, code);
    if (!report.ok) {
      throw report.input === undefined
        ? new Error(report.error.message)
        : new SmilesError(report.input, report.error);
    }
    return report;
  }

  /**
   * Calculates the similarity of two molecules for each kind of
   * fingerprint, with the Tanimoto, Dice and Tversky measures. The Tversky
   * weights are 1 and 0, so the Tversky similarity is the fraction of the
   * bits of the first molecule that the second also has.
   *
   * @param {string} first The SMILES of the first molecule.
   * @param {string} second The SMILES of the second molecule.
   * @returns {import("./mini-mol.d.ts").Similarity}
   * @throws {SmilesError} If `first` or `second` is not SMILES. Its `part`
   *   is `"first"` or `"second"`.
   * @throws {Error} If a molecule has no fingerprint. Its `part` is
   *   `"first"` or `"second"`.
   */
  similarity(first, second) {
    const report = this.#call("mm_similarity", [first, second]);
    if (!report.ok) throw MiniMol.#reportError(report);
    return report;
  }

  /**
   * Reads a component of the PDB's Chemical Component Dictionary, as the
   * text of its CIF file, and returns the 3D positions of its atoms. The
   * molecule is rotated so that a view along z shows its largest
   * projection. The report also has the bonds, the partial charge of each
   * atom, and the potential of those charges at dots on the surface.
   *
   * @param {string} cif The file's text. Its first component is read.
   * @returns {import("./mini-mol.d.ts").Shape}
   * @throws {ShapeError} If `cif` holds no component with coordinates.
   */
  shape(cif) {
    const shape = this.#call("mm_shape", cif);
    if (!shape.ok) {
      throw new ShapeError(shape.error.message);
    }
    return shape;
  }

  /**
   * Reads a SMILES string, with or without a title after it, and starts
   * an energy minimisation of the molecule by the Universal Force Field.
   * The atoms start at a guess made from the 2D drawing, with every
   * hydrogen added as an atom.
   *
   * The force field has no electrostatic term. The relaxation adds the
   * electrostatic energy between the Gasteiger partial charges of the
   * atoms, which do not change when the atoms move.
   *
   * @param {string} input The SMILES: `C1CCCCC1 cyclohexane`.
   * @param {{ tolerance?: number, electrostatics?: "none" | "vacuum" | "screened" }} [options]
   *   `tolerance`: the relaxation converges when the largest force on any
   *   atom is at or below this value, in kcal/mol/Å. The default is 0.01.
   *   `electrostatics`: `"none"` adds no electrostatic term. `"vacuum"`
   *   uses Coulomb's law in vacuum. `"screened"`, the default, uses a
   *   relative permittivity of 4 multiplied by the distance in ångströms,
   *   which is a simple model of a solvent.
   * @returns {Relaxation}
   * @throws {SmilesError} If `input` is not SMILES.
   * @throws {RangeError} If `electrostatics` is not one of the three names.
   * @throws {RelaxError} If the tolerance is not a positive number, or
   *   there is no 3D guess or no force field parameters for the molecule.
   */
  relax(input, { tolerance = DEFAULT_TOLERANCE, electrostatics = DEFAULT_ELECTROSTATICS } = {}) {
    const code = ELECTROSTATICS[electrostatics];
    if (code === undefined) {
      throw new RangeError(`the electrostatics must be "none", "vacuum" or "screened", not ${electrostatics}`);
    }
    const report = this.#call("mm_relax_start", input, tolerance, code);
    if (!report.ok) {
      throw relaxError(report);
    }
    const { mm_relax_step, mm_relax_set_tolerance, mm_relax_export, mm_relax_free } = this.#exports;
    return new Relaxation(report, {
      step: (handle, steps) => this.#read(mm_relax_step(handle, steps)),
      setTolerance: (handle, value) => this.#read(mm_relax_set_tolerance(handle, value)),
      export: (handle, format) => this.#read(mm_relax_export(handle, format)),
      free: (handle) => mm_relax_free(handle),
    });
  }

  /**
   * Reads a SMILES string, with or without a title after it, and runs a
   * Hartree–Fock calculation of the molecule. The positions of the atoms
   * come from a guess made from the 2D drawing, minimised by the Universal
   * Force Field, with every hydrogen added as an atom. A singlet uses the
   * restricted method unless `unrestricted` is true, and every other
   * multiplicity uses the unrestricted method.
   *
   * @param {string} input The SMILES: `C=C ethene`.
   * @param {{ basis?: "sto-3g" | "6-31g" | "6-31g*" | "cc-pvdz" | "def2-tzvp" | "cc-pvtz", multiplicity?: number, mp2?: "frozen" | "all", ccsd?: "frozen" | "all", ccsdT?: "frozen" | "all", unrestricted?: boolean }} [options]
   *   `basis`: the basis set. The default is `"sto-3g"`, the smallest
   *   and fastest. `multiplicity`: the spin multiplicity, 2S + 1: 1 for a
   *   singlet, 2 for a doublet, 3 for a triplet. The default is the
   *   lowest for the number of electrons: a doublet for a radical.
   *   `mp2`: also calculate the MP2 correlation energy, with the core
   *   electrons frozen (`"frozen"`) or with all electrons (`"all"`). The
   *   default is no MP2. `ccsd`: also calculate the correlation energy of
   *   the coupled-cluster method with single and double excitations, with
   *   the same values as `mp2`. `ccsdT`: also calculate the CCSD(T)
   *   correlation energy, which is CCSD and the perturbative triples
   *   correction, with the same values. The calculation takes at most
   *   one of `mp2`, `ccsd` and `ccsdT`. `unrestricted`: use the
   *   unrestricted method also
   *   for a singlet, for a stretched bond that breaks into two radicals.
   *   The default is false.
   * @returns {Calculation}
   * @throws {SmilesError} If `input` is not SMILES.
   * @throws {RangeError} If `basis` is not one of the names of
   *   `BASIS_SETS`, `multiplicity` is not a positive integer, `mp2`,
   *   `ccsd` or `ccsdT` is not `"frozen"` or `"all"`, or more than one of
   *   the three is given.
   * @throws {OrbitalsError} If there is no 3D guess, the number of
   *   electrons cannot have the multiplicity, the basis set does not cover
   *   an element, or the molecule needs more than 100 Cartesian functions.
   *   Also if the coupled-cluster method is asked for and the molecule
   *   has too many basis functions for it, or its amplitudes do not
   *   converge.
   */
  orbitals(input, { basis = "sto-3g", multiplicity, mp2, ccsd, ccsdT, unrestricted = false } = {}) {
    const code = BASES[basis];
    if (code === undefined) {
      throw new RangeError(`the basis set must be one of ${BASIS_SETS.join(", ")}, not ${basis}`);
    }
    if (multiplicity !== undefined && !(Number.isInteger(multiplicity) && multiplicity >= 1)) {
      throw new RangeError(`the multiplicity must be a positive integer, not ${multiplicity}`);
    }
    const methods = Object.entries({ mp2, ccsd, ccsdT }).filter(([, core]) => core !== undefined);
    if (methods.length > 1) {
      throw new RangeError(`give at most one of mp2, ccsd and ccsdT, not ${methods.map(([name]) => name).join(" and ")}`);
    }
    const correlation = methods.map(([name, core]) => {
      const code = CORRELATION[name][core];
      if (code === undefined) {
        throw new RangeError(`${name} must be "frozen" or "all", not ${core}`);
      }
      return code;
    })[0] ?? 0;
    // The code 0 asks for the lowest multiplicity.
    const report = this.#call("mm_qm_start", input, code, multiplicity ?? 0, correlation, unrestricted ? 1 : 0);
    if (!report.ok) {
      throw orbitalsError(report);
    }
    const { mm_qm_surface, mm_qm_free } = this.#exports;
    return new Calculation(report, {
      surface: (handle, field, spin, level, spacing) => this.#read(mm_qm_surface(handle, field, spin, level, spacing)),
      free: (handle) => mm_qm_free(handle),
    });
  }

  /**
   * Calls the export `name`. Copies each string of `texts` into the memory
   * of the module, and passes it as a pointer and a length. Passes the
   * numbers of `extra` after them. Returns the parsed JSON of the result.
   */
  #call(name, texts, ...extra) {
    const { memory, mm_alloc, mm_free } = this.#exports;
    const inputs = [texts].flat().map((text) => {
      const bytes = this.#encoder.encode(text);
      return { bytes, ptr: mm_alloc(bytes.length) };
    });
    let output;
    try {
      // Any call can grow the memory, and a growth detaches the old views
      // of it. Make a new view each time.
      for (const { bytes, ptr } of inputs) {
        new Uint8Array(memory.buffer, ptr, bytes.length).set(bytes);
      }
      const args = inputs.flatMap(({ bytes, ptr }) => [ptr, bytes.length]);
      output = this.#exports[name](...args, ...extra);
    } finally {
      for (const { bytes, ptr } of inputs) mm_free(ptr, bytes.length);
    }
    return this.#read(output);
  }

  /** Reads the JSON of a result at `output`, and frees the result. */
  #read(output) {
    const { memory, mm_free } = this.#exports;
    const length = new DataView(memory.buffer).getUint32(output, true);
    try {
      const json = new Uint8Array(memory.buffer, output + HEADER, length);
      return JSON.parse(this.#decoder.decode(json));
    } finally {
      mm_free(output, HEADER + length);
    }
  }
}

/**
 * Loads the module.
 *
 * @param {string | URL | Response | Promise<Response> | BufferSource | WebAssembly.Module} [source]
 *   The module: its URL, a response that fetches it, its bytes, or the
 *   compiled module. If `source` is not given, `load` fetches
 *   `mini_mol.wasm` from the directory of this file.
 * @returns {Promise<MiniMol>}
 */
export async function load(source = BESIDE) {
  source = await source;
  if (typeof source === "string" || source instanceof URL) {
    source = await fetch(source);
  }
  let instance;
  if (source instanceof WebAssembly.Module) {
    instance = await WebAssembly.instantiate(source, {});
  } else if (typeof Response !== "undefined" && source instanceof Response) {
    if (!source.ok) {
      throw new Error(`cannot fetch ${source.url}: ${source.status} ${source.statusText}`);
    }
    // Streaming compilation requires the MIME type application/wasm. If
    // the server sends a different type, read the whole response, then
    // compile it.
    const wasm = (source.headers.get("Content-Type") ?? "").startsWith("application/wasm");
    ({ instance } = wasm
      ? await WebAssembly.instantiateStreaming(source, {})
      : await WebAssembly.instantiate(await source.arrayBuffer(), {}));
  } else {
    ({ instance } = await WebAssembly.instantiate(source, {}));
  }
  return new MiniMol(instance);
}
