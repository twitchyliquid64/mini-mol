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
// The shape of a report is written down in mini-mol.d.ts. It runs in a
// browser and in Node alike; in Node, give `load` the module's bytes.

/** Where the module is, if `load` is not told: beside this file. */
const BESIDE = new URL("mini_mol.wasm", import.meta.url);

/**
 * The default convergence tolerance of a relaxation, in kcal/mol/Å: the
 * largest force on any atom at which it converges.
 */
export const DEFAULT_TOLERANCE = 0.01;

/** The codes of the file formats of `mm_relax_export`. */
const EXPORTS = { sdf: 0, xyz: 1 };

/** How many bytes say how long a result is, ahead of it. */
const HEADER = 4;

/** Why a SMILES string could not be read. */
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
    /** Where in `input` the problem was found, in bytes of UTF-8. */
    this.offset = error.offset;
    /** The same, in characters. */
    this.column = error.column;
    /** The message with the SMILES under it and a mark under the place. */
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
    /** Where in `input` the problem was found, in bytes of UTF-8. */
    this.offset = error.offset;
    /** The same, in characters. */
    this.column = error.column;
    /** The message with the pattern under it and a mark under the place. */
    this.pointed = error.pointed;
  }
}

/** Why a Molfile could not be read. */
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

/** Why a file gave no molecule in three dimensions. */
export class ShapeError extends Error {
  /** @param {string} message */
  constructor(message) {
    super(message);
    this.name = "ShapeError";
  }
}

/** Why a molecule could not be relaxed, when its SMILES could be read. */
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
    /** Every atom, the hydrogens added at the end. */
    this.atoms = report.atoms;
    this.bonds = report.bonds;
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

/** The module, loaded. Make one with `load`. */
export class MiniMol {
  #exports;
  #encoder = new TextEncoder();
  #decoder = new TextDecoder();

  /** @param {WebAssembly.Instance} instance */
  constructor(instance) {
    this.#exports = instance.exports;
  }

  /**
   * Reads a SMILES string, with or without a title after it, and says
   * everything about the molecule: its formula, atoms, bonds, stereo and
   * rings, what kind of molecule it is, the names its atoms go by, and a
   * drawing of it.
   *
   * The input can also be a V2000 Molfile. The report then describes the
   * molecule of the file, and its `input` is the SMILES of that molecule
   * with the title of the file after it.
   *
   * @param {string} input The SMILES, as `mm` takes it: `CCO ethanol`, or
   *   the text of a Molfile.
   * @returns {import("./mini-mol.d.ts").Report}
   * @throws {SmilesError} If `input` is not SMILES.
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
   * @throws {SmartsError} If `pattern` is not SMARTS.
   * @throws {SmilesError} If `input` is not SMILES.
   */
  find(pattern, input, { all = false, stereo = false } = {}) {
    const flags = (all ? 1 : 0) | (stereo ? 2 : 0);
    const found = this.#call("mm_find", [pattern, input], flags);
    if (!found.ok) {
      throw found.in === "smarts"
        ? new SmartsError(found.input, found.error)
        : new SmilesError(found.input, found.error);
    }
    return found;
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
   * Reads a component of the PDB's Chemical Component Dictionary, as the
   * text of its CIF file, and says where its atoms are in three
   * dimensions: turned to show as much of the molecule as can be seen
   * from one side, with the bonds between them, each atom's partial
   * charge, and the field of those charges at dots on the surface.
   *
   * @param {string} cif The file's text. Its first component is read.
   * @returns {import("./mini-mol.d.ts").Shape}
   * @throws {ShapeError} If `cif` holds no component with coordinates.
   */
  shape(cif) {
    const shape = this.#call("mm_shape", cif);
    if (!shape.ok) {
      throw new ShapeError(shape.error);
    }
    return shape;
  }

  /**
   * Reads a SMILES string, with or without a title after it, and starts
   * an energy minimisation of the molecule by the Universal Force Field.
   * The atoms start at a guess made from the 2D drawing, with every
   * hydrogen added as an atom.
   *
   * @param {string} input The SMILES: `C1CCCCC1 cyclohexane`.
   * @param {{ tolerance?: number }} [options]
   *   `tolerance`: the relaxation converges when the largest force on any
   *   atom is at or below this value, in kcal/mol/Å. The default is 0.01.
   * @returns {Relaxation}
   * @throws {SmilesError} If `input` is not SMILES.
   * @throws {RelaxError} If the tolerance is not a positive number, or
   *   there is no 3D guess or no force field parameters for the molecule.
   */
  relax(input, { tolerance = DEFAULT_TOLERANCE } = {}) {
    const report = this.#call("mm_relax_start", input, tolerance);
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
   * Calls an export that takes a string, or each string of an array in
   * turn, and the numbers in `extra` after them, and returns JSON.
   */
  #call(name, texts, ...extra) {
    const { memory, mm_alloc, mm_free } = this.#exports;
    const inputs = [texts].flat().map((text) => {
      const bytes = this.#encoder.encode(text);
      return { bytes, ptr: mm_alloc(bytes.length) };
    });
    let output;
    try {
      // The memory can grow on any call, which leaves an old view of it
      // looking at nothing: take a new view each time.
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
 *   Where the module is: its address, a response fetching it, its bytes,
 *   or the module compiled already. Without one, `mini_mol.wasm` beside
 *   this file, fetched.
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
    // Compiling as it arrives wants the server to call it application/wasm.
    // Where it does not, wait for all of it.
    const wasm = (source.headers.get("Content-Type") ?? "").startsWith("application/wasm");
    ({ instance } = wasm
      ? await WebAssembly.instantiateStreaming(source, {})
      : await WebAssembly.instantiate(await source.arrayBuffer(), {}));
  } else {
    ({ instance } = await WebAssembly.instantiate(source, {}));
  }
  return new MiniMol(instance);
}
