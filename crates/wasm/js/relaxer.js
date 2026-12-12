// Energy minimisation of a molecule from SMILES in a web worker, for a web
// page. The worker (relax-worker.js) loads mini-mol and runs the
// minimisation, and the page receives a frame of positions at intervals.
//
//   import { Relaxer } from "./relaxer.js";
//
//   const relaxer = new Relaxer();
//   const run = relaxer.relax("C1CCCCC1 cyclohexane", {
//     onBegin: (report) => setUp(report.atoms, report.bonds),
//     onFrame: (frame) => draw(frame.positions),
//   });
//   run.setPace(100);                          // 100 steps a second
//   run.setTolerance(0.1);                     // converge at 0.1 kcal/mol/Å
//   run.setMaxSteps(Infinity);                 // no step limit
//   const { frame, reason } = await run.done; // reason: "converged", ...
//   run.stop();                                // stops it early
//   const sdf = await run.export("sdf");       // the positions as a file
//
// The types are in relaxer.d.ts.

import { RelaxError, SmilesError } from "./mini-mol.js";

/** The URL of the worker script, in the directory of this file. */
const WORKER = new URL("relax-worker.js", import.meta.url);

/** The default URL of the module, in the directory of this file. */
const WASM = new URL("mini_mol.wasm", import.meta.url);

/** The names of the electrostatic terms that `MiniMol.relax` accepts. */
const ELECTROSTATICS = ["none", "vacuum", "screened"];

/** Runs relaxations in one web worker, one at a time. */
export class Relaxer {
  #worker;
  #wasm;
  #next = 1;
  /** The callbacks of the relaxation in progress, or null. */
  #current = null;
  /** The number of the next export request. */
  #request = 1;
  /** The callbacks of each export that has no reply yet, by request number. */
  #exports = new Map();

  /**
   * Starts the worker.
   *
   * @param {{ wasm?: string | URL | WebAssembly.Module }} [options]
   *   `wasm`: the URL of the module, or the compiled module. The default
   *   is `mini_mol.wasm` in the directory of this file.
   */
  constructor({ wasm = WASM } = {}) {
    // A message to a worker cannot contain a URL object. Convert the URL
    // to a string.
    this.#wasm = wasm instanceof URL ? wasm.href : wasm;
    this.#worker = new Worker(WORKER, { type: "module" });
    this.#worker.addEventListener("message", ({ data }) => this.#receive(data));
    this.#worker.addEventListener("error", (event) => {
      const error = new Error(`the relax worker failed: ${event.message}`);
      this.#current?.reject(error);
      this.#current = null;
      this.#rejectExports(error);
    });
  }

  /**
   * Starts a relaxation of the molecule of `smiles`. Stops the
   * relaxation in progress, if there is one.
   *
   * @param {string} smiles The SMILES, with or without a title after it.
   * @param {import("./relaxer.d.ts").RelaxOptions} [options]
   * @returns {import("./relaxer.d.ts").Run}
   */
  relax(smiles, { onBegin, onFrame, tolerance, electrostatics, stepsPerSecond = null, frameInterval, maxSteps } = {}) {
    if (tolerance !== undefined) {
      checkTolerance(tolerance);
    }
    if (electrostatics !== undefined && !ELECTROSTATICS.includes(electrostatics)) {
      throw new RangeError(`the electrostatics must be "none", "vacuum" or "screened", not ${electrostatics}`);
    }
    if (maxSteps !== undefined) {
      checkMaxSteps(maxSteps);
    }
    this.#current?.resolve({ frame: null, reason: "stopped" });
    const id = this.#next++;
    const done = new Promise((resolve, reject) => {
      this.#current = { id, onBegin, onFrame, resolve, reject };
    });
    this.#worker.postMessage({
      type: "start",
      id,
      smiles,
      wasm: this.#wasm,
      tolerance,
      electrostatics,
      stepsPerSecond,
      frameInterval,
      maxSteps,
    });
    return {
      done,
      setPace: (stepsPerSecond) => this.#worker.postMessage({ type: "pace", id, stepsPerSecond }),
      setTolerance: (value) => {
        checkTolerance(value);
        this.#worker.postMessage({ type: "tolerance", id, tolerance: value });
      },
      setMaxSteps: (value) => {
        checkMaxSteps(value);
        this.#worker.postMessage({ type: "maxSteps", id, maxSteps: value });
      },
      stop: () => this.#worker.postMessage({ type: "stop", id }),
      export: (format) => {
        if (format !== "sdf" && format !== "xyz") {
          throw new RangeError(`the format must be "sdf" or "xyz", not ${format}`);
        }
        const request = this.#request++;
        return new Promise((resolve, reject) => {
          this.#exports.set(request, { resolve, reject });
          this.#worker.postMessage({ type: "export", id, request, format });
        });
      },
    };
  }

  /** Stops the worker. A relaxation in progress does not finish. */
  terminate() {
    this.#worker.terminate();
    this.#current?.resolve({ frame: null, reason: "stopped" });
    this.#current = null;
    this.#rejectExports(new Error("the relax worker is terminated"));
  }

  /** Rejects every export that has no reply yet. */
  #rejectExports(error) {
    for (const { reject } of this.#exports.values()) reject(error);
    this.#exports.clear();
  }

  #receive(data) {
    // A reply to an export can arrive after the relaxation ends.
    if (data.type === "exported") {
      const pending = this.#exports.get(data.request);
      this.#exports.delete(data.request);
      if (data.error === null) {
        pending?.resolve(data.text);
      } else {
        pending?.reject(new Error(data.error));
      }
      return;
    }
    const current = this.#current;
    // A message about an earlier relaxation is out of date.
    if (current === null || current.id !== data.id) {
      return;
    }
    switch (data.type) {
      case "begin":
        current.onBegin?.(data.report);
        break;
      case "frame":
        current.onFrame?.(data.frame);
        break;
      case "done":
        current.onFrame?.(data.frame);
        current.resolve({ frame: data.frame, reason: data.reason });
        this.#current = null;
        break;
      case "error":
        current.reject(toError(data.error));
        this.#current = null;
        break;
    }
  }
}

/**
 * Throws a RangeError if `tolerance` is not a positive, finite number. The
 * module makes the same check, but in the worker its error does not reach
 * the caller of `setTolerance`.
 */
function checkTolerance(tolerance) {
  if (!(Number.isFinite(tolerance) && tolerance > 0)) {
    throw new RangeError(`the tolerance must be a positive, finite force in kcal/mol/Å, not ${tolerance}`);
  }
}

/**
 * Throws a RangeError if `maxSteps` is not a positive integer or
 * Infinity. Infinity is no limit.
 */
function checkMaxSteps(maxSteps) {
  if (!((Number.isInteger(maxSteps) || maxSteps === Infinity) && maxSteps > 0)) {
    throw new RangeError(`the step limit must be a positive integer or Infinity, not ${maxSteps}`);
  }
}

/** Makes an error from the fields that the worker sends. */
function toError(error) {
  switch (error.name) {
    case "SmilesError":
      return new SmilesError(error.input, error);
    case "RelaxError":
      return new RelaxError(error.input, error.message);
    default:
      return new Error(error.message);
  }
}
