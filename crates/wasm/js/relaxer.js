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
//   const { frame, reason } = await run.done; // reason: "converged", ...
//   run.stop();                                // stops it early
//
// The types are in relaxer.d.ts.

import { RelaxError, SmilesError } from "./mini-mol.js";

/** Where the worker is: beside this file. */
const WORKER = new URL("relax-worker.js", import.meta.url);

/** Where the module is, if the constructor is not told: beside this file. */
const WASM = new URL("mini_mol.wasm", import.meta.url);

/** Runs relaxations in one web worker, one at a time. */
export class Relaxer {
  #worker;
  #wasm;
  #next = 1;
  /** The callbacks of the relaxation in progress, or null. */
  #current = null;

  /**
   * Starts the worker.
   *
   * @param {{ wasm?: string | URL | WebAssembly.Module }} [options]
   *   `wasm`: where the module is, or the compiled module. The default is
   *   `mini_mol.wasm` beside this file.
   */
  constructor({ wasm = WASM } = {}) {
    // A URL object cannot pass to a worker in a message. A string can.
    this.#wasm = wasm instanceof URL ? wasm.href : wasm;
    this.#worker = new Worker(WORKER, { type: "module" });
    this.#worker.addEventListener("message", ({ data }) => this.#receive(data));
    this.#worker.addEventListener("error", (event) => {
      this.#current?.reject(new Error(`the relax worker failed: ${event.message}`));
      this.#current = null;
    });
  }

  /**
   * Starts a relaxation of the molecule that `smiles` writes. Stops the
   * relaxation in progress, if there is one.
   *
   * @param {string} smiles The SMILES, with or without a title after it.
   * @param {import("./relaxer.d.ts").RelaxOptions} [options]
   * @returns {import("./relaxer.d.ts").Run}
   */
  relax(smiles, { onBegin, onFrame, tolerance, stepsPerSecond = null, frameInterval, maxSteps } = {}) {
    if (tolerance !== undefined) {
      checkTolerance(tolerance);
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
      stop: () => this.#worker.postMessage({ type: "stop", id }),
    };
  }

  /** Stops the worker. A relaxation in progress does not finish. */
  terminate() {
    this.#worker.terminate();
    this.#current?.resolve({ frame: null, reason: "stopped" });
    this.#current = null;
  }

  #receive(data) {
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
