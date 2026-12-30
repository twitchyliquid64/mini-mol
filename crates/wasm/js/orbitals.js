// Hartree–Fock calculations and their surfaces in a web worker, for a web
// page. The worker (orbitals-worker.js) loads mini-mol, runs the
// calculation and makes the triangles of each surface.
//
//   import { OrbitalsWorker } from "./orbitals.js";
//
//   const orbitals = new OrbitalsWorker();
//   const { value: water } = await orbitals.start("O water", { basis: "6-31g*" });
//   const { value: density } = await orbitals.surface("density");
//   const { value: homo } = await orbitals.surface(water.occupied - 1, { level: 0.05 });
//   draw(homo.meshes);              // positive lobe, then negative lobe
//
// A call into the module cannot stop part way. If a calculation is in
// progress, `start` and `stop` terminate the worker and start a new one.
// The promises of the work that stops reject with a `StoppedError`.
//
// The types are in orbitals.d.ts.

import { OrbitalsError, SmilesError } from "./mini-mol.js";

/** The URL of the worker script, in the directory of this file. */
const WORKER = new URL("orbitals-worker.js", import.meta.url);

/** The default URL of the module, in the directory of this file. */
const WASM = new URL("mini_mol.wasm", import.meta.url);

/** The error of a request that stops because the worker was terminated. */
export class StoppedError extends Error {
  constructor() {
    super("the calculation was stopped");
    this.name = "StoppedError";
  }
}

/** Runs Hartree–Fock calculations in a web worker, one at a time. */
export class OrbitalsWorker {
  /** The compiled module, which each new worker receives. */
  #wasm;
  #worker = null;
  #next = 1;
  /** The callbacks of each request that has no reply yet, by request number. */
  #pending = new Map();

  /**
   * Compiles the module. The worker starts on the first request.
   *
   * @param {{ wasm?: string | URL | WebAssembly.Module }} [options]
   *   `wasm`: the URL of the module, or the compiled module. The default
   *   is `mini_mol.wasm` in the directory of this file.
   */
  constructor({ wasm = WASM } = {}) {
    this.#wasm = wasm instanceof WebAssembly.Module ? Promise.resolve(wasm) : compile(wasm);
  }

  /**
   * Runs a calculation of the molecule of `smiles`. Stops the work in
   * progress, if there is some.
   *
   * @param {string} smiles The SMILES, with or without a title after it.
   * @param {{ basis?: import("./mini-mol.d.ts").BasisSet, multiplicity?: number, mp2?: "frozen" | "all", ccsd?: "frozen" | "all", ccsdT?: "frozen" | "all", unrestricted?: boolean }} [options]
   *   As `MiniMol.orbitals` in mini-mol.js takes them.
   * @returns {Promise<{ value: import("./mini-mol.d.ts").OrbitalsReport, seconds: number }>}
   */
  async start(smiles, { basis = "sto-3g", multiplicity, mp2, ccsd, ccsdT, unrestricted = false } = {}) {
    this.stop();
    const wasm = await this.#wasm;
    return this.#send({ type: "start", smiles, basis, multiplicity, mp2, ccsd, ccsdT, unrestricted, wasm });
  }

  /**
   * Makes the surfaces of `field` for the latest calculation. The worker
   * handles requests in order, so a surface that is requested after
   * `start` is for that calculation.
   *
   * @param {"density" | "spin density" | number} field
   * @param {{ level?: number, spacing?: number, potential?: boolean, spin?: "alpha" | "beta" }} [options]
   *   As `Calculation.surface` in mini-mol.js takes them.
   * @returns {Promise<{ value: import("./mini-mol.d.ts").Surface, seconds: number }>}
   */
  surface(field, { level, spacing, potential = false, spin = "alpha" } = {}) {
    return this.#send({ type: "surface", field, level, spacing, potential, spin });
  }

  /**
   * Stops the work in progress, if there is some. The calculation is lost:
   * call `start` again before `surface`.
   */
  stop() {
    if (this.#pending.size === 0) return;
    this.#worker.terminate();
    this.#worker = null;
    for (const { reject } of this.#pending.values()) reject(new StoppedError());
    this.#pending.clear();
  }

  /** Stops the worker. The object cannot be used after this. */
  terminate() {
    this.stop();
    this.#worker?.terminate();
    this.#worker = null;
  }

  #send(message) {
    const request = this.#next++;
    const worker = this.#ensure();
    return new Promise((resolve, reject) => {
      this.#pending.set(request, { resolve, reject });
      worker.postMessage({ ...message, request });
    });
  }

  /** Returns the worker, and starts it if there is none. */
  #ensure() {
    if (this.#worker === null) {
      const worker = new Worker(WORKER, { type: "module" });
      worker.addEventListener("message", ({ data }) => this.#receive(data));
      worker.addEventListener("error", (event) => {
        const error = new Error(`the orbitals worker failed: ${event.message}`);
        for (const { reject } of this.#pending.values()) reject(error);
        this.#pending.clear();
      });
      this.#worker = worker;
    }
    return this.#worker;
  }

  #receive({ request, ok, value, seconds, error }) {
    const callbacks = this.#pending.get(request);
    if (callbacks === undefined) return;
    this.#pending.delete(request);
    if (ok) callbacks.resolve({ value, seconds });
    else callbacks.reject(rebuilt(error));
  }
}

/** Fetches and compiles the module at `url`. */
async function compile(url) {
  const response = await fetch(url);
  if (!response.ok) {
    throw new Error(`cannot fetch ${response.url}: ${response.status} ${response.statusText}`);
  }
  // Streaming compilation requires the MIME type application/wasm.
  return (response.headers.get("Content-Type") ?? "").startsWith("application/wasm")
    ? WebAssembly.compileStreaming(response)
    : WebAssembly.compile(await response.arrayBuffer());
}

/** Makes an error of the page from the fields of an error of the worker. */
function rebuilt({ name, message, input, offset, column, pointed }) {
  switch (name) {
    case "SmilesError":
      return new SmilesError(input, { message, offset, column, pointed });
    case "OrbitalsError":
      return new OrbitalsError(input, message);
    case "RangeError":
      return new RangeError(message);
    default:
      return new Error(message);
  }
}
