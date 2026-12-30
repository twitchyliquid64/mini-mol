// The types of orbitals.js. mini-mol.d.ts declares the report and the
// surfaces.

import type { BasisSet, Core, OrbitalsReport, Surface } from "./mini-mol.d.ts";

/** The error of a request that stops because the worker was terminated. */
export class StoppedError extends Error {}

export class OrbitalsWorker {
  /**
   * Compiles the module. `wasm` is the URL of the module, or the compiled
   * module. The default is `mini_mol.wasm` in the directory of
   * orbitals.js. The worker starts on the first request.
   */
  constructor(options?: { wasm?: string | URL | WebAssembly.Module });
  /**
   * Runs a Hartree–Fock calculation of the molecule of `smiles` in
   * `options.basis` (`"sto-3g"` by default), with the spin
   * `options.multiplicity` (the lowest by default), with MP2, CCSD
   * or CCSD(T) if `options.mp2`, `options.ccsd` or `options.ccsdT` is
   * `"frozen"` or `"all"`, and with the unrestricted
   * method for a singlet if `options.unrestricted` is true. Stops the work
   * in progress.
   * Rejects with a SmilesError, an OrbitalsError or a RangeError, as
   * `MiniMol.orbitals` throws them.
   */
  start(
    smiles: string,
    options?: { basis?: BasisSet; multiplicity?: number; mp2?: Core; ccsd?: Core; ccsdT?: Core; unrestricted?: boolean },
  ): Promise<Timed<OrbitalsReport>>;
  /**
   * Makes the surfaces of `field` for the latest calculation. Rejects
   * with a RangeError, as `Calculation.surface` throws it.
   */
  surface(
    field: "density" | "spin density" | number,
    options?: { level?: number; spacing?: number; potential?: boolean; spin?: "alpha" | "beta" },
  ): Promise<Timed<Surface>>;
  /** Stops the work in progress. Its promises reject with a StoppedError. */
  stop(): void;
  /** Stops the worker. The object cannot be used after this. */
  terminate(): void;
}

/** A result of the worker, and the time of the work in the worker. */
export interface Timed<T> {
  value: T;
  seconds: number;
}
