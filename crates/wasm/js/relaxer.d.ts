// What relaxer.js gives. The report and the frames are declared in
// mini-mol.d.ts.

import type { Frame, RelaxReport } from "./mini-mol.d.ts";

export class Relaxer {
  /**
   * Starts the worker. `wasm` is where the module is, or the compiled
   * module. The default is `mini_mol.wasm` beside relaxer.js.
   */
  constructor(options?: { wasm?: string | URL | WebAssembly.Module });
  /**
   * Starts a relaxation of the molecule that `smiles` writes. Stops the
   * relaxation in progress, if there is one.
   */
  relax(smiles: string, options?: RelaxOptions): Run;
  /** Stops the worker. A relaxation in progress does not finish. */
  terminate(): void;
}

export interface RelaxOptions {
  /** Called once, with the atoms, the bonds and frame 0. */
  onBegin?: (report: RelaxReport & { frame: Frame & { positions: Float64Array } }) => void;
  /** Called with each frame, the last frame included. */
  onFrame?: (frame: Frame & { positions: Float64Array }) => void;
  /**
   * The number of steps for each frame. Without it, the worker takes as
   * many steps as fit in `frameInterval`. Use a small number to see the
   * motion of a small molecule, which otherwise converges in one frame.
   */
  stepsPerFrame?: number;
  /** The time between frames, in milliseconds. The default is 33. */
  frameInterval?: number;
  /** The relaxation stops after this many steps. The default is 20 000. */
  maxSteps?: number;
}

export interface Run {
  /**
   * Resolves when the relaxation ends. `frame` is null if another
   * relaxation replaced this one before it started.
   * Rejects with a SmilesError or a RelaxError if it does not start.
   */
  done: Promise<{
    frame: (Frame & { positions: Float64Array }) | null;
    reason: "converged" | "diverged" | "maxSteps" | "stopped";
  }>;
  /** Stops the relaxation. `done` then resolves with reason "stopped". */
  stop(): void;
}
