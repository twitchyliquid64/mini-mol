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
   * The pace, in steps a second. The default, null, is as fast as the
   * worker can go. A small molecule converges in a few hundred steps, so
   * use a low pace, such as 100, to see it move.
   */
  stepsPerSecond?: number | null;
  /** The time between frames, in milliseconds. The default is 33. */
  frameInterval?: number;
  /** The relaxation stops after this many steps. The default is 100 000. */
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
  /**
   * Changes the pace while the relaxation runs: steps a second, or null
   * for as fast as possible.
   */
  setPace(stepsPerSecond: number | null): void;
  /** Stops the relaxation. `done` then resolves with reason "stopped". */
  stop(): void;
}
