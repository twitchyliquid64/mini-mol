// The types of relaxer.js. mini-mol.d.ts declares the report and the
// frames.

import type { Electrostatics, Frame, RelaxReport } from "./mini-mol.d.ts";

export class Relaxer {
  /**
   * Starts the worker. `wasm` is the URL of the module, or the compiled
   * module. The default is `mini_mol.wasm` in the directory of
   * relaxer.js.
   */
  constructor(options?: { wasm?: string | URL | WebAssembly.Module });
  /**
   * Starts a relaxation of the molecule of `smiles`. Stops the
   * relaxation in progress, if there is one. Throws a RangeError if
   * `options.tolerance` is given and is not a positive, finite number,
   * `options.electrostatics` is given and is not an `Electrostatics`, or
   * `options.maxSteps` is given and is not a positive integer or
   * `Infinity`.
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
   * The pace, in steps a second. The default, null, is as fast as
   * possible. A small molecule converges in a few hundred steps, so
   * use a low pace, such as 100, to see it move.
   */
  stepsPerSecond?: number | null;
  /**
   * The relaxation converges when the largest force on any atom is at or
   * below this value, in kcal/mol/Å. The default is 0.01.
   */
  tolerance?: number;
  /** The electrostatic term of the energy. The default is `"screened"`. */
  electrostatics?: Electrostatics;
  /** The time between frames, in milliseconds. The default is 33. */
  frameInterval?: number;
  /**
   * The relaxation stops after this many steps. The default is
   * 1 000 000. `Infinity` is no limit.
   */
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
  /**
   * Changes the tolerance while the relaxation runs, in kcal/mol/Å. If the
   * largest force is already at or below it, the relaxation converges.
   * After the relaxation ends, this does nothing: start a new one.
   * Throws a RangeError if `tolerance` is not a positive, finite number.
   */
  setTolerance(tolerance: number): void;
  /**
   * Changes the step limit while the relaxation runs. `Infinity` is no
   * limit. If the relaxation has already taken that many steps, it ends
   * with reason "maxSteps". After the relaxation ends, this does nothing:
   * start a new one. Throws a RangeError if `maxSteps` is not a positive
   * integer or `Infinity`.
   */
  setMaxSteps(maxSteps: number): void;
  /** Stops the relaxation. `done` then resolves with reason "stopped". */
  stop(): void;
  /**
   * Resolves with the current positions as the text of a file: an SDF
   * record with the bonds, or an XYZ frame. It works while the relaxation
   * runs and after it ends, until the next relaxation starts. Throws a
   * RangeError if `format` is not "sdf" or "xyz".
   */
  export(format: "sdf" | "xyz"): Promise<string>;
}
