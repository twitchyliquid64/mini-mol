// A web worker that runs energy minimisations with mini-mol, so that the
// page that starts them continues to respond. Start it as a module worker.
// relaxer.js starts it and sends it messages. Use `Relaxer` instead of
// this file directly.
//
// The worker runs one relaxation at a time. A new "start" message stops
// the relaxation in progress. The worker keeps the latest relaxation after
// it ends, so that an "export" message can write its positions, and frees
// it on the next "start" message.
//
// Messages to the worker:
//   { type: "start", id, smiles, wasm, tolerance, electrostatics, stepsPerSecond, frameInterval, maxSteps }
//       wasm: the module, as `load` in mini-mol.js takes it: a URL
//       as a string, or a compiled WebAssembly.Module. The worker loads
//       the module once, on the first "start" message.
//       tolerance: the largest force at which the relaxation converges, in
//       kcal/mol/Å. If it is not given, the worker uses the default of
//       mini-mol.js.
//       electrostatics: "none", "vacuum" or "screened". If it is not
//       given, the worker uses the default of mini-mol.js.
//       stepsPerSecond: the pace, or null for as fast as possible.
//       maxSteps: the step limit. Infinity is no limit. If it is not
//       given, the limit is 1 000 000 steps.
//   { type: "pace", id, stepsPerSecond }   changes the pace of a relaxation
//   { type: "tolerance", id, tolerance }   changes its tolerance
//   { type: "maxSteps", id, maxSteps }     changes its step limit
//   { type: "stop", id }
//   { type: "export", id, request, format }
//       format: "sdf" or "xyz". request: a number that the reply repeats.
// Messages from the worker, each with the `id` of its "start" message:
//   { type: "begin", id, report }    the atoms, the bonds and frame 0
//   { type: "frame", id, frame }     after each group of steps
//   { type: "done", id, frame, reason }
//       reason: "converged", "diverged", "maxSteps" or "stopped"
//   { type: "error", id, error }     the relaxation did not start
//   { type: "exported", id, request, text, error }
//       text: the file, or null if the export failed. error: the message
//       if the export failed, otherwise null.
//
// The positions of a frame arrive as a Float64Array: x, y and z of each
// atom in turn.

import { load } from "./mini-mol.js";

/** The module, loaded on the first "start" message. */
let module = null;

/** The relaxation in progress, or null. */
let current = null;

/** The latest relaxation, `{ id, relaxation }`, or null. */
let kept = null;

self.addEventListener("message", ({ data }) => {
  switch (data.type) {
    case "start":
      stop();
      kept?.relaxation.free();
      kept = null;
      begin(data);
      break;
    case "export":
      exportFile(data);
      break;
    case "pace":
      if (current?.id === data.id) {
        current.stepsPerSecond = data.stepsPerSecond;
      }
      break;
    case "tolerance":
      // Store the tolerance in the run. If the relaxation does not exist
      // yet, `start` uses this value.
      if (current?.id === data.id) {
        current.tolerance = data.tolerance;
        current.relaxation?.setTolerance(data.tolerance);
      }
      break;
    case "maxSteps":
      if (current?.id === data.id) {
        current.maxSteps = data.maxSteps;
      }
      break;
    case "stop":
      if (current?.id === data.id) {
        stop();
      }
      break;
  }
});

/** The step limit of a relaxation that is started without one. */
const MAX_STEPS = 1000000;

/** Writes the positions of the kept relaxation and posts the file. */
function exportFile({ id, request, format }) {
  const reply = { request, text: null, error: null };
  if (kept?.id !== id) {
    reply.error = "the relaxation is no longer kept";
  } else {
    try {
      reply.text = kept.relaxation.export(format);
    } catch (error) {
      reply.error = String(error.message ?? error);
    }
  }
  post("exported", id, reply);
}

/** Stops the relaxation in progress, if there is one. */
function stop() {
  if (current !== null) {
    current.stopped = true;
    current = null;
  }
}

/** Starts a relaxation and runs it until it ends or is stopped. */
async function begin({ id, smiles, tolerance, electrostatics, stepsPerSecond, frameInterval, maxSteps = MAX_STEPS, wasm }) {
  // A "pace" message changes `stepsPerSecond` while the loop runs, a
  // "maxSteps" message changes `maxSteps`, and a "tolerance" message
  // changes the tolerance of `relaxation`.
  const run = { id, stopped: false, stepsPerSecond, maxSteps, tolerance, relaxation: null };
  current = run;
  module ??= load(wasm);
  let mm;
  try {
    mm = await module;
  } catch (error) {
    post("error", id, { error: { name: "Error", message: String(error.message ?? error) } });
    return;
  }
  if (run.stopped) {
    return;
  }
  let relaxation;
  try {
    // An option that is undefined gets the default of mini-mol.js.
    relaxation = mm.relax(smiles, { tolerance: run.tolerance, electrostatics });
    run.relaxation = relaxation;
    kept = { id, relaxation };
  } catch (error) {
    post("error", id, { error: describeError(error) });
    current = null;
    return;
  }
  try {
    // The spread copies the public fields of the relaxation, not its
    // handle.
    const { frame, ...report } = { ...relaxation };
    post("begin", id, { report: { ...report, frame: transferable(frame) } });
    await loop(run, relaxation, { frameInterval });
  } finally {
    // The relaxation stays in `kept` for "export" messages.
    run.relaxation = null;
    if (current === run) {
      current = null;
    }
  }
}

/**
 * Takes steps and posts frames until the relaxation ends or is stopped.
 *
 * Without a pace (`run.stepsPerSecond` is null), the loop takes as many
 * steps as fit in `frameInterval` milliseconds, posts a frame, and
 * continues at once. With a pace, the loop counts the steps that are due
 * at that pace since the previous frame, takes them, and waits for the
 * rest of the interval. The count keeps the fraction of a step, so the
 * steps stay evenly spaced when the pace is less than one step for each
 * frame. If the steps that are due
 * take longer than the interval, the loop takes as many as fit and drops
 * the rest, so a slow molecule does not build up a backlog.
 *
 * The loop reads the step limit (`run.maxSteps`) before each group of
 * steps. If the limit decreases to the number of steps taken or below it,
 * the relaxation ends at once.
 */
async function loop(run, relaxation, { frameInterval = 33 }) {
  /** The largest number of steps between two checks of the clock. */
  const chunk = 25;
  /**
   * The number of steps that are due at the pace and not yet taken. The
   * number can have a fraction.
   */
  let due = 0;
  let previous = performance.now();
  for (;;) {
    const started = performance.now();
    const pace = run.stepsPerSecond;
    const maxSteps = run.maxSteps;
    due = pace ? due + (pace * (started - previous)) / 1000 : Infinity;
    previous = started;
    let frame = relaxation.frame;
    const before = frame.steps;
    while (
      frame.state === "running" &&
      frame.steps < maxSteps &&
      due >= 1 &&
      performance.now() - started < frameInterval
    ) {
      const steps = Math.min(chunk, maxSteps - frame.steps, Math.floor(due));
      frame = relaxation.step(steps);
      due -= steps;
    }
    // Keep at most one step that is due. Drop the steps that did not fit in
    // the interval.
    due = pace ? Math.min(due, 1) : 0;
    const reason =
      frame.state !== "running" ? frame.state : frame.steps >= maxSteps ? "maxSteps" : null;
    if (reason !== null) {
      post("done", run.id, { frame: transferable(frame), reason });
      return;
    }
    if (frame.steps > before) {
      post("frame", run.id, { frame: transferable(frame) });
    }
    // Wait, so that a "pace", "stop" or "start" message can arrive.
    const rest = pace ? Math.max(0, frameInterval - (performance.now() - started)) : 0;
    await new Promise((resolve) => setTimeout(resolve, rest));
    if (run.stopped) {
      post("done", run.id, { frame: transferable(relaxation.frame), reason: "stopped" });
      return;
    }
  }
}

/** Returns `frame` with its positions as a Float64Array. */
function transferable(frame) {
  return { ...frame, positions: Float64Array.from(frame.positions) };
}

/** Posts a message, and transfers the buffer of the frame's positions. */
function post(type, id, body) {
  const frame = body.frame ?? body.report?.frame;
  const transfer = frame ? [frame.positions.buffer] : [];
  self.postMessage({ type, id, ...body }, transfer);
}

/** Returns the fields of an error that a message can carry. */
function describeError(error) {
  return {
    name: error.name,
    message: error.message,
    input: error.input,
    offset: error.offset,
    column: error.column,
    pointed: error.pointed,
  };
}
