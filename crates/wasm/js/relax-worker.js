// A web worker that runs energy minimisations with mini-mol, so that the
// page that starts them continues to respond. Start it as a module worker.
// relaxer.js starts it and sends it messages. Use `Relaxer` instead of
// this file directly.
//
// The worker runs one relaxation at a time. A new "start" message stops
// the relaxation in progress.
//
// Messages to the worker:
//   { type: "start", id, smiles, wasm, stepsPerFrame, frameInterval, maxSteps }
//       wasm: where the module is, as `load` in mini-mol.js takes it: a URL
//       as a string, or a compiled WebAssembly.Module. The worker loads
//       the module once, on the first "start" message.
//   { type: "stop", id }
// Messages from the worker, each with the `id` of its "start" message:
//   { type: "begin", id, report }    the atoms, the bonds and frame 0
//   { type: "frame", id, frame }     after each group of steps
//   { type: "done", id, frame, reason }
//       reason: "converged", "diverged", "maxSteps" or "stopped"
//   { type: "error", id, error }     the relaxation did not start
//
// The positions of a frame arrive as a Float64Array: x, y and z of each
// atom in turn.

import { load, relaxError } from "./mini-mol.js";

/** The module, loaded on the first "start" message. */
let module = null;

/** The relaxation in progress, or null. */
let current = null;

self.addEventListener("message", ({ data }) => {
  switch (data.type) {
    case "start":
      stop();
      begin(data);
      break;
    case "stop":
      if (current?.id === data.id) {
        stop();
      }
      break;
  }
});

/** Stops the relaxation in progress, if there is one. */
function stop() {
  if (current !== null) {
    current.stopped = true;
    current = null;
  }
}

/** Starts a relaxation and runs it until it ends or is stopped. */
async function begin({ id, smiles, stepsPerFrame, frameInterval, maxSteps, wasm }) {
  const run = { id, stopped: false };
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
    relaxation = mm.relax(smiles);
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
    await loop(run, relaxation, { stepsPerFrame, frameInterval, maxSteps });
  } finally {
    relaxation.free();
    if (current === run) {
      current = null;
    }
  }
}

/**
 * Takes steps and posts frames until the relaxation ends or is stopped.
 * Without `stepsPerFrame`, takes as many steps as fit in `frameInterval`
 * milliseconds. With it, takes that many steps for each frame and waits
 * for the rest of the interval, so that a person can see the motion.
 */
async function loop(run, relaxation, { stepsPerFrame, frameInterval = 33, maxSteps = 20000 }) {
  const chunk = 25;
  for (;;) {
    const started = performance.now();
    let frame = relaxation.frame;
    if (stepsPerFrame) {
      frame = relaxation.step(Math.min(stepsPerFrame, maxSteps - frame.steps));
    } else {
      while (
        frame.state === "running" &&
        frame.steps < maxSteps &&
        performance.now() - started < frameInterval
      ) {
        frame = relaxation.step(Math.min(chunk, maxSteps - frame.steps));
      }
    }
    const reason =
      frame.state !== "running" ? frame.state : frame.steps >= maxSteps ? "maxSteps" : null;
    if (reason !== null) {
      post("done", run.id, { frame: transferable(frame), reason });
      return;
    }
    post("frame", run.id, { frame: transferable(frame) });
    // Wait, so that a "stop" or "start" message can arrive.
    const rest = stepsPerFrame ? Math.max(0, frameInterval - (performance.now() - started)) : 0;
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
