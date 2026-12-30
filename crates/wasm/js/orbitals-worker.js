// A web worker that runs Hartree–Fock calculations with mini-mol and makes
// their surfaces, so that the page that asks for them continues to
// respond. Start it as a module worker. orbitals.js starts it and sends it
// messages. Use `OrbitalsWorker` instead of this file directly.
//
// The worker keeps one calculation. A "start" message frees the previous
// one. The worker handles its messages one at a time, in order.
//
// Messages to the worker:
//   { type: "start", request, smiles, basis, multiplicity, mp2, ccsd, ccsdT,
//     unrestricted, wasm }
//       wasm: the module, as `load` in mini-mol.js takes it. The worker
//       loads the module once, on the first "start" message.
//       basis: a name of BASIS_SETS, such as "sto-3g" or "cc-pvtz".
//       multiplicity: the spin multiplicity, or undefined for the lowest.
//       mp2: "frozen", "all", or undefined for no MP2.
//       ccsd, ccsdT: the same values, for CCSD and for CCSD(T). At most
//       one of mp2, ccsd and ccsdT is defined.
//       unrestricted: true for the unrestricted method also for a singlet.
//   { type: "surface", request, field, level, spacing, potential, spin }
//       field: "density", "spin density" or the index of an orbital.
//       level and spacing can be undefined for the defaults of
//       mini-mol.js. potential: true for the electrostatic potential at
//       each vertex of the density. spin: "alpha" or "beta", for an
//       orbital.
// Messages from the worker, each with the `request` of its message:
//   { request, ok: true, value, seconds }
//       value: the report of the calculation for "start", or the surface
//       for "surface". The arrays of the meshes of a surface are
//       transferred, not copied. seconds: the time of the work.
//   { request, ok: false, error }
//       error: `name`, `message`, and for a SmilesError also `input`,
//       `offset`, `column` and `pointed`.

import { load } from "./mini-mol.js";

/** The module, loaded on the first "start" message. */
let mm = null;

/** The current calculation, or null. */
let calculation = null;

/** The end of the work of the previous messages. */
let queue = Promise.resolve();

self.addEventListener("message", ({ data }) => {
  queue = queue.then(() => handle(data));
});

async function handle(data) {
  const { request } = data;
  try {
    const begun = performance.now();
    switch (data.type) {
      case "start": {
        mm ??= await load(data.wasm);
        calculation?.free();
        calculation = null;
        calculation = mm.orbitals(data.smiles, {
          basis: data.basis,
          multiplicity: data.multiplicity,
          mp2: data.mp2,
          ccsd: data.ccsd,
          ccsdT: data.ccsdT,
          unrestricted: data.unrestricted,
        });
        // The spread copies the public members of the report, not the
        // methods.
        self.postMessage({ request, ok: true, value: { ...calculation }, seconds: since(begun) });
        break;
      }
      case "surface": {
        if (calculation === null) {
          throw new Error("there is no calculation: send a start message first");
        }
        const surface = calculation.surface(data.field, {
          level: data.level, spacing: data.spacing, potential: data.potential, spin: data.spin,
        });
        const buffers = surface.meshes.flatMap((m) => [m.positions, m.normals, m.triangles, m.potential])
          .filter((array) => array !== null)
          .map((array) => array.buffer);
        self.postMessage({ request, ok: true, value: surface, seconds: since(begun) }, buffers);
        break;
      }
      default:
        throw new Error(`the message type ${data.type} is not known`);
    }
  } catch (e) {
    const { name, message, input, offset, column, pointed } = e;
    self.postMessage({ request, ok: false, error: { name, message, input, offset, column, pointed } });
  }
}

/** Returns the seconds since `begun`, a time from `performance.now()`. */
function since(begun) {
  return (performance.now() - begun) / 1000;
}
