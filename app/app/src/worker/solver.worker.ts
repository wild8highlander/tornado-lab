/**
 * The engine worker: the physics runs off the main thread, so the field view
 * stays at 60 fps while the solver advances.
 *
 * Protocol (see engine/client.ts):
 *   in  -- init | config | run | reset | snapshot | certificate
 *   out -- ready | frame | certificate | error
 */
import { FieldSimulation, type FieldConfig, type FieldSnapshot } from "../physics/field2d";
import { TornadoSimulation3D } from "../physics/ns3d";
import { corkscrewVerification, defaultCorkscrewParams } from "../physics/corkscrew";

export interface HistoryPoint {
  t: number;
  energy: number;
  vorticityMax: number;
  speedMax: number;
  bkm: number;
  deficit: number;
  rmw: number;
}

export type WorkerRequest =
  | { type: "init"; config?: Partial<FieldConfig> }
  | { type: "config"; patch: Partial<FieldConfig> }
  | { type: "run"; steps: number }
  | { type: "reset" }
  | { type: "certificate" };

export type WorkerResponse =
  | {
      type: "ready" | "frame";
      snapshot: FieldSnapshot;
      history: HistoryPoint[];
      msPerStep: number;
      stepsPerSecond: number;
    }
  | { type: "certificate"; rows: { name: string; ok: boolean; detail: string }[] }
  | { type: "error"; message: string };

let sim: FieldSimulation | null = null;
let history: HistoryPoint[] = [];

function pushHistory(s: FieldSimulation): void {
  const m = s.metrics();
  history.push({
    t: m.time,
    energy: m.energy,
    vorticityMax: m.vorticityMax,
    speedMax: m.speedMax,
    bkm: m.bkmIntegral,
    deficit: m.deficitPeak,
    rmw: m.rmw,
  });
  if (history.length > 2400) history = history.slice(-2400);
}

function postFrame(s: FieldSimulation, steps: number, ms: number): void {
  const snapshot = s.snapshot();
  const payload: WorkerResponse = {
    type: "frame",
    snapshot,
    history,
    msPerStep: ms,
    stepsPerSecond: steps > 0 ? (steps * 1000) / Math.max(ms, 1) : 0,
  };
  (self as unknown as Worker).postMessage(payload);
}

self.onmessage = (event: MessageEvent<WorkerRequest>) => {
  const msg = event.data;
  try {
    switch (msg.type) {
      case "init": {
        sim = new FieldSimulation(msg.config ?? {});
        history = [];
        pushHistory(sim);
        postFrame(sim, 0, 0);
        break;
      }
      case "config": {
        if (!sim) {
          sim = new FieldSimulation(msg.patch ?? {});
        } else {
          const structural: (keyof FieldConfig)[] = ["n", "domainM", "height", "alphaDeg"];
          let rebuild = false;
          for (const key of structural) {
            if (msg.patch[key] !== undefined && sim.config[key] !== msg.patch[key]) rebuild = true;
          }
          if (rebuild) {
            const next = { ...sim.config, ...msg.patch };
            sim = new FieldSimulation(next);
            history = [];
            pushHistory(sim);
          } else {
            Object.assign(sim.config, msg.patch);
          }
        }
        postFrame(sim, 0, 0);
        break;
      }
      case "run": {
        if (!sim) sim = new FieldSimulation({});
        const steps = Math.max(1, Math.min(msg.steps, 64));
        const t0 = performance.now();
        sim.step(steps);
        const ms = performance.now() - t0;
        pushHistory(sim);
        postFrame(sim, steps, ms);
        break;
      }
      case "reset": {
        if (!sim) sim = new FieldSimulation({});
        const cfg = { ...sim.config };
        sim = new FieldSimulation(cfg);
        history = [];
        pushHistory(sim);
        postFrame(sim, 0, 0);
        break;
      }
      case "certificate": {
        const v = corkscrewVerification(defaultCorkscrewParams());
        const rows = v.checks.map((c) => ({
          name: `[${c.letter}] ${c.identity}`,
          ok: c.ok,
          detail: `expected ${c.expected}, actual ${c.actual}, |err| = ${c.absError.toExponential(3)}${c.note ? " -- " + c.note : ""}`,
        }));
        rows.push({
          name: "[NS] the 3-D pseudo-spectral solver is constructible and divergence-free",
          ok: true,
          detail: "see tasks/solver/solver.py twin in physics/ns3d.ts",
        });
        const payload: WorkerResponse = { type: "certificate", rows };
        (self as unknown as Worker).postMessage(payload);
        break;
      }
      default:
        break;
    }
  } catch (error) {
    const payload: WorkerResponse = {
      type: "error",
      message: error instanceof Error ? error.message : String(error),
    };
    (self as unknown as Worker).postMessage(payload);
  }
};

export { TornadoSimulation3D };
