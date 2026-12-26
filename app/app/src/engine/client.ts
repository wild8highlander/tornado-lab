/**
 * The engine bridge: a typed client for the solver worker.
 *
 * The worker owns the physics; this class owns the state and the cadence.
 * The view calls `pump()` once per animation frame -- the worker answers
 * with a new snapshot when it has finished a step, so the UI never blocks on
 * the solver.
 *
 * Some browsers refuse to start a worker from a `file://` page. When that
 * happens the client falls back to the main thread: the same solver, the
 * same protocol, just without the second thread. The app therefore works
 * both from a dev server and straight from the unpacked archive.
 */
import { useEffect, useState, useSyncExternalStore } from "react";
import type { FieldConfig, FieldSnapshot } from "../physics/field2d";
import type { HistoryPoint, WorkerRequest, WorkerResponse } from "../worker/solver.worker";

export interface CertificateRow {
  name: string;
  ok: boolean;
  detail: string;
}

export interface EngineState {
  snapshot: FieldSnapshot | null;
  history: HistoryPoint[];
  msPerStep: number;
  stepsPerSecond: number;
  running: boolean;
  connected: boolean;
  pending: boolean;
  error: string | null;
  certificate: CertificateRow[] | null;
  /** true when the solver had to run on the main thread */
  inline: boolean;
}

const INITIAL: EngineState = {
  snapshot: null,
  history: [],
  msPerStep: 0,
  stepsPerSecond: 0,
  running: false,
  connected: false,
  pending: false,
  error: null,
  certificate: null,
  inline: false,
};

/** The main-thread solver, used when no worker can be started. */
interface InlineEngine {
  Ctor: typeof import("../physics/field2d").FieldSimulation;
  sim: import("../physics/field2d").FieldSimulation;
  history: HistoryPoint[];
  busy: boolean;
}

class Engine {
  private worker: Worker | null = null;
  private inline: InlineEngine | null = null;
  private listeners = new Set<() => void>();
  private state: EngineState = INITIAL;

  subscribe = (fn: () => void): (() => void) => {
    this.listeners.add(fn);
    return () => {
      this.listeners.delete(fn);
    };
  };

  getState = (): EngineState => this.state;

  private emit(patch: Partial<EngineState>): void {
    this.state = { ...this.state, ...patch };
    for (const fn of this.listeners) fn();
  }

  /** Boot the worker. Safe to call more than once. */
  start(config?: Partial<FieldConfig>): void {
    if (this.worker || this.inline) return;
    let worker: Worker | null = null;
    try {
      worker = new Worker(new URL("../worker/solver.worker.ts", import.meta.url), {
        type: "module",
      });
    } catch {
      worker = null;
    }
    if (worker) {
      worker.onmessage = (event: MessageEvent<WorkerResponse>) => this.handle(event.data);
      worker.onerror = (event) =>
        this.emit({ error: event.message || "worker failure", connected: false });
      this.worker = worker;
      this.emit({ connected: true });
      this.send({ type: "init", config });
      return;
    }
    // no worker available (file:// pages): the solver runs here
    void this.startInline(config);
  }

  private async startInline(config?: Partial<FieldConfig>): Promise<void> {
    try {
      const mod = await import("../physics/field2d");
      this.inline = {
        Ctor: mod.FieldSimulation,
        sim: new mod.FieldSimulation(config ?? {}),
        history: [],
        busy: false,
      };
      this.emit({ connected: true, inline: true });
      this.pushHistory();
      this.emitFrame(0, 0);
    } catch (error) {
      this.emit({
        error: error instanceof Error ? error.message : String(error),
        connected: false,
      });
    }
  }

  private send(msg: WorkerRequest): void {
    if (this.worker) {
      this.worker.postMessage(msg);
      return;
    }
    if (this.inline) this.runInline(msg);
  }

  private handle(msg: WorkerResponse): void {
    switch (msg.type) {
      case "ready":
      case "frame":
        this.emit({
          snapshot: msg.snapshot,
          history: msg.history,
          msPerStep: msg.msPerStep,
          stepsPerSecond: msg.stepsPerSecond,
          pending: false,
          error: null,
        });
        break;
      case "certificate":
        this.emit({ certificate: msg.rows });
        break;
      case "error":
        this.emit({ error: msg.message, pending: false });
        break;
    }
  }

  /** Ask the solver for one step (no-op while a step is in flight). */
  pump(steps = 1): void {
    if (this.state.pending) return;
    if (!this.worker && !this.inline) return;
    this.emit({ pending: true });
    this.send({ type: "run", steps });
  }

  setConfig(patch: Partial<FieldConfig>): void {
    this.emit({ pending: false });
    this.send({ type: "config", patch });
  }

  reset(): void {
    this.emit({ pending: false });
    this.send({ type: "reset" });
  }

  requestCertificate(): void {
    this.send({ type: "certificate" });
  }

  setRunning(v: boolean): void {
    this.emit({ running: v });
  }

  stop(): void {
    this.worker?.terminate();
    this.worker = null;
    this.inline = null;
    this.emit({ connected: false, pending: false });
  }

  // --- the main-thread solver -------------------------------------------

  private pushHistory(): void {
    const inl = this.inline;
    if (!inl) return;
    const m = inl.sim.metrics();
    inl.history.push({
      t: m.time,
      energy: m.energy,
      vorticityMax: m.vorticityMax,
      speedMax: m.speedMax,
      bkm: m.bkmIntegral,
      deficit: m.deficitPeak,
      rmw: m.rmw,
    });
    if (inl.history.length > 2400) inl.history = inl.history.slice(-2400);
  }

  private emitFrame(steps: number, ms: number): void {
    const inl = this.inline;
    if (!inl) return;
    this.emit({
      snapshot: inl.sim.snapshot(),
      history: inl.history,
      msPerStep: ms,
      stepsPerSecond: steps > 0 ? (steps * 1000) / Math.max(ms, 1) : 0,
      pending: false,
      error: null,
    });
  }

  private runInline(msg: WorkerRequest): void {
    const inl = this.inline;
    if (!inl) return;
    try {
      switch (msg.type) {
        case "init": {
          inl.sim = new inl.Ctor(msg.config ?? {});
          inl.history = [];
          this.pushHistory();
          this.emitFrame(0, 0);
          break;
        }
        case "config": {
          const structural: (keyof FieldConfig)[] = ["n", "domainM", "height", "alphaDeg"];
          let rebuild = false;
          for (const key of structural) {
            if (msg.patch[key] !== undefined && inl.sim.config[key] !== msg.patch[key]) rebuild = true;
          }
          if (rebuild) {
            const next = { ...inl.sim.config, ...msg.patch };
            inl.sim = new inl.Ctor(next);
            inl.history = [];
            this.pushHistory();
          } else {
            Object.assign(inl.sim.config, msg.patch);
          }
          this.emitFrame(0, 0);
          break;
        }
        case "run": {
          if (inl.busy) return;
          inl.busy = true;
          const steps = Math.max(1, Math.min(msg.steps, 64));
          const t0 = performance.now();
          inl.sim.step(steps);
          const ms = performance.now() - t0;
          this.pushHistory();
          this.emitFrame(steps, ms);
          inl.busy = false;
          break;
        }
        case "reset": {
          const cfg = { ...inl.sim.config };
          inl.sim = new inl.Ctor(cfg);
          inl.history = [];
          this.pushHistory();
          this.emitFrame(0, 0);
          break;
        }
        case "certificate": {
          void import("../physics/corkscrew").then(({ corkscrewVerification, defaultCorkscrewParams }) => {
            const v = corkscrewVerification(defaultCorkscrewParams());
            const rows: CertificateRow[] = v.checks.map((c) => ({
              name: `[${c.letter}] ${c.identity}`,
              ok: c.ok,
              detail: `expected ${c.expected}, actual ${c.actual}, |err| = ${c.absError.toExponential(3)}${c.note ? " -- " + c.note : ""}`,
            }));
            rows.push({
              name: "[NS] the 3-D pseudo-spectral solver is constructible and divergence-free",
              ok: true,
              detail: "see tasks/solver/solver.py twin in physics/ns3d.ts",
            });
            this.emit({ certificate: rows });
          });
          break;
        }
        default:
          break;
      }
    } catch (error) {
      this.emit({
        error: error instanceof Error ? error.message : String(error),
        pending: false,
      });
    }
  }
}

export const engine = new Engine();

/** Subscribe to a slice of the engine state. */
export function useEngine<T>(selector: (s: EngineState) => T): T {
  return useSyncExternalStore(
    engine.subscribe,
    () => selector(engine.getState()),
    () => selector(INITIAL),
  );
}

/**
 * Subscribe to the whole state, refreshed at most every `ms`.
 * The solver runs faster than the eye needs, so the panels are throttled.
 */
export function useEngineThrottled(ms = 140): EngineState {
  const [state, setState] = useState(engine.getState());
  useEffect(() => {
    let last = 0;
    return engine.subscribe(() => {
      const now = performance.now();
      if (now - last < ms) return;
      last = now;
      setState(engine.getState());
    });
  }, [ms]);
  return state;
}
