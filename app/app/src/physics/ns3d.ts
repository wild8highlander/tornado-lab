/**
 * The 3-D pseudo-spectral incompressible Navier-Stokes solver -- the browser
 * twin of `tasks/solver/solver.py`.
 *
 * Same scheme as the Python protocol:
 *   - pseudo-spectral on a periodic box [0, 2 pi]^3, grids 8/16/32;
 *   - 2/3 dealiasing, Leray projection;
 *   - Heun (RK2) time integrator;
 *   - the operator of the master equation:
 *         du/dt = P[ u x omega + s_mode B_b(u) + C(u; f) + N(u) ] - nu Lap u
 *     with nu = 1/Re, the Rodrigues phase-gyre kick B_b and the Coriolis
 *     term C(f) = (f v, -f u, 0).
 *
 * Difference from Python: the seed perturbation uses a local deterministic
 * PRNG (mulberry32) instead of numpy's PCG64, so trajectories are not
 * bit-identical -- the *structure*, the identities and the invariants are.
 */
import { SpectralGrid3, spectrum, type Spectrum } from "./grid";
import { FIBONACCI, PHI, THETA_B, TWO_PI } from "./constants";

export type SolverMode = "control" | "gyre" | "pulsed";

export interface SolverConfig {
  grid: number;
  re: number;
  rossby: number;
  rotation: boolean;
  thetaDeg: number;
  gain: number;
  mode: SolverMode;
  kickEvery: number;
  gate: number;
  delta: number;
  dt: number;
  tornadoSeed: number;
  circulationScale: number;
  seed: number;
}

export const DEFAULT_CONFIG: SolverConfig = {
  grid: 16,
  re: 400,
  rossby: 1,
  rotation: true,
  thetaDeg: (THETA_B * 180) / Math.PI,
  gain: 0.35,
  mode: "gyre",
  kickEvery: 2,
  gate: 0.25,
  delta: 0.05,
  dt: 0.025,
  tornadoSeed: 1,
  circulationScale: 0.035,
  seed: 424242,
};

export interface SolverMetrics {
  time: number;
  step: number;
  energy: number;
  enstrophy: number;
  vorticityMax: number;
  bkmIntegral: number;
  dissipation: number;
  divergenceMax: number;
  gyreRawEnergyDelta: number;
  gyreProjectionEnergyDelta: number;
  gyreTotalEnergyDelta: number;
  gyreCumulativeEnergyDelta: number;
  gyreKickCount: number;
  gyreMeanAngle: number;
  gyreAverageAngle: number;
}

/** Deterministic PRNG (the browser twin uses a local 32-bit generator). */
export function mulberry32(seed: number): () => number {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function periodicDelta(coord: number, center: number): number {
  return (((coord - center + Math.PI) % TWO_PI) + TWO_PI) % TWO_PI - Math.PI;
}

export interface PhiGeometry {
  centers: number[][];
  axes: number[][];
  radii: number[];
  circulations: number[];
  phi: number;
  initialEnergy: number;
  circulationScale: number;
  tornadoSeed: number;
}

/** The four-vortex phi-attractor seed of the Python protocol. */
export function initialPhiField(
  grid: SpectralGrid3,
  cfg: SolverConfig,
): { uHat: Spectrum[]; geometry: PhiGeometry } {
  const n = grid.n;
  const r1 = 0.72;
  const r2 = r1 / PHI;
  const h = 0.72;
  const cx = Math.PI;
  const centers = [
    [cx + r1, cx, cx - h],
    [cx - r1, cx, cx + h],
    [cx, cx + r2, cx - h],
    [cx, cx - r2, cx + h],
  ];
  const axesRaw = [
    [0.16, 0, 1],
    [-0.16, 0, 1],
    [0, 0.16, 1],
    [0, -0.16, 1],
  ];
  const axes = axesRaw.map((a) => {
    const len = Math.hypot(a[0], a[1], a[2]);
    return [a[0] / len, a[1] / len, a[2] / len];
  });
  const circulations = FIBONACCI.map((c) => c * cfg.circulationScale);

  const u = [new Float64Array(n ** 3), new Float64Array(n ** 3), new Float64Array(n ** 3)];
  const x = new Float64Array(n);
  for (let i = 0; i < n; i++) x[i] = (i / n) * TWO_PI;

  for (let j = 0; j < 4; j++) {
    const c = centers[j];
    const ax = axes[j];
    const gamma = circulations[j];
    const core = 0.25 + 0.025 * j;
    const length = 1.15;
    for (let i = 0; i < n; i++) {
      const dx = periodicDelta(x[i], c[0]);
      const dy = periodicDelta(x[i], c[1]);
      const dz = periodicDelta(x[i], c[2]);
      const rx = dx;
      const ry = dy;
      const rz = dz;
      const axial = rx * ax[0] + ry * ax[1] + rz * ax[2];
      const px = rx - axial * ax[0];
      const py = ry - axial * ax[1];
      const pz = rz - axial * ax[2];
      const r2perp = px * px + py * py + pz * pz;
      const envelope = Math.exp(-(axial * axial) / (2 * length * length));
      const factor = (gamma / (TWO_PI * (r2perp + core * core))) * envelope;
      // axis x r_perp
      const sx = ax[1] * pz - ax[2] * py;
      const sy = ax[2] * px - ax[0] * pz;
      const sz = ax[0] * py - ax[1] * px;
      const axialFlow =
        0.055 * gamma * Math.exp(-r2perp / (2 * core * core)) * envelope;
      for (let jj = 0; jj < n; jj++) {
        for (let k = 0; k < n; k++) {
          const idx = (i * n + jj) * n + k;
          u[0][idx] += sx * factor + ax[0] * axialFlow;
          u[1][idx] += sy * factor + ax[1] * axialFlow;
          u[2][idx] += sz * factor + ax[2] * axialFlow;
        }
      }
    }
  }

  // Central tornado seed.
  if (Math.abs(cfg.tornadoSeed) > 1e-12) {
    const gammaT = 18 * cfg.circulationScale * cfg.tornadoSeed;
    const core2 = 0.38 * 0.38;
    for (let i = 0; i < n; i++) {
      const dx = periodicDelta(x[i], Math.PI);
      for (let j = 0; j < n; j++) {
        const dy = periodicDelta(x[j], Math.PI);
        const r2 = dx * dx + dy * dy;
        for (let k = 0; k < n; k++) {
          const dz = periodicDelta(x[k], Math.PI);
          const vertical = Math.exp(-Math.pow((dz - Math.PI) / 1.65, 2));
          const swirlFactor = (gammaT / (TWO_PI * (r2 + core2))) * vertical;
          const idx = (i * n + j) * n + k;
          u[0][idx] += -dy * swirlFactor;
          u[1][idx] += dx * swirlFactor;
          const updraft =
            0.16 * cfg.tornadoSeed * Math.exp(-r2 / (2 * 0.48 * 0.48)) * Math.cos((dz - Math.PI) * 0.8);
          u[2][idx] += updraft;
        }
      }
    }
  }

  // Deterministic 3-D perturbation (excites vortex stretching).
  const rng = mulberry32(cfg.seed);
  const phase = rng() * TWO_PI;
  const pert = 0.025;
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < n; j++) {
      for (let k = 0; k < n; k++) {
        const idx = (i * n + j) * n + k;
        const X = x[i];
        const Y = x[j];
        const Z = x[k];
        u[0][idx] += pert * Math.sin(2 * Y + phase) * Math.cos(Z);
        u[1][idx] += pert * Math.sin(2 * X - phase) * Math.sin(Z);
        u[2][idx] += 0.6 * pert * Math.cos(2 * X) * Math.sin(2 * Y + phase);
      }
    }
  }

  const uHat = [spectrum(n ** 3), spectrum(n ** 3), spectrum(n ** 3)];
  for (let c = 0; c < 3; c++) grid.forward(u[c], uHat[c]);
  grid.project(uHat);
  const uPhys = [new Float64Array(n ** 3), new Float64Array(n ** 3), new Float64Array(n ** 3)];
  for (let c = 0; c < 3; c++) grid.inverse(uHat[c], uPhys[c]);
  let energy = 0;
  for (let idx = 0; idx < n ** 3; idx++) {
    energy +=
      uPhys[0][idx] * uPhys[0][idx] +
      uPhys[1][idx] * uPhys[1][idx] +
      uPhys[2][idx] * uPhys[2][idx];
  }
  energy = 0.5 * (energy / n ** 3);
  if (energy > 1e-14) {
    const s = Math.sqrt(0.5 / energy);
    // rescale in spectral space
    for (let c = 0; c < 3; c++) {
      for (let idx = 0; idx < n ** 3; idx++) {
        uHat[c].re[idx] *= s;
        uHat[c].im[idx] *= s;
      }
    }
  }

  const geometry: PhiGeometry = {
    centers,
    axes,
    radii: [r1, r2],
    circulations,
    phi: PHI,
    initialEnergy: 0.5,
    circulationScale: cfg.circulationScale,
    tornadoSeed: cfg.tornadoSeed,
  };
  return { uHat, geometry };
}

export interface GyreInfo {
  gyreRawEnergyDelta: number;
  gyreProjectionEnergyDelta: number;
  gyreTotalEnergyDelta: number;
  gyreMeanAngle: number;
  gyreMaxAngle: number;
}

/**
 * The Rodrigues phase-gyre kick (letter B_b) followed by a Leray projection:
 *   B_theta[u] = u + sin(theta_eff)(n x u_perp) - (1 - cos(theta_eff)) u_perp
 */
export function rodriguesGyreKick(
  grid: SpectralGrid3,
  uHat: Spectrum[],
  theta: number,
  gain: number,
  gateThreshold: number,
  deltaFraction: number,
): { uHat: Spectrum[]; info: GyreInfo } {
  const n = grid.n;
  const n3 = n ** 3;
  const u = [new Float64Array(n3), new Float64Array(n3), new Float64Array(n3)];
  const w = [new Float64Array(n3), new Float64Array(n3), new Float64Array(n3)];
  for (let c = 0; c < 3; c++) grid.inverse(uHat[c], u[c]);
  const wHat = [spectrum(n3), spectrum(n3), spectrum(n3)];
  grid.curl(uHat, wHat);
  for (let c = 0; c < 3; c++) grid.inverse(wHat[c], w[c]);

  let wmagSqSum = 0;
  for (let idx = 0; idx < n3; idx++) {
    wmagSqSum += w[0][idx] ** 2 + w[1][idx] ** 2 + w[2][idx] ** 2;
  }
  const wrms = Math.max(Math.sqrt(wmagSqSum / n3), 1e-10);
  const delta = Math.max(deltaFraction * wrms, 1e-10);

  const rotated = [new Float64Array(n3), new Float64Array(n3), new Float64Array(n3)];
  let before = 0;
  let rawAfter = 0;
  let angleSum = 0;
  let angleMax = 0;
  const newHat = [spectrum(n3), spectrum(n3), spectrum(n3)];

  for (let idx = 0; idx < n3; idx++) {
    const wm = Math.sqrt(w[0][idx] ** 2 + w[1][idx] ** 2 + w[2][idx] ** 2);
    const denom = Math.sqrt(wm * wm + delta * delta);
    const nx = w[0][idx] / denom;
    const ny = w[1][idx] / denom;
    const nz = w[2][idx] / denom;
    const upar = u[0][idx] * nx + u[1][idx] * ny + u[2][idx] * nz;
    const ux = u[0][idx] - upar * nx;
    const uy = u[1][idx] - upar * ny;
    const uz = u[2][idx] - upar * nz;
    const gate = Math.min(Math.max((wm - gateThreshold * wrms) / wrms, 0), 1);
    const regularizer = wm / denom;
    const thetaEff = theta * gain * gate * regularizer;
    const s = Math.sin(thetaEff);
    const cs = Math.cos(thetaEff);
    // n x u_perp
    const cx = ny * uz - nz * uy;
    const cy = nz * ux - nx * uz;
    const cz = nx * uy - ny * ux;
    rotated[0][idx] = u[0][idx] + cx * s - ux * (1 - cs);
    rotated[1][idx] = u[1][idx] + cy * s - uy * (1 - cs);
    rotated[2][idx] = u[2][idx] + cz * s - uz * (1 - cs);
    before += u[0][idx] ** 2 + u[1][idx] ** 2 + u[2][idx] ** 2;
    rawAfter += rotated[0][idx] ** 2 + rotated[1][idx] ** 2 + rotated[2][idx] ** 2;
    angleSum += thetaEff;
    if (thetaEff > angleMax) angleMax = thetaEff;
  }
  before = 0.5 * (before / n3);
  rawAfter = 0.5 * (rawAfter / n3);

  for (let c = 0; c < 3; c++) {
    grid.forward(rotated[c], newHat[c]);
  }
  grid.project(newHat);
  let projectedAfter = 0;
  for (let c = 0; c < 3; c++) {
    grid.inverse(newHat[c], u[c]);
    for (let idx = 0; idx < n3; idx++) {
      projectedAfter += u[c][idx] ** 2;
    }
  }
  projectedAfter = 0.5 * (projectedAfter / n3);

  return {
    uHat: newHat,
    info: {
      gyreRawEnergyDelta: rawAfter - before,
      gyreProjectionEnergyDelta: projectedAfter - rawAfter,
      gyreTotalEnergyDelta: projectedAfter - before,
      gyreMeanAngle: angleSum / n3,
      gyreMaxAngle: angleMax,
    },
  };
}

/** Stateful 3-D solver -- the browser twin of `TornadoSimulation`. */
export class TornadoSimulation3D {
  readonly config: SolverConfig;
  readonly grid: SpectralGrid3;
  uHat: Spectrum[];
  geometry!: PhiGeometry;
  history: SolverMetrics[] = [];
  time = 0;
  stepCount = 0;
  bkmIntegral = 0;
  private previousVorticityMax = 0;
  private gyreCumulativeEnergyDelta = 0;
  private gyreKickCount = 0;
  private gyreAngleSum = 0;

  constructor(config?: Partial<SolverConfig>) {
    this.config = { ...DEFAULT_CONFIG, ...(config ?? {}) };
    this.config.grid = Math.max(4, Math.round(this.config.grid));
    this.config.re = Math.max(this.config.re, 1);
    this.config.rossby = Math.max(this.config.rossby, 0.05);
    this.config.gain = Math.min(Math.max(this.config.gain, 0), 1);
    this.config.gate = Math.min(Math.max(this.config.gate, 0), 2);
    this.config.delta = Math.max(this.config.delta, 0.001);
    this.config.dt = Math.min(Math.max(this.config.dt, 0.001), 0.08);
    this.config.kickEvery = Math.max(Math.round(this.config.kickEvery), 1);
    this.grid = new SpectralGrid3(this.config.grid, TWO_PI);
    const seeded = initialPhiField(this.grid, this.config);
    this.uHat = seeded.uHat;
    this.geometry = seeded.geometry;
    this.previousVorticityMax = this.vorticityMax();
    this.record({});
  }

  private gyreActive(): boolean {
    const m = this.config.mode;
    if (m === "control" || this.config.gain <= 0) return false;
    if (m === "gyre") return true;
    return this.time >= 0.75 && this.time <= 2.15;
  }

  private rhs(uHat: Spectrum[]): Spectrum[] {
    const n3 = this.grid.n ** 3;
    const u = [new Float64Array(n3), new Float64Array(n3), new Float64Array(n3)];
    const w = [new Float64Array(n3), new Float64Array(n3), new Float64Array(n3)];
    for (let c = 0; c < 3; c++) this.grid.inverse(uHat[c], u[c]);
    const wHat = [spectrum(n3), spectrum(n3), spectrum(n3)];
    this.grid.curl(uHat, wHat);
    for (let c = 0; c < 3; c++) this.grid.inverse(wHat[c], w[c]);

    const non = [new Float64Array(n3), new Float64Array(n3), new Float64Array(n3)];
    for (let idx = 0; idx < n3; idx++) {
      // u x omega
      non[0][idx] = u[1][idx] * w[2][idx] - u[2][idx] * w[1][idx];
      non[1][idx] = u[2][idx] * w[0][idx] - u[0][idx] * w[2][idx];
      non[2][idx] = u[0][idx] * w[1][idx] - u[1][idx] * w[0][idx];
      if (this.config.rotation) {
        const f = 1 / this.config.rossby;
        non[0][idx] += f * u[1][idx];
        non[1][idx] -= f * u[0][idx];
      }
    }
    const nu = 1 / this.config.re;
    const rhsHat = [spectrum(n3), spectrum(n3), spectrum(n3)];
    for (let c = 0; c < 3; c++) {
      this.grid.forward(non[c], rhsHat[c]);
      for (let idx = 0; idx < n3; idx++) {
        rhsHat[c].re[idx] -= nu * this.grid.k2[idx] * uHat[c].re[idx];
        rhsHat[c].im[idx] -= nu * this.grid.k2[idx] * uHat[c].im[idx];
      }
    }
    this.grid.project(rhsHat);
    return rhsHat;
  }

  private vorticityMax(): number {
    const n3 = this.grid.n ** 3;
    const wHat = [spectrum(n3), spectrum(n3), spectrum(n3)];
    this.grid.curl(this.uHat, wHat);
    const w = new Float64Array(n3);
    this.grid.inverse(wHat[2], w);
    let m = 0;
    for (let idx = 0; idx < n3; idx++) m = Math.max(m, Math.abs(w[idx]));
    return m;
  }

  private record(gyre: Partial<GyreInfo>): void {
    const n3 = this.grid.n ** 3;
    const u = [new Float64Array(n3), new Float64Array(n3), new Float64Array(n3)];
    const w = [new Float64Array(n3), new Float64Array(n3), new Float64Array(n3)];
    for (let c = 0; c < 3; c++) this.grid.inverse(this.uHat[c], u[c]);
    const wHat = [spectrum(n3), spectrum(n3), spectrum(n3)];
    this.grid.curl(this.uHat, wHat);
    for (let c = 0; c < 3; c++) this.grid.inverse(wHat[c], w[c]);

    let energy = 0;
    let enstrophy = 0;
    let vortMax = 0;
    for (let idx = 0; idx < n3; idx++) {
      energy += u[0][idx] ** 2 + u[1][idx] ** 2 + u[2][idx] ** 2;
      const wm2 = w[0][idx] ** 2 + w[1][idx] ** 2 + w[2][idx] ** 2;
      enstrophy += wm2;
      vortMax = Math.max(vortMax, Math.sqrt(wm2));
    }
    energy = 0.5 * (energy / n3);
    enstrophy = 0.5 * (enstrophy / n3);
    if (this.stepCount > 0) {
      this.bkmIntegral += 0.5 * (this.previousVorticityMax + vortMax) * this.config.dt;
    }
    this.previousVorticityMax = vortMax;

    let divMax = 0;
    const divHat = spectrum(n3);
    const n = this.grid.n;
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) {
        for (let k = 0; k < n; k++) {
          const idx = (i * n + j) * n + k;
          const dr =
            this.grid.kx[i] * this.uHat[0].re[idx] +
            this.grid.ky[j] * this.uHat[1].re[idx] +
            this.grid.kz[k] * this.uHat[2].re[idx];
          const di =
            this.grid.kx[i] * this.uHat[0].im[idx] +
            this.grid.ky[j] * this.uHat[1].im[idx] +
            this.grid.kz[k] * this.uHat[2].im[idx];
          divHat.re[idx] = -di;
          divHat.im[idx] = dr;
        }
      }
    }
    const div = new Float64Array(n3);
    this.grid.inverse(divHat, div);
    for (let idx = 0; idx < n3; idx++) divMax = Math.max(divMax, Math.abs(div[idx]));

    this.history.push({
      time: this.time,
      step: this.stepCount,
      energy,
      enstrophy,
      vorticityMax: vortMax,
      bkmIntegral: this.bkmIntegral,
      dissipation: (1 / this.config.re) * (2 * enstrophy),
      divergenceMax: divMax,
      gyreRawEnergyDelta: gyre.gyreRawEnergyDelta ?? 0,
      gyreProjectionEnergyDelta: gyre.gyreProjectionEnergyDelta ?? 0,
      gyreTotalEnergyDelta: gyre.gyreTotalEnergyDelta ?? 0,
      gyreCumulativeEnergyDelta: this.gyreCumulativeEnergyDelta,
      gyreKickCount: this.gyreKickCount,
      gyreMeanAngle: gyre.gyreMeanAngle ?? 0,
      gyreAverageAngle: this.gyreKickCount ? this.gyreAngleSum / this.gyreKickCount : 0,
    });
    if (this.history.length > 4000) this.history = this.history.slice(-4000);
  }

  /** One Heun step of the master operator. */
  stepOnce(): SolverMetrics {
    const dt = this.config.dt;
    const k1 = this.rhs(this.uHat);
    const predicted = k1.map((h) => spectrum(h.re.length));
    for (let c = 0; c < 3; c++) {
      for (let idx = 0; idx < predicted[c].re.length; idx++) {
        predicted[c].re[idx] = this.uHat[c].re[idx] + dt * k1[c].re[idx];
        predicted[c].im[idx] = this.uHat[c].im[idx] + dt * k1[c].im[idx];
      }
    }
    this.grid.project(predicted);
    const k2 = this.rhs(predicted);
    const next = this.uHat.map((h) => spectrum(h.re.length));
    for (let c = 0; c < 3; c++) {
      for (let idx = 0; idx < next[c].re.length; idx++) {
        next[c].re[idx] = this.uHat[c].re[idx] + 0.5 * dt * (k1[c].re[idx] + k2[c].re[idx]);
        next[c].im[idx] = this.uHat[c].im[idx] + 0.5 * dt * (k1[c].im[idx] + k2[c].im[idx]);
      }
    }
    this.grid.project(next);

    let gyre: GyreInfo = {
      gyreRawEnergyDelta: 0,
      gyreProjectionEnergyDelta: 0,
      gyreTotalEnergyDelta: 0,
      gyreMeanAngle: 0,
      gyreMaxAngle: 0,
    };
    if (this.gyreActive() && this.stepCount % this.config.kickEvery === 0) {
      const kicked = rodriguesGyreKick(
        this.grid,
        next,
        (this.config.thetaDeg * Math.PI) / 180,
        this.config.gain,
        this.config.gate,
        this.config.delta,
      );
      this.uHat = kicked.uHat;
      gyre = kicked.info;
      this.gyreCumulativeEnergyDelta += gyre.gyreTotalEnergyDelta;
      this.gyreKickCount += 1;
      this.gyreAngleSum += gyre.gyreMeanAngle;
    } else {
      this.uHat = next;
    }

    this.time += dt;
    this.stepCount += 1;
    this.record(gyre);
    return this.history[this.history.length - 1];
  }

  step(count = 1): SolverMetrics {
    for (let i = 0; i < count; i++) this.stepOnce();
    return this.history[this.history.length - 1];
  }

  /** A horizontal slice of the vertical vorticity and the vertical velocity. */
  slice(zIndex?: number): {
    z: number;
    omegaZ: Float32Array;
    w: Float32Array;
    speedMax: number;
    vorticityMax: number;
  } {
    const n = this.grid.n;
    const n3 = n ** 3;
    const k = zIndex ?? Math.floor(n / 2);
    const wHat = [spectrum(n3), spectrum(n3), spectrum(n3)];
    this.grid.curl(this.uHat, wHat);
    const wz = new Float64Array(n3);
    const ww = new Float64Array(n3);
    this.grid.inverse(wHat[2], wz);
    this.grid.inverse(this.uHat[2], ww);
    const omegaZ = new Float32Array(n * n);
    const wSlice = new Float32Array(n * n);
    let speedMax = 0;
    const u = [new Float64Array(n3), new Float64Array(n3), new Float64Array(n3)];
    for (let c = 0; c < 2; c++) this.grid.inverse(this.uHat[c], u[c]);
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) {
        const idx = (i * n + j) * n + k;
        omegaZ[i * n + j] = wz[idx];
        wSlice[i * n + j] = ww[idx];
        speedMax = Math.max(speedMax, Math.hypot(u[0][idx], u[1][idx]));
      }
    }
    return { z: (k / n) * TWO_PI, omegaZ, w: wSlice, speedMax, vorticityMax: this.previousVorticityMax };
  }
}
