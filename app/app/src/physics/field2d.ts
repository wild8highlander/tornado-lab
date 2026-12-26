/**
 * The zoomable field: a pseudo-spectral 2-D horizontal solver closed by the
 * two-cylinder corkscrew.
 *
 * The horizontal reduction of the master equation. The operator keeps the same
 * letter set as `ns3d.ts`:
 *
 *   du/dt = P[ u x omega + s_mode B_b(u) + C(u; f) + N(u; antenna) ] - nu Lap u
 *
 * with the 2-D forms:
 *   u x omega = (v*omega, -u*omega)          (omega = omega_z)
 *   C(u; f)   = (f v, -f u)                  (ageostrophic wind)
 *   B_b       = Rodrigues rotation about the local vorticity axis
 *   N(u)      = the pi-antenna coupling: a relaxation of the flow toward the
 *               certified design vortices (trunk on the axis, companion on
 *               the helical axis A2(z,t)), weighted by the vortex cores
 *   nu        = U*L/Re -- the *effective* (turbulent) viscosity of a resolved
 *               large-eddy closure, plus an optional Smagorinsky term.
 *
 * Everything is in SI units: metres, seconds, m/s, Pa.
 *
 * The corkscrew closure supplies the geometry: the companion vortex sits on
 * A2(z,t) = (rho(z) cos psi, rho(z) sin psi) with
 *   rho(z) = z tan(alpha),  psi(z,t) = sigma (k_h z - Omega_p t),
 * so the horizontal slice shows the trunk winding onto the companion -- the
 * helix of the master equation, seen from above.
 */
import { SpectralGrid2, spectrum, type Spectrum } from "./grid";
import {
  chirality,
  defaultCorkscrewParams,
  gamma2,
  helixPhase,
  helixWavenumber,
  lambOseenPeak,
  lateralCoreRadius,
  precessionOmega,
  straightAxisOffset,
  tanAlpha,
  type CorkscrewParams,
} from "./corkscrew";
import { mulberry32 } from "./ns3d";
import type { SolverMode } from "./ns3d";

export interface FieldConfig {
  /** grid size (power of two) */
  n: number;
  /** physical domain size, m */
  domainM: number;
  /** Reynolds number of the resolved closure */
  re: number;
  /** reference wind used for the viscosity closure, m/s */
  uRef: number;
  /** Courant number */
  cfl: number;
  /** phase-gyre mode */
  mode: SolverMode;
  thetaDeg: number;
  gain: number;
  gate: number;
  delta: number;
  kickEvery: number;
  /** Coriolis parameter, 1/s */
  coriolis: number;
  /** Smagorinsky constant (0 disables the LES term) */
  cs: number;
  /** height of the slice, m */
  height: number;
  /** corkscrew tilt, deg */
  alphaDeg: number;
  /** handedness of the screw (+1 right-handed) */
  handedness: number;
  /** strength of the pi-antenna coupling, 0..1 */
  antenna: number;
  /** rotation sense of the companion vortex relative to the trunk */
  companionSign: number;
  /** density used by the cyclostrophic balance, kg/m^3 */
  rho: number;
  seed: number;
}

export const DEFAULT_FIELD_CONFIG: FieldConfig = {
  n: 128,
  domainM: 1000,
  re: 400,
  uRef: 60,
  cfl: 0.35,
  mode: "gyre",
  thetaDeg: 4.5,
  gain: 0.35,
  gate: 0.25,
  delta: 0.05,
  kickEvery: 2,
  coriolis: 8.43e-5,
  cs: 0.12,
  height: 300,
  alphaDeg: 10,
  handedness: 1,
  antenna: 0.35,
  companionSign: -1,
  rho: 1.2,
  seed: 424242,
};

export interface FieldMetrics {
  time: number;
  step: number;
  /** kinetic energy, m^2/s^2 */
  energy: number;
  /** enstrophy, 1/s^2 */
  enstrophy: number;
  /** max |omega_z|, 1/s */
  vorticityMax: number;
  /** BKM integral of the maximum vorticity */
  bkmIntegral: number;
  /** dissipation epsilon = nu <|omega|^2> */
  dissipation: number;
  /** max divergence residual (the projection keeps it at round-off) */
  divergenceMax: number;
  /** peak wind speed, m/s */
  speedMax: number;
  /** radius of the maximum wind, m */
  rmw: number;
  /** peak cyclostrophic pressure deficit, Pa */
  deficitPeak: number;
  /** Courant number of the last step */
  cfl: number;
  /** effective viscosity, m^2/s */
  nuEff: number;
  /** mean Smagorinsky viscosity, m^2/s */
  nuTurb: number;
  /** mean angle of the phase-gyre kicks, rad */
  gyreMeanAngle: number;
  /** number of phase-gyre kicks */
  gyreKicks: number;
}

export interface RadialProfile {
  r: Float32Array;
  uTheta: Float32Array;
  deficit: Float32Array;
  speed: Float32Array;
  /** radius of the maximum tangential wind, m */
  rmw: number;
  /** peak deficit, Pa */
  deficitPeak: number;
}

export interface FieldSnapshot {
  n: number;
  domainM: number;
  /** vertical vorticity, 1/s */
  omega: Float32Array;
  /** wind speed, m/s */
  speed: Float32Array;
  /** horizontal velocity, m/s */
  u: Float32Array;
  v: Float32Array;
  /** cyclostrophic pressure deficit, Pa */
  deficit: Float32Array;
  metrics: FieldMetrics;
  radial: RadialProfile;
  /** corkscrew state of the slice */
  corkscrew: {
    z: number;
    alphaDeg: number;
    psi: number;
    rho: number;
    companionX: number;
    companionY: number;
    companionR: number;
    chirality: number;
    omegaP: number;
    kH: number;
    gamma1: number;
    gamma2: number;
    r1: number;
    r2: number;
  };
}

export class FieldSimulation {
  readonly config: FieldConfig;
  readonly grid: SpectralGrid2;
  uHat: Spectrum;
  vHat: Spectrum;
  time = 0;
  stepCount = 0;
  bkmIntegral = 0;
  private prevVortMax = 0;
  private gyreAngleSum = 0;
  private gyreKickCount = 0;
  private lastCfl = 0;
  private lastNuTurb = 0;
  /** reusable work buffers (avoid per-step allocation) */
  private readonly bu: Float64Array;
  private readonly bv: Float64Array;
  private readonly bw: Float64Array;
  private readonly bwHat: Spectrum;
  private readonly nonU: Float64Array;
  private readonly nonV: Float64Array;
  private readonly strain: Float64Array;
  private readonly targetU: Float64Array;
  private readonly targetV: Float64Array;
  private readonly weight: Float64Array;
  private readonly sNonU: Spectrum;
  private readonly sNonV: Spectrum;
  private readonly sPredU: Spectrum;
  private readonly sPredV: Spectrum;
  private readonly sNextU: Spectrum;
  private readonly sNextV: Spectrum;
  private readonly sK1U: Spectrum;
  private readonly sK1V: Spectrum;
  private readonly sK2U: Spectrum;
  private readonly sK2V: Spectrum;

  constructor(config?: Partial<FieldConfig>) {
    this.config = { ...DEFAULT_FIELD_CONFIG, ...(config ?? {}) };
    this.config.n = Math.max(32, Math.round(this.config.n));
    this.grid = new SpectralGrid2(this.config.n, this.config.domainM);
    this.uHat = spectrum(this.config.n ** 2);
    this.vHat = spectrum(this.config.n ** 2);
    const n2 = this.config.n ** 2;
    this.bu = new Float64Array(n2);
    this.bv = new Float64Array(n2);
    this.bw = new Float64Array(n2);
    this.bwHat = spectrum(n2);
    this.nonU = new Float64Array(n2);
    this.nonV = new Float64Array(n2);
    this.strain = new Float64Array(n2);
    this.targetU = new Float64Array(n2);
    this.targetV = new Float64Array(n2);
    this.weight = new Float64Array(n2);
    this.sNonU = spectrum(n2);
    this.sNonV = spectrum(n2);
    this.sPredU = spectrum(n2);
    this.sPredV = spectrum(n2);
    this.sNextU = spectrum(n2);
    this.sNextV = spectrum(n2);
    this.sK1U = spectrum(n2);
    this.sK1V = spectrum(n2);
    this.sK2U = spectrum(n2);
    this.sK2V = spectrum(n2);
    this.seedField();
    this.prevVortMax = this.metrics().vorticityMax;
  }

  /** Corkscrew parameters of the current slice. */
  corkscrewParams(): CorkscrewParams {
    const p = defaultCorkscrewParams();
    p.alphaDeg = this.config.alphaDeg;
    p.handedness = this.config.handedness;
    return p;
  }

  /** Physical position of the companion vortex in the slice. */
  companion(): { x: number; y: number; psi: number; rho: number; rc: number } {
    const p = this.corkscrewParams();
    const z = this.config.height;
    const rho = straightAxisOffset(z, p);
    const psi = helixPhase(z, this.time, p);
    const rc = lateralCoreRadius(z, p, this.time);
    return { x: rho * Math.cos(psi), y: rho * Math.sin(psi), psi, rho, rc };
  }

  /** Effective (turbulent) viscosity of the resolved closure, m^2/s. */
  nuEff(): number {
    return (this.config.uRef * this.config.domainM) / this.config.re;
  }

  /**
   * Lamb-Oseen swirl of one vortex, sampled on the grid.
   * `weight` collects a smooth core mask used by the antenna relaxation.
   */
  private addVortex(
    cx: number,
    cy: number,
    gamma: number,
    rc: number,
    sign: number,
    target: { u: Float64Array; v: Float64Array },
    weight?: Float64Array,
  ): void {
    const n = this.config.n;
    const L = this.config.domainM;
    const dx = L / n;
    const half = L / 2;
    const rc2 = rc * rc;
    const wSigma = 2.4 * rc;
    for (let i = 0; i < n; i++) {
      const px = (i + 0.5) * dx - half;
      for (let j = 0; j < n; j++) {
        const py = (j + 0.5) * dx - half;
        const rx = px - cx;
        const ry = py - cy;
        const r2 = rx * rx + ry * ry;
        const r = Math.sqrt(r2);
        const vt =
          ((sign * gamma) / (2 * Math.PI * Math.max(r, 1e-6))) * (1 - Math.exp(-r2 / rc2));
        const ex = r > 1e-9 ? -ry / r : 0;
        const ey = r > 1e-9 ? rx / r : 0;
        const idx = i * n + j;
        target.u[idx] += vt * ex;
        target.v[idx] += vt * ey;
        if (weight) weight[idx] = Math.max(weight[idx], Math.exp(-r2 / (wSigma * wSigma)));
      }
    }
  }

  private seedField(): void {
    const n = this.config.n;
    const u = new Float64Array(n * n);
    const v = new Float64Array(n * n);
    const p = this.corkscrewParams();
    const comp = this.companion();

    this.addVortex(0, 0, p.gamma1, p.R1, 1, { u, v });
    this.addVortex(comp.x, comp.y, gamma2(p), comp.rc, this.config.companionSign, { u, v });

    // deterministic perturbation: breaks the symmetry and excites the cascade
    const rng = mulberry32(this.config.seed);
    const amp = 0.015 * this.config.uRef;
    for (let i = 0; i < n * n; i++) {
      u[i] += amp * (rng() - 0.5);
      v[i] += amp * (rng() - 0.5);
    }
    this.grid.forward(u, this.uHat);
    this.grid.forward(v, this.vHat);
    this.grid.project(this.uHat, this.vHat);
  }

  private gyreActive(): boolean {
    const m = this.config.mode;
    if (m === "control" || this.config.gain <= 0) return false;
    if (m === "gyre") return true;
    return this.time >= 0.75 && this.time <= 2.15;
  }

  /** The right-hand side of the master operator on the horizontal plane. */
  private rhs(
    uHat: Spectrum,
    vHat: Spectrum,
    outU: Spectrum,
    outV: Spectrum,
  ): { u: Spectrum; v: Spectrum } {
    const n = this.config.n;
    const n2 = n * n;
    const dx = this.config.domainM / n;
    const u = this.bu;
    const v = this.bv;
    const w = this.bw;
    const wHat = this.bwHat;
    this.grid.curl(uHat, vHat, wHat);
    this.grid.inverse(uHat, u);
    this.grid.inverse(vHat, v);
    this.grid.inverse(wHat, w);

    const nonU = this.nonU;
    const nonV = this.nonV;
    for (let idx = 0; idx < n2; idx++) {
      nonU[idx] = v[idx] * w[idx];
      nonV[idx] = -u[idx] * w[idx];
      if (this.config.coriolis !== 0) {
        const f = this.config.coriolis;
        nonU[idx] += f * v[idx];
        nonV[idx] -= f * u[idx];
      }
    }

    // N(u): the pi-antenna coupling -- a relaxation toward the certified
    // design vortices, weighted by the vortex cores so the outer flow keeps
    // evolving freely. The target is refreshed once per step (the companion
    // moves far less than one cell within a step).
    if (this.config.antenna > 0) {
      const lambda = this.config.antenna * 0.05; // 1/s
      for (let idx = 0; idx < n2; idx++) {
        const g = lambda * this.weight[idx];
        nonU[idx] += g * (this.targetU[idx] - u[idx]);
        nonV[idx] += g * (this.targetV[idx] - v[idx]);
      }
    }

    const nonUHat = this.sNonU;
    const nonVHat = this.sNonV;
    this.grid.forward(nonU, nonUHat);
    this.grid.forward(nonV, nonVHat);

    // strain rate for the Smagorinsky term (physical units, 1/s)
    const strain = this.strain;
    for (let i = 0; i < n; i++) {
      const ip = (i + 1) % n;
      const im = (i - 1 + n) % n;
      for (let j = 0; j < n; j++) {
        const jp = (j + 1) % n;
        const jm = (j - 1 + n) % n;
        const dudx = (u[i * n + jp] - u[i * n + jm]) / (2 * dx);
        const dudy = (u[ip * n + j] - u[im * n + j]) / (2 * dx);
        const dvdx = (v[i * n + jp] - v[i * n + jm]) / (2 * dx);
        const dvdy = (v[ip * n + j] - v[im * n + j]) / (2 * dx);
        strain[i * n + j] = Math.hypot(dudx - dvdy, dudy + dvdx);
      }
    }
    let strainMean = 0;
    for (let idx = 0; idx < n2; idx++) strainMean += strain[idx];
    strainMean /= n2;
    const csDelta = this.config.cs * dx;
    this.lastNuTurb = csDelta * csDelta * strainMean;

    const nu0 = this.nuEff();
    for (let c = 0; c < 2; c++) {
      const srcHat = c === 0 ? nonUHat : nonVHat;
      const dstHat = c === 0 ? outU : outV;
      const srcState = c === 0 ? uHat : vHat;
      for (let idx = 0; idx < n2; idx++) {
        const nu = nu0 + (this.config.cs > 0 ? csDelta * csDelta * strain[idx] : 0);
        dstHat.re[idx] = srcHat.re[idx] - nu * this.grid.k2[idx] * srcState.re[idx];
        dstHat.im[idx] = srcHat.im[idx] - nu * this.grid.k2[idx] * srcState.im[idx];
      }
    }
    this.grid.project(outU, outV);
    return { u: outU, v: outV };
  }

  /** Refresh the certified design vortices used by the antenna relaxation. */
  private refreshAntennaTarget(): void {
    const n2 = this.config.n ** 2;
    this.targetU.fill(0);
    this.targetV.fill(0);
    this.weight.fill(0);
    const p = this.corkscrewParams();
    const comp = this.companion();
    const target = { u: this.targetU, v: this.targetV };
    this.addVortex(0, 0, p.gamma1, p.R1, 1, target, this.weight);
    this.addVortex(
      comp.x,
      comp.y,
      gamma2(p),
      comp.rc,
      this.config.companionSign,
      target,
      this.weight,
    );
    void n2;
  }

  /** The Rodrigues phase-gyre kick (letter B_b) in the horizontal plane. */
  private gyreKick(): void {
    const n = this.config.n;
    const n2 = n * n;
    const u = new Float64Array(n2);
    const v = new Float64Array(n2);
    const wHat = spectrum(n2);
    this.grid.curl(this.uHat, this.vHat, wHat);
    const w = new Float64Array(n2);
    this.grid.inverse(this.uHat, u);
    this.grid.inverse(this.vHat, v);
    this.grid.inverse(wHat, w);

    let sum = 0;
    for (let idx = 0; idx < n2; idx++) sum += w[idx] * w[idx];
    const wrms = Math.max(Math.sqrt(sum / n2), 1e-10);
    const delta = Math.max(this.config.delta * wrms, 1e-10);

    const rotU = new Float64Array(n2);
    const rotV = new Float64Array(n2);
    let angleSum = 0;
    for (let idx = 0; idx < n2; idx++) {
      const wm = Math.abs(w[idx]);
      const denom = Math.sqrt(wm * wm + delta * delta);
      // n = omega/|omega| is +- z_hat, so n x u_perp = +- (-v, u)
      const sgn = w[idx] >= 0 ? 1 : -1;
      const gate = Math.min(Math.max((wm - this.config.gate * wrms) / wrms, 0), 1);
      const thetaEff =
        ((this.config.thetaDeg * Math.PI) / 180) * this.config.gain * gate * (wm / denom);
      const s = Math.sin(thetaEff);
      const cs = Math.cos(thetaEff);
      rotU[idx] = u[idx] - sgn * s * v[idx] - u[idx] * (1 - cs);
      rotV[idx] = v[idx] + sgn * s * u[idx] - v[idx] * (1 - cs);
      angleSum += thetaEff;
    }
    this.gyreAngleSum += angleSum / n2;
    this.gyreKickCount += 1;

    this.grid.forward(rotU, this.uHat);
    this.grid.forward(rotV, this.vHat);
    this.grid.project(this.uHat, this.vHat);
  }

  /** One Heun step (or several). */
  step(steps = 1): FieldMetrics {
    const n = this.config.n;
    const n2 = n * n;
    const dx = this.config.domainM / n;
    for (let s = 0; s < steps; s++) {
      const umax = Math.max(this.speedMax(), 1e-6);
      const dt = Math.min((this.config.cfl * dx) / umax, 0.05 * this.config.domainM / umax);
      this.lastCfl = (umax * dt) / dx;

      // refresh the antenna target once per step
      if (this.config.antenna > 0) this.refreshAntennaTarget();

      const k1 = this.rhs(this.uHat, this.vHat, this.sK1U, this.sK1V);
      const predU = this.sPredU;
      const predV = this.sPredV;
      for (let idx = 0; idx < n2; idx++) {
        predU.re[idx] = this.uHat.re[idx] + dt * k1.u.re[idx];
        predU.im[idx] = this.uHat.im[idx] + dt * k1.u.im[idx];
        predV.re[idx] = this.vHat.re[idx] + dt * k1.v.re[idx];
        predV.im[idx] = this.vHat.im[idx] + dt * k1.v.im[idx];
      }
      this.grid.project(predU, predV);
      const k2 = this.rhs(predU, predV, this.sK2U, this.sK2V);
      const nextU = this.sNextU;
      const nextV = this.sNextV;
      for (let idx = 0; idx < n2; idx++) {
        nextU.re[idx] = this.uHat.re[idx] + 0.5 * dt * (k1.u.re[idx] + k2.u.re[idx]);
        nextU.im[idx] = this.uHat.im[idx] + 0.5 * dt * (k1.u.im[idx] + k2.u.im[idx]);
        nextV.re[idx] = this.vHat.re[idx] + 0.5 * dt * (k1.v.re[idx] + k2.v.re[idx]);
        nextV.im[idx] = this.vHat.im[idx] + 0.5 * dt * (k1.v.im[idx] + k2.v.im[idx]);
      }
      this.grid.project(nextU, nextV);
      this.uHat = nextU;
      this.vHat = nextV;

      if (this.gyreActive() && this.stepCount % this.config.kickEvery === 0) {
        this.gyreKick();
      }

      this.time += dt;
      this.stepCount += 1;
      // max |omega_z| of the updated state (one inverse transform)
      this.grid.curl(this.uHat, this.vHat, this.bwHat);
      this.grid.inverse(this.bwHat, this.bw);
      let vortMax = 0;
      for (let idx = 0; idx < n2; idx++) {
        const a = Math.abs(this.bw[idx]);
        if (a > vortMax) vortMax = a;
      }
      this.bkmIntegral += 0.5 * (this.prevVortMax + vortMax) * dt;
      this.prevVortMax = vortMax;
    }
    return this.metrics();
  }

  private speedMax(): number {
    const n2 = this.config.n ** 2;
    const u = new Float64Array(n2);
    const v = new Float64Array(n2);
    this.grid.inverse(this.uHat, u);
    this.grid.inverse(this.vHat, v);
    let m = 0;
    for (let idx = 0; idx < n2; idx++) m = Math.max(m, Math.hypot(u[idx], v[idx]));
    return m;
  }

  /** Azimuthal-mean radial profile and the cyclostrophic pressure deficit. */
  radialProfile(bins = 160): RadialProfile {
    const n = this.config.n;
    const n2 = n * n;
    const u = new Float64Array(n2);
    const v = new Float64Array(n2);
    this.grid.inverse(this.uHat, u);
    this.grid.inverse(this.vHat, v);
    const dx = this.config.domainM / n;
    const half = this.config.domainM / 2;
    const sumU = new Float64Array(bins);
    const sumS = new Float64Array(bins);
    const count = new Float64Array(bins);
    const rMax = half * 0.92;
    for (let i = 0; i < n; i++) {
      const px = (i + 0.5) * dx - half;
      for (let j = 0; j < n; j++) {
        const py = (j + 0.5) * dx - half;
        const r = Math.hypot(px, py);
        if (r > rMax) continue;
        const bin = Math.min(bins - 1, Math.floor((r / rMax) * bins));
        const ex = r > 1e-9 ? -py / r : 0;
        const ey = r > 1e-9 ? px / r : 0;
        sumU[bin] += u[i * n + j] * ex + v[i * n + j] * ey;
        sumS[bin] += Math.hypot(u[i * n + j], v[i * n + j]);
        count[bin] += 1;
      }
    }
    const r = new Float32Array(bins);
    const uTheta = new Float32Array(bins);
    const speed = new Float32Array(bins);
    for (let b = 0; b < bins; b++) {
      r[b] = ((b + 0.5) / bins) * rMax;
      if (count[b] > 0) {
        uTheta[b] = sumU[b] / count[b];
        speed[b] = sumS[b] / count[b];
      }
    }
    // cyclostrophic balance: dp/dr = rho u_theta^2 / r
    const deficit = new Float32Array(bins);
    for (let b = bins - 1; b > 0; b--) {
      const dr = r[b] - r[b - 1];
      const up = Math.abs(uTheta[b]);
      deficit[b - 1] = deficit[b] + this.config.rho * ((up * up) / Math.max(r[b], 1e-6)) * dr;
    }
    let rmw = 0;
    let umax = 0;
    for (let b = 0; b < bins; b++) {
      if (Math.abs(uTheta[b]) > umax) {
        umax = Math.abs(uTheta[b]);
        rmw = r[b];
      }
    }
    let deficitPeak = 0;
    for (let b = 0; b < bins; b++) deficitPeak = Math.max(deficitPeak, deficit[b]);
    return { r, uTheta, deficit, speed, rmw, deficitPeak };
  }

  /** Full metric set of the field. */
  metrics(): FieldMetrics {
    const n = this.config.n;
    const n2 = n * n;
    const u = new Float64Array(n2);
    const v = new Float64Array(n2);
    const wHat = spectrum(n2);
    this.grid.curl(this.uHat, this.vHat, wHat);
    const w = new Float64Array(n2);
    this.grid.inverse(this.uHat, u);
    this.grid.inverse(this.vHat, v);
    this.grid.inverse(wHat, w);
    let energy = 0;
    let enstrophy = 0;
    let vortMax = 0;
    let speedMax = 0;
    for (let idx = 0; idx < n2; idx++) {
      const uu = u[idx] * u[idx] + v[idx] * v[idx];
      energy += uu;
      enstrophy += w[idx] * w[idx];
      vortMax = Math.max(vortMax, Math.abs(w[idx]));
      speedMax = Math.max(speedMax, Math.sqrt(uu));
    }
    energy = 0.5 * (energy / n2);
    enstrophy = 0.5 * (enstrophy / n2);
    const radial = this.radialProfile();
    return {
      time: this.time,
      step: this.stepCount,
      energy,
      enstrophy,
      vorticityMax: vortMax,
      bkmIntegral: this.bkmIntegral,
      dissipation: this.nuEff() * 2 * enstrophy,
      divergenceMax: this.divergenceMax(),
      speedMax,
      rmw: radial.rmw,
      deficitPeak: radial.deficitPeak,
      cfl: this.lastCfl,
      nuEff: this.nuEff(),
      nuTurb: this.lastNuTurb,
      gyreMeanAngle: this.gyreKickCount ? this.gyreAngleSum / this.gyreKickCount : 0,
      gyreKicks: this.gyreKickCount,
    };
  }

  /**
   * Max |div u| -- computed spectrally, so it measures the residual of the
   * Leray projection itself (not the truncation error of a finite difference).
   */
  divergenceMax(): number {
    const n2 = this.config.n ** 2;
    const divHat = spectrum(n2);
    this.grid.divergence2(this.uHat, this.vHat, divHat);
    const div = new Float64Array(n2);
    this.grid.inverse(divHat, div);
    let m = 0;
    for (let idx = 0; idx < n2; idx++) m = Math.max(m, Math.abs(div[idx]));
    return m;
  }

  /** Snapshot for the renderer and the panels. */
  snapshot(): FieldSnapshot {
    const n = this.config.n;
    const n2 = n * n;
    const u = new Float64Array(n2);
    const v = new Float64Array(n2);
    this.grid.inverse(this.uHat, u);
    this.grid.inverse(this.vHat, v);
    const wHat = spectrum(n2);
    this.grid.curl(this.uHat, this.vHat, wHat);
    const w = new Float64Array(n2);
    this.grid.inverse(wHat, w);

    const omega = new Float32Array(n2);
    const speed = new Float32Array(n2);
    const uOut = new Float32Array(n2);
    const vOut = new Float32Array(n2);
    for (let idx = 0; idx < n2; idx++) {
      omega[idx] = w[idx];
      uOut[idx] = u[idx];
      vOut[idx] = v[idx];
      speed[idx] = Math.hypot(u[idx], v[idx]);
    }
    const radial = this.radialProfile();
    const deficit = new Float32Array(n2);
    const dx = this.config.domainM / n;
    const half = this.config.domainM / 2;
    const bins = radial.r.length;
    for (let i = 0; i < n; i++) {
      const px = (i + 0.5) * dx - half;
      for (let j = 0; j < n; j++) {
        const py = (j + 0.5) * dx - half;
        const r = Math.hypot(px, py);
        const bin = Math.min(bins - 1, Math.floor((r / (half * 0.92)) * bins));
        deficit[i * n + j] = radial.deficit[bin];
      }
    }
    const p = this.corkscrewParams();
    const comp = this.companion();
    return {
      n,
      domainM: this.config.domainM,
      omega,
      speed,
      u: uOut,
      v: vOut,
      deficit,
      metrics: this.metrics(),
      radial,
      corkscrew: {
        z: this.config.height,
        alphaDeg: this.config.alphaDeg,
        psi: comp.psi,
        rho: comp.rho,
        companionX: comp.x,
        companionY: comp.y,
        companionR: comp.rc,
        chirality: chirality(this.config.height, p),
        omegaP: precessionOmega(p),
        kH: helixWavenumber(p),
        gamma1: p.gamma1,
        gamma2: gamma2(p),
        r1: p.R1,
        r2: p.R2,
      },
    };
  }
}

/** Peak wind of the design vortex (used by the panels). */
export function designPeakWind(p: CorkscrewParams): number {
  return lambOseenPeak(p.gamma1, p.R1).vPeak;
}

export { tanAlpha };
