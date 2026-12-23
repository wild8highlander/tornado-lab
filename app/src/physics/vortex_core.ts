/**
 * Browser twin of lab/stage2/vortex_core_stability.py (Stage-2 section 2.8).
 * Same analytic profiles, same declared modal closure. The selftest
 * (vortex_core.selftest.ts) checks this twin against the committed Python
 * protocol lab/stage2/data/stage11_vortex_core.json.
 */

export type ProfileName = "rankine" | "lamb_oseen";

export class VortexProfile {
  readonly name: ProfileName;
  readonly coreRadius: number;
  readonly peakSpeed: number;

  constructor(name: ProfileName, coreRadius = 1.0, peakSpeed = 1.0) {
    this.name = name;
    this.coreRadius = coreRadius;
    this.peakSpeed = peakSpeed;
  }

  velocity(rIn: number | number[]): number[] {
    const R = this.coreRadius;
    const V = this.peakSpeed;
    const arr = Array.isArray(rIn) ? rIn : [rIn];
    if (arr.some((r) => r < 0)) throw new Error("r must be non-negative");
    if (this.name === "rankine") {
      return arr.map((r) => (r <= R ? (V * r) / R : (V * R) / Math.max(r, 1e-300)));
    }
    if (this.name === "lamb_oseen") {
      const c = 1.0 - Math.exp(-1.0);
      return arr.map((r) => {
        if (r === 0) return 0.0;
        const x = Math.max(r / R, 1e-12);
        return (V * (1.0 - Math.exp(-x * x))) / (c * Math.max(x, 1e-300));
      });
    }
    throw new Error("profile name must be rankine or lamb_oseen");
  }

  /** Ω = Vθ/r; Ω(0) := peak/core matches the Python twin's grid convention. */
  angularVelocity(rIn: number | number[]): number[] {
    const arr = Array.isArray(rIn) ? rIn : [rIn];
    const v = this.velocity(arr);
    return v.map((value, i) => (arr[i] > 0 ? value / arr[i] : this.peakSpeed / this.coreRadius));
  }

  /** ζ = (1/r) d(r Vθ)/dr, analytic for both profiles. */
  axialVorticity(rIn: number | number[]): number[] {
    const R = this.coreRadius;
    const V = this.peakSpeed;
    const arr = Array.isArray(rIn) ? rIn : [rIn];
    if (this.name === "rankine") return arr.map((r) => (r < R ? (2 * V) / R : 0.0));
    const c = 1.0 - Math.exp(-1.0);
    return arr.map((r) => {
      const x = r / R;
      return ((2 * V) / (R * c)) * Math.exp(-x * x);
    });
  }

  /** Φ = 2 Ω ζ; Φ < 0 is the local centrifugal-instability sign. */
  rayleighDiscriminant(rIn: number | number[]): number[] {
    const om = this.angularVelocity(rIn);
    const zeta = this.axialVorticity(rIn);
    return om.map((value, i) => 2.0 * value * zeta[i]);
  }
}

export interface ProfileReport {
  profile: string;
  minRayleighDiscriminant: number;
  negativeFraction: number;
  axisymmetricSignTest: "centrifugal-sign-risk" | "no-negative-region-detected";
  warning: string;
}

export function rayleighProfileReport(profile: VortexProfile, radii: number[]): ProfileReport {
  const phi = profile.rayleighDiscriminant(radii);
  const min = Math.min(...phi);
  const neg = phi.filter((p) => p < -1e-12).length / phi.length;
  return {
    profile: profile.name,
    minRayleighDiscriminant: min,
    negativeFraction: neg,
    axisymmetricSignTest: neg > 0 ? "centrifugal-sign-risk" : "no-negative-region-detected",
    warning: "A local sign diagnostic is not a complete stability proof.",
  };
}

export interface ModalParameters {
  viscosity: number;
  axialWavenumber: number;
  baseGrowth: number;
  needleDamping: number;
  ringDamping: number;
  helixDamping: number;
  azimuthalFastenerDamping: number;
  ringToM2: number;
  helixToM1: number;
}

export function defaultModalParameters(): ModalParameters {
  return {
    viscosity: 0.02,
    axialWavenumber: 1.0,
    baseGrowth: 0.0,
    needleDamping: 0.0,
    ringDamping: 0.0,
    helixDamping: 0.0,
    azimuthalFastenerDamping: 0.0,
    ringToM2: 0.0,
    helixToM1: 0.0,
  };
}

/** sigma_m = g0 - nu(k^2+m^2) - d_m + cross_m — the declared closure. */
export function modalGrowthRates(modes: number[], p: ModalParameters): Map<number, number> {
  for (const [key, value] of Object.entries(p)) {
    if (!Number.isFinite(value)) throw new Error(`${key} must be finite`);
  }
  if (p.viscosity < 0) throw new Error("viscosity must be >= 0");
  if (p.axialWavenumber < 0) throw new Error("k must be >= 0");
  const out = new Map<number, number>();
  for (const m of modes) {
    if (!Number.isInteger(m) || m < 0) throw new Error("modes must be nonnegative integers");
    let damping = 0.0;
    if (m === 1) damping += p.needleDamping + p.helixDamping;
    if (m === 0) damping += p.ringDamping;
    if (m >= 2) damping += p.azimuthalFastenerDamping;
    let cross = 0.0;
    if (m === 2) cross += p.ringToM2;
    if (m === 1) cross += p.helixToM1;
    out.set(m, p.baseGrowth - p.viscosity * (p.axialWavenumber ** 2 + m * m) - damping + cross);
  }
  return out;
}

export type ModeClass = "growing" | "decaying" | "neutral";

export function classifyModes(rates: Map<number, number>, tol = 1e-12): Map<number, ModeClass> {
  const out = new Map<number, ModeClass>();
  for (const [m, s] of rates) {
    out.set(m, s > tol ? "growing" : s < -tol ? "decaying" : "neutral");
  }
  return out;
}

/** Exact exponential evolution of the constant-coefficient modal ODE. */
export function evolveModes(
  initial: Map<number, complex>,
  rates: Map<number, number>,
  times: number[],
): Map<number, complex[]> {
  for (let i = 1; i < times.length; i += 1) if (times[i] < times[i - 1]) throw new Error("times must be nondecreasing");
  const out = new Map<number, complex[]>();
  for (const [m, a0] of initial) {
    const rate = rates.get(m);
    if (rate === undefined) throw new Error(`missing growth rate for m=${m}`);
    out.set(m, times.map((t) => ({ re: a0.re * Math.exp(rate * t), im: a0.im * Math.exp(rate * t) })));
  }
  return out;
}

export type complex = { re: number; im: number };

export interface Scenario {
  parameters: ModalParameters;
  growthRates: Map<number, number>;
  classification: Map<number, ModeClass>;
  maxGrowthRate: number;
}

export const SCENARIO_MODES = [0, 1, 2, 3, 4, 5];

export function runExperiment(): {
  profiles: Record<string, ProfileReport>;
  scenarios: Record<string, Scenario>;
} {
  const radii = Array.from({ length: 501 }, (_, i) => (5.0 * i) / 500);
  const profiles: Record<string, ProfileReport> = {
    rankine: rayleighProfileReport(new VortexProfile("rankine"), radii),
    lamb_oseen: rayleighProfileReport(new VortexProfile("lamb_oseen"), radii),
  };
  const scenariosSpec: Record<string, Partial<ModalParameters>> = {
    control: { baseGrowth: 0.16, viscosity: 0.012 },
    needles_only: { baseGrowth: 0.16, viscosity: 0.012, needleDamping: 0.12 },
    needles_rings: { baseGrowth: 0.16, viscosity: 0.012, needleDamping: 0.12, ringDamping: 0.08, ringToM2: 0.03 },
    needles_rings_helix: {
      baseGrowth: 0.16, viscosity: 0.012, needleDamping: 0.12, ringDamping: 0.08,
      helixDamping: 0.05, ringToM2: 0.03, helixToM1: 0.02,
    },
    all_hypothetical_structures: {
      baseGrowth: 0.16, viscosity: 0.012, needleDamping: 0.12, ringDamping: 0.08,
      helixDamping: 0.05, azimuthalFastenerDamping: 0.06, ringToM2: 0.03, helixToM1: 0.02,
    },
  };
  const scenarios: Record<string, Scenario> = {};
  for (const [name, spec] of Object.entries(scenariosSpec)) {
    const parameters = { ...defaultModalParameters(), ...spec };
    const growthRates = modalGrowthRates(SCENARIO_MODES, parameters);
    const classification = classifyModes(growthRates);
    scenarios[name] = {
      parameters,
      growthRates,
      classification,
      maxGrowthRate: Math.max(...growthRates.values()),
    };
  }
  return { profiles, scenarios };
}
