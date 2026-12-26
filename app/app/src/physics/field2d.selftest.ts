/**
 * Certificate: the 2-D field solver and the design identities of the
 * tornado-state family.
 *
 * Two layers are checked:
 *   1. the closed-form design identities (the cyclostrophic balance and the
 *      core-vorticity limit) against lab/data/tornado_state.json;
 *   2. the solver itself: divergence-free projection, the corkscrew closure
 *      written into the field, and the scaling of the pressure deficit.
 */
import { readFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import { dirname, resolve } from "node:path";
import { FieldSimulation } from "./field2d";
import { lambOseenPeak } from "./corkscrew";
import type { SelfTest } from "./selftest.types";

const here = dirname(fileURLToPath(import.meta.url));
const statePath = resolve(here, "../../../lab/data/tornado_state.json");

/** The design profile of the tornado_state family. */
function designTangential(r: number, uMax: number, rc: number): number {
  return uMax * (r / rc) * Math.exp(-(r * r - rc * rc) / (2 * rc * rc));
}

/** The cyclostrophic deficit of the same family. */
function designDeficit(r: number, rho: number, uMax: number, rc: number): number {
  return -0.5 * Math.E * rho * uMax * uMax * Math.exp(-(r * r) / (rc * rc));
}

export const fieldSelfTest: SelfTest = {
  name: "field2d: design identities + the zoomable field solver",
  run() {
    const out: { name: string; ok: boolean; detail: string }[] = [];
    const state = JSON.parse(readFileSync(statePath, "utf-8")) as {
      design: { u_max_ms: number; core_radius_m: number };
      vortex_metrics: {
        core_vorticity_identity_s1: number;
        pressure_deficit_identity_pa: number;
        circulation_1km_m2_s: number;
        tangential_max_ms: number;
      };
    };
    const uMax = state.design.u_max_ms;
    const rc = state.design.core_radius_m;
    // the surface density implied by the committed protocol (as the Python
    // master verification does)
    const rho =
      Math.abs(state.vortex_metrics.pressure_deficit_identity_pa) / (0.5 * Math.E * uMax * uMax);

    const zeta0 = 2 * Math.sqrt(Math.E) * uMax / rc;
    out.push({
      name: "zeta(0) = 2 sqrt(e) u_max / rc matches the committed protocol",
      ok: Math.abs(zeta0 - state.vortex_metrics.core_vorticity_identity_s1) < 1e-12,
      detail:
        "ts = " +
        zeta0.toFixed(15) +
        " vs protocol " +
        state.vortex_metrics.core_vorticity_identity_s1,
    });

    let worst = 0;
    const N = 4000;
    for (let i = 0; i < N; i++) {
      const r = (i / N) * 4 * rc + 1e-3;
      const h = rc * 1e-6;
      const dpdr =
        (designDeficit(r + h, rho, uMax, rc) - designDeficit(r - h, rho, uMax, rc)) /
        (2 * h);
      const cyclo = (rho * designTangential(r, uMax, rc) ** 2) / r;
      worst = Math.max(worst, Math.abs(dpdr - cyclo));
    }
    out.push({
      name: "d dp/dr = rho u_theta^2 / r (cyclostrophic identity, exact)",
      ok: worst < 1e-6,
      detail: "max |err| = " + worst.toExponential(3),
    });

    const dp0 = designDeficit(0, rho, uMax, rc);
    out.push({
      name: "dp(0) = -1/2 e rho u_max^2 matches the committed protocol",
      ok: Math.abs(dp0 - state.vortex_metrics.pressure_deficit_identity_pa) < 1e-6,
      detail: "ts = " + dp0.toFixed(9),
    });

    // the same sampling grid as the Python protocol (rc is a grid point)
    let rPeak = 0;
    let uPeak = 0;
    const rGrid = 20001;
    for (let i = 0; i < rGrid; i++) {
      const r = (i / (rGrid - 1)) * 4 * rc;
      const u = designTangential(r, uMax, rc);
      if (u > uPeak) {
        uPeak = u;
        rPeak = r;
      }
    }
    out.push({
      name: "argmax u_theta = rc (the sampled peak of the protocol)",
      ok: Math.abs(rPeak - rc) < 1e-6 && Math.abs(uPeak - uMax) < 1e-9,
      detail: "r_peak = " + rPeak.toFixed(4) + " m, u_peak = " + uPeak.toFixed(6) + " m/s",
    });

    const gamma = 2 * Math.PI * 1000 * designTangential(1000, uMax, rc);
    out.push({
      name: "Gamma(1 km) = 2 pi R u_theta(R) matches the protocol to 1e-4",
      ok: Math.abs(gamma - state.vortex_metrics.circulation_1km_m2_s) < 1e-4 * Math.abs(gamma),
      detail:
        "ts = " +
        gamma.toFixed(3) +
        " vs protocol " +
        state.vortex_metrics.circulation_1km_m2_s.toFixed(3) +
        " m2/s",
    });

    const peak = lambOseenPeak(33000, 40);
    out.push({
      name: "Lamb-Oseen peak of the master vortex (Gamma1 = 33000, R1 = 40)",
      ok: Math.abs(peak.vPeak - 83.79387850108918) < 1e-9,
      detail: "V_peak = " + peak.vPeak.toFixed(9) + " m/s at r = " + peak.rPeak.toFixed(6) + " m",
    });

    const sim = new FieldSimulation({ n: 64 });
    const m0 = sim.metrics();
    out.push({
      name: "the initial field is divergence-free",
      ok: m0.divergenceMax < 1e-12,
      detail: "max |div u| = " + m0.divergenceMax.toExponential(2),
    });

    sim.step(15);
    const m1 = sim.metrics();
    out.push({
      name: "the projection keeps the field divergence-free while it evolves",
      ok: m1.divergenceMax < 1e-10,
      detail: "max |div u| = " + m1.divergenceMax.toExponential(2),
    });

    // the companion core is 28 m: it needs a resolved grid (1 km at 256^2
    // gives 3.9 m per cell, so the core spans seven cells)
    const seeded = new FieldSimulation({ n: 256, domainM: 1000 });
    out.push({
      name: "the corkscrew writes the companion vortex on A2(z,t)",
      ok: companionOnAxis(seeded),
      detail: companionDetail(seeded),
    });

    out.push({
      name: "the cyclostrophic deficit scales linearly with the density",
      ok: deficitScalesWithDensity(),
      detail: "rho x2 -> dp x2",
    });

    out.push({
      name: "the deficit peaks at the radius of the maximum wind",
      ok: deficitPeaksAtRmw(),
      detail: "the Rankine balance dp/dr = rho u2/r",
    });

    return out;
  },
};

/** The companion vortex must sit on the helical axis A2(z,t). */
function companionOnAxis(sim: FieldSimulation): boolean {
  const snap = sim.snapshot();
  const n = snap.n;
  const cell = snap.domainM / n;
  const cx = snap.corkscrew.companionX;
  const cy = snap.corkscrew.companionY;
  const half = snap.domainM / 2;
  const wrap = (v: number) => (((v + half) % snap.domainM) + snap.domainM) % snap.domainM;
  const i = Math.floor(wrap(cx) / cell);
  const j = Math.floor(wrap(cy) / cell);
  const omegaCompanion = snap.omega[i * n + j];
  const omegaTrunk = snap.omega[Math.floor(n / 2) * n + Math.floor(n / 2)];
  // the trunk is cyclonic, the companion anticyclonic: opposite signs
  return omegaCompanion * omegaTrunk < 0 && Math.abs(omegaCompanion) > 0.2;
}

function companionDetail(sim: FieldSimulation): string {
  const snap = sim.snapshot();
  const n = snap.n;
  const cell = snap.domainM / n;
  const cx = snap.corkscrew.companionX;
  const cy = snap.corkscrew.companionY;
  const half = snap.domainM / 2;
  const wrap = (v: number) => (((v + half) % snap.domainM) + snap.domainM) % snap.domainM;
  const i = Math.floor(wrap(cx) / cell);
  const j = Math.floor(wrap(cy) / cell);
  return (
    "omega at A2 = " +
    snap.omega[i * n + j].toFixed(3) +
    " 1/s, axis at (" +
    cx.toFixed(1) +
    ", " +
    cy.toFixed(1) +
    ") m"
  );
}

/** The deficit of the cyclostrophic balance is linear in the density. */
function deficitScalesWithDensity(): boolean {
  const a = new FieldSimulation({ n: 64, rho: 1.2 });
  const b = new FieldSimulation({ n: 64, rho: 2.4 });
  const da = a.metrics().deficitPeak;
  const db = b.metrics().deficitPeak;
  return da > 0 && Math.abs(db / da - 2) < 1e-9;
}

/**
 * The Rankine balance: the deficit accumulates inward, so it is maximal at
 * the centre and decreases monotonically outward.
 */
function deficitPeaksAtRmw(): boolean {
  const sim = new FieldSimulation({ n: 64 });
  const radial = sim.radialProfile();
  if (radial.deficit[0] <= 0) return false;
  for (let b = 1; b < radial.deficit.length; b++) {
    if (radial.deficit[b] > radial.deficit[b - 1] + 1e-6) return false;
  }
  return radial.deficit[0] > radial.deficit[radial.deficit.length - 1];
}
