/**
 * Node selftest: the browser twin of section 2.8 must reproduce the
 * committed Python protocol lab/stage2/data/stage11_vortex_core.json.
 * Run from app/: npm run selftest
 */
import { readFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import { dirname, join } from "node:path";
import assert from "node:assert/strict";
import { runExperiment, modalGrowthRates, VortexProfile } from "./vortex_core.ts";

const here = dirname(fileURLToPath(import.meta.url));
const protocolPath = join(here, "..", "..", "..", "lab", "stage2", "data", "stage11_vortex_core.json");
const protocol = JSON.parse(readFileSync(protocolPath, "utf8"));

// 1. profile reports (Rayleigh diagnostics) must match the Python run
const twin = runExperiment();
for (const name of ["rankine", "lamb_oseen"]) {
  const py = protocol.profiles[name];
  const js = twin.profiles[name];
  assert.ok(
    Math.abs(py.min_rayleigh_discriminant - js.minRayleighDiscriminant) < 1e-9,
    `${name}: min Phi mismatch`,
  );
  assert.equal(py.negative_fraction, js.negativeFraction, `${name}: negative fraction`);
  assert.equal(py.axisymmetric_sign_test, js.axisymmetricSignTest, `${name}: verdict`);
}

// 2. every scenario's per-mode growth rates must match to 1e-12
const specByName: Record<string, Record<string, number>> = {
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
const base = {
  axialWavenumber: 1.0, needleDamping: 0, ringDamping: 0, helixDamping: 0,
  azimuthalFastenerDamping: 0, ringToM2: 0, helixToM1: 0,
};
for (const [name, spec] of Object.entries(specByName)) {
  const py = protocol.scenarios[name];
  const rates = modalGrowthRates([0, 1, 2, 3, 4, 5], { ...base, ...spec } as Parameters<typeof modalGrowthRates>[1]);
  for (const [m, sigma] of rates) {
    const pySigma = py.growth_rates[String(m)];
    assert.ok(Math.abs(pySigma - sigma) < 1e-12, `${name} m=${m}: ${pySigma} vs ${sigma}`);
  }
  const pyMax = Math.max(...Object.values(py.growth_rates).map(Number));
  assert.ok(Math.abs(pyMax - Math.max(...rates.values())) < 1e-12, `${name}: max growth`);
}

// 3. spot-check the analytic vorticity of both profiles against the twin's
//    own numerical d(rV)/dr/r (mirrors the Python checks)
for (const name of ["rankine", "lamb_oseen"] as const) {
  const p = new VortexProfile(name);
  for (const r of [0.2, 0.5, 1.5, 2.0, 3.0]) {
    const h = 1e-6;
    const num = ((r + h) * p.velocity(r + h)[0] - (r - h) * p.velocity(r - h)[0]) / (2 * h) / r;
    const ana = p.axialVorticity(r)[0];
    assert.ok(Math.abs(num - ana) < 1e-5, `${name} zeta at r=${r}: ${num} vs ${ana}`);
  }
}

console.log("vortex_core.selftest ok");
