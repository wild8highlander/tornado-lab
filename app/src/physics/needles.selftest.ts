import assert from "node:assert/strict";
import {
  ASPECT,
  CERTIFIED_GAMMA,
  COLLAR,
  GOLDEN_COLLAR_STEP,
  N_STATIONS,
  PI_A,
  PI_L,
  gammaRate,
  scalesFor,
  screwLayout,
  vMaxMs,
} from "./needles.ts";

assert.equal(PI_L / PI_A, ASPECT);
assert.equal(COLLAR, 1200);
assert.equal(GOLDEN_COLLAR_STEP, 458);
assert.equal(N_STATIONS, 30);
assert.ok(Math.abs(vMaxMs() - 23.25) < 1e-9);
const scales = scalesFor(4, 1);
assert.ok(Math.abs(scales.gamma - CERTIFIED_GAMMA) / CERTIFIED_GAMMA < 1e-9);
assert.ok(Math.abs(gammaRate(4, 1) - CERTIFIED_GAMMA) < 1e-12);
assert.ok(scales.survival < 0.05);
assert.ok(scales.survival > 0.03);
const screw = screwLayout(4);
assert.equal(screw.sinB, 0.75);
assert.ok(Math.abs(screw.etaLat - 1.5625) < 1e-12);
assert.ok(Math.abs(screw.chi - 0.75 * Math.sqrt(0.4375)) < 1e-12);
assert.ok(Math.abs(screw.betaDeg - 48.59037789051153) < 1e-9);
assert.ok(screw.nTurns > 0.4 && screw.nTurns < 0.44);
assert.ok(screw.pitchM < screw.scrutonPitchM);
const ribs = screwLayout(3);
assert.equal(ribs.nTurns, 0);
assert.equal(ribs.etaLat, 2);
assert.equal(ribs.chi, 0);
const tight = screwLayout(1200);
assert.ok(Math.abs(tight.etaLat - 1) < 1e-4);
assert.ok(tight.chi < 0.003);
console.log("needles.selftest ok", scales.gamma, screw.nTurns);
