/**
 * Дополнительный самотест аналитических инвариантов для app/src/physics/.
 * Проверяет следствия, строго вытекающие из структуры вихря:
 *   1. Масштабную инвариантность gamma / S_theta и beta_mat / S_theta к R_c;
 *   2. Добротность основной моды Кельвина Q_1 >> 1;
 *   3. Точное подавление гармоник m = 1, 2 группой C_n и золотым шагом m = 4;
 *   4. Закон сохранения следа etaLat + etaHeave = 2 и близость к максимуму chi;
 *   5. Инвариантность Q_1 при вспышке ствола (Gamma = const => S_theta ~ kappa^-2).
 */
import assert from "node:assert/strict";
import {
  ASPECT,
  AZIMUTHAL_SHEAR_S1,
  COLLAR,
  GOLDEN_COLLAR_STEP,
  N_STATIONS,
  PI_A,
  PI_L,
  coreRadiusM,
  gammaRate,
  kelvinBand,
  liaBetaMatrix,
  screwLayout,
  stationAzimuth,
} from "./needles.ts";

// 1. Масштабная инвариантность к R_c при фиксированном сдвиге S_theta
const rBase = coreRadiusM();
for (const scale of [0.5, 1.0, 2.0, 3.5]) {
  const r = rBase * scale;
  const v = AZIMUTHAL_SHEAR_S1 * r;
  const g = gammaRate(4, 1, v, r);
  const g0 = gammaRate(4, 1, AZIMUTHAL_SHEAR_S1 * rBase, rBase);
  assert.ok(Math.abs(g - g0) < 1e-15, `gamma must be independent of R_c at scale=${scale}`);

  const b = liaBetaMatrix(v, r);
  const b0 = liaBetaMatrix(AZIMUTHAL_SHEAR_S1 * rBase, rBase);
  assert.ok(Math.abs(b - b0) < 1e-12, `betaMatrix must be independent of R_c at scale=${scale}`);
}

// 2. Аналитическая формула отношения gamma / S_theta и добротность Q_1
const gRef = gammaRate(4, 1);
const ratioExpected = (4 / (Math.PI * ASPECT)) * Math.log(1 + PI_L);
assert.ok(Math.abs(gRef / AZIMUTHAL_SHEAR_S1 - ratioExpected) < 1e-15);

const omega1 = kelvinBand(liaBetaMatrix(), 2)[1].omega;
const q1 = omega1 / gRef;
assert.ok(q1 > 930 && q1 < 945, `unexpected Q1=${q1}`);

// 3. Подавление угловых мультиполей: m=1,2 => 0, m=4 подавляется золотым шагом
function normMoment(nTheta: number, step: number, m: number): number {
  let re = 0;
  let im = 0;
  for (let s = 0; s < N_STATIONS; s += 1) {
    for (let arm = 0; arm < nTheta; arm += 1) {
      const th = s * ((2 * Math.PI * step) / COLLAR) + (2 * Math.PI * arm) / nTheta;
      re += Math.cos(m * th);
      im += Math.sin(m * th);
    }
  }
  return Math.hypot(re, im) / (N_STATIONS * nTheta);
}
assert.ok(normMoment(4, GOLDEN_COLLAR_STEP, 1) < 1e-12);
assert.ok(normMoment(4, GOLDEN_COLLAR_STEP, 2) < 1e-12);
assert.ok(normMoment(4, GOLDEN_COLLAR_STEP, 4) < 0.025);
assert.ok(Math.abs(normMoment(4, 0, 4) - 1.0) < 1e-12);

// Проверка, что stationAzimuth использует тот же шаг
assert.ok(Math.abs(stationAzimuth(1, 0, 4) - (2 * Math.PI * GOLDEN_COLLAR_STEP) / COLLAR) < 1e-15);

// 4. Инвариант следа спиральной намотки и близость к максимуму хиральности
for (const n of [3, 4, 5, 8, 12, 1200]) {
  const s = screwLayout(n);
  assert.ok(Math.abs(s.etaLat + s.etaHeave - 2.0) < 1e-12, `trace invariant broken for n=${n}`);
}
const s4 = screwLayout(4);
assert.ok(s4.chi / 0.5 > 0.99, `expected chi >= 99% of max at n=4, got ${s4.chi / 0.5}`);

// 5. Инвариантность Q_1 при вихревой вспышке (Gamma = const => V ~ 1/kappa, R ~ kappa)
for (const kappa of [1.0, 1.5, 2.0, 3.0]) {
  const rFlare = rBase * kappa;
  const vFlare = (AZIMUTHAL_SHEAR_S1 * rBase) / kappa;
  const gFlare = gammaRate(4, 1, vFlare, rFlare);
  const om1Flare = kelvinBand(liaBetaMatrix(vFlare, rFlare), 2)[1].omega;
  assert.ok(Math.abs(gFlare - gRef / (kappa * kappa)) < 1e-15);
  assert.ok(Math.abs(om1Flare / gFlare - q1) < 1e-10, `Q1 must stay invariant under flare kappa=${kappa}`);
}

console.log("analytical_invariants.selftest ok", { q1, piA: PI_A, m4Gold: normMoment(4, GOLDEN_COLLAR_STEP, 4) });
