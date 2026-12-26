/**
 * Certificate: the rules of the chase.
 *
 * The chase has no licence to invent physics. Its wind and its pressure
 * deficit come from the model's own surface values through the Rankine
 * shape function, and the two must agree with one density -- the balance
 * dp/dr = rho u^2 / r that the field certificate checks.
 */
import { inflowSpeed, rankineDeficit, rankineWind, stepSonde, stepVehicle, vehicleLoad, windAt } from "./rules";
import type { SelfTest } from "../physics/selftest.types";

const SURFACE = { rc: 37, u: 27.7, dp: 698.5 };

export const chaseSelfTest: SelfTest = {
  name: "chase: the Rankine shape of the wind, the vehicle and the sonde",
  run() {
    const out: { name: string; ok: boolean; detail: string }[] = [];
    const s = SURFACE;

    // the wind is continuous at the core radius
    const inside = rankineWind(s.rc - 1e-6, s);
    const outside = rankineWind(s.rc + 1e-6, s);
    out.push({
      name: "the tangential wind is continuous at r_c",
      ok: Math.abs(inside - outside) < 1e-6,
      detail: inside.toFixed(6) + " vs " + outside.toFixed(6) + " m/s",
    });

    // the wind peaks at the core radius
    out.push({
      name: "the wind peaks at r_c and decays as 1/r outside it",
      ok:
        Math.abs(rankineWind(s.rc, s) - s.u) < 1e-9 &&
        Math.abs(rankineWind(0, s)) < 1e-12 &&
        Math.abs(rankineWind(2 * s.rc, s) - s.u / 2) < 1e-9,
      detail: "u(r_c) = " + rankineWind(s.rc, s).toFixed(3) + ", u(2 r_c) = " + rankineWind(2 * s.rc, s).toFixed(3),
    });

    // the deficit accumulates inward, as the field solver has it
    out.push({
      name: "the pressure deficit is maximal at the centre and decays as 1/r^2",
      ok:
        Math.abs(rankineDeficit(0, s) - s.dp) < 1e-6 &&
        Math.abs(rankineDeficit(s.rc, s) - s.dp) < 1e-6 &&
        Math.abs(rankineDeficit(2 * s.rc, s) - s.dp / 4) < 1e-6,
      detail: "dp(0) = " + rankineDeficit(0, s).toFixed(1) + " Pa, dp(2 r_c) = " + rankineDeficit(2 * s.rc, s).toFixed(1) + " Pa",
    });

    // outside the core the deficit and the wind agree with one density
    const rho = (2 * s.dp) / (s.u * s.u);
    let worst = 0;
    for (const r of [1.2, 1.5, 2.0, 3.0, 4.0].map((f) => f * s.rc)) {
      const h = 1e-4 * s.rc;
      const d = (rankineDeficit(r + h, s) - rankineDeficit(r - h, s)) / (2 * h);
      const want = -(rho * rankineWind(r, s) ** 2) / r;
      worst = Math.max(worst, Math.abs(d - want) / Math.max(1, Math.abs(want)));
    }
    out.push({
      name: "dp/dr = rho u^2 / r holds outside the core",
      ok: worst < 1e-4,
      detail: "rho = " + rho.toFixed(4) + " kg/m^3, worst relative error " + worst.toExponential(2),
    });

    // the wind is tangential, with the inflow along the radius
    const w = windAt(120, 0, s);
    out.push({
      name: "the wind at the vehicle is tangential, with the inflow inward",
      ok:
        Math.abs(w.z - rankineWind(120, s)) < 1e-9 &&
        Math.abs(w.x + inflowSpeed(120, s)) < 1e-9,
      detail: "w = (" + w.x.toFixed(3) + ", " + w.z.toFixed(3) + ") m/s",
    });

    // the vehicle is carried by the wind and slowed by the headwind
    const parked = stepVehicle({ x: 150, z: 0, heading: 0, speed: 0, stress: 0 }, { throttle: 0, steer: 0 }, s, 0.5);
    out.push({
      name: "the wind carries the vehicle even with no throttle",
      ok: Math.hypot(parked.x - 150, parked.z) > 1,
      detail: "moved " + Math.hypot(parked.x - 150, parked.z).toFixed(2) + " m in 0.5 s",
    });
    const into = stepVehicle({ x: 150, z: 0, heading: 0, speed: 20, stress: 0 }, { throttle: 1, steer: 0 }, s, 0.5);
    const withWind = stepVehicle({ x: 150, z: 0, heading: Math.PI, speed: 20, stress: 0 }, { throttle: 1, steer: 0 }, s, 0.5);
    out.push({
      name: "driving into the wind costs speed",
      ok: withWind.speed < into.speed,
      detail: "with the wind " + withWind.speed.toFixed(2) + " m/s, against it " + into.speed.toFixed(2) + " m/s",
    });

    // the load: the worst of the wind, the deficit and the funnel overhead
    const under = vehicleLoad(0, s);
    const core = vehicleLoad(s.rc, s);
    const out2 = vehicleLoad(2 * s.rc, s);
    out.push({
      name: "the load peaks on the core and falls away outside it",
      ok: under.load > 0.99 && core.load > 0.99 && out2.load < 0.6,
      detail:
        "under the funnel " + under.load.toFixed(2) +
        ", on the core " + core.load.toFixed(2) +
        ", outside " + out2.load.toFixed(2),
    });
    const load = stepVehicle({ x: 0, z: 0, heading: 0, speed: 0, stress: 0 }, { throttle: 0, steer: 0 }, s, 1);
    const clear = stepVehicle({ x: 2 * s.rc, z: 0, heading: 0, speed: 0, stress: 0 }, { throttle: 0, steer: 0 }, s, 1);
    out.push({
      name: "the load builds on the vehicle only near the core",
      ok: load.stress > 0.1 && clear.stress === 0,
      detail:
        "stress under the funnel = " + load.stress.toFixed(3) +
        ", outside = " + clear.stress.toFixed(3),
    });

    // the sonde: near the axis it is captured, far away it is not
    const profile = (z: number) => ({ rc: 37 + z * 0.15, u: 27.7 - z * 0.03, dp: 698 - z * 1.3 });
    const near = stepSonde({ x: 20, z: 0, y: 40, t: 0 }, s, profile, 0.5, 18);
    const far = stepSonde({ x: 300, z: 0, y: 40, t: 0 }, s, profile, 0.5, 18);
    out.push({
      name: "a sonde launched near the axis records the profile",
      ok: near.reading !== null && near.reading.err < 0.2,
      detail: near.reading ? "err = " + near.reading.err.toFixed(3) : "no reading",
    });
    out.push({
      name: "a sonde launched far from the axis records nothing",
      ok: far.reading === null,
      detail: "r = " + Math.hypot(far.sonde.x, far.sonde.z).toFixed(0) + " m",
    });

    return out;
  },
};
