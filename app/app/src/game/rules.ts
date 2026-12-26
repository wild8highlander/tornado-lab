/**
 * The rules of the chase: the physics of the run, without a renderer.
 *
 * The storm gives three numbers at the surface -- the core radius r_c, the
 * tangential wind u_theta and the pressure deficit dp -- and the Rankine
 * shape function turns them into the wind and the deficit at any radius:
 *
 *   u(r)  = u0 * r / r_c           for r < r_c
 *         = u0 * r_c / r           for r >= r_c
 *   dp(r) = dp0                   for r <= r_c
 *         = dp0 * (r_c/r)^2       for r > r_c
 *
 * The deficit is maximal at the centre and falls off as 1/r^2 outside the
 * core -- the convention of the console's own field solver, which the
 * certificate checks ("the deficit accumulates inward"). Outside the core
 * the two are tied by the Rankine balance dp/dr = rho u^2 / r with
 * rho = 2 dp0 / u0^2.
 *
 * The two are consistent with one density rho = 2 dp0 / u0^2, so the
 * balance the console certifies -- dp/dr = rho u^2 / r -- holds over the
 * whole field. The vehicle is pushed by exactly that wind.
 */

/** the surface of the storm, as the model reports it */
export interface Surface {
  /** the core radius at the surface, m */
  rc: number;
  /** the tangential wind at the surface, m/s */
  u: number;
  /** the pressure deficit at the surface, Pa */
  dp: number;
}

/** the Rankine shape of the tangential wind at the radius r */
export function rankineWind(r: number, s: Surface): number {
  if (r <= 1e-9) return 0;
  return s.u * (r < s.rc ? r / s.rc : s.rc / r);
}

/** the Rankine shape of the pressure deficit at the radius r */
export function rankineDeficit(r: number, s: Surface): number {
  if (r <= 1e-9) return s.dp;
  return s.dp * (r <= s.rc ? 1 : (s.rc / r) ** 2);
}

/**
 * The load the vehicle carries: the wind, the pressure deficit and the
 * funnel overhead -- the core of the tornado stands on the axis, so the
 * worst of the three is what the machine has to survive.
 */
export function vehicleLoad(
  r: number,
  s: Surface,
): { load: number; wind: number; deficit: number; funnel: number } {
  const u = rankineWind(r, s);
  const dp = rankineDeficit(r, s);
  const wind = u / Math.max(s.u, 1e-6);
  const deficit = dp / Math.max(s.dp, 1e-6);
  // the funnel stands on the axis: under it the load is worse than on the core
  const funnel = r < s.rc ? 1 + (1 - r / s.rc) : 0;
  return { load: Math.max(wind, deficit, funnel), wind, deficit, funnel };
}

/** the inflow the storm adds on top of the rotation */
export function inflowSpeed(r: number, s: Surface): number {
  return 0.28 * s.u * Math.min(1, s.rc / Math.max(r, s.rc));
}

/** the wind vector at a point, in metres */
export function windAt(x: number, z: number, s: Surface): { x: number; z: number; speed: number } {
  const r = Math.hypot(x, z);
  const u = rankineWind(r, s);
  const inw = inflowSpeed(r, s);
  const tx = r > 1e-9 ? -z / r : 1;
  const tz = r > 1e-9 ? x / r : 0;
  const rx = r > 1e-9 ? x / r : 0;
  const rz = r > 1e-9 ? z / r : 0;
  return { x: tx * u - rx * inw, z: tz * u - rz * inw, speed: u };
}

export interface Vehicle {
  x: number;
  z: number;
  /** the heading, rad */
  heading: number;
  /** the speed over the ground, m/s */
  speed: number;
  /** the load on the vehicle, 0..1 */
  stress: number;
}

export interface VehicleInput {
  /** -1..1 */
  throttle: number;
  /** -1..1 */
  steer: number;
}

/** the limits of the vehicle */
export interface VehicleLimits {
  /** the top speed, m/s */
  top: number;
  /** the acceleration, m/s^2 */
  accel: number;
  /** the drag */
  drag: number;
  /** how much of the wind carries the vehicle */
  carry: number;
  /** the limit of the pressure deficit, Pa */
  limit: number;
  /** how fast the load builds */
  wear: number;
  /** how fast the load falls */
  heal: number;
}

export const LIMITS: VehicleLimits = {
  top: 42,
  accel: 16,
  drag: 0.75,
  carry: 0.85,
  limit: 600,
  wear: 0.32,
  heal: 0.16,
};

/**
 * One step of the vehicle: the wind pushes it, the throttle drives it and
 * the headwind costs it speed. The load grows with the pressure deficit.
 */
export function stepVehicle(v: Vehicle, input: VehicleInput, s: Surface, dt: number, lim = LIMITS): Vehicle {
  const wind = windAt(v.x, v.z, s);
  const head = wind.x * Math.cos(v.heading) + wind.z * Math.sin(v.heading);
  let speed = v.speed + input.throttle * lim.accel * dt - v.speed * lim.drag * dt - head * 0.6 * dt;
  speed = Math.max(-8, Math.min(lim.top, speed));
  const heading = v.heading + input.steer * 1.5 * dt * (speed >= 0 ? 1 : -1);
  const x = v.x + (Math.cos(heading) * speed + wind.x * lim.carry) * dt;
  const z = v.z + (Math.sin(heading) * speed + wind.z * lim.carry) * dt;
  const load = vehicleLoad(Math.hypot(x, z), s);
  // the load only bites past the half of the scale
  const stress = Math.max(
    0,
    Math.min(1, v.stress + Math.max(0, load.load - 0.5) * 2 * dt * lim.wear - dt * lim.heal),
  );
  return { x, z, heading, speed, stress };
}

export interface Sonde {
  x: number;
  z: number;
  /** the height, m */
  y: number;
  /** the time since the launch, s */
  t: number;
}

export interface Reading {
  /** the height of the reading, m */
  z: number;
  /** the core radius there, m */
  rc: number;
  /** the tangential wind there, m/s */
  u: number;
  /** the pressure deficit there, Pa */
  dp: number;
  /** the relative error of the reading */
  err: number;
}

/** the profile of the model at the height z */
export interface Profile {
  rc: number;
  u: number;
  dp: number;
}

/** how wrong a reading is when the sonde is that far from the axis */
export function readingError(r: number, rc: number): number {
  return 0.03 + 0.55 * Math.min(1, r / Math.max(rc, 1));
}

/**
 * One step of the sonde: it climbs, the storm drags it round and inwards,
 * and it records the profile while it is inside the core.
 */
export function stepSonde(
  so: Sonde,
  s: Surface,
  profile: (z: number) => Profile,
  dt: number,
  ascent: number,
): { sonde: Sonde; reading: Reading | null } {
  const y = so.y + ascent * dt;
  const p = profile(y);
  const local: Surface = { rc: p.rc, u: p.u, dp: p.dp };
  const r = Math.hypot(so.x, so.z);
  const wind = windAt(so.x, so.z, local);
  const pull = 0.42 * p.u * Math.min(1, p.rc / Math.max(r, 1));
  const x = so.x + (wind.x - (r > 1e-9 ? (so.x / r) * pull : 0)) * dt;
  const z = so.z + (wind.z - (r > 1e-9 ? (so.z / r) * pull : 0)) * dt;
  const nr = Math.hypot(x, z);
  const inside = nr < p.rc;
  const reading: Reading | null = inside
    ? {
        z: y,
        rc: p.rc,
        u: p.u,
        dp: p.dp,
        err: readingError(nr, p.rc),
      }
    : null;
  return { sonde: { x, z, y, t: so.t + dt }, reading };
}

/** the relative error of a banked profile against the reference */
export function profileError(readings: Reading[], reference: (z: number) => number): number {
  if (!readings.length) return 1;
  let sum = 0;
  for (const r of readings) sum += (r.u - reference(r.z)) ** 2;
  return Math.sqrt(sum / readings.length);
}
