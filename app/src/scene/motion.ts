/** Manual steering (visual only): arrows/WASD relative to the view, or a double-clicked goal. */
import * as THREE from "three";
import { drive } from "./drive";
const prev = { x: 0, z: 0 };
export function move(cam: THREE.Vector3, target: THREE.Vector3, dt: number) {
  const has = (k: string) => (drive.keys.has(k) ? 1 : 0);
  const fx = target.x - cam.x, fz = target.z - cam.z, fl = Math.hypot(fx, fz) || 1;
  const a = has("up") - has("down"), s = has("right") - has("left");
  let ix = (a * fx - s * fz) / fl, iz = (a * fz + s * fx) / fl;
  if (a || s) drive.goal = null;
  else if (drive.goal) {
    const dx = drive.goal.x - drive.x, dz = drive.goal.z - drive.z, d = Math.hypot(dx, dz);
    if (d < 0.3) drive.goal = null;
    else { ix = (dx / d) * Math.min(1, d / 3); iz = (dz / d) * Math.min(1, d / 3); }
  }
  const top = 4 * drive.m.speed * (has("boost") ? 3 : 1);
  drive.vx = THREE.MathUtils.damp(drive.vx, ix * top, 2.5, dt);
  drive.vz = THREE.MathUtils.damp(drive.vz, iz * top, 2.5, dt);
  drive.x = THREE.MathUtils.clamp(drive.x + drive.vx * dt, -400, 400);
  drive.z = THREE.MathUtils.clamp(drive.z + drive.vz * dt, -400, 400);
  for (const p of [cam, target]) { p.x += drive.x - prev.x; p.z += drive.z - prev.z; }
  prev.x = drive.x;
  prev.z = drive.z;
}
