/** Director mode: camera waypoints (relative to the storm) flown as a smooth spline, optionally recorded. */
import * as THREE from "three";
import { drive } from "./drive";
import { record, recording } from "./record";

const pts: THREE.Vector3[][] = [];
let t = -1, ours = false, pending = false;
export const director = {
  count: () => pts.length,
  playing: () => t >= 0,
  add: () => { pending = true; },
  clear() { pts.length = 0; t = -1; },
  play(film: boolean) {
    if (pts.length < 2) return;
    t = 0;
    if (film && !recording()) { record(); ours = true; }
  },
  update(cam: THREE.Vector3, target: THREE.Vector3, dt: number) {
    const o = new THREE.Vector3(drive.x, 0, drive.z);
    if (pending) { pts.push([cam.clone().sub(o), target.clone().sub(o)]); pending = false; }
    if (t < 0) return false;
    t += dt;
    const u = Math.min(1, t / ((pts.length - 1) * 4)), s = THREE.MathUtils.smoothstep(u, 0, 1);
    [cam, target].forEach((v, k) => v.copy(new THREE.CatmullRomCurve3(pts.map((p) => p[k])).getPoint(s)).add(o));
    if (u >= 1) { t = -1; if (ours && recording()) record(); ours = false; }
    return true;
  },
};
