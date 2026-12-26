/** Tracer-like points circling at Ω(z) = u_θ,peak / r_c from the solver. Heights are fixed: w is not exported. */
import * as THREE from "three";
import type { sample } from "./data";
import { HEIGHT as VISUAL_HEIGHT_WORLD, SCALE as VISUAL_METERS_TO_WORLD } from "./scale";

export function createFlow(n = 3500) {
  const pos = new THREE.BufferAttribute(new Float32Array(n * 3), 3);
  const col = new THREE.BufferAttribute(new Float32Array(n * 3), 3);
  const geo = new THREE.BufferGeometry().setAttribute("position", pos).setAttribute("color", col);
  const mat = new THREE.PointsMaterial({ vertexColors: true, size: 0.035, transparent: true, opacity: 0.65, depthWrite: false });
  const points = new THREE.Points(geo, mat);
  points.renderOrder = 14;
  points.frustumCulled = false;
  const seed = Array.from({ length: n }, () => ({ h: Math.random() ** 1.6, a: Math.random() * 6.283, r: 0.9 + Math.random() * 0.6 }));
  return {
    points,
    update(data: ReturnType<typeof sample>, dt: number) {
      points.visible = !!data;
      if (!data) return;
      seed.forEach((p, i) => {
        const x = p.h * (data.z.length - 1), j = Math.min(Math.floor(x), data.z.length - 2), k = x - j;
        const at = (q: number[]) => q[j] + (q[j + 1] - q[j]) * k;
        const rc = at(data.rc), r = rc * p.r * VISUAL_METERS_TO_WORLD;
        p.a += (at(data.v) / rc) * dt;
        const h = Math.min(1, at(data.v) / 28);
        col.setXYZ(i, 0.3 + 0.7 * h, 0.55 + 0.1 * h, 0.9 - 0.65 * h);
        pos.setXYZ(i, r * Math.cos(p.a), (at(data.z) / 480) * VISUAL_HEIGHT_WORLD, r * Math.sin(p.a));
      });
      pos.needsUpdate = col.needsUpdate = true;
    },
    dispose() { geo.dispose(); mat.dispose(); },
  };
}
