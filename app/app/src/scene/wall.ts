/** Wall graph: arcs (bit 1, periodic in azimuth), screws (bit 2), joints (bit 4). Drawn on radius r_c(z). */
import * as THREE from "three";
import type { sample } from "./data";
import { HEIGHT as VISUAL_HEIGHT_WORLD, SCALE as VISUAL_METERS_TO_WORLD } from "./scale";

export function createWall() {
  const pos = new THREE.BufferAttribute(new Float32Array(24 * 64 * 12), 3);
  const col = new THREE.BufferAttribute(new Float32Array(24 * 64 * 12), 3);
  const geo = new THREE.BufferGeometry().setAttribute("position", pos).setAttribute("color", col);
  const mat = new THREE.LineBasicMaterial({ vertexColors: true, transparent: true, opacity: 0.6, depthWrite: false, blending: THREE.AdditiveBlending });
  const lines = new THREE.LineSegments(geo, mat);
  lines.renderOrder = 13;
  lines.frustumCulled = false;
  return {
    lines,
    update(data: ReturnType<typeof sample>) {
      lines.visible = !!data;
      if (!data) return;
      let n = 0;
      const bit = (i: number, j: number) => parseInt(data.rows[i][j % 64], 16);
      const put = (i: number, j: number, c: number[]) => {
        const a = (j * Math.PI) / 32, r = data.rc[i] * VISUAL_METERS_TO_WORLD;
        pos.setXYZ(n, r * Math.cos(a), (data.z[i] / 480) * VISUAL_HEIGHT_WORLD, r * Math.sin(a));
        col.setXYZ(n++, c[0], c[1], c[2]);
      };
      for (let i = 0; i < data.rows.length; i++)
        for (let j = 0; j < 64; j++) {
          const b = bit(i, j), joint = (b & 4) !== 0;
          if (b & 1 && bit(i, j + 1) & 1) { const c = joint ? [1, 1, 1] : [1, 0.62, 0.2]; put(i, j, c); put(i, j + 1, c); }
          if (i + 1 < data.rows.length && b & 2 && bit(i + 1, j) & 2) { const c = joint ? [1, 1, 1] : [0.2, 0.75, 1]; put(i, j, c); put(i + 1, j, c); }
        }
      geo.setDrawRange(0, n);
      pos.needsUpdate = col.needsUpdate = true;
    },
    dispose() { geo.dispose(); mat.dispose(); },
  };
}
