/** Engineering view: the r_c(z) surface coloured by data, with a cutaway, and glTF export in true metres. */
import * as THREE from "three";
import { GLTFExporter } from "three/addons/exporters/GLTFExporter.js";
import { ui, type sample } from "./data";
import { HEIGHT, SCALE } from "./scale";
import { save } from "./record";

const N = 96;
export function createEng() {
  const pos = new THREE.BufferAttribute(new Float32Array(24 * (N + 1) * 3), 3), col = pos.clone();
  const index: number[] = [];
  for (let i = 0; i < 23; i++) for (let j = 0; j < N; j++) {
    const a = i * (N + 1) + j, b = a + N + 1;
    index.push(a, b, a + 1, b, b + 1, a + 1);
  }
  const geo = new THREE.BufferGeometry().setAttribute("position", pos).setAttribute("color", col);
  geo.setIndex(index);
  const mat = new THREE.MeshStandardMaterial({ vertexColors: true, side: THREE.DoubleSide, roughness: 0.55 });
  const mesh = new THREE.Mesh(geo, mat), c = new THREE.Color();
  mesh.castShadow = true;
  mesh.frustumCulled = false;
  return {
    mesh,
    update(d: ReturnType<typeof sample>) {
      mesh.visible = ui.eng && !!d;
      if (!d) return;
      const q = ui.color === "v" ? d.v : d.dp, lo = Math.min(...q), hi = Math.max(...q);
      ui.range = [lo, hi];
      for (let i = 0; i < 24; i++) {
        c.setHSL(0.62 * (1 - (q[i] - lo) / (hi - lo || 1)), 0.75, 0.5);
        for (let j = 0; j <= N; j++) {
          const a = (j / N) * 2 * Math.PI * (1 - (ui.eng ? ui.cut : 0)), n = i * (N + 1) + j, r = d.rc[i] * SCALE;
          pos.setXYZ(n, r * Math.cos(a), (d.z[i] / 480) * HEIGHT, r * Math.sin(a));
          col.setXYZ(n, c.r, c.g, c.b);
        }
      }
      pos.needsUpdate = col.needsUpdate = true;
      geo.computeVertexNormals();
    },
    exportGltf(wall: THREE.BufferGeometry) {
      const lines = new THREE.BufferGeometry();
      for (const k of ["position", "color"]) lines.setAttribute(k, new THREE.BufferAttribute((wall.getAttribute(k).array as Float32Array).slice(0, wall.drawRange.count * 3), 3));
      const root = new THREE.Group(), surface = new THREE.Mesh(geo, mat), net = new THREE.LineSegments(lines, new THREE.LineBasicMaterial({ vertexColors: true }));
      surface.name = "r_c_surface";
      net.name = "wall_network";
      root.add(surface, net);
      root.scale.set(1 / SCALE, 480 / HEIGHT, 1 / SCALE);
      new GLTFExporter().parse(root, (out) => save(new Blob([out as ArrayBuffer]), "tornado.glb"), console.error, { binary: true });
    },
    dispose() { geo.dispose(); mat.dispose(); },
  };
}
