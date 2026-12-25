/** Visual-only scenery: trees and houses the funnel tears up, so motion and scale show. */
import * as THREE from "three";
import { mergeGeometries } from "three/addons/utils/BufferGeometryUtils.js";

export function createWorld() {
  const group = new THREE.Group();
  const house = mergeGeometries([
    new THREE.BoxGeometry(0.5, 0.3, 0.36).translate(0, 0.15, 0).toNonIndexed(),
    new THREE.ConeGeometry(0.37, 0.22, 4).rotateY(Math.PI / 4).translate(0, 0.41, 0).toNonIndexed(),
  ]);
  const kinds = [
    { geo: new THREE.ConeGeometry(0.17, 0.7, 7).translate(0, 0.35, 0) as THREE.BufferGeometry, color: "#24402c", n: 2600 },
    { geo: house, color: "#a8917a", n: 450 },
  ].map(({ geo, color, n }) => {
    const mat = new THREE.MeshStandardMaterial({ color, roughness: 0.9, flatShading: true });
    const mesh = new THREE.InstancedMesh(geo, mat, n);
    mesh.frustumCulled = false;
    group.add(mesh);
    const items = Array.from({ length: n }, () => {
      const r = 5 + Math.pow(Math.random(), 0.7) * 280;
      const a = Math.random() * Math.PI * 2;
      return { x: Math.cos(a) * r, z: Math.sin(a) * r, y: 0, r: 0, a: 0, s: 0.6 + Math.random() * 0.8, rot: Math.random() * 6.28, fly: false, broken: false };
    });
    return { mesh, mat, geo, items };
  });
  const o = new THREE.Object3D();
  const place = (mesh: THREE.InstancedMesh, i: number, p: (typeof kinds)[number]["items"][number], t: number) => {
    o.position.set(p.x, p.y, p.z);
    o.rotation.set(p.fly ? t * 3 + i : 0, p.rot, p.fly ? t * 2 : p.broken ? 1.45 : 0);
    o.scale.setScalar(p.s);
    o.updateMatrix();
    mesh.setMatrixAt(i, o.matrix);
    mesh.instanceMatrix.needsUpdate = true;
  };
  for (const k of kinds) k.items.forEach((p, i) => place(k.mesh, i, p, 0));
  return {
    group,
    update(dt: number, t: number, tx: number, tz: number, radius: number, height: number) {
      for (const { mesh, items } of kinds) {
        for (let i = 0; i < items.length; i += 1) {
          const p = items[i];
          if (!p.fly) {
            const d = Math.hypot(p.x - tx, p.z - tz);
            if (d > radius) continue;
            p.fly = true;
            p.r = d;
            p.a = Math.atan2(p.z - tz, p.x - tx);
          }
          p.a += (dt * 4) / (0.5 + p.r / radius);
          p.y += dt * p.s * height * 0.18;
          p.r += dt * radius * 0.15;
          if (p.y > height * 0.8 || p.r > radius * 2.5) {
            p.fly = false;
            p.broken = true;
            p.y = 0;
            p.r = radius * (1.3 + Math.random() * 1.5);
          }
          p.x = tx + Math.cos(p.a) * p.r;
          p.z = tz + Math.sin(p.a) * p.r;
          place(mesh, i, p, t);
        }
      }
    },
    dispose() { for (const k of kinds) { k.geo.dispose(); k.mat.dispose(); k.mesh.dispose(); } },
  };
}
