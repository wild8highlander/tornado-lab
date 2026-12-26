/** Art layer, not computed physics: debris, dust skirt, power lines, hills, shadow catcher. */
import * as THREE from "three";
import { at, type sample } from "./data";
import { HEIGHT, SCALE } from "./scale";

export function createArt() {
  const storm = new THREE.Group(), land = new THREE.Group(), o = new THREE.Object3D(), R = Math.random;
  const std = (color: number, extra = {}) => new THREE.MeshStandardMaterial({ color, roughness: 0.85, ...extra });
  const inst = (g: THREE.BufferGeometry, m: THREE.Material, n: number, to: THREE.Group) => {
    const x = new THREE.InstancedMesh(g, m, n);
    x.castShadow = true;
    x.frustumCulled = false;
    to.add(x);
    return x;
  };
  const debris = [
    inst(new THREE.BoxGeometry(0.22, 0.025, 0.05), std(0x8a6a45), 80, storm),
    inst(new THREE.BoxGeometry(0.16, 0.008, 0.12), std(0x9aa3ab, { metalness: 0.7 }), 50, storm),
    inst(new THREE.CylinderGeometry(0.007, 0.014, 0.2, 5), std(0x4a3a28), 90, storm),
  ].map((mesh) => ({ mesh, p: Array.from({ length: mesh.count }, () => ({ h: R() ** 2.5 * 0.7, a: R() * 6.283, r: 1.2 + R() * 1.6, s: 1 + R() * 5 })) }));
  const skirtGeo = new THREE.BufferGeometry().setAttribute("position", new THREE.BufferAttribute(new Float32Array(2400), 3));
  const skirt = new THREE.Points(skirtGeo, new THREE.PointsMaterial({ color: 0x8c7254, size: 0.22, transparent: true, opacity: 0.16, depthWrite: false }));
  skirt.frustumCulled = false;
  storm.add(skirt);
  const sk = Array.from({ length: 800 }, () => ({ a: R() * 6.283, r: 1 + R() * 2.2, y: R() ** 2 }));

  const poles = inst(new THREE.CylinderGeometry(0.02, 0.03, 0.9, 6).translate(0, 0.45, 0), std(0x3b2e22), 25, land);
  const wire: number[] = [];
  for (let i = 0; i < 25; i++) {
    o.position.set(-36 + i * 3, 0, -7);
    o.updateMatrix();
    poles.setMatrixAt(i, o.matrix);
    if (i < 24) for (const dz of [-0.08, 0.08]) for (let k = 0; k < 8; k++) for (const u of [k / 8, (k + 1) / 8]) wire.push(-36 + (i + u) * 3, 0.88 - 0.5 * u * (1 - u), -7 + dz);
  }
  land.add(new THREE.LineSegments(new THREE.BufferGeometry().setAttribute("position", new THREE.Float32BufferAttribute(wire, 3)), new THREE.LineBasicMaterial({ color: 0x15171a })));
  const hills = inst(new THREE.ConeGeometry(1, 1, 24).translate(0, 0.5, 0), std(0x26291f), 36, land);
  for (let i = 0; i < 36; i++) {
    const a = (i / 36) * 6.283, d = 130 + R() * 40;
    o.position.set(Math.cos(a) * d, -0.1, Math.sin(a) * d);
    o.scale.set(18 + R() * 20, 4 + R() * 9, 18 + R() * 20);
    o.updateMatrix();
    hills.setMatrixAt(i, o.matrix);
  }
  const floor = new THREE.Mesh(new THREE.PlaneGeometry(90, 90).rotateX(-Math.PI / 2), new THREE.ShadowMaterial({ opacity: 0.35 }));
  floor.position.y = 0.012;
  floor.receiveShadow = true;
  land.add(floor);

  return {
    storm, land,
    update(d: ReturnType<typeof sample>, dt: number) {
      if (!d) return;
      const radius = (h: number) => at(d.z, d.rc, h * 480) * SCALE;
      for (const { mesh, p } of debris) {
        p.forEach((q, i) => {
          const r = radius(q.h) * q.r;
          q.a += ((at(d.z, d.v, q.h * 480) * SCALE) / r) * dt;
          o.position.set(r * Math.cos(q.a), q.h * HEIGHT + 0.1 + 0.08 * Math.sin(q.a * q.s), r * Math.sin(q.a));
          o.rotation.set(q.a * q.s, q.a, q.a * q.s * 0.6);
          o.scale.setScalar(1);
          o.updateMatrix();
          mesh.setMatrixAt(i, o.matrix);
        });
        mesh.instanceMatrix.needsUpdate = true;
      }
      const pos = skirtGeo.attributes.position as THREE.BufferAttribute, base = radius(0);
      sk.forEach((q, i) => {
        q.a += (dt * 1.4) / q.r;
        pos.setXYZ(i, base * q.r * Math.cos(q.a), 0.05 + q.y * 0.7, base * q.r * Math.sin(q.a));
      });
      pos.needsUpdate = true;
    },
    dispose() {
      for (const g of [storm, land]) g.traverse((x) => { const m = x as THREE.Mesh; m.geometry?.dispose(); (m.material as THREE.Material | undefined)?.dispose(); });
    },
  };
}
