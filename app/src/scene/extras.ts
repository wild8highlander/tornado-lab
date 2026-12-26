/** Probe ring at height z (radius r_c from data) and a ground track of the lowest-level r_c. */
import * as THREE from "three";
import { at, type sample } from "./data";
import { HEIGHT, SCALE } from "./scale";
import { drive } from "./drive";

export function createExtras() {
  const ring = new THREE.Mesh(new THREE.TorusGeometry(1, 0.012, 8, 96).rotateX(Math.PI / 2), new THREE.MeshBasicMaterial({ color: 0x7fe0ff }));
  const geo = new THREE.CircleGeometry(1, 24).rotateX(-Math.PI / 2);
  const mat = new THREE.MeshBasicMaterial({ color: 0x0b0806, transparent: true, opacity: 0.2, depthWrite: false });
  const track = new THREE.InstancedMesh(geo, mat, 1500), m = new THREE.Matrix4();
  track.count = 0;
  track.frustumCulled = false;
  let n = 0, x = 0, z = 0;
  return {
    ring, track,
    update(d: ReturnType<typeof sample>, height: number, width: number) {
      ring.visible = !!d;
      if (!d) return;
      ring.scale.setScalar(at(d.z, d.rc, height) * SCALE);
      ring.position.y = (height / 480) * HEIGHT;
      const r = d.rc[0] * SCALE * width;
      if (Math.hypot(drive.x - x, drive.z - z) < r * 0.4) return;
      x = drive.x;
      z = drive.z;
      track.setMatrixAt(n++ % 1500, m.makeScale(r, 1, r).setPosition(x, 0.02, z));
      track.count = Math.min(n, 1500);
      track.instanceMatrix.needsUpdate = true;
    },
    dispose() { ring.geometry.dispose(); ring.material.dispose(); geo.dispose(); mat.dispose(); track.dispose(); },
  };
}
