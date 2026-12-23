/**
 * Vortex particle field: dust sheath at the funnel base + tumbling debris
 * orbiting the core. The rotation profile follows the Rankine family used
 * across the repository: solid body inside the core radius, V ~ 1/r
 * (Omega ~ 1/r^2) outside — the same profile the 2.6 constructed tornado
 * state and the needle gauge are built on.
 */
import * as THREE from "three";
import { loadBakuSprite, makeSoftSprite } from "./textures";

export interface VortexFieldHandle {
  group: THREE.Group;
  /** elapsed, coreRadius (scene units), funnel base position (x, z) */
  update(elapsed: number, dt: number, coreRadius: number, baseX: number, baseZ: number): void;
  setEnabled(dust: boolean, debris: boolean): void;
  dispose(): void;
}

export function createVortexField(): VortexFieldHandle {
  const group = new THREE.Group();

  // ---------------------------------------------------------- dust sheath
  const DUST = 5200;
  const dustGeo = new THREE.BufferGeometry();
  const dustPos = new Float32Array(DUST * 3);
  const dustState = new Float32Array(DUST * 4); // r0, angle, y, riseSpeed
  for (let i = 0; i < DUST; i += 1) {
    const r0 = 0.25 + Math.pow(Math.random(), 0.6) * 2.6;
    const ang = Math.random() * Math.PI * 2;
    const y = Math.random() * 2.6;
    dustState[i * 4] = r0;
    dustState[i * 4 + 1] = ang;
    dustState[i * 4 + 2] = y;
    dustState[i * 4 + 3] = 0.25 + Math.random() * 0.8;
  }
  dustGeo.setAttribute("position", new THREE.BufferAttribute(dustPos, 3));
  // Baku-baked dust puff; procedural canvas sprite as fallback
  const dustTex = loadBakuSprite("./baku/dust_puff.png", makeSoftSprite(64, 0.08, 1.7));
  const dustMat = new THREE.PointsMaterial({
    map: dustTex,
    color: new THREE.Color("#8d8371"),
    size: 0.09,
    sizeAttenuation: true,
    transparent: true,
    opacity: 0.5,
    depthWrite: false,
  });
  const dust = new THREE.Points(dustGeo, dustMat);
  dust.renderOrder = 8;
  group.add(dust);

  // ------------------------------------------------------------- debris
  const DEBRIS = 140;
  const debrisGeo = new THREE.BoxGeometry(0.05, 0.05, 0.08);
  const debrisMat = new THREE.MeshStandardMaterial({
    color: new THREE.Color("#5b5148"),
    roughness: 0.95,
    metalness: 0.05,
  });
  const debris = new THREE.InstancedMesh(debrisGeo, debrisMat, DEBRIS);
  const debrisState = new Float32Array(DEBRIS * 7); // r, ang, y, spinAxis xyz seed, spin
  for (let i = 0; i < DEBRIS; i += 1) {
    debrisState[i * 7] = 0.9 + Math.random() * 1.7;
    debrisState[i * 7 + 1] = Math.random() * Math.PI * 2;
    debrisState[i * 7 + 2] = 0.1 + Math.random() * 1.9;
    debrisState[i * 7 + 3] = Math.random();
    debrisState[i * 7 + 4] = Math.random();
    debrisState[i * 7 + 5] = Math.random();
    debrisState[i * 7 + 6] = 1.5 + Math.random() * 4.0;
  }
  debris.instanceMatrix.setUsage(THREE.DynamicDrawUsage);
  group.add(debris);

  const dummy = new THREE.Object3D();
  const omegaAt = (r: number, coreRadius: number) =>
    (r < coreRadius ? 1.0 : (coreRadius * coreRadius) / (r * r)) * 2.6;

  let enabled = { dust: true, debris: true };

  return {
    group,
    setEnabled(d, b) {
      enabled = { dust: d, debris: b };
      dust.visible = d;
      debris.visible = b;
    },
    update(t, dt, coreRadius, baseX, baseZ) {
      group.position.x = baseX;
      group.position.z = baseZ;
      if (enabled.dust) {
        for (let i = 0; i < DUST; i += 1) {
          const r0 = dustState[i * 4];
          // slow inflow toward the core, capped
          const r = coreRadius * 0.35 + r0 * Math.exp(-t * 0.012);
          const omega = omegaAt(r, coreRadius);
          const ang = dustState[i * 4 + 1] + t * omega;
          let y = dustState[i * 4 + 2] + (t * dustState[i * 4 + 3]) % 2.8;
          if (y > 2.8) y -= 2.8;
          dustPos[i * 3] = Math.cos(ang) * r;
          dustPos[i * 3 + 1] = y * y * 0.42 + y * 0.35;
          dustPos[i * 3 + 2] = Math.sin(ang) * r;
        }
        (dustGeo.getAttribute("position") as THREE.BufferAttribute).needsUpdate = true;
      }
      if (enabled.debris) {
        for (let i = 0; i < DEBRIS; i += 1) {
          const r = debrisState[i * 7];
          const omega = omegaAt(r, coreRadius);
          const ang = debrisState[i * 7 + 1] + t * omega;
          const y = debrisState[i * 7 + 2] + 0.12 * Math.sin(t * 0.7 + i);
          dummy.position.set(Math.cos(ang) * r, y, Math.sin(ang) * r);
          dummy.rotation.set(
            debrisState[i * 7 + 3] + t * debrisState[i * 7 + 6],
            debrisState[i * 7 + 4] + t * debrisState[i * 7 + 6] * 1.3,
            debrisState[i * 7 + 5],
          );
          dummy.updateMatrix();
          debris.setMatrixAt(i, dummy.matrix);
        }
        debris.instanceMatrix.needsUpdate = true;
      }
      void dt;
    },
    dispose() {
      dustGeo.dispose();
      dustMat.dispose();
      dustTex.dispose();
      debrisGeo.dispose();
      debrisMat.dispose();
    },
  };
}
