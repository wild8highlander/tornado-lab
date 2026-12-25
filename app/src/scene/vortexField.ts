/**
 * Dust sheath and tumbling debris around the funnel base.
 *
 * Positions and angular velocities are sampled from the archived SI fields:
 *   - dust ring radius r_ring(z) = r_c_thinned(z)·(1.15 + 0.55 z/z_top) and
 *     the WEH central clearing from debris_lift_module.py C_dust(r,z);
 *   - rotation Ω(r,z) = u_θ(r,z)/r from cone_profile.py;
 *   - upward lift modulation from debris_lift_module.py F_lift(r,z).
 * The particle rendering itself is still a visualization: it does not feed
 * momentum or pressure back into the fields.
 */
import * as THREE from "three";
import { loadBakuSprite, makeSoftSprite } from "./textures";
import {
  angularVelocityProfile,
  dustConcentration,
  liftAcceleration,
  rCThinned,
  type MasterState,
} from "../physics/masterEquation";
import { VISUAL_METERS_TO_WORLD, heightWorldPerMeter } from "./visualScale";

export interface VortexFieldHandle {
  group: THREE.Group;
  update(elapsed: number, dt: number, master: MasterState, baseX: number, baseZ: number): void;
  setEnabled(dust: boolean, debris: boolean): void;
  dispose(): void;
}

const DUST = 3600;
const DEBRIS = 160;
const DUST_Z_FRACTION = 0.42;

export function createVortexField(): VortexFieldHandle {
  const group = new THREE.Group();

  // ---------------------------------------------------------- dust sheath
  const dustGeo = new THREE.BufferGeometry();
  const dustPos = new Float32Array(DUST * 3);
  const dustColor = new Float32Array(DUST * 3);
  const dustState = new Float32Array(DUST * 4); // r_m, zFraction, angle0, omega
  const dustSeed = new Float32Array(DUST * 2); // radial jitter, gaussian sign
  for (let i = 0; i < DUST; i += 1) {
    const zFrac = Math.pow(Math.random(), 1.8) * DUST_Z_FRACTION;
    dustState[i * 4 + 1] = zFrac; // stored as fraction, converted on state change
    dustState[i * 4 + 2] = Math.random() * Math.PI * 2;
    dustSeed[i * 2] = (Math.random() + Math.random() + Math.random() - 1.5) / 1.5;
    dustSeed[i * 2 + 1] = Math.random();
    dustColor[i * 3] = 0.55;
    dustColor[i * 3 + 1] = 0.51;
    dustColor[i * 3 + 2] = 0.44;
  }
  dustGeo.setAttribute("position", new THREE.BufferAttribute(dustPos, 3));
  dustGeo.setAttribute("color", new THREE.BufferAttribute(dustColor, 3));
  const dustTex = loadBakuSprite("./baku/dust_puff.png", makeSoftSprite(64, 0.08, 1.7));
  const dustMat = new THREE.PointsMaterial({
    map: dustTex,
    color: new THREE.Color("#8d8371"),
    vertexColors: true,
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
  const debrisGeo = new THREE.BoxGeometry(0.05, 0.05, 0.08);
  const debrisMat = new THREE.MeshStandardMaterial({
    color: new THREE.Color("#5b5148"),
    roughness: 0.95,
    metalness: 0.05,
  });
  const debris = new THREE.InstancedMesh(debrisGeo, debrisMat, DEBRIS);
  const debrisState = new Float32Array(DEBRIS * 7); // r_m, zFraction, angle0, spin xyz, spin rate
  for (let i = 0; i < DEBRIS; i += 1) {
    debrisState[i * 7 + 1] = Math.pow(Math.random(), 1.4) * DUST_Z_FRACTION;
    debrisState[i * 7 + 2] = Math.random() * Math.PI * 2;
    debrisState[i * 7 + 3] = Math.random();
    debrisState[i * 7 + 4] = Math.random();
    debrisState[i * 7 + 5] = Math.random();
    debrisState[i * 7 + 6] = 1.5 + Math.random() * 4.0;
  }
  debris.instanceMatrix.setUsage(THREE.DynamicDrawUsage);
  group.add(debris);

  const dummy = new THREE.Object3D();
  let enabled = { dust: true, debris: true };
  let lastControls: MasterState["controls"] | null = null;

  function sampleFields(master: MasterState) {
    const c = master.controls;
    const zTop = Math.max(c.zTopM, 1);
    const rcGround = Math.max(rCThinned(0, c), 1e-6);
    for (let i = 0; i < DUST; i += 1) {
      const zM = dustState[i * 4 + 1] * zTop;
      const rcThin = rCThinned(zM, c);
      const zNorm = Math.min(Math.max(zM / zTop, 0), 1);
      const rRing = rcThin * (1.15 + 0.55 * zNorm);
      const ringWidth = Math.max(0.45 * rcThin, 16);
      // Truncated gaussian sample around the computed ring, clamped away from the axis.
      const rM = Math.max(0.12 * rcGround, rRing + dustSeed[i * 2] * ringWidth);
      dustState[i * 4] = rM;
      dustState[i * 4 + 3] = angularVelocityProfile(rM, zM, c);
      const loading = dustConcentration(rM, zM, c) / Math.max(c.dustLoadingScale, 1e-6);
      const shade = 0.25 + 0.75 * Math.min(Math.max(loading, 0), 1);
      dustColor[i * 3] = 0.55 * shade;
      dustColor[i * 3 + 1] = 0.51 * shade;
      dustColor[i * 3 + 2] = 0.44 * shade;
    }
    for (let i = 0; i < DEBRIS; i += 1) {
      const zM = debrisState[i * 7 + 1] * zTop;
      const rcThin = rCThinned(zM, c);
      const zNorm = Math.min(Math.max(zM / zTop, 0), 1);
      const ring = rcThin * (1.05 + 0.95 * zNorm);
      const seed = debrisState[i * 7 + 3];
      const rM = Math.max(0.2 * rcGround, ring * (0.85 + 0.35 * seed));
      debrisState[i * 7] = rM;
    }
    lastControls = c;
  }

  return {
    group,
    setEnabled(d, b) {
      enabled = { dust: d, debris: b };
      dust.visible = d;
      debris.visible = b;
    },
    update(t, dt, master, baseX, baseZ) {
      group.position.x = baseX;
      group.position.z = baseZ;
      if (lastControls !== master.controls) {
        sampleFields(master);
        (dustGeo.getAttribute("color") as THREE.BufferAttribute).needsUpdate = true;
      }
      const c = master.controls;
      const zTop = Math.max(c.zTopM, 1);
      const hpm = heightWorldPerMeter(zTop);
      const dustLoadingRatio = Math.min(
        Math.max(master.dustRingPeakGround / Math.max(c.dustLoadingScale, 1e-6), 0),
        1,
      );
      dustMat.opacity = 0.2 + 0.45 * dustLoadingRatio;
      if (enabled.dust) {
        for (let i = 0; i < DUST; i += 1) {
          const rM = dustState[i * 4];
          const zM = dustState[i * 4 + 1] * zTop;
          const omega = dustState[i * 4 + 3];
          const ang = dustState[i * 4 + 2] + t * omega;
          const rW = rM * VISUAL_METERS_TO_WORLD;
          dustPos[i * 3] = Math.cos(ang) * rW;
          dustPos[i * 3 + 1] = zM * hpm;
          dustPos[i * 3 + 2] = Math.sin(ang) * rW;
        }
        (dustGeo.getAttribute("position") as THREE.BufferAttribute).needsUpdate = true;
      }
      if (enabled.debris) {
        for (let i = 0; i < DEBRIS; i += 1) {
          const rM = debrisState[i * 7];
          const zM = debrisState[i * 7 + 1] * zTop;
          const omega = angularVelocityProfile(rM, zM, c);
          const ang = debrisState[i * 7 + 2] + t * omega;
          const lift = liftAcceleration(rM, zM, c) / Math.max(c.liftForceMaxMs2, 1e-9);
          const y = zM * hpm + 0.06 * lift * Math.sin(t * 0.9 + i * 0.31);
          dummy.position.set(
            Math.cos(ang) * rM * VISUAL_METERS_TO_WORLD,
            y,
            Math.sin(ang) * rM * VISUAL_METERS_TO_WORLD,
          );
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
