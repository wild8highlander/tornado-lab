/**
 * Certified overlays — the physics objects drawn exactly from the browser
 * twin of section 2.7 (lab/stage2/pi_needles.py):
 *   - the needle antenna: 30 stations x n_theta radial needles, golden
 *     collar step 458/1200, length pi/30 * R_c — the geometry whose
 *     antenna tensor equals (n_theta/2) I;
 *   - the Moore track ruler (storm speed x duration, true metres);
 *   - the ghost trunk (Goldstone mode, linear drift w0*t) vs the live
 *     trunk (decay e^{-gamma t}, offset (w0/gamma)(1-e^{-gamma t})).
 * Radar mode hides the steel: the first angular moment of the antenna is
 * zero, the needles are invisible to the radar comparison (P1/P2/P5).
 */
import * as THREE from "three";
import {
  DURATION_S,
  N_STATIONS,
  PI_L,
  STORM_SPEED_MS,
  coreRadiusM,
  liveOffset,
  stationAzimuth,
} from "../physics/needles";

export const R_VIS = 1.55;
export const TRUNK_HEIGHT = Math.PI * R_VIS;
export const METERS_TO_WORLD = R_VIS / coreRadiusM();
export const TRACK_METERS = STORM_SPEED_MS * DURATION_S;

export interface OverlayState {
  time: number;
  w0: number;
  gamma: number;
}

export interface CertifiedOverlayHandle {
  trackRig: THREE.Group;
  ghost: THREE.Object3D;
  rebuildNeedles(nTheta: number, show: boolean, radar: boolean): void;
  update(state: OverlayState): { along: number; liveZ: number; gain: number };
  dispose(): void;
}

export function createCertifiedOverlay(): CertifiedOverlayHandle {
  const trackRig = new THREE.Group();

  const disposables: { dispose(): void }[] = [];

  // --- track ruler ---
  const trackGeo = new THREE.BufferGeometry().setFromPoints([
    new THREE.Vector3(0, 0.02, 0),
    new THREE.Vector3(TRACK_METERS * METERS_TO_WORLD, 0.02, 0),
  ]);
  const trackMat = new THREE.LineBasicMaterial({ color: 0x8a9a6a, transparent: true, opacity: 0.85 });
  trackRig.add(new THREE.Line(trackGeo, trackMat));
  disposables.push(trackGeo, trackMat);

  const TICKS = 8;
  const tickPositions: number[] = [];
  for (let i = 0; i <= TICKS; i += 1) {
    const x = (TRACK_METERS * METERS_TO_WORLD * i) / TICKS;
    tickPositions.push(x, 0.02, -0.35, x, 0.02, 0.35);
  }
  const tickGeo = new THREE.BufferGeometry();
  tickGeo.setAttribute("position", new THREE.Float32BufferAttribute(tickPositions, 3));
  const tickMat = new THREE.LineBasicMaterial({ color: 0x8a9a6a, transparent: true, opacity: 0.4 });
  trackRig.add(new THREE.LineSegments(tickGeo, tickMat));
  disposables.push(tickGeo, tickMat);

  // --- ghost trunk (neutral Goldstone mode) ---
  const ghostMat = new THREE.MeshBasicMaterial({ color: 0x9a958a, wireframe: true, transparent: true, opacity: 0.14 });
  const ghostGeo = new THREE.CylinderGeometry(R_VIS * 0.72, R_VIS * 0.72, TRUNK_HEIGHT, 10, 3, true);
  ghostGeo.translate(0, TRUNK_HEIGHT / 2, 0);
  const ghost = new THREE.Mesh(ghostGeo, ghostMat);
  trackRig.add(ghost);
  disposables.push(ghostGeo, ghostMat);

  // --- needle antenna ---
  const needleGeo = new THREE.CylinderGeometry(0.008, 0.028, 1, 7);
  const needleMat = new THREE.MeshStandardMaterial({
    color: 0xa89f8c,
    emissive: 0x6d4f2c,
    emissiveIntensity: 0.35,
    metalness: 0.25,
    roughness: 0.4,
  });
  disposables.push(needleGeo, needleMat);
  let needles: THREE.InstancedMesh | null = null;

  const dummy = new THREE.Object3D();
  const radial = new THREE.Vector3();
  const up = new THREE.Vector3(0, 1, 0);
  const needleLength = PI_L * R_VIS;

  function rebuildNeedles(nTheta: number, show: boolean, radar: boolean) {
    if (needles) {
      trackRig.remove(needles);
      needles.dispose();
      needles = null;
    }
    if (!show || radar) return;
    const drawn = Math.min(nTheta, 12);
    const count = N_STATIONS * drawn;
    needles = new THREE.InstancedMesh(needleGeo, needleMat, count);
    const positions: number[] = [];
    let cursor = 0;
    for (let station = 0; station < N_STATIONS; station += 1) {
      const y = ((station + 0.5) / N_STATIONS) * TRUNK_HEIGHT;
      for (let arm = 0; arm < drawn; arm += 1) {
        const theta = stationAzimuth(station, arm, drawn);
        radial.set(Math.cos(theta), 0, Math.sin(theta));
        const root = radial.clone().multiplyScalar(R_VIS * 0.98);
        const tip = radial.clone().multiplyScalar(R_VIS * 0.98 + needleLength);
        positions.push(root.x, y, root.z, tip.x, y, tip.z);
        dummy.position.copy(radial).multiplyScalar(R_VIS * 0.98 + needleLength / 2);
        dummy.position.y = y;
        dummy.quaternion.setFromUnitVectors(up, radial);
        dummy.scale.set(1.3, needleLength, 1.3);
        dummy.updateMatrix();
        needles.setMatrixAt(cursor, dummy.matrix);
        cursor += 1;
      }
    }
    needles.instanceMatrix.needsUpdate = true;
    trackRig.add(needles);
  }

  function update(state: OverlayState): { along: number; liveZ: number; gain: number } {
    const along = state.time * STORM_SPEED_MS * METERS_TO_WORLD;
    const ghostAtEnd = Math.max(state.w0 * DURATION_S, 1);
    // cross-track is gain-compressed so both trunks stay in frame; the
    // numeric panels report the true metres.
    const gain = 7 / (ghostAtEnd * METERS_TO_WORLD);
    trackRig.position.x = -along;
    ghost.position.set(along, 0, state.w0 * state.time * METERS_TO_WORLD * gain);
    const liveOffsetM = liveOffset(state.gamma, state.w0, state.time);
    return { along, liveZ: liveOffsetM * METERS_TO_WORLD * gain, gain };
  }

  return {
    trackRig,
    ghost,
    rebuildNeedles,
    update,
    dispose() {
      for (const d of disposables) d.dispose();
    },
  };
}
