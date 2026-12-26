/**
 * Weather dressing: shear-tilted rain streaks and the lightning scheduler
 * (cloud flash + light pulse). The lightning schedule is a renewal process
 * with 3-9 s intervals; flashes decay exponentially over ~0.35 s.
 */
import * as THREE from "three";
import { loadBakuSprite, makeStreakSprite } from "./textures";

export interface RainHandle {
  points: THREE.Points;
  update(dt: number, camera: THREE.Camera): void;
  setVisible(v: boolean): void;
  dispose(): void;
}

export function createRain(): RainHandle {
  const COUNT = 1600;
  const geo = new THREE.BufferGeometry();
  const positions = new Float32Array(COUNT * 3);
  const speeds = new Float32Array(COUNT);
  const AREA = 60;
  const TOP = 22;
  const reset = (i: number) => {
    positions[i * 3] = (Math.random() - 0.5) * AREA;
    positions[i * 3 + 1] = Math.random() * TOP;
    positions[i * 3 + 2] = (Math.random() - 0.5) * AREA;
    speeds[i] = 14 + Math.random() * 10;
  };
  for (let i = 0; i < COUNT; i += 1) reset(i);
  geo.setAttribute("position", new THREE.BufferAttribute(positions, 3));
  // Baku-baked streak texture; procedural canvas streak as fallback
  const tex = loadBakuSprite("./baku/rain_streak.png", makeStreakSprite());
  const mat = new THREE.PointsMaterial({
    map: tex,
    color: new THREE.Color("#aeb6c2"),
    size: 0.55,
    sizeAttenuation: true,
    transparent: true,
    opacity: 0.4,
    depthWrite: false,
  });
  const points = new THREE.Points(geo, mat);
  points.frustumCulled = false;
  points.renderOrder = 9;
  const wind = new THREE.Vector3(0.35, 0, 0.12);
  return {
    points,
    update(dt, camera) {
      const followX = camera.position.x;
      const followZ = camera.position.z;
      for (let i = 0; i < COUNT; i += 1) {
        let y = positions[i * 3 + 1] - speeds[i] * dt;
        positions[i * 3] += wind.x * dt * 3.0;
        positions[i * 3 + 2] += wind.z * dt * 3.0;
        if (y < -1) {
          reset(i);
          positions[i * 3] += followX * 0.8;
          positions[i * 3 + 2] += followZ * 0.8;
          y = TOP;
        }
        positions[i * 3 + 1] = y;
      }
      (geo.getAttribute("position") as THREE.BufferAttribute).needsUpdate = true;
    },
    setVisible(v) {
      points.visible = v;
    },
    dispose() {
      geo.dispose();
      mat.dispose();
      tex.dispose();
    },
  };
}

export interface LightningHandle {
  light: THREE.PointLight;
  /** current flash strength 0..1 (also drives sky/cloud/sky-uniform) */
  value: number;
  update(elapsed: number, dt: number, baseX: number, baseZ: number): void;
  dispose(): void;
}

export function createLightning(): LightningHandle {
  const light = new THREE.PointLight(new THREE.Color("#d6e2ff"), 0, 120, 1.6);
  light.position.set(0, 10.5, 0);
  let nextAt = 2.5 + Math.random() * 4;
  let value = 0;
  // visible jagged bolt with one fork, parented to the flash light
  const SEG = 32;
  const pts = new Float32Array(SEG * 6);
  const boltGeo = new THREE.BufferGeometry();
  boltGeo.setAttribute("position", new THREE.BufferAttribute(pts, 3));
  const boltMat = new THREE.LineBasicMaterial({
    color: new THREE.Color(6, 8, 12), transparent: true, opacity: 0,
    depthWrite: false, blending: THREE.AdditiveBlending, fog: false,
  });
  const bolt = new THREE.LineSegments(boltGeo, boltMat);
  bolt.frustumCulled = false;
  light.add(bolt);
  const strike = () => {
    let p = [0, 0, 0];
    let fork = p;
    const step = light.position.y / 24;
    for (let i = 0; i < SEG; i += 1) {
      if (i === 24) p = fork;
      const lean = i >= 24 ? 0.6 : 0;
      const q = [p[0] + (Math.random() - 0.5) * 1.4 + lean, p[1] - step, p[2] + (Math.random() - 0.5) * 1.4];
      pts.set([...p, ...q], i * 6);
      p = q;
      if (i === 8) fork = q;
    }
    (boltGeo.getAttribute("position") as THREE.BufferAttribute).needsUpdate = true;
  };
  return {
    light,
    get value() {
      return value;
    },
    update(t, dt, baseX, baseZ) {
      if (t >= nextAt) {
        nextAt = t + 2.5 + Math.random() * 5.5;
        const angle = Math.random() * Math.PI * 2;
        const radius = 6 + Math.random() * 22;
        light.position.set(baseX + Math.cos(angle) * radius, 10.5 + Math.random() * 2, baseZ + Math.sin(angle) * radius);
        value = 1;
        strike();
      }
      value = Math.max(0, value - dt * 2.8);
      light.intensity = value * value * 1250;
      boltMat.opacity = value * (Math.random() > 0.25 ? 1 : 0.3);
    },
    dispose() {
      boltGeo.dispose();
      boltMat.dispose();
    },
  };
}
