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
  return {
    light,
    get value() {
      return value;
    },
    update(t, dt, baseX, baseZ) {
      if (t >= nextAt) {
        nextAt = t + 3 + Math.random() * 6;
        const angle = Math.random() * Math.PI * 2;
        const radius = 14 + Math.random() * 30;
        light.position.set(baseX + Math.cos(angle) * radius, 10.5 + Math.random() * 2, baseZ + Math.sin(angle) * radius);
        value = 1;
      }
      value = Math.max(0, value - dt * 2.8);
      light.intensity = value * value * 900;
    },
    dispose() {
      // nothing to dispose: light owns no buffers
    },
  };
}
