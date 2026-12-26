/**
 * Atmosphere layers -- the visible air around the storm.
 *
 * Everything here is light and weather: the shafts of sun through the
 * rain, the curtain of precipitation under the cloud base, the wet ground
 * that mirrors the sky and the splashes where the rain lands. No physics
 * is read; the layers only look at the scene.
 */
import * as THREE from "three";
import { makePuddleTexture } from "./textures";

export interface AtmosphereHandle {
  group: THREE.Group;
  /** the wet ground, reflecting the sky */
  wet: THREE.Mesh;
  /** where the rain lands */
  splashes: THREE.Points;
  /** move the wet ground and the splashes with the storm */
  follow(x: number, z: number): void;
  update(elapsed: number, dt: number, flash: number, sun: THREE.Vector3, camera: THREE.Camera): void;
  dispose(): void;
}

const SHAFT_VERT = /* glsl */ `
varying vec2 vUv;
void main() {
  vUv = uv;
  gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0);
}
`;

/** a beam of light: soft across, fading along, streaked by the rain */
const SHAFT_FRAG = /* glsl */ `
uniform float uTime;
uniform float uStrength;
uniform vec3 uColor;
varying vec2 vUv;
float hash(float x){ return fract(sin(x * 127.1) * 43758.5453); }
void main() {
  float across = pow(sin(clamp(vUv.x, 0.0, 1.0) * 3.14159), 1.6);
  float along = smoothstep(0.0, 0.22, vUv.y) * (1.0 - smoothstep(0.55, 1.0, vUv.y));
  float streak = 0.55 + 0.45 * hash(floor(vUv.x * 26.0) + floor(vUv.y * 5.0 - uTime * 0.35) * 17.0);
  float a = across * along * streak * uStrength;
  gl_FragColor = vec4(uColor * a, a);
}
`;

/** the curtain of rain hanging under the cloud base */
const CURTAIN_FRAG = /* glsl */ `
uniform float uTime;
uniform float uStrength;
uniform vec3 uColor;
varying vec2 vUv;
float hash(float x){ return fract(sin(x * 127.1) * 43758.5453); }
void main() {
  float col = floor(vUv.x * 190.0);
  float density = 0.35 + 0.65 * hash(col * 1.7);
  float fall = fract(vUv.y * 2.2 + uTime * (0.5 + hash(col) * 0.5));
  float streak = smoothstep(0.0, 0.35, fall) * (1.0 - smoothstep(0.45, 1.0, fall));
  float top = 1.0 - smoothstep(0.72, 1.0, vUv.y);
  float bottom = smoothstep(0.0, 0.12, vUv.y);
  float a = density * (0.35 + 0.65 * streak) * top * bottom * uStrength;
  gl_FragColor = vec4(uColor, a);
}
`;

const SPLASH_FRAG = /* glsl */ `
uniform float uTime;
varying float vA;
void main() {
  float d = length(gl_PointCoord - 0.5) * 2.0;
  float ring = smoothstep(0.55, 0.95, d) * (1.0 - smoothstep(0.95, 1.0, d));
  gl_FragColor = vec4(vec3(0.62, 0.72, 0.88), ring * vA * 0.32);
}
`;

const SPLASH_VERT = /* glsl */ `
attribute vec4 aSeed;
uniform float uTime;
uniform float uScale;
varying float vA;
void main() {
  float life = fract(aSeed.x + uTime * (0.5 + aSeed.y * 0.9));
  vec3 p = position;
  p.x += sin(life * 6.283) * 0.02;
  float s = 0.014 + life * 0.07;
  vec4 mv = modelViewMatrix * vec4(p, 1.0);
  vA = (1.0 - life) * (1.0 - life);
  gl_PointSize = max(1.0, s * uScale / -mv.z);
  gl_Position = projectionMatrix * mv;
}
`;

/**
 * The atmosphere: sun shafts through the rain, the rain curtain under the
 * cloud base, the wet ground and the splashes. The shafts are billboards
 * that keep their axis on the sun and turn around it to face the camera.
 */
export interface AtmosphereOptions {
  /** the shafts of sun, 0..1 */
  shaft?: number;
  /** the rain curtain, 0..1 */
  curtain?: number;
  /** the wet ground, 0..1 */
  wet?: number;
}

export function createAtmosphere(options: AtmosphereOptions = {}): AtmosphereHandle {
  const shaftScale = options.shaft ?? 1;
  const curtainScale = options.curtain ?? 1;
  const wetScale = options.wet ?? 1;
  const group = new THREE.Group();
  const disposables: { dispose(): void }[] = [];

  // --- sun shafts ---
  const shaftMat = new THREE.ShaderMaterial({
    uniforms: {
      uTime: { value: 0 },
      uStrength: { value: 0.12 },
      uColor: { value: new THREE.Color("#ffd9a8") },
    },
    vertexShader: SHAFT_VERT,
    fragmentShader: SHAFT_FRAG,
    transparent: true,
    depthWrite: false,
    blending: THREE.AdditiveBlending,
    side: THREE.DoubleSide,
  });
  disposables.push(shaftMat);
  const shaftGeo = new THREE.PlaneGeometry(1, 1);
  disposables.push(shaftGeo);
  const COUNT = 7;
  const shafts = new THREE.Group();
  const rays: { angle: number; offset: number; width: number; length: number }[] = [];
  for (let i = 0; i < COUNT; i += 1) {
    const quad = new THREE.Mesh(shaftGeo, shaftMat);
    quad.frustumCulled = false;
    quad.renderOrder = 21;
    quad.matrixAutoUpdate = false;
    rays.push({
      angle: (i / COUNT) * Math.PI * 2 + 0.4,
      offset: -18 - i * 9,
      width: 13 + (i % 3) * 9,
      length: 120 + (i % 4) * 28,
    });
    shafts.add(quad);
  }
  group.add(shafts);

  // --- rain curtain under the cloud base ---
  const curtainMat = new THREE.ShaderMaterial({
    uniforms: {
      uTime: { value: 0 },
      uStrength: { value: 0.16 },
      uColor: { value: new THREE.Color("#8fa2bb") },
    },
    vertexShader: /* glsl */ `
      varying vec2 vUv;
      void main() {
        vUv = uv;
        gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0);
      }
    `,
    fragmentShader: CURTAIN_FRAG,
    transparent: true,
    depthWrite: false,
    side: THREE.DoubleSide,
  });
  disposables.push(curtainMat);
  const curtainGeo = new THREE.CylinderGeometry(118, 132, 11.5, 56, 1, true);
  disposables.push(curtainGeo);
  const curtain = new THREE.Mesh(curtainGeo, curtainMat);
  curtain.position.y = 5.75;
  curtain.renderOrder = 16;
  curtain.frustumCulled = false;
  group.add(curtain);

  // --- the wet ground ---
  const puddle = makePuddleTexture();
  disposables.push(puddle);
  const wetMat = new THREE.MeshStandardMaterial({
    color: new THREE.Color("#0a0f16"),
    roughness: 0.22,
    metalness: 0.22,
    transparent: true,
    opacity: 0.45 * wetScale,
    alphaMap: puddle,
    depthWrite: false,
    envMapIntensity: 0.5,
  });
  disposables.push(wetMat);
  const wetGeo = new THREE.CircleGeometry(320, 64);
  disposables.push(wetGeo);
  const wet = new THREE.Mesh(wetGeo, wetMat);
  wet.rotation.x = -Math.PI / 2;
  wet.position.y = 0.008;
  wet.renderOrder = 3;
  group.add(wet);

  // --- splashes ---
  const N = 420;
  const splashGeo = new THREE.BufferGeometry();
  splashGeo.setAttribute("position", new THREE.BufferAttribute(new Float32Array(N * 3), 3));
  splashGeo.setAttribute("aSeed", new THREE.BufferAttribute(new Float32Array(N * 4).map(() => Math.random()), 4));
  const splashMat = new THREE.ShaderMaterial({
    uniforms: { uTime: { value: 0 }, uScale: { value: 240 } },
    vertexShader: SPLASH_VERT,
    fragmentShader: SPLASH_FRAG,
    transparent: true,
    depthWrite: false,
  });
  disposables.push(splashGeo, splashMat);
  const splashes = new THREE.Points(splashGeo, splashMat);
  splashes.frustumCulled = false;
  splashes.renderOrder = 20;
  const pos = splashGeo.getAttribute("position") as THREE.BufferAttribute;
  for (let i = 0; i < N; i += 1) {
    const a = Math.random() * 6.28318;
    const r = Math.sqrt(Math.random()) * 11;
    pos.setXYZ(i, Math.cos(a) * r, 0.02, Math.sin(a) * r);
  }
  pos.needsUpdate = true;
  group.add(splashes);

  // --- the shaft billboards ---
  const axis = new THREE.Vector3();
  const toCam = new THREE.Vector3();
  const right = new THREE.Vector3();
  const up = new THREE.Vector3();
  const normal = new THREE.Vector3();
  const quat = new THREE.Quaternion();
  const basis = new THREE.Matrix4();
  const scale = new THREE.Vector3();
  const rayPos = new THREE.Vector3();
  const centre = new THREE.Vector3();

  return {
    group,
    wet,
    splashes,
    follow(x, z) {
      wet.position.x = x;
      wet.position.z = z;
      splashes.position.x = x;
      splashes.position.z = z;
      centre.set(x, 0, z);
    },
    update(elapsed, dt, flash, sun, camera) {
      shaftMat.uniforms.uTime.value = elapsed;
      shaftMat.uniforms.uStrength.value = (0.11 + flash * 0.2) * shaftScale;
      curtainMat.uniforms.uTime.value = elapsed;
      curtainMat.uniforms.uStrength.value = (0.15 + flash * 0.14) * curtainScale;
      splashMat.uniforms.uTime.value = elapsed;
      (void dt);

      // the shafts keep their axis on the sun and turn around it
      axis.copy(sun).normalize();
      for (let i = 0; i < COUNT; i += 1) {
        const ray = rays[i];
        const quad = shafts.children[i] as THREE.Mesh;
        rayPos.copy(axis).multiplyScalar(ray.offset).add(centre);
        up.copy(axis);
        toCam.copy(camera.position).sub(rayPos);
        toCam.addScaledVector(axis, -toCam.dot(axis));
        if (toCam.lengthSq() < 1e-6) toCam.set(1, 0, 0).addScaledVector(axis, -axis.x);
        right.copy(toCam).normalize().applyAxisAngle(axis, ray.angle);
        normal.copy(right).cross(up).normalize();
        basis.makeBasis(right, up, normal);
        quat.setFromRotationMatrix(basis);
        scale.set(ray.width, ray.length, 1);
        quad.matrix.compose(rayPos, quat, scale);
      }
    },
    dispose() {
      for (const d of disposables) d.dispose();
    },
  };
}
