/**
 * The funnel: a GLSL port of the official three.js "vfx tornado" example
 * technique (examples/webgpu_tsl_vfx_tornado.html, MIT; based on the
 * Three.js Journey lesson). The TSL node graph is translated to ShaderMaterial:
 * a twisted paraboloid shell (positionNode -> vertex displacement), two
 * perlin layers scrolled radially, and an emissive inner core picked up by
 * the bloom pass. Extended with a mist sheath and trunk-wander bending so
 * the funnel matches the repository's trunk-reconstruction language
 * (2.3b: wander max 405.6 m / mean 251.7 m).
 */
import * as THREE from "three";

const TWO_PI = Math.PI * 2;
const PI = Math.PI;

const VERT = /* glsl */ `
uniform float uTime;
uniform float uStrength;
uniform float uOffset;
uniform float uAmplitude;
uniform float uTurbulence;
uniform float uSwayX;
uniform float uSwayZ;
varying vec2 vUv;

void main() {
  vUv = uv;
  vec3 pos = position;              // open cylinder: radius 1, y in [0, 1]
  float angle = atan(pos.z, pos.x);
  float elev = pos.y;
  float radius = uStrength * pow(max(elev - uOffset, 0.0), 2.0) + uAmplitude;
  radius += uTurbulence * sin(elev * 20.0 - uTime * 4.0 + angle * 2.0);
  vec3 twisted = vec3(cos(angle) * radius, elev, sin(angle) * radius);
  twisted.x += uSwayX * elev * elev;
  twisted.z += uSwayZ * elev * elev;
  gl_Position = projectionMatrix * modelViewMatrix * vec4(twisted, 1.0);
}
`;

const RADIAL_NOISE = /* glsl */ `
vec2 toRadial(vec2 uvIn, vec2 mult, float rot, float off) {
  vec2 c = uvIn - 0.5;
  float d = length(c);
  float ang = atan(c.y, c.x);
  vec2 r = vec2((ang + ${PI.toFixed(8)}) / ${TWO_PI.toFixed(8)}, d) * mult;
  r.x += rot;
  r.y += off;
  return r;
}
vec2 toSkewed(vec2 uvIn, vec2 skew) {
  return vec2(uvIn.x + uvIn.y * skew.x, uvIn.y + uvIn.x * skew.y);
}
float remap(float x, float a, float b) {
  return clamp((x - a) / (b - a), 0.0, 1.0);
}
`;

const FRAG_SHELL = /* glsl */ `
uniform sampler2D uPerlin;
uniform float uTime;
uniform float uOpacity;
uniform vec3 uColor;
varying vec2 vUv;
${RADIAL_NOISE}
void main() {
  float st = uTime;
  // layer 1: slow rotating shear bands (plain cylinder uv, like the official
  // example — uv.x wraps the circumference, uv.y runs bottom to top)
  vec2 n1uv = vUv + vec2(st * 0.11, -st * 0.11);
  n1uv = toSkewed(n1uv, vec2(-1.0, 0.0));
  n1uv *= vec2(3.0, 0.30);
  float n1 = remap(texture2D(uPerlin, n1uv).r, 0.42, 0.66);
  // layer 2: tighter rising filaments
  vec2 n2uv = vUv + vec2(st * 0.05, -st * 0.30);
  n2uv = toSkewed(n2uv, vec2(-1.0, 0.0));
  n2uv *= vec2(8.0, 1.2);
  float n2 = remap(texture2D(uPerlin, n2uv).g, 0.42, 0.66);
  float outerFade = min(
    smoothstep(0.0, 0.10, vUv.y),
    smoothstep(0.0, 0.45, 1.0 - vUv.y)
  );
  float effect = n1 * n2 * outerFade;
  // near-binary mask like the official dark shell: the silhouette comes
  // from the noise mask, the density from effect itself
  float alpha = smoothstep(0.004, 0.06, effect) * uOpacity;
  vec3 col = mix(uColor * 0.45, uColor * 1.25, effect);
  gl_FragColor = vec4(col, alpha);
}
`;

const FRAG_CORE = /* glsl */ `
uniform sampler2D uPerlin;
uniform float uTime;
uniform float uOpacity;
uniform vec3 uColor;
varying vec2 vUv;
${RADIAL_NOISE}
void main() {
  float st = uTime * 0.7;
  vec2 n1uv = vUv + vec2(st * 0.10, -st * 0.45);
  n1uv = toSkewed(n1uv, vec2(-1.0, 0.0));
  n1uv *= vec2(4.0, 0.5);
  float n1 = remap(texture2D(uPerlin, n1uv).r, 0.42, 0.64);
  vec2 n2uv = vUv + vec2(st * 0.05, -st * 0.25);
  n2uv = toSkewed(n2uv, vec2(-1.0, 0.0));
  n2uv *= vec2(10.0, 1.6);
  float n2 = remap(texture2D(uPerlin, n2uv).g, 0.42, 0.64);
  float outerFade = min(
    smoothstep(0.0, 0.10, vUv.y),
    smoothstep(0.0, 0.35, 1.0 - vUv.y)
  );
  float effect = n1 * n2 * outerFade;
  float alpha = smoothstep(0.004, 0.05, effect) * uOpacity;
  gl_FragColor = vec4(uColor * (0.6 + 1.2 * effect), alpha);
}
`;

export interface FunnelHandle {
  group: THREE.Group;
  /** sway offsets (trunk wander), world units at the funnel top */
  setSway(x: number, z: number): void;
  /** overall condensation amount, 0..1 */
  setIntensity(v: number): void;
  update(timeSeconds: number): void;
  dispose(): void;
}

function makeCylinderGeometry(): THREE.CylinderGeometry {
  const geo = new THREE.CylinderGeometry(1, 1, 1, 48, 40, true);
  geo.translate(0, 0.5, 0);
  return geo;
}

export function createFunnel(perlin: THREE.Texture): FunnelHandle {
  const group = new THREE.Group();
  const geometry = makeCylinderGeometry();

  const sway = { x: 0, z: 0 };
  const intensity = { value: 0.85 };

  const shared = (extra: Partial<THREE.ShaderMaterialParameters>) =>
    new THREE.ShaderMaterial({
      uniforms: {
        uPerlin: { value: perlin },
        uTime: { value: 0 },
        uStrength: { value: 1.15 },
        uOffset: { value: 0.12 },
        uAmplitude: { value: 0.16 },
        uTurbulence: { value: 0.05 },
        uSwayX: { value: 0 },
        uSwayZ: { value: 0 },
        uOpacity: { value: 1 },
        uColor: { value: new THREE.Color("#8f9aa6") },
      },
      vertexShader: VERT,
      transparent: true,
      depthWrite: false,
      side: THREE.DoubleSide,
      ...extra,
    });

  const darkMat = shared({
    fragmentShader: FRAG_SHELL,
    uniforms: {
      uPerlin: { value: perlin },
      uTime: { value: 0 },
      uStrength: { value: 1.3 },
      uOffset: { value: 0.10 },
      uAmplitude: { value: 0.14 },
      uTurbulence: { value: 0.05 },
      uSwayX: { value: 0 },
      uSwayZ: { value: 0 },
      uOpacity: { value: 0.96 },
      uColor: { value: new THREE.Color("#33383e") },
    },
  });
  const dark = new THREE.Mesh(geometry, darkMat);
  dark.scale.set(1.55, 6.4, 1.55);
  dark.renderOrder = 20;
  group.add(dark);

  const coreMat = shared({
    fragmentShader: FRAG_CORE,
    uniforms: {
      uPerlin: { value: perlin },
      uTime: { value: 0 },
      uStrength: { value: 1.05 },
      uOffset: { value: 0.10 },
      uAmplitude: { value: 0.11 },
      uTurbulence: { value: 0.04 },
      uSwayX: { value: 0 },
      uSwayZ: { value: 0 },
      uOpacity: { value: 0.55 },
      uColor: { value: new THREE.Color("#c2a37e") },
    },
  });
  const core = new THREE.Mesh(geometry, coreMat);
  core.scale.set(0.9, 6.2, 0.9);
  core.renderOrder = 21;
  group.add(core);

  const sheathMat = shared({
    fragmentShader: FRAG_SHELL,
    uniforms: {
      uPerlin: { value: perlin },
      uTime: { value: 0 },
      uStrength: { value: 0.9 },
      uOffset: { value: 0.16 },
      uAmplitude: { value: 0.30 },
      uTurbulence: { value: 0.07 },
      uSwayX: { value: 0 },
      uSwayZ: { value: 0 },
      uOpacity: { value: 0.30 },
      uColor: { value: new THREE.Color("#7a8490") },
    },
  });
  const sheath = new THREE.Mesh(geometry, sheathMat);
  sheath.scale.set(2.3, 6.5, 2.3);
  sheath.renderOrder = 19;
  group.add(sheath);

  const materials = [darkMat, coreMat, sheathMat];

  return {
    group,
    setSway(x, z) {
      sway.x = x;
      sway.z = z;
    },
    setIntensity(v) {
      intensity.value = THREE.MathUtils.clamp(v, 0, 1);
    },
    update(t) {
      for (const mat of materials) {
        mat.uniforms.uTime.value = t;
        mat.uniforms.uSwayX.value = sway.x;
        mat.uniforms.uSwayZ.value = sway.z;
      }
      darkMat.uniforms.uOpacity.value = 0.55 + 0.45 * intensity.value;
      coreMat.uniforms.uOpacity.value = (0.28 + 0.45 * intensity.value) * 0.8;
      sheathMat.uniforms.uOpacity.value = 0.14 + 0.25 * intensity.value;
    },
    dispose() {
      geometry.dispose();
      for (const mat of materials) mat.dispose();
    },
  };
}
