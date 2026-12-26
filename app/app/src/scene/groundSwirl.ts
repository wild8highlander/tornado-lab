/**
 * Ground vortex disc — direct GLSL port of the official three.js vfx-tornado
 * "tornado floor": two radially-mapped perlin layers, one rotating, one
 * scrolling outward, multiplied and faded from the centre. colour kept as
 * dust beige instead of the demo's ember palette.
 */
import * as THREE from "three";

const FRAG = /* glsl */ `
uniform sampler2D uPerlin;
uniform float uTime;
uniform float uOpacity;
uniform vec3 uColor;
varying vec2 vUv;

const float PI = 3.14159265;
const float TWO_PI = 6.28318531;
vec2 toRadial(vec2 uvIn, vec2 mult, float rot, float off) {
  vec2 c = uvIn - 0.5;
  float d = length(c);
  float ang = atan(c.y, c.x);
  vec2 r = vec2((ang + PI) / TWO_PI, d) * mult;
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

void main() {
  float st = uTime;
  // noise 1 — slow rotating spiral
  vec2 n1uv = toRadial(vUv, vec2(0.5, 0.5), st * 0.30, st * 0.30);
  n1uv = toSkewed(n1uv, vec2(-1.0, 0.0));
  n1uv *= vec2(4.0, 1.0);
  float n1 = remap(texture2D(uPerlin, n1uv).r, 0.45, 0.70);
  // noise 2 — fast outward streaks
  vec2 n2uv = toRadial(vUv, vec2(2.0, 8.0), st * 0.60, st * 2.2);
  n2uv = toSkewed(n2uv, vec2(-0.25, 0.0));
  n2uv *= vec2(2.0, 0.25);
  float n2 = remap(texture2D(uPerlin, n2uv).b, 0.45, 0.70);
  // outer fade
  vec2 c = vUv - 0.5;
  float d = length(c);
  float outerFade = min(
    (1.0 - d).smoothstep6(0.5, 0.9),
    smoothstep(0.0, 0.2, d)
  );
  float effect = n1 * n2 * outerFade;
  gl_FragColor = vec4(uColor * effect * 2.2, smoothstep(0.0, 0.01, effect) * uOpacity);
}
`;

// (smoothstep on a float is fine in GLSL; the helper above must not exist —
// rewrite without it)
const FRAG_FIXED = FRAG.replace("(1.0 - d).smoothstep6(0.5, 0.9)", "smoothstep(0.5, 0.9, 1.0 - d)");

export interface GroundSwirlHandle {
  mesh: THREE.Mesh;
  update(elapsed: number): void;
  dispose(): void;
}

export function createGroundSwirl(perlin: THREE.Texture, radius = 3.2): GroundSwirlHandle {
  const material = new THREE.ShaderMaterial({
    uniforms: {
      uPerlin: { value: perlin },
      uTime: { value: 0 },
      uOpacity: { value: 0.85 },
      uColor: { value: new THREE.Color("#a08b6a") },
    },
    vertexShader: /* glsl */ `
      varying vec2 vUv;
      void main() {
        vUv = uv;
        gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0);
      }
    `,
    fragmentShader: FRAG_FIXED,
    transparent: true,
    depthWrite: false,
  });
  const mesh = new THREE.Mesh(new THREE.PlaneGeometry(radius * 2, radius * 2), material);
  mesh.rotation.x = -Math.PI / 2;
  mesh.position.y = 0.015;
  mesh.renderOrder = 5;
  return {
    mesh,
    update(t) {
      material.uniforms.uTime.value = t;
    },
    dispose() {
      mesh.geometry.dispose();
      material.dispose();
    },
  };
}
