/**
 * Cinematic post passes: the anamorphic streak of the bright parts of the
 * frame and the shafts of light around the sun. Both run in linear HDR,
 * before the tonemap, so they read as light rather than as paint.
 */
import * as THREE from "three";
import { ShaderPass } from "three/addons/postprocessing/ShaderPass.js";

const VERT = `varying vec2 vUv;
void main(){ vUv=uv; gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.0); }`;

/** the horizontal anamorphic streak */
export function createStreakPass() {
  return new ShaderPass({
    uniforms: {
      tDiffuse: { value: null },
      uTexel: { value: new THREE.Vector2(1 / 1024, 1 / 1024) },
      uStrength: { value: 0.14 },
      uThreshold: { value: 0.86 },
      uColor: { value: new THREE.Color("#9ec6ff") },
    },
    vertexShader: VERT,
    fragmentShader: `uniform sampler2D tDiffuse; uniform vec2 uTexel; uniform float uStrength; uniform float uThreshold; uniform vec3 uColor;
varying vec2 vUv;
void main(){
  vec3 base = texture2D(tDiffuse, vUv).rgb;
  vec3 sum = vec3(0.0);
  float w = 1.0;
  for(int i=1;i<=14;i++){
    float fi = float(i);
    vec3 s = texture2D(tDiffuse, vUv + vec2(uTexel.x * fi * 3.0, 0.0)).rgb;
    float lum = max(max(s.r, s.g), s.b);
    s *= smoothstep(uThreshold, uThreshold + 0.35, lum);
    sum += s * w;
    w *= 0.78;
  }
  gl_FragColor = vec4(base + sum * uStrength * uColor, 1.0);
}`,
  });
}

/** the shafts of light around the sun */
export function createGodRaysPass() {
  return new ShaderPass({
    uniforms: {
      tDiffuse: { value: null },
      uSun: { value: new THREE.Vector2(0.5, 0.5) },
      uDensity: { value: 0.8 },
      uDecay: { value: 0.94 },
      uWeight: { value: 0.045 },
      uExposure: { value: 0.1 },
      uOn: { value: 1 },
    },
    vertexShader: VERT,
    fragmentShader: `uniform sampler2D tDiffuse; uniform vec2 uSun; uniform float uDensity; uniform float uDecay; uniform float uWeight; uniform float uExposure; uniform float uOn;
varying vec2 vUv;
void main(){
  vec3 base = texture2D(tDiffuse, vUv).rgb;
  vec2 delta = (vUv - uSun) * (uDensity / 24.0) * uOn;
  vec2 coord = vUv;
  float illum = 1.0;
  vec3 sum = vec3(0.0);
  for(int i=0;i<24;i++){
    coord -= delta;
    vec3 s = texture2D(tDiffuse, coord).rgb;
    float lum = max(max(s.r, s.g), s.b);
    s *= smoothstep(0.9, 1.7, lum);
    sum += s * illum * uWeight;
    illum *= uDecay;
  }
  gl_FragColor = vec4(base + sum * uExposure, 1.0);
}`,
  });
}

/** the screen position of the sun, in uv */
export function sunUv(sun: THREE.Vector3, camera: THREE.Camera, out = new THREE.Vector2()): THREE.Vector2 {
  const p = sun.clone().project(camera);
  out.set(p.x * 0.5 + 0.5, p.y * 0.5 + 0.5);
  return out;
}
