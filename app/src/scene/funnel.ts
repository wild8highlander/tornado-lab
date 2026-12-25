/**
 * The funnel: a GLSL shell whose radius follows the archived conical profile
 * r_c(z) = r0 + α_eff z (0.35 + 0.65 tanh(z/z_trans)) from
 * research/tornado_master_equation_lab/master_lab/cone_profile.py.
 *
 * The noise texture, sway and turbulence are visual layering only: they do not
 * feed the physics. Geometry that carries physical values — parabolic needle
 * tracks (needles_twist.py), the core boundary r_c(z) and the condensation
 * funnel outline R_funnel(z) (cone_profile.py) — is drawn from the evaluated
 * MasterState in world units.
 */
import * as THREE from "three";
import {
  condensationFunnelRadius,
  parabolicNeedleTracks,
  rCProfile,
  type MasterState,
} from "../physics/masterEquation";
import { VISUAL_HEIGHT_WORLD, VISUAL_METERS_TO_WORLD, heightWorldPerMeter } from "./visualScale";

const TWO_PI = Math.PI * 2;
const PI = Math.PI;

const VERT = /* glsl */ `
uniform float uTime;
uniform float uAlphaEff;
uniform float uR0;
uniform float uZTop;
uniform float uZTrans;
uniform float uHeight;
uniform float uRadiusScale;
uniform float uLayer;
uniform float uTurbulence;
uniform float uSwayX;
uniform float uSwayZ;
uniform float uTwistActivity;
uniform float uLift;
varying vec2 vUv;
varying vec3 vN;
varying vec3 vV;

void main() {
  vUv = uv;
  vec3 pos = position;              // open cylinder: y in [0, 1]
  float angle = atan(pos.z, pos.x);
  float elev = pos.y;
  float zM = elev * uZTop;
  // Exact conical core radius from cone_profile.py (smooth_tanh branch).
  float rcM = uR0 + uAlphaEff * zM * (0.35 + 0.65 * tanh(zM / max(uZTrans, 1.0)));
  float radius = rcM * uRadiusScale * uLayer;
  float helicalPhase = angle * (2.0 + 5.0 * uTwistActivity) - uTime * (3.2 + 2.0 * uTwistActivity);
  // Visual turbulence: a relative ripple on the computed radius, not a new law.
  radius += uTurbulence * radius * (1.0 + 2.2 * uTwistActivity) * sin(elev * 20.0 - uTime * 4.0 + helicalPhase);
  radius += 0.035 * uLift * sin(elev * 31.0 + angle * 3.0 - uTime * 2.0);
  vec3 worldPos = vec3(cos(angle) * radius, elev * uHeight, sin(angle) * radius);
  worldPos.x += uSwayX * elev * elev * uHeight;
  worldPos.z += uSwayZ * elev * elev * uHeight;
  vN = normalize(normalMatrix * vec3(cos(angle), 0.0, sin(angle)));
  vec4 mv = modelViewMatrix * vec4(worldPos, 1.0);
  vV = normalize(-mv.xyz);
  gl_Position = projectionMatrix * mv;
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
uniform sampler2D uPerlin; uniform float uTime; uniform float uOpacity; uniform vec3 uColor;
varying vec2 vUv; varying vec3 vN; varying vec3 vV;
float nz(vec2 p){ return texture2D(uPerlin,p).r; }
void main(){
  // whole-number horizontal repeats keep the seam invisible
  vec2 p=vec2(vUv.x*2.0+vUv.y*1.6-uTime*0.22, vUv.y*1.1-uTime*0.09);
  float d=smoothstep(0.40,0.59, nz(p)*0.55+nz(p*vec2(2.0,2.6)-vec2(uTime*0.12,0.0))*0.3+nz(p*vec2(5.0,7.0))*0.15);
  vec3 n=normalize(vN);
  float facing=abs(dot(n,normalize(vV)));
  float rim=pow(1.0-facing,2.0);
  vec3 col=uColor*(0.3+1.5*d)
    + rim*d*(vec3(1.0,0.5,0.2)*max(-n.x,0.0)*0.9 + vec3(0.3,0.5,0.85)*max(n.x,0.0)*0.5);
  float ends=smoothstep(0.0,0.07,vUv.y)*smoothstep(0.0,0.3,1.0-vUv.y);
  gl_FragColor=vec4(col,(0.3+0.7*d)*smoothstep(0.0,0.6,facing)*ends*uOpacity);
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
  /** overall visual condensation amount, 0..1 (display only) */
  setIntensity(v: number): void;
  /** exact SI conical state; updates geometry lines and needle tracks */
  setMasterState(state: MasterState): void;
  update(timeSeconds: number): void;
  dispose(): void;
}

function makeCylinderGeometry(): THREE.CylinderGeometry {
  const geo = new THREE.CylinderGeometry(1, 1, 1, 48, 40, true);
  geo.translate(0, 0.5, 0);
  return geo;
}

const NEEDLE_POINTS = 88;

export function createFunnel(perlin: THREE.Texture): FunnelHandle {
  const group = new THREE.Group();
  const geometry = makeCylinderGeometry();

  const sway = { x: 0, z: 0 };
  const intensity = { value: 0.85 };
  const profile = { alphaEff: 0.136, r0: 35, zTop: 1200, zTrans: 250, height: VISUAL_HEIGHT_WORLD };

  const layerUniforms = (extra: Partial<THREE.ShaderMaterialParameters>, layer: number) =>
    new THREE.ShaderMaterial({
      uniforms: {
        uPerlin: { value: perlin },
        uTime: { value: 0 },
        uAlphaEff: { value: profile.alphaEff },
        uR0: { value: profile.r0 },
        uZTop: { value: profile.zTop },
        uZTrans: { value: profile.zTrans },
        uHeight: { value: profile.height },
        uRadiusScale: { value: VISUAL_METERS_TO_WORLD },
        uLayer: { value: layer },
        uTurbulence: { value: 0.05 },
        uSwayX: { value: 0 },
        uSwayZ: { value: 0 },
        uTwistActivity: { value: 0.05 },
        uLift: { value: 1 },
        uOpacity: { value: 1 },
        uColor: { value: new THREE.Color("#8f9aa6") },
      },
      vertexShader: VERT,
      transparent: true,
      depthWrite: false,
      side: THREE.DoubleSide,
      ...extra,
    });

  const darkMat = layerUniforms(
    {
      fragmentShader: FRAG_SHELL,
      uniforms: {
        uPerlin: { value: perlin }, uTime: { value: 0 },
        uAlphaEff: { value: profile.alphaEff }, uR0: { value: profile.r0 },
        uZTop: { value: profile.zTop }, uZTrans: { value: profile.zTrans },
        uHeight: { value: profile.height }, uRadiusScale: { value: VISUAL_METERS_TO_WORLD },
        uLayer: { value: 1.0 }, uTurbulence: { value: 0.05 },
        uSwayX: { value: 0 }, uSwayZ: { value: 0 }, uTwistActivity: { value: 0.05 },
        uLift: { value: 1 }, uOpacity: { value: 0.96 },
        uColor: { value: new THREE.Color("#33383e") },
      },
    },
    1.0,
  );
  const dark = new THREE.Mesh(geometry, darkMat);
  dark.renderOrder = 20;
  group.add(dark);

  const coreMat = layerUniforms(
    {
      fragmentShader: FRAG_CORE,
      uniforms: {
        uPerlin: { value: perlin }, uTime: { value: 0 },
        uAlphaEff: { value: profile.alphaEff }, uR0: { value: profile.r0 },
        uZTop: { value: profile.zTop }, uZTrans: { value: profile.zTrans },
        uHeight: { value: profile.height }, uRadiusScale: { value: VISUAL_METERS_TO_WORLD },
        uLayer: { value: 0.72 }, uTurbulence: { value: 0.04 },
        uSwayX: { value: 0 }, uSwayZ: { value: 0 }, uTwistActivity: { value: 0.05 },
        uLift: { value: 1 }, uOpacity: { value: 0.55 },
        uColor: { value: new THREE.Color("#c2a37e") },
      },
    },
    0.72,
  );
  const core = new THREE.Mesh(geometry, coreMat);
  core.renderOrder = 21;
  group.add(core);

  const sheathMat = layerUniforms(
    {
      fragmentShader: FRAG_SHELL,
      uniforms: {
        uPerlin: { value: perlin }, uTime: { value: 0 },
        uAlphaEff: { value: profile.alphaEff }, uR0: { value: profile.r0 },
        uZTop: { value: profile.zTop }, uZTrans: { value: profile.zTrans },
        uHeight: { value: profile.height }, uRadiusScale: { value: VISUAL_METERS_TO_WORLD },
        uLayer: { value: 1.28 }, uTurbulence: { value: 0.07 },
        uSwayX: { value: 0 }, uSwayZ: { value: 0 }, uTwistActivity: { value: 0.05 },
        uLift: { value: 1 }, uOpacity: { value: 0.30 },
        uColor: { value: new THREE.Color("#7a8490") },
      },
    },
    1.28,
  );
  const sheath = new THREE.Mesh(geometry, sheathMat);
  sheath.renderOrder = 19;
  group.add(sheath);

  const materials = [darkMat, coreMat, sheathMat];

  // --- computed geometry: needle tracks + core/condensation outlines -------
  const needleMaterial = new THREE.LineBasicMaterial({
    color: new THREE.Color("#c89a69"), transparent: true, opacity: 0.42,
    depthWrite: false, blending: THREE.AdditiveBlending,
  });
  const needleGeometries: THREE.BufferGeometry[] = [];
  for (let branch = 0; branch < 4; branch += 1) {
    const geo = new THREE.BufferGeometry();
    geo.setAttribute("position", new THREE.BufferAttribute(new Float32Array(NEEDLE_POINTS * 3), 3));
    const line = new THREE.Line(geo, needleMaterial);
    line.frustumCulled = false;
    line.renderOrder = 22;
    group.add(line);
    needleGeometries.push(geo);
  }

  const outlineMaterial = new THREE.LineBasicMaterial({
    color: new THREE.Color("#d7c7a3"), transparent: true, opacity: 0.35, depthWrite: false,
  });
  const outlineGeometries: THREE.BufferGeometry[] = [];
  const OUTLINE_POINTS = 120;
  for (let m = 0; m < 4; m += 1) {
    const geo = new THREE.BufferGeometry();
    geo.setAttribute("position", new THREE.BufferAttribute(new Float32Array(OUTLINE_POINTS * 3), 3));
    const line = new THREE.Line(geo, outlineMaterial);
    line.frustumCulled = false;
    line.renderOrder = 23;
    group.add(line);
    outlineGeometries.push(geo);
  }
  let masterState: MasterState | null = null;

  function writeGeometry(state: MasterState) {
    const zTop = state.topHeightM;
    // Parabolic needle tracks, exact needles_twist.py construction.
    const tracks = parabolicNeedleTracks(state.controls, NEEDLE_POINTS);
    for (let branch = 0; branch < tracks.length; branch += 1) {
      const attr = needleGeometries[branch].getAttribute("position") as THREE.BufferAttribute;
      const tr = tracks[branch];
      for (let i = 0; i < NEEDLE_POINTS; i += 1) {
        attr.setXYZ(i, tr.x[i] * VISUAL_METERS_TO_WORLD, (tr.z[i] / zTop) * profile.height, tr.y[i] * VISUAL_METERS_TO_WORLD);
      }
      attr.needsUpdate = true;
      needleGeometries[branch].computeBoundingSphere();
    }
    // Meridians of r_c(z) and the condensation outline R_funnel(z) >= 0.
    const c = state.controls;
    const hpm = heightWorldPerMeter(zTop);
    for (let m = 0; m < outlineGeometries.length; m += 1) {
      const attr = outlineGeometries[m].getAttribute("position") as THREE.BufferAttribute;
      const az = (m * Math.PI) / 2;
      for (let i = 0; i < OUTLINE_POINTS; i += 1) {
        const z = (zTop * i) / (OUTLINE_POINTS - 1);
        const rc = rCProfile(z, c);
        const radiusW = rc * VISUAL_METERS_TO_WORLD;
        const rf = condensationFunnelRadius(z, c);
        const rShow = rf > 0 ? rf * VISUAL_METERS_TO_WORLD : radiusW;
        attr.setXYZ(i, Math.cos(az) * rShow, z * hpm, Math.sin(az) * rShow);
      }
      attr.needsUpdate = true;
      outlineGeometries[m].computeBoundingSphere();
    }
  }

  return {
    group,
    setSway(x, z) {
      sway.x = x;
      sway.z = z;
    },
    setIntensity(v) {
      intensity.value = THREE.MathUtils.clamp(v, 0, 1);
    },
    setMasterState(state) {
      const changed = state.controls !== masterState?.controls;
      masterState = state;
      profile.alphaEff = state.effectiveConeAlpha;
      profile.r0 = state.controls.r0M;
      profile.zTop = state.controls.zTopM;
      profile.zTrans = state.controls.zTransM;
      const twist = THREE.MathUtils.clamp(state.twistRatio, 0, 0.25);
      const lift = THREE.MathUtils.clamp(state.liftAccelerationPeakMs2 / state.controls.liftForceMaxMs2, 0, 1);
      for (const mat of materials) {
        mat.uniforms.uAlphaEff.value = profile.alphaEff;
        mat.uniforms.uR0.value = profile.r0;
        mat.uniforms.uZTop.value = profile.zTop;
        mat.uniforms.uZTrans.value = profile.zTrans;
        mat.uniforms.uTwistActivity.value = twist;
        mat.uniforms.uLift.value = lift;
      }
      if (changed) writeGeometry(state);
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
      for (const geo of needleGeometries) geo.dispose();
      for (const geo of outlineGeometries) geo.dispose();
      needleMaterial.dispose();
      outlineMaterial.dispose();
      for (const mat of materials) mat.dispose();
    },
  };
}
