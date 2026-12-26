/**
 * The chase -- a playable run around a real storm.
 *
 * The storm is not decoration here: the funnel is raymarched from the
 * solver's own radius profile, and the wind that pushes the vehicle comes
 * from the same profile. At the ground the model gives a core radius
 * r_c(z=0) and a tangential wind u_theta(z=0); the Rankine shape function
 * (the balance the console's own selftest checks) turns them into the wind
 * and the pressure deficit at the vehicle:
 *
 *   u(r)  = u0 * r / r_c            for r < r_c
 *         = u0 * r_c / r            for r >= r_c
 *   dp(r) = dp0 * (1 - (r/r_c)^2)  for r < r_c
 *         = dp0 * (r_c/r)^2        for r >= r_c
 *
 * The sonde is a radiosonde: it is launched into the inflow, it is dragged
 * by the vortex and it records the profile while it is inside the core, so
 * the data is only worth what the placement is worth.
 */
import * as THREE from "three";
import { EffectComposer } from "three/addons/postprocessing/EffectComposer.js";
import { RenderPass } from "three/addons/postprocessing/RenderPass.js";
import { UnrealBloomPass } from "three/addons/postprocessing/UnrealBloomPass.js";
import { OutputPass } from "three/addons/postprocessing/OutputPass.js";
import { loadPerlinTexture } from "../scene/textures";
import { createEnvironment } from "../scene/environment";
import { createGroundSwirl } from "../scene/groundSwirl";
import { createVolume } from "../scene/volume";
import { createDust } from "../scene/dust";
import { createRain, createLightning } from "../scene/weather";
import { createGradePass } from "../scene/grade";
import { createAtmosphere } from "../scene/atmosphere";
import { createGodRaysPass, createStreakPass, sunUv } from "../scene/post";
import { at, sample } from "../scene/data";
import { sound } from "../scene/sound";
import { rankineDeficit, rankineWind, stepSonde, stepVehicle } from "./rules";
import { HEIGHT, SCALE } from "../scene/scale";

/** the sondes's climb, m/s */
const ASCENT = 18;
/** how long a round lasts, s of storm time */
const ROUND = 60;

export interface SondeSample {
  z: number;
  rc: number;
  u: number;
  dp: number;
  /** the relative error of the reading */
  err: number;
}

export interface ChaseState {
  /** the position of the vehicle, m */
  x: number;
  z: number;
  /** the distance from the storm axis, m */
  r: number;
  /** the ground-level deficit of the model, Pa */
  dp0: number;
  /** the ground-level tangential wind of the model, m/s */
  u0: number;
  /** the core radius at the ground, m */
  core: number;
  /** the speed over the ground, m/s */
  speed: number;
  /** the heading, rad */
  heading: number;
  /** the wind at the vehicle, m/s */
  wind: number;
  /** the pressure deficit at the vehicle, Pa */
  deficit: number;
  /** the load on the vehicle, 0..1 */
  stress: number;
  /** the seconds left in the round */
  time: number;
  /** the points banked */
  score: number;
  /** the best relative error of the banked profile */
  best: number;
  /** the sonde in the air */
  sonde: { height: number; r: number; captured: boolean; samples: number } | null;
  /** the sondes launched */
  launches: number;
  status: "running" | "banked" | "lost";
  /** the banked readings */
  banked: SondeSample[];
  /** the reference profile of the current frame */
  reference: { z: number[]; rc: number[]; u: number[]; dp: number[] };
}

export interface ChaseHandle {
  state(): ChaseState;
  restart(): void;
  dispose(): void;
}

const keys = new Set<string>();

export function createChase(host: HTMLDivElement, onState: (s: ChaseState) => void): ChaseHandle {
  const scene = new THREE.Scene();
  scene.fog = new THREE.FogExp2(0x46525e, 0.016);
  const camera = new THREE.PerspectiveCamera(52, 1, 0.05, 3000);
  camera.position.set(0, 3, 12);
  const renderer = new THREE.WebGLRenderer({ antialias: true, powerPreference: "high-performance" });
  renderer.setPixelRatio(Math.min(window.devicePixelRatio, 1.5));
  renderer.toneMapping = THREE.ACESFilmicToneMapping;
  renderer.toneMappingExposure = 0.82;
  host.appendChild(renderer.domElement);

  const sun = new THREE.DirectionalLight(0xffd2a4, 1.7);
  sun.position.set(-40, 26, -60);
  scene.add(sun, new THREE.HemisphereLight(0x8fb6d8, 0x3c3326, 0.85), new THREE.AmbientLight(0x7f93a6, 0.5));

  const perlin = loadPerlinTexture();
  const env = createEnvironment(perlin);
  const swirl = createGroundSwirl(perlin, 3.6);
  const volume = createVolume(40);
  const dust = createDust();
  const rain = createRain();
  const lightning = createLightning();
  const air = createAtmosphere({ shaft: 0.3, curtain: 0.6, wet: 0.3 });
  const storm = new THREE.Group();
  storm.add(swirl.mesh, volume.mesh, dust.points);
  scene.add(env.group, storm, rain.points, lightning.light, air.group);
  env.clouds.position.set(0, 0, 0);

  // --- the chase vehicle -------------------------------------------------
  const rig = new THREE.Group();
  const body = new THREE.Mesh(
    new THREE.BoxGeometry(0.26, 0.16, 0.52),
    new THREE.MeshStandardMaterial({ color: 0x5b6672, roughness: 0.55, metalness: 0.25 }),
  );
  body.position.y = 0.14;
  const cab = new THREE.Mesh(
    new THREE.BoxGeometry(0.22, 0.13, 0.2),
    new THREE.MeshStandardMaterial({ color: 0x39434f, roughness: 0.4, metalness: 0.4 }),
  );
  cab.position.set(0, 0.24, -0.12);
  const wheels = new THREE.Group();
  const wheelGeo = new THREE.CylinderGeometry(0.075, 0.075, 0.06, 12);
  wheelGeo.rotateZ(Math.PI / 2);
  const wheelMat = new THREE.MeshStandardMaterial({ color: 0x14181d, roughness: 0.9 });
  const wheelList: THREE.Mesh[] = [];
  for (const [x, z] of [[0.14, 0.16], [-0.14, 0.16], [0.14, -0.17], [-0.14, -0.17]]) {
    const w = new THREE.Mesh(wheelGeo, wheelMat);
    w.position.set(x, 0.075, z);
    wheels.add(w);
    wheelList.push(w);
  }
  // the light bar and its beacon
  const bar = new THREE.Mesh(
    new THREE.BoxGeometry(0.14, 0.025, 0.05),
    new THREE.MeshBasicMaterial({ color: 0x7a5322 }),
  );
  bar.position.set(0, 0.33, -0.1);
  // the anemometer on the mast
  const mast = new THREE.Mesh(
    new THREE.CylinderGeometry(0.008, 0.008, 0.3, 6),
    new THREE.MeshStandardMaterial({ color: 0x8a939c, roughness: 0.6 }),
  );
  mast.position.set(0.1, 0.3, 0.14);
  const cups = new THREE.Group();
  for (let i = 0; i < 3; i += 1) {
    const cup = new THREE.Mesh(
      new THREE.SphereGeometry(0.022, 6, 6),
      new THREE.MeshStandardMaterial({ color: 0xd8dde3, roughness: 0.4 }),
    );
    cup.position.set(Math.cos((i / 3) * 6.283) * 0.05, 0.47, Math.sin((i / 3) * 6.283) * 0.05);
    cups.add(cup);
  }
  const head1 = new THREE.SpotLight(0xffe6bd, 9, 18, 0.5, 0.6, 1.4);
  head1.position.set(0.09, 0.22, -0.24);
  const head2 = new THREE.SpotLight(0xffe6bd, 9, 18, 0.5, 0.6, 1.4);
  head2.position.set(-0.09, 0.22, -0.24);
  const beamGeo = new THREE.ConeGeometry(0.2, 1.8, 16, 1, true);
  beamGeo.rotateX(-Math.PI / 2);
  const beamMat = new THREE.MeshBasicMaterial({
    color: 0xffe6bd,
    transparent: true,
    opacity: 0.016,
    depthWrite: false,
    blending: THREE.AdditiveBlending,
    side: THREE.DoubleSide,
  });
  const beams = new THREE.Group();
  for (const x of [0.09, -0.09]) {
    const beam = new THREE.Mesh(beamGeo, beamMat);
    beam.position.set(x, 0.18, -1.05);
    beams.add(beam);
  }
  rig.add(body, cab, wheels, bar, mast, cups, head1, head2, beams);
  scene.add(rig);

  // the dust the wheels throw up
  const plumeGeo = new THREE.BufferGeometry();
  const PN = 260;
  plumeGeo.setAttribute("position", new THREE.BufferAttribute(new Float32Array(PN * 3), 3));
  plumeGeo.setAttribute("aSeed", new THREE.BufferAttribute(new Float32Array(PN * 3).map(() => Math.random()), 3));
  const plumeMat = new THREE.ShaderMaterial({
    uniforms: { uTime: { value: 0 }, uScale: { value: 70 } },
    transparent: true,
    depthWrite: false,
    vertexShader: `attribute vec3 aSeed; uniform float uTime; uniform float uScale; varying float vA;
void main(){
  float life = fract(aSeed.x + uTime * (0.25 + aSeed.y * 0.4));
  float a = aSeed.z * 6.283 + uTime * 0.6;
  float r = 0.05 + life * 0.42;
  vec3 p = position;
  p.x += cos(a) * r;
  p.z += sin(a) * r;
  p.y = life * 0.22;
  vec4 mv = modelViewMatrix * vec4(p, 1.0);
  vA = (1.0 - life) * 0.5;
  gl_PointSize = max(1.0, (0.06 + life * 0.2) * uScale / -mv.z);
  gl_Position = projectionMatrix * mv;
}`,
    fragmentShader: `varying float vA;
void main(){
  float d = length(gl_PointCoord - 0.5) * 2.0;
  gl_FragColor = vec4(vec3(0.42, 0.36, 0.29), (1.0 - smoothstep(0.4, 1.0, d)) * vA * 0.7);
}`,
  });
  const plume = new THREE.Points(plumeGeo, plumeMat);
  plume.frustumCulled = false;
  scene.add(plume);

  // --- the sonde ---------------------------------------------------------
  const sondeMesh = new THREE.Group();
  const sondeBody = new THREE.Mesh(
    new THREE.SphereGeometry(0.06, 10, 8),
    new THREE.MeshStandardMaterial({ color: 0xf2f4f7, roughness: 0.5 }),
  );
  const tetherGeo = new THREE.BufferGeometry();
  tetherGeo.setAttribute("position", new THREE.BufferAttribute(new Float32Array(2 * 3), 3));
  const tether = new THREE.Line(
    tetherGeo,
    new THREE.LineBasicMaterial({ color: 0xdfe6ef, transparent: true, opacity: 0.45 }),
  );
  tether.frustumCulled = false;
  sondeMesh.add(sondeBody);
  scene.add(sondeMesh, tether);

  // --- post --------------------------------------------------------------
  const composer = new EffectComposer(renderer);
  composer.renderTarget1.samples = composer.renderTarget2.samples = 4;
  const bloom = new UnrealBloomPass(new THREE.Vector2(1, 1), 0.6, 0.55, 0.72);
  const streak = createStreakPass();
  const rays = createGodRaysPass();
  const grade = createGradePass();
  for (const p of [new RenderPass(scene, camera), bloom, streak, rays, new OutputPass(), grade]) composer.addPass(p);
  const sunPos = new THREE.Vector3().copy(sun.position);
  const uvs = new THREE.Vector2();

  const resize = () => {
    const w = host.clientWidth || 1;
    const h = host.clientHeight || 1;
    camera.aspect = w / h;
    renderer.setSize(w, h, false);
    composer.setSize(w, h);
    const pr = renderer.getPixelRatio();
    streak.uniforms.uTexel.value.set(1 / Math.max(1, w * pr), 1 / Math.max(1, h * pr));
  };
  const observer = new ResizeObserver(resize);
  observer.observe(host);
  resize();

  // --- the round ---------------------------------------------------------
  const rig2 = {
    x: 150,
    z: 40,
    heading: Math.PI,
    speed: 0,
    time: ROUND,
    stress: 0,
    score: 0,
    best: 1,
    launches: 0,
    status: "running" as ChaseState["status"],
    banked: [] as SondeSample[],
    sonde: null as null | { x: number; z: number; y: number; t: number; samples: SondeSample[]; captured: boolean },
  };

  const reset = () => {
    rig2.x = 150;
    rig2.z = 40;
    rig2.heading = Math.PI;
    rig2.speed = 0;
    rig2.time = ROUND;
    rig2.stress = 0;
    rig2.score = 0;
    rig2.best = 1;
    rig2.launches = 0;
    rig2.status = "running";
    rig2.banked = [];
    rig2.sonde = null;
    sondeMesh.visible = false;
    tether.visible = false;
  };

  const keyDown = (e: KeyboardEvent) => {
    const el = e.target as HTMLElement | null;
    if (el && (el.tagName === "INPUT" || el.tagName === "TEXTAREA")) return;
    keys.add(e.code);
    if (e.code === "Space") {
      e.preventDefault();
      launch();
    }
    if (e.code === "KeyR") reset();
  };
  const keyUp = (e: KeyboardEvent) => keys.delete(e.code);
  window.addEventListener("keydown", keyDown);
  window.addEventListener("keyup", keyUp);

  const launch = () => {
    if (rig2.status !== "running" || rig2.sonde) return;
    rig2.launches += 1;
    rig2.sonde = { x: rig2.x, z: rig2.z, y: 0, t: 0, samples: [], captured: false };
    sondeMesh.visible = true;
    tether.visible = true;
  };

  // --- the loop ----------------------------------------------------------
  let raf = 0;
  let last = performance.now();
  let elapsed = 0;
  let t = 0;
  let push = 0;
  const camPos = new THREE.Vector3();
  const camLook = new THREE.Vector3();
  const shake = new THREE.Vector3();

  const frame = (now: number) => {
    raf = requestAnimationFrame(frame);
    const dt = Math.min(0.05, Math.max(0, (now - last) / 1000));
    last = now;
    elapsed += dt;

    const d = sample(t);
    const z = d?.z ?? [];
    const rc0 = d ? at(z, d.rc, 0) : 40;
    const u0 = d ? at(z, d.v, 0) : 15;
    const dp0 = d ? at(z, d.dp, 0) : 400;

    // the storm time of the round
    if (rig2.status === "running") {
      t = (t + dt) % 48;
      rig2.time -= dt;
      if (rig2.time <= 0) rig2.status = "banked";
    }

    // --- the vehicle ------------------------------------------------------
    const throttle = (keys.has("KeyW") || keys.has("ArrowUp") ? 1 : 0) - (keys.has("KeyS") || keys.has("ArrowDown") ? 1 : 0);
    const steer = (keys.has("KeyD") || keys.has("ArrowRight") ? 1 : 0) - (keys.has("KeyA") || keys.has("ArrowLeft") ? 1 : 0);
    const r = Math.hypot(rig2.x, rig2.z);
    const wind = rankineWind(r, { rc: rc0, u: u0, dp: dp0 });
    const deficit = rankineDeficit(r, { rc: rc0, u: u0, dp: dp0 });

    if (rig2.status === "running") {
      // the tested rules: the wind carries the vehicle, the deficit loads it
      const next = stepVehicle(
        { x: rig2.x, z: rig2.z, heading: rig2.heading, speed: rig2.speed, stress: rig2.stress },
        { throttle, steer },
        { rc: rc0, u: u0, dp: dp0 },
        dt,
      );
      rig2.x = next.x;
      rig2.z = next.z;
      rig2.heading = next.heading;
      rig2.speed = next.speed;
      rig2.stress = next.stress;
      if (rig2.stress >= 1) rig2.status = "lost";
    }

    // --- the sonde --------------------------------------------------------
    const s = rig2.sonde;
    if (s) {
      const sz = d ? at(z, d.rc, Math.min(460, s.y)) : 40;
      const su = d ? at(z, d.v, Math.min(460, s.y)) : 15;
      const sdp = d ? at(z, d.dp, Math.min(460, s.y)) : 300;
      const moved = stepSonde(
        { x: s.x, z: s.z, y: s.y, t: s.t },
        { rc: sz, u: su, dp: sdp },
        (zz) => {
          const h = Math.min(460, zz);
          if (!d) return { rc: sz, u: su, dp: sdp };
          return { rc: at(z, d.rc, h), u: at(z, d.v, h), dp: at(z, d.dp, h) };
        },
        dt,
        ASCENT,
      );
      s.x = moved.sonde.x;
      s.z = moved.sonde.z;
      s.y = moved.sonde.y;
      s.t = moved.sonde.t;
      if (moved.reading) {
        s.captured = true;
        s.samples.push(moved.reading);
      }
      if (s.y > 420 || (s.captured && s.y > 260) || s.t > 26) {
        bankSonde(s.samples);
        rig2.sonde = null;
        sondeMesh.visible = false;
        tether.visible = false;
      }
    }

    // --- the scene --------------------------------------------------------
    const scale = SCALE;
    rig.position.set(rig2.x * scale, 0, rig2.z * scale);
    rig.rotation.y = -rig2.heading - Math.PI / 2;
    wheelList.forEach((w) => (w.rotation.x += rig2.speed * dt * 6));
    cups.rotation.y += (2 + wind * 0.6) * dt * 6;
    bar.material.color.setHex(lightning.value > 0.2 ? 0xfff2d0 : 0x7a5322);
    plume.position.set(rig2.x * scale, 0.02, rig2.z * scale);
    plumeMat.uniforms.uTime.value = elapsed;
    plume.visible = Math.abs(rig2.speed) > 2;

    if (s) {
      sondeMesh.position.set(s.x * scale, s.y * scale * 0.6, s.z * scale);
      const tp = tetherGeo.getAttribute("position") as THREE.BufferAttribute;
      tp.setXYZ(0, rig2.x * scale, 0.25, rig2.z * scale);
      tp.setXYZ(1, s.x * scale, s.y * scale * 0.6, s.z * scale);
      tp.needsUpdate = true;
    }

    volume.mesh.visible = !!d;
    if (d) {
      volume.update(elapsed, lightning.value, d.rc.map((v) => v * SCALE), HEIGHT);
      swirl.update(elapsed);
      swirl.mesh.rotation.z = elapsed * 0.4;
      dust.update(elapsed, host.clientHeight * renderer.getPixelRatio() * 0.45, 1);
      dust.points.position.set(0, 0, 0);
    }
    sound.wind(rig2.status === "running" ? wind : 0);
    rain.update(dt, camera);
    env.update(elapsed, lightning.value);
    lightning.update(elapsed, dt, 0, 0);
    air.follow(rig2.x * scale, rig2.z * scale);
    air.update(elapsed, dt, lightning.value, sunPos, camera);

    // the chase camera: behind the vehicle, shaken by the wind
    const back = 1.5;
    const want = new THREE.Vector3(
      rig2.x * scale - Math.cos(rig2.heading) * back,
      0.72,
      rig2.z * scale - Math.sin(rig2.heading) * back,
    );
    camPos.lerp(want, 1 - Math.pow(0.001, dt));
    const gust = Math.min(1, wind / 30);
    shake.set((Math.random() - 0.5) * gust * 0.05, (Math.random() - 0.5) * gust * 0.04, 0);
    camera.position.copy(camPos).add(shake);
    // the look keeps the storm in frame: the heading, pulled towards the axis
    const toAxis = Math.atan2(-rig2.z, -rig2.x);
    const look = rig2.heading + Math.atan2(Math.sin(toAxis - rig2.heading), Math.cos(toAxis - rig2.heading)) * 0.5;
    camLook.set(
      rig2.x * scale + Math.cos(look) * 0.6,
      0.42,
      rig2.z * scale + Math.sin(look) * 0.6,
    );
    camera.lookAt(camLook);
    camera.rotation.z += (Math.random() - 0.5) * gust * 0.02;

    streak.uniforms.uStrength.value = 0.12 + lightning.value * 0.2;
    sunUv(sunPos, camera, uvs);
    rays.uniforms.uSun.value.copy(uvs);
    rays.uniforms.uOn.value = uvs.x > -0.6 && uvs.x < 1.6 && uvs.y > -0.6 && uvs.y < 1.6 ? 1 : 0;
    bloom.strength = 0.6 + lightning.value * 0.9;
    grade.uniforms.uTime.value = elapsed;
    grade.uniforms.uFlash.value = lightning.value;
    composer.render();

    // --- the state --------------------------------------------------------
    push += dt;
    if (push > 0.08) {
      push = 0;
      onState({
        x: rig2.x,
        z: rig2.z,
        r,
        dp0,
        u0,
        core: rc0,
        speed: Math.abs(rig2.speed),
        heading: rig2.heading,
        wind,
        deficit,
        stress: rig2.stress,
        time: Math.max(0, rig2.time),
        score: rig2.score,
        best: rig2.best,
        launches: rig2.launches,
        status: rig2.status,
        banked: rig2.banked,
        sonde: s ? { height: s.y, r: Math.hypot(s.x, s.z), captured: s.captured, samples: s.samples.length } : null,
        reference: d ? { z, rc: d.rc, u: d.v, dp: d.dp } : { z: [], rc: [], u: [], dp: [] },
      });
    }
  };

  const bankSonde = (samples: SondeSample[]) => {
    if (!samples.length) return;
    rig2.banked = rig2.banked.concat(samples);
    rig2.score += samples.length * 120;
    const err = samples.reduce((p, q) => p + q.err, 0) / samples.length;
    if (err < rig2.best) rig2.best = err;
  };

  raf = requestAnimationFrame(frame);

  return {
    state: () => ({
      x: rig2.x,
      z: rig2.z,
      r: Math.hypot(rig2.x, rig2.z),
      dp0: 400,
      u0: 15,
      core: 40,
      speed: Math.abs(rig2.speed),
      heading: rig2.heading,
      wind: 0,
      deficit: 0,
      stress: rig2.stress,
      time: rig2.time,
      score: rig2.score,
      best: rig2.best,
      launches: rig2.launches,
      status: rig2.status,
      banked: rig2.banked,
      sonde: null,
      reference: { z: [], rc: [], u: [], dp: [] },
    }),
    restart: reset,
    dispose() {
      cancelAnimationFrame(raf);
      observer.disconnect();
      window.removeEventListener("keydown", keyDown);
      window.removeEventListener("keyup", keyUp);
      for (const o of [env, swirl, volume, dust, rain, lightning, air, grade, streak, rays, perlin, composer, renderer]) o.dispose();
      renderer.domElement.remove();
    },
  };
}
