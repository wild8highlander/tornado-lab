/** Funnel, wall graph and tracers follow solver data; weather, dust and lighting are visual effects. */
import * as THREE from "three";
import { EffectComposer } from "three/addons/postprocessing/EffectComposer.js";
import { RenderPass } from "three/addons/postprocessing/RenderPass.js";
import { UnrealBloomPass } from "three/addons/postprocessing/UnrealBloomPass.js";
import { OutputPass } from "three/addons/postprocessing/OutputPass.js";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";
import { loadPerlinTexture, loadBakuPanorama } from "./textures";
import { createEnvironment } from "./environment";
import { createGroundSwirl } from "./groundSwirl";
import { createVolume } from "./volume";
import { createWall } from "./wall";
import { createFlow } from "./flow";
import { createDust } from "./dust";
import { createWorld } from "./world";
import { createRain, createLightning } from "./weather";
import { createGradePass, createHorizonGlow } from "./grade";
import { createAtmosphere } from "./atmosphere";
import { createGodRaysPass, createStreakPass, sunUv } from "./post";
import { clock, sample, ui, DURATION } from "./data";
import { createExtras } from "./extras";
import { createArt } from "./art";
import { createEng } from "./eng";
import { director } from "./director";
import { move } from "./motion";
import { drive } from "./drive";
import { save } from "./record";
import { sound } from "./sound";
import { HEIGHT, SCALE } from "./scale";

// camera x, y, z, target height; then orbit (rad), dolly ratio, crane
const SHOTS = [[8.2, 4.2, 12.5, 0.4, 0.45, 0.8, -1], [4.4, 0.6, 6.8, 0.6, -0.35, 1.15, 2.4], [17, 2.2, 27, 0.45, 0.25, 0.65, 1.2], [13, 1.4, 3, 0.5, 0.6, 1.3, 0.5]];

export function createScene(host: HTMLDivElement) {
  const scene = new THREE.Scene();
  scene.fog = new THREE.FogExp2(0x46525e, 0.02);
  const camera = new THREE.PerspectiveCamera(42, 1, 0.2, 3000);
  camera.position.set(8.2, 4.2, 12.5);
  const renderer = new THREE.WebGLRenderer({ antialias: true, powerPreference: "high-performance" });
  renderer.setPixelRatio(Math.min(window.devicePixelRatio, 1.5));
  renderer.toneMapping = THREE.ACESFilmicToneMapping;
  renderer.toneMappingExposure = 1.22;
  host.appendChild(renderer.domElement);

  const sun = new THREE.DirectionalLight(0xffd2a4, 2.7);
  sun.position.set(-14, 9, -22);
  scene.add(sun, new THREE.HemisphereLight(0x8fb6d8, 0x3c3326, 1.15), new THREE.AmbientLight(0x7f93a6, 0.55));
  const perlin = loadPerlinTexture();
  const env = createEnvironment(perlin), swirl = createGroundSwirl(perlin, 3.4), volume = createVolume();
  const wall = createWall(), flow = createFlow(), dust = createDust(), world = createWorld();
  const rain = createRain(), lightning = createLightning(), glow = createHorizonGlow();
  const air = createAtmosphere();
  const storm = new THREE.Group(), extras = createExtras();
  storm.add(swirl.mesh, volume.mesh, wall.lines, flow.points, dust.points, extras.ring);
  scene.add(env.group, storm, extras.track, world.group, rain.points, lightning.light, glow.mesh, air.group);
  swirl.mesh.position.y = 0.015;
  const art = createArt(), eng = createEng();
  storm.add(art.storm, eng.mesh);
  scene.add(art.land);
  world.group.traverse((o) => { o.castShadow = true; });
  renderer.shadowMap.enabled = true;
  sun.castShadow = true;
  sun.shadow.mapSize.set(2048, 2048);
  Object.assign(sun.shadow.camera, { left: -30, right: 30, top: 30, bottom: -30, far: 80 });
  loadBakuPanorama((tex) => {
    scene.background = scene.environment = tex;
    scene.backgroundIntensity = 0.95;
    scene.environmentIntensity = 0.8;
    env.setPanoramaActive(true);
  });

  const controls = new OrbitControls(camera, renderer.domElement);
  controls.enableDamping = true;
  controls.target.set(0, HEIGHT * 0.4, 0);
  controls.maxPolarAngle = Math.PI * 0.495;
  controls.minDistance = 2;
  controls.maxDistance = 600;
  const ray = new THREE.Raycaster(), floor = new THREE.Plane(new THREE.Vector3(0, 1, 0), 0);
  renderer.domElement.addEventListener("dblclick", (e) => {
    const r = renderer.domElement.getBoundingClientRect();
    ray.setFromCamera(new THREE.Vector2(((e.clientX - r.left) / r.width) * 2 - 1, 1 - ((e.clientY - r.top) / r.height) * 2), camera);
    const hit = ray.ray.intersectPlane(floor, new THREE.Vector3());
    if (hit) drive.goal = { x: hit.x, z: hit.z };
  });
  // free, chase, top, close: x, y, z, target height
  const VIEWS = [[8.2, 4.2, 12.5, 0.4], [3, 0.7, 11, 0.45], [0.1, 20, 2, 0.1], [2.6, 1.3, 3.8, 0.35]];
  let view = 0, pk = 1;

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
    const w = host.clientWidth || 1, h = host.clientHeight || 1;
    camera.aspect = w / h;
    renderer.setSize(w, h, false);
    composer.setSize(w, h);
    streak.uniforms.uTexel.value.set(1 / Math.max(1, w * renderer.getPixelRatio()), 1 / Math.max(1, h * renderer.getPixelRatio()));
  };
  const observer = new ResizeObserver(resize);
  observer.observe(host);
  resize();

  const still = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  let raf = 0, last = performance.now(), elapsed = 0, spin = 0, shotT = 0, flash = 0;
  const loop = (now: number) => {
    raf = requestAnimationFrame(loop);
    // The rAF timestamp is the start of the frame, which can precede the
    // end of a heavy setup: clamp the step so the clock never runs backwards.
    const dt = Math.min(0.05, Math.max(0, (now - last) / 1000)), step = clock.playing ? dt : 0;
    last = now;
    elapsed += dt;
    const cinema = document.body.classList.contains("cinema");
    const d = sample(clock.t);
    clock.t = (clock.t + step * ui.rate) % DURATION;
    const m = drive.m, sx = m.size * m.width, sy = m.size * m.height;
    const k = m.size * Math.max(1, m.height * 0.8, m.width * 0.6);
    move(camera.position, controls.target, dt);
    if (k !== pk) {
      camera.position.sub(controls.target).multiplyScalar(k / pk);
      controls.target.y *= k / pk;
      camera.position.add(controls.target);
      pk = k;
    }
    if (view !== ui.view) {
      view = ui.view;
      const [x, y, z, ty] = VIEWS[view];
      camera.position.set(drive.x + x * k, y * k, drive.z + z * k);
      controls.target.set(drive.x, HEIGHT * ty * k, drive.z);
    }
    storm.position.set(drive.x, 0, drive.z);
    storm.scale.set(sx, sy, sx);
    env.clouds.position.set(drive.x, 0, drive.z);
    env.clouds.scale.set(k, sy, k);
    glow.mesh.position.set(drive.x, 5, drive.z);
    glow.mesh.scale.setScalar(k);
    (scene.fog as THREE.FogExp2).density = 0.02 / k;
    const peak = d ? Math.max(...d.v) : 0;
    spin += step * (0.4 + peak / 25) * m.spin;
    volume.mesh.visible = !!d;
    if (d) volume.update(spin, lightning.value, d.rc.map((r) => r * SCALE), HEIGHT);
    wall.update(d);
    flow.update(d, step * m.spin);
    wall.lines.visible = !!d && ui.wall;
    flow.points.visible = !!d && ui.flow;
    extras.update(d, ui.z, sx);
    rain.setVisible(ui.rain && !ui.eng);
    eng.update(d);
    art.update(d, step * m.spin);
    art.storm.visible = ui.art && !ui.eng;
    art.land.visible = world.group.visible = ui.art;
    swirl.mesh.visible = dust.points.visible = !ui.eng;
    if (ui.eng) volume.mesh.visible = flow.points.visible = false;
    if (ui.gltf && d) { ui.gltf = false; eng.exportGltf(wall.lines.geometry); }
    swirl.update(spin);
    swirl.mesh.rotation.z = spin * 0.4;
    world.update(dt, elapsed, drive.x, drive.z, 1.3 * sx, HEIGHT * sy);
    env.update(elapsed, lightning.value);
    lightning.update(elapsed, dt, drive.x, drive.z);
    rain.update(dt, camera);
    dust.update(spin, host.clientHeight * renderer.getPixelRatio() * m.size, m.dust);
    sound.wind(clock.playing ? peak : 0);
    if (lightning.value > flash + 0.5) sound.thunder();
    flash = lightning.value;

    let fade = 1;
    controls.enabled = !cinema || still;
    if (cinema && !still) {
      shotT += dt;
      const u = THREE.MathUtils.smootherstep(shotT % 12, 0, 12);
      const [x, y, z, ty, turn, push, lift] = SHOTS[Math.floor(shotT / 12) % SHOTS.length];
      const c = Math.cos(turn * u), s = Math.sin(turn * u), q = 1 + (push - 1) * u;
      camera.position.set(drive.x + (x * c - z * s) * q * k, (y + lift * u) * k, drive.z + (x * s + z * c) * q * k);
      controls.target.set(drive.x, HEIGHT * ty * k, drive.z);
      fade = Math.min(1, (shotT % 12) / 0.8, (12 - (shotT % 12)) / 0.8);
    } else shotT = 0;
    if (director.update(camera.position, controls.target, dt)) { controls.enabled = false; fade = 1; }
    controls.update();
    const w = host.clientWidth, h = host.clientHeight;
    camera.setViewOffset(w, h, !cinema && !director.playing() && w > 980 ? 170 : 0, 0, w, h);
    air.follow(drive.x, drive.z);
    air.update(elapsed, dt, lightning.value, sunPos, camera);
    streak.uniforms.uStrength.value = 0.12 + lightning.value * 0.2;
    sunUv(sunPos, camera, uvs);
    rays.uniforms.uSun.value.copy(uvs);
    rays.uniforms.uOn.value = uvs.x > -0.6 && uvs.x < 1.6 && uvs.y > -0.6 && uvs.y < 1.6 ? 1 : 0;
    bloom.strength = 0.6 + lightning.value * 0.9;
    grade.uniforms.uTime.value = elapsed;
    grade.uniforms.uFade.value = fade;
    grade.uniforms.uFlash.value = still ? 0 : lightning.value;
    composer.render();
    if (ui.snap) { ui.snap = false; renderer.domElement.toBlob((b) => b && save(b, "tornado.png")); }
  };
  raf = requestAnimationFrame(loop);

  return () => {
    cancelAnimationFrame(raf);
    observer.disconnect();
    for (const o of [controls, env, swirl, volume, wall, flow, extras, art, eng, dust, world, rain, lightning, glow, air, grade, streak, rays, perlin, composer, renderer]) o.dispose();
    renderer.domElement.remove();
  };
}
