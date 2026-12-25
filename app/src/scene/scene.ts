/**
 * Scene orchestrator: cinematic storm scene + certified physics overlays.
 * Rendering pipeline: RenderPass -> UnrealBloomPass -> OutputPass (three.js
 * examples postprocessing stack). All subsystems dispose cleanly on unmount.
 */
import * as THREE from "three";
import { EffectComposer } from "three/addons/postprocessing/EffectComposer.js";
import { RenderPass } from "three/addons/postprocessing/RenderPass.js";
import { UnrealBloomPass } from "three/addons/postprocessing/UnrealBloomPass.js";
import { OutputPass } from "three/addons/postprocessing/OutputPass.js";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";

import { loadPerlinTexture, loadBakuPanorama, loadBakuSprite, makeSoftSprite } from "./textures";
import { createFunnel } from "./funnel";
import { createEnvironment } from "./environment";
import { createGroundSwirl } from "./groundSwirl";
import { createVortexField } from "./vortexField";
import { createRain, createLightning } from "./weather";
import { createCertifiedOverlay, R_VIS, TRUNK_HEIGHT } from "./certifiedOverlay";
import { VISUAL_HEIGHT_WORLD } from "./visualScale";
import { evaluateMasterEquation, type MasterControls } from "../physics/masterEquation";

export interface SceneModel {
  time: number;
  nTheta: number;
  cN: number;
  w0: number;
  gamma: number;
  showSteel: boolean;
  radar: boolean;
  rain: boolean;
  playing: boolean;
  quality: "high" | "medium" | "low";
  masterControls: MasterControls;
}

export interface SceneHandle {
  dispose(): void;
}

const damp = (current: number, target: number, lambda: number, dt: number) =>
  THREE.MathUtils.damp(current, target, lambda, dt);

export function createScene(host: HTMLDivElement, modelRef: { current: SceneModel }): SceneHandle {
  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(42, 1, 0.05, 600);
  camera.position.set(8.2, 4.2, 12.5);

  const renderer = new THREE.WebGLRenderer({ antialias: true, powerPreference: "high-performance" });
  renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
  renderer.toneMapping = THREE.ACESFilmicToneMapping;
  renderer.toneMappingExposure = 1.05;
  renderer.domElement.style.width = "100%";
  renderer.domElement.style.height = "100%";
  renderer.domElement.style.display = "block";
  host.appendChild(renderer.domElement);

  scene.fog = new THREE.FogExp2(new THREE.Color("#5d646b"), 0.026);

  // Baku-baked equirectangular storm panorama: scene background + environment
  // lighting. The procedural sky dome stays as the fallback until it loads.
  loadBakuPanorama((tex) => {
    scene.background = tex;
    scene.backgroundIntensity = 0.9;
    scene.environment = tex;
    scene.environmentIntensity = 0.45;
    env.setPanoramaActive(true);
  });

  // lights
  const hemi = new THREE.HemisphereLight(0xbfc7cf, 0x35322c, 1.0);
  scene.add(hemi);
  const sun = new THREE.DirectionalLight(0xcfd6dd, 1.6);
  sun.position.set(18, 26, 10);
  scene.add(sun);
  const ambient = new THREE.AmbientLight(0x8d949c, 0.5);
  scene.add(ambient);

  // subsystems
  const perlin = loadPerlinTexture();
  const env = createEnvironment(perlin);
  scene.add(env.group);
  const swirl = createGroundSwirl(perlin, 3.4);
  scene.add(swirl.mesh);
  const funnel = createFunnel(perlin);
  scene.add(funnel.group);
  const field = createVortexField();
  scene.add(field.group);
  const rain = createRain();
  scene.add(rain.points);
  const lightning = createLightning();
  scene.add(lightning.light);
  const overlay = createCertifiedOverlay();
  scene.add(overlay.trackRig);
  overlay.rebuildNeedles(modelRef.current.nTheta, modelRef.current.showSteel, modelRef.current.radar);

  // Baku-baked funnel shell: crossed photographic slices of the Blender
  // funnel, layered over the procedural GLSL funnel for volume
  const shellTex = loadBakuSprite("./baku/funnel_sprite.png", makeSoftSprite(64, 0.4, 2.0));
  const shellMat = new THREE.MeshBasicMaterial({
    map: shellTex,
    transparent: true,
    opacity: 0.55,
    depthWrite: false,
    side: THREE.DoubleSide,
    color: new THREE.Color("#9aa0a8"),
  });
  const shellGroup = new THREE.Group();
  const SHELL_H = TRUNK_HEIGHT * 1.9;
  for (let i = 0; i < 3; i += 1) {
    const plane = new THREE.Mesh(new THREE.PlaneGeometry(SHELL_H * 0.92, SHELL_H), shellMat);
    plane.rotation.y = (i * Math.PI) / 3;
    plane.renderOrder = 6;
    shellGroup.add(plane);
  }
  scene.add(shellGroup);

  // certified point light inside the funnel base for grounding
  const baseGlow = new THREE.PointLight(0xd8b98a, 14, 12, 1.8);
  baseGlow.position.set(0, 1.2, 0);
  scene.add(baseGlow);

  // controls
  const controls = new OrbitControls(camera, renderer.domElement);
  controls.enableDamping = true;
  controls.target.set(0, VISUAL_HEIGHT_WORLD * 0.40, 0);
  controls.maxPolarAngle = Math.PI * 0.495;
  controls.minDistance = 4;
  controls.maxDistance = 60;
  controls.autoRotate = true;
  controls.autoRotateSpeed = 0.35;
  controls.update();

  // postprocessing
  const composer = new EffectComposer(renderer);
  composer.addPass(new RenderPass(scene, camera));
  const bloom = new UnrealBloomPass(new THREE.Vector2(1, 1), 0.45, 0.55, 0.72);
  composer.addPass(bloom);
  composer.addPass(new OutputPass());

  const resize = () => {
    const w = host.clientWidth || 1;
    const h = host.clientHeight || 1;
    camera.aspect = w / h;
    camera.updateProjectionMatrix();
    renderer.setSize(w, h, false);
    composer.setSize(w, h);
  };
  resize();
  const observer = new ResizeObserver(resize);
  observer.observe(host);

  const reduced = window.matchMedia("(prefers-reduced-motion: reduce)").matches;

  // camera shake state
  const shake = { amp: 0 };
  const funnelPos = { x: 0, z: 0 };
  const chase = { along: 0 };
  let lastKey = "";
  let raf = 0;
  let last = performance.now();
  let elapsed = 0;

  const loop = (now: number) => {
    raf = requestAnimationFrame(loop);
    const dt = Math.min(0.05, (now - last) / 1000);
    last = now;
    elapsed += dt;
    const model = modelRef.current;
    const masterState = evaluateMasterEquation(model.masterControls);

    // rebuild steel only when the configuration changes
    const key = `${model.nTheta}|${model.showSteel}|${model.radar}`;
    if (key !== lastKey) {
      lastKey = key;
      overlay.rebuildNeedles(model.nTheta, model.showSteel, model.radar);
      // camera presets: nadir-ish view for the radar, low orbit for the lab
      if (model.radar) {
        camera.position.set(funnelPos.x + 0.5, 19, funnelPos.z + 4.5);
        controls.target.set(funnelPos.x, 0.6, funnelPos.z);
      } else {
        camera.position.set(funnelPos.x + 8.2, 4.2, funnelPos.z + 12.5);
        controls.target.set(funnelPos.x, VISUAL_HEIGHT_WORLD * 0.40, funnelPos.z);
      }
      controls.update();
    }
    rain.setVisible(model.rain && !model.radar);
    field.setEnabled(model.showSteel || true, model.showSteel);

    // physics overlays (exact certified twin)
    const overlayState = overlay.update({
      time: model.time,
      w0: model.w0,
      gamma: model.gamma,
    });

    // funnel follows the live trunk (wander + certified cross-track offset)
    const swayX = 0.14 * Math.sin(elapsed * 0.21) + 0.06 * Math.sin(elapsed * 0.47 + 1.3);
    const swayZ = 0.13 * Math.cos(elapsed * 0.17 + 0.6);
    funnel.setSway(swayX * 0.35, swayZ * 0.35);
    funnel.setMasterState(masterState);
    // Visual condensation opacity follows the computed condensed extent.
    funnel.setIntensity(THREE.MathUtils.clamp(0.55 + 0.45 * masterState.condensationTopFraction, 0, 1));
    const targetX = overlayState.along;
    const targetZ = overlayState.liveZ;
    funnelPos.x = damp(funnelPos.x, targetX, 8, dt);
    funnelPos.z = damp(funnelPos.z, targetZ, 8, dt);
    funnel.group.position.set(funnelPos.x + swayX * 0.8, 0, funnelPos.z + swayZ * 0.8);
    shellGroup.position.set(funnel.group.position.x, 0, funnel.group.position.z);
    shellGroup.rotation.y = elapsed * 0.05;
    shellMat.opacity = model.radar ? 0.0 : 0.55;
    // chase camera: follow the storm along the track so the trunk stays in frame
    const dAlong = overlayState.along - chase.along;
    chase.along = overlayState.along;
    camera.position.x += dAlong;
    controls.target.x += dAlong;
    controls.autoRotate = !model.playing && !model.radar;
    baseGlow.position.set(funnel.group.position.x, 1.2, funnel.group.position.z);
    swirl.mesh.position.set(funnel.group.position.x, 0.015, funnel.group.position.z);
    swirl.mesh.rotation.z = elapsed * 0.4;
    field.update(elapsed, dt, masterState, funnel.group.position.x, funnel.group.position.z);
    void R_VIS;

    // storm life
    funnel.update(elapsed);
    env.update(elapsed, lightning.value);
    lightning.update(elapsed, dt, funnel.group.position.x, funnel.group.position.z);
    if (model.rain && !model.radar) rain.update(dt, camera);
    bloom.strength = damp(bloom.strength, 0.45 + lightning.value * 0.9, 6, dt);

    // camera work: gentle storm shake near the funnel
    if (!reduced) {
      shake.amp = damp(shake.amp, 0.012 + lightning.value * 0.02, 4, dt);
      camera.position.x += (Math.random() - 0.5) * shake.amp;
      camera.position.y += (Math.random() - 0.5) * shake.amp * 0.6;
    }
    controls.update();
    composer.render();
  };
  raf = requestAnimationFrame(loop);

  return {
    dispose() {
      cancelAnimationFrame(raf);
      observer.disconnect();
      controls.dispose();
      env.dispose();
      shellTex.dispose();
      shellMat.dispose();
      shellGroup.children.forEach((c) => (c as THREE.Mesh).geometry.dispose());
      swirl.dispose();
      funnel.dispose();
      field.dispose();
      rain.dispose();
      lightning.dispose();
      overlay.dispose();
      perlin.dispose();
      composer.dispose();
      renderer.dispose();
      if (renderer.domElement.parentElement === host) host.removeChild(renderer.domElement);
    },
  };
}
