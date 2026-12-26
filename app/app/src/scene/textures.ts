/**
 * Procedural canvas textures — no external assets beyond the bundled perlin
 * tile (public/perlin-rgb-256.png, from the MIT-licensed three.js example
 * repository, examples/textures/noises/perlin).
 *
 * Cinematic assets baked in headless Blender via Baku (public/baku/*): an
 * equirectangular storm-sky panorama, rendered cloud/dust puff sprites, a
 * photographic funnel shell and a rain streak. Every loader here falls back
 * to the procedural canvas texture when an asset is missing, so the scene
 * degrades gracefully.
 */
import * as THREE from "three";

export function loadPerlinTexture(): THREE.Texture {
  const tex = new THREE.TextureLoader().load("./perlin-rgb-256.png");
  tex.wrapS = THREE.RepeatWrapping;
  tex.wrapT = THREE.RepeatWrapping;
  tex.colorSpace = THREE.NoColorSpace;
  return tex;
}

/** Load a Baku-baked sprite; on error swap in the procedural fallback. */
export function loadBakuSprite(url: string, fallback: THREE.Texture): THREE.Texture {
  const loader = new THREE.TextureLoader();
  let tex: THREE.Texture;
  try {
    tex = loader.load(url, undefined, undefined, () => {
      // asset missing (e.g. bare dev checkout): use the procedural sprite
      if (fallback.image) {
        tex.image = fallback.image;
        tex.needsUpdate = true;
      }
    });
  } catch {
    return fallback;
  }
  tex.colorSpace = THREE.SRGBColorSpace;
  return tex;
}

/** The Baku equirectangular storm panorama (scene.background / environment). */
export function loadBakuPanorama(onLoaded?: (tex: THREE.Texture) => void): THREE.Texture | null {
  const loader = new THREE.TextureLoader();
  let tex: THREE.Texture | null = null;
  try {
    tex = loader.load(
      "./baku/sky_panorama.jpg",
      (t) => {
        t.mapping = THREE.EquirectangularReflectionMapping;
        t.colorSpace = THREE.SRGBColorSpace;
        if (onLoaded) onLoaded(t);
      },
      undefined,
      () => { /* keep the procedural sky */ },
    );
  } catch {
    return null;
  }
  return tex;
}

/** Soft radial sprite for dust points and cloud billboards. */
export function makeSoftSprite(size = 128, inner = 0.0, falloff = 1.6): THREE.Texture {
  const canvas = document.createElement("canvas");
  canvas.width = canvas.height = size;
  const ctx = canvas.getContext("2d")!;
  const img = ctx.createImageData(size, size);
  const half = size / 2;
  for (let y = 0; y < size; y += 1) {
    for (let x = 0; x < size; x += 1) {
      const dx = (x - half) / half;
      const dy = (y - half) / half;
      const d = Math.sqrt(dx * dx + dy * dy);
      let a = Math.max(0, 1 - d);
      a = Math.pow(a, falloff);
      if (d < inner) a = 0;
      const i = (y * size + x) * 4;
      img.data[i] = 255;
      img.data[i + 1] = 255;
      img.data[i + 2] = 255;
      img.data[i + 3] = Math.round(a * 255);
    }
  }
  ctx.putImageData(img, 0, 0);
  const tex = new THREE.CanvasTexture(canvas);
  tex.colorSpace = THREE.NoColorSpace;
  return tex;
}

/** Elongated rain streak sprite. */
export function makeStreakSprite(size = 64): THREE.Texture {
  const canvas = document.createElement("canvas");
  canvas.width = canvas.height = size;
  const ctx = canvas.getContext("2d")!;
  const grad = ctx.createLinearGradient(0, 0, 0, size);
  grad.addColorStop(0.0, "rgba(255,255,255,0)");
  grad.addColorStop(0.5, "rgba(255,255,255,0.9)");
  grad.addColorStop(1.0, "rgba(255,255,255,0)");
  ctx.strokeStyle = grad;
  ctx.lineWidth = size * 0.08;
  ctx.beginPath();
  ctx.moveTo(size / 2, 0);
  ctx.lineTo(size / 2, size);
  ctx.stroke();
  const tex = new THREE.CanvasTexture(canvas);
  tex.colorSpace = THREE.NoColorSpace;
  return tex;
}

/** Tiling fbm dirt/grass ground texture baked on canvas. */
export function makeGroundTexture(size = 512): THREE.Texture {
  const canvas = document.createElement("canvas");
  canvas.width = canvas.height = size;
  const ctx = canvas.getContext("2d")!;
  ctx.fillStyle = "#20231f";
  ctx.fillRect(0, 0, size, size);
  // value-noise patches
  let seed = 9;
  const rnd = () => {
    seed = (seed * 16807) % 2147483647;
    return seed / 2147483647;
  };
  for (let i = 0; i < 2600; i += 1) {
    const x = rnd() * size;
    const y = rnd() * size;
    const r = 2 + rnd() * 26;
    const g = rnd();
    const shade = 18 + g * 34;
    ctx.fillStyle = `rgba(${shade + 6},${shade + 10},${shade + 2},${0.12 + rnd() * 0.15})`;
    ctx.beginPath();
    ctx.ellipse(x, y, r, r * (0.4 + rnd() * 0.6), rnd() * Math.PI, 0, Math.PI * 2);
    ctx.fill();
  }
  const tex = new THREE.CanvasTexture(canvas);
  tex.wrapS = THREE.RepeatWrapping;
  tex.wrapT = THREE.RepeatWrapping;
  tex.colorSpace = THREE.SRGBColorSpace;
  tex.repeat.set(180, 180);
  tex.anisotropy = 8;
  return tex;
}

/** Soft puddle mask for the wet ground: white where water stands. */
export function makePuddleTexture(size = 512): THREE.Texture {
  const canvas = document.createElement("canvas");
  canvas.width = canvas.height = size;
  const ctx = canvas.getContext("2d")!;
  ctx.fillStyle = "#000";
  ctx.fillRect(0, 0, size, size);
  let seed = 17;
  const rnd = () => {
    seed = (seed * 16807) % 2147483647;
    return seed / 2147483647;
  };
  for (let i = 0; i < 320; i += 1) {
    const x = rnd() * size;
    const y = rnd() * size;
    const r = 6 + rnd() * 64;
    const grad = ctx.createRadialGradient(x, y, 0, x, y, r);
    grad.addColorStop(0, "rgba(255,255,255,0.95)");
    grad.addColorStop(0.6, "rgba(255,255,255,0.45)");
    grad.addColorStop(1, "rgba(255,255,255,0)");
    ctx.fillStyle = grad;
    ctx.beginPath();
    ctx.ellipse(x, y, r, r * (0.35 + rnd() * 0.55), rnd() * Math.PI, 0, 6.28318);
    ctx.fill();
  }
  const out = new THREE.CanvasTexture(canvas);
  out.wrapS = out.wrapT = THREE.RepeatWrapping;
  out.repeat.set(46, 46);
  out.colorSpace = THREE.NoColorSpace;
  return out;
}
