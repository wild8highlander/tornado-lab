/**
 * The storm layer -- the outer visual skin of the console.
 *
 * Decoration only, in the same spirit as scene/art.ts: a cumulonimbus
 * ceiling over the working surface, a lightning bolt that reaches the
 * prairie, wind-blown rain, a lit horizon and a screen-wide flash. Nothing
 * here reads or writes the solver -- the layer is paint over the console.
 *
 * The ceiling is painted once per resize on an offscreen canvas: a fractal
 * noise field shaped into an anvil, a trunk and a shelf base, then lit
 * from the upper left so the billows read as volume. It drifts slowly and
 * the rest of the frame only moves the rain and paints an active strike,
 * so the layer stays cheap enough to sit above the whole application.
 */

export interface StormPreset {
  /** the cumulonimbus ceiling over the working surface */
  ceiling: boolean;
  /** lightning bolts down to the prairie */
  bolts: boolean;
  /** rain density, 0..1 */
  rain: number;
  /** the prairie strip and the lit horizon */
  horizon: boolean;
}

/**
 * One preset per console mode. The data modes carry the full storm; the 3-D
 * cinema keeps its own sky and lightning, so it only gets the rain.
 */
export const STORM_PRESETS: Record<string, StormPreset> = {
  field: { ceiling: true, bolts: true, rain: 0.5, horizon: true },
  cinema: { ceiling: false, bolts: false, rain: 0.85, horizon: false },
  chase: { ceiling: false, bolts: false, rain: 0.8, horizon: false },
  corkscrew: { ceiling: true, bolts: true, rain: 0.35, horizon: true },
  certificate: { ceiling: true, bolts: true, rain: 0.35, horizon: true },
};

/** the working surface the scenery is drawn into, in CSS pixels */
export interface StormWindow {
  left: number;
  top: number;
  width: number;
  height: number;
}

export interface StormHandle {
  /** switch the layer between presets */
  setPreset(preset: StormPreset): void;
  /** move the scenery into the working surface */
  setWindow(win: StormWindow): void;
  dispose(): void;
}

type Drop = { x: number; y: number; len: number; sp: number };
type Strike = { pts: number[]; forks: number[][]; t: number; x: number; y: number; ground: number };

/** the flicker envelope of a strike: instant break, re-strikes, then out */
const FLASH_KEYS: [number, number][] = [
  [0, 1],
  [0.05, 0.26],
  [0.1, 0.95],
  [0.17, 0.28],
  [0.24, 0.7],
  [0.32, 0.2],
  [0.42, 0],
];

function flashAt(t: number): number {
  if (t <= 0 || t >= FLASH_KEYS[FLASH_KEYS.length - 1][0]) return 0;
  for (let i = 1; i < FLASH_KEYS.length; i += 1) {
    const [t1, v1] = FLASH_KEYS[i];
    if (t <= t1) {
      const [t0, v0] = FLASH_KEYS[i - 1];
      return v0 + (v1 - v0) * ((t - t0) / (t1 - t0 || 1));
    }
  }
  return 0;
}

/* ------------------------------------------------------------------ */
/* noise                                                              */
/* ------------------------------------------------------------------ */

function hash2(ix: number, iy: number, seed: number): number {
  let n = Math.imul(ix, 374761393) ^ Math.imul(iy, 668265263) ^ Math.imul(seed, 1442695041);
  n = Math.imul(n ^ (n >>> 13), 1274126177);
  return ((n ^ (n >>> 16)) >>> 0) / 4294967295;
}

/** value noise with a smooth kernel */
function vnoise(x: number, y: number, seed: number): number {
  const ix = Math.floor(x);
  const iy = Math.floor(y);
  const fx = x - ix;
  const fy = y - iy;
  const sx = fx * fx * (3 - 2 * fx);
  const sy = fy * fy * (3 - 2 * fy);
  const a = hash2(ix, iy, seed);
  const b = hash2(ix + 1, iy, seed);
  const c = hash2(ix, iy + 1, seed);
  const d = hash2(ix + 1, iy + 1, seed);
  return a + (b - a) * sx + (c - a) * sy + (a - b - c + d) * sx * sy;
}

/** fractal noise, normalised to 0..1 */
function fbm(x: number, y: number, seed: number, octaves = 4): number {
  let sum = 0;
  let amp = 0.5;
  let norm = 0;
  let f = 1;
  for (let i = 0; i < octaves; i += 1) {
    sum += amp * vnoise(x * f, y * f, seed + i * 131);
    norm += amp;
    amp *= 0.5;
    f *= 2;
  }
  return sum / norm;
}

/** the signed distance from a point to a thick segment: 1 inside, 0 outside */
function capsule(
  px: number,
  py: number,
  ax: number,
  ay: number,
  bx: number,
  by: number,
  ra: number,
  rb = ra,
): number {
  const dx = bx - ax;
  const dy = by - ay;
  const len = dx * dx + dy * dy || 1;
  const t = Math.max(0, Math.min(1, ((px - ax) * dx + (py - ay) * dy) / len));
  const d = Math.hypot(px - (ax + dx * t), py - (ay + dy * t));
  return 1 - d / (ra + (rb - ra) * t);
}

function smoothstep(a: number, b: number, x: number): number {
  const t = Math.max(0, Math.min(1, (x - a) / (b - a || 1)));
  return t * t * (3 - 2 * t);
}

/* ------------------------------------------------------------------ */
/* the ceiling                                                        */
/* ------------------------------------------------------------------ */

interface Shape {
  ax: number;
  ay: number;
  bx: number;
  by: number;
  r: number;
  r2?: number;
}

/**
 * The cumulonimbus: a fractal noise field shaped into an anvil, a trunk
 * and a shelf base, then lit from the upper left so the billows read as
 * volume. The silhouette carries the anvil over the right of the frame
 * and leaves the blue opening on the left, as in the reference storm.
 */
function bakeCeiling(winW: number, winH: number, rnd: () => number): HTMLCanvasElement {
  const band = Math.round(winH * 0.52);
  const bakeW = Math.round(winW * 1.4);
  const dx = bakeW - winW;
  const c = document.createElement("canvas");
  c.width = bakeW;
  c.height = band;
  const g = c.getContext("2d")!;

  // the sky behind the cloud
  const sky = g.createLinearGradient(0, 0, 0, band);
  sky.addColorStop(0, "rgba(11,22,34,0.12)");
  sky.addColorStop(0.45, "rgba(18,36,54,0.18)");
  sky.addColorStop(0.8, "rgba(40,54,68,0.14)");
  sky.addColorStop(1, "rgba(70,64,58,0)");
  g.fillStyle = sky;
  g.fillRect(0, 0, bakeW, band);

  // the sunlit opening the anvil leaves on the left
  const hole = g.createRadialGradient(dx + winW * 0.26, band * 0.46, 0, dx + winW * 0.26, band * 0.46, band * 0.62);
  hole.addColorStop(0, "rgba(255,192,120,0.3)");
  hole.addColorStop(0.5, "rgba(255,164,96,0.12)");
  hole.addColorStop(1, "rgba(255,150,90,0)");
  g.fillStyle = hole;
  g.fillRect(0, 0, bakeW, band);

  // the silhouette of the storm: a union of discs along three paths, so the
  // mass towers up, spreads right and keeps a ragged base
  const shapes: Shape[] = [];
  const disc = (x: number, y: number, r: number) => shapes.push({ ax: x, ay: y, bx: x, by: y, r });
  // the anvil: a wide slab spreading out of the right of the frame
  for (let i = 0; i <= 12; i += 1) {
    const t = i / 12;
    disc(
      dx + winW * (0.36 + 1.0 * t),
      band * (0.3 - 0.19 * Math.sin(t * 1.65)),
      band * (0.21 - 0.1 * t + 0.045 * Math.sin(t * 3.1)),
    );
  }
  // the tower: the mass keeps rising past the top of the band
  for (let i = 0; i <= 5; i += 1) {
    const t = i / 5;
    disc(dx + winW * (0.58 + 0.05 * t), band * (0.16 - 0.2 * t), band * (0.16 - 0.02 * t));
  }
  // the shoulder where the anvil meets the trunk
  for (let i = 0; i <= 4; i += 1) {
    const t = i / 4;
    disc(dx + winW * (0.37 + 0.2 * t), band * (0.42 - 0.08 * t), band * (0.15 - 0.02 * t));
  }
  // the trunk the funnel hangs from
  for (let i = 0; i <= 8; i += 1) {
    const t = i / 8;
    disc(dx + winW * (0.69 + 0.04 * t), band * (0.5 + 0.46 * t), band * (0.105 - 0.05 * t));
  }
  // the shelf base along the bottom of the ceiling
  for (let i = 0; i <= 14; i += 1) {
    const t = i / 14;
    disc(dx + winW * (0.24 + 0.96 * t), band * (0.95 + 0.04 * t), band * (0.055 + 0.015 * rnd()));
  }

  // the density field: shaped noise, lit by its own gradient
  const fw = 440;
  const fh = Math.max(80, Math.round((fw * band) / bakeW));
  const px = bakeW / fw;
  const py = band / fh;
  const dens = new Float32Array(fw * fh);
  const alpha = new Float32Array(fw * fh);
  for (let j = 0; j < fh; j += 1) {
    for (let i = 0; i < fw; i += 1) {
      const x = (i + 0.5) * px;
      const y = (j + 0.5) * py;
      let s = 0;
      for (const sh of shapes) s = Math.max(s, capsule(x, y, sh.ax, sh.ay, sh.bx, sh.by, sh.r, sh.r2 ?? sh.r));
      const nx = (x / band) * 2.5;
      const ny = (y / band) * 2.5;
      const warp = fbm(nx * 0.85, ny * 0.85, 101, 3) - 0.5;
      const warp2 = fbm(nx * 0.85 + 3.3, ny * 0.85 + 1.7, 202, 3) - 0.5;
      const wx = nx + 1.2 * warp;
      const wy = ny + 1.2 * warp2;
      const n1 = fbm(wx * 1.45, wy * 1.45, 17, 4);
      const n2 = fbm(wx * 0.5, wy * 0.5, 41, 3);
      const k = j * fw + i;
      dens[k] = smoothstep(0, 0.22, s) * (0.35 + 0.9 * n1);
      // the left edge melts into the open sky, so the console stays readable
      const left = smoothstep(0.08, 0.36, (x - dx) / winW);
      alpha[k] = smoothstep(0, 0.2, s + (n2 - 0.5) * 0.42) * left;
    }
  }

  // shade the field: a normal from the gradient, a light from the upper left
  const img = g.createImageData(fw, fh);
  const lx = -0.52;
  const ly = -0.68;
  const lz = 0.52;
  const at = (i: number, j: number) => dens[Math.min(fh - 1, Math.max(0, j)) * fw + Math.min(fw - 1, Math.max(0, i))];
  for (let j = 0; j < fh; j += 1) {
    for (let i = 0; i < fw; i += 1) {
      const k = j * fw + i;
      const gx = (at(i + 1, j) - at(i - 1, j)) * 2.6;
      const gy = (at(i, j + 1) - at(i, j - 1)) * 2.6;
      const len = Math.hypot(gx, gy, 1);
      const shade = Math.max(0, (-gx * lx - gy * ly + lz) / len);
      const v = j / fh;
      const lit = Math.pow(shade, 1.2) * (0.16 + 0.84 * Math.pow(1 - v, 1.5));
      // the crown is lit warm, the base stays cold
      const warm = Math.pow(1 - v, 1.4);
      const r = 26 + (252 - 26) * lit;
      const gr = 36 + (196 + 44 * warm - 36) * lit;
      const b = 54 + (176 + 58 * warm - 54) * lit;
      const o = k * 4;
      img.data[o] = Math.min(255, r);
      img.data[o + 1] = Math.min(255, gr);
      img.data[o + 2] = Math.min(255, b);
      img.data[o + 3] = Math.round(Math.min(1, alpha[k]) * 232);
    }
  }
  const field = document.createElement("canvas");
  field.width = fw;
  field.height = fh;
  field.getContext("2d")!.putImageData(img, 0, 0);
  g.imageSmoothingEnabled = true;
  g.imageSmoothingQuality = "high";
  g.drawImage(field, 0, 0, bakeW, band);

  // thin cirrus in the open sky on the left
  for (let i = 0; i < 12; i += 1) {
    const x = dx + winW * (0.02 + rnd() * 0.3);
    const y = band * (0.08 + rnd() * 0.55);
    const r = band * (0.04 + rnd() * 0.08);
    const gr = g.createRadialGradient(x, y, 0, x, y, r);
    gr.addColorStop(0, `rgba(224,232,242,${0.04 + rnd() * 0.05})`);
    gr.addColorStop(1, "rgba(224,232,242,0)");
    g.fillStyle = gr;
    g.beginPath();
    g.arc(x, y, r, 0, 6.28318);
    g.fill();
  }

  // the ceiling dissolves into the console
  g.globalCompositeOperation = "destination-out";
  const fade = g.createLinearGradient(0, band * 0.24, 0, band * 0.99);
  fade.addColorStop(0, "rgba(0,0,0,0)");
  fade.addColorStop(0.62, "rgba(0,0,0,0.6)");
  fade.addColorStop(1, "rgba(0,0,0,1)");
  g.fillStyle = fade;
  g.fillRect(0, 0, bakeW, band);
  g.globalCompositeOperation = "source-over";
  return c;
}

/** the optional photo plate: a wide storm sky dropped into public/storm/ */
function loadPlate(onReady: (img: HTMLImageElement | null) => void) {
  const img = new Image();
  img.onload = () => onReady(img);
  img.onerror = () => onReady(null);
  img.src = "./storm/plate.jpg";
}

export function createStorm(canvas: HTMLCanvasElement): StormHandle {
  const ctx = canvas.getContext("2d")!;
  const rnd = Math.random;
  let w = 1;
  let h = 1;
  let dpr = 1;
  let ceiling: HTMLCanvasElement | null = null;
  let plate: HTMLImageElement | null = null;
  let preset: StormPreset = STORM_PRESETS.field;
  let win: StormWindow = { left: 0, top: 0, width: 1, height: 1 };
  let drops: Drop[] = [];
  let strike: Strike | null = null;
  let next = 1.1 + rnd() * 1.5;
  let raf = 0;
  let last = performance.now();
  let elapsed = 0;
  const motion = window.matchMedia("(prefers-reduced-motion: reduce)");

  const bandPx = () => Math.round(win.height * dpr * 0.52);
  const prairiePx = () => Math.round(win.height * dpr * 0.03);
  const horizonY = () => win.top * dpr + win.height * dpr - prairiePx();

  const bake = () => {
    if (!preset.ceiling) {
      ceiling = null;
      return;
    }
    const winW = Math.max(1, Math.round(win.width * dpr));
    const winH = Math.max(1, Math.round(win.height * dpr));
    if (plate && plate.width > 0) {
      // the photo: the sky part of the frame, dissolved at the bottom
      const band = bandPx();
      const bakeW = Math.round(winW * 1.4);
      const c = document.createElement("canvas");
      c.width = bakeW;
      c.height = band;
      const g = c.getContext("2d")!;
      const scale = Math.max(bakeW / plate.width, band / (plate.height * 0.72));
      const dw = plate.width * scale;
      const dh = plate.height * scale;
      g.drawImage(plate, (bakeW - dw) / 2, (band - dh) * 0.34, dw, dh);
      g.globalCompositeOperation = "destination-out";
      const fade = g.createLinearGradient(0, band * 0.2, 0, band);
      fade.addColorStop(0, "rgba(0,0,0,0)");
      fade.addColorStop(0.68, "rgba(0,0,0,0.62)");
      fade.addColorStop(1, "rgba(0,0,0,1)");
      g.fillStyle = fade;
      g.fillRect(0, 0, bakeW, band);
      g.globalCompositeOperation = "source-over";
      ceiling = c;
    } else {
      ceiling = bakeCeiling(winW, winH, rnd);
    }
  };

  const seedRain = () => {
    const count = Math.round(preset.rain * 240);
    drops = Array.from({ length: count }, () => ({
      x: rnd() * w,
      y: rnd() * h,
      len: (12 + rnd() * 24) * dpr,
      sp: (520 + rnd() * 520) * dpr,
    }));
  };

  const resize = () => {
    dpr = Math.min(window.devicePixelRatio || 1, 1.5);
    w = Math.max(1, Math.round((canvas.clientWidth || window.innerWidth) * dpr));
    h = Math.max(1, Math.round((canvas.clientHeight || window.innerHeight) * dpr));
    canvas.width = w;
    canvas.height = h;
    bake();
    seedRain();
  };

  /** a jagged channel from the cloud base down to the prairie */
  const channel = (x0: number, y0: number, x1: number, y1: number, spread: number) => {
    const pts: number[] = [];
    const steps = 24;
    let cx = x0;
    for (let i = 0; i <= steps; i += 1) {
      const t = i / steps;
      cx += (rnd() - 0.5) * spread;
      const line = x0 + (x1 - x0) * t;
      cx += (line - cx) * 0.22;
      pts.push(cx, y0 + (y1 - y0) * t);
    }
    return pts;
  };

  const strikeNow = () => {
    const base = win.top * dpr + bandPx() * 0.86;
    const x0 = (win.left + win.width * (0.4 + rnd() * 0.46)) * dpr;
    const ground = horizonY();
    const pts = channel(x0, base, x0 + (rnd() - 0.5) * win.width * dpr * 0.12, ground, win.width * dpr * 0.035);
    const forks: number[][] = [];
    const at = Math.floor(6 + rnd() * 12);
    const fx = pts[at * 2];
    const fy = pts[at * 2 + 1];
    forks.push(channel(fx, fy, fx + (rnd() - 0.5) * win.width * dpr * 0.22, fy + (ground - fy) * (0.2 + rnd() * 0.35), win.width * dpr * 0.022));
    strike = { pts, forks, t: 0, x: x0, y: base, ground };
  };

  const drawBolt = (s: Strike, power: number) => {
    const stroke = (pts: number[], width: number, style: string) => {
      ctx.beginPath();
      ctx.moveTo(pts[0], pts[1]);
      for (let i = 2; i < pts.length; i += 2) ctx.lineTo(pts[i], pts[i + 1]);
      ctx.lineWidth = width;
      ctx.strokeStyle = style;
      ctx.stroke();
    };
    ctx.save();
    ctx.globalCompositeOperation = "lighter";
    ctx.lineCap = "round";
    ctx.lineJoin = "round";
    stroke(s.pts, 9 * dpr, `rgba(120,150,255,${0.13 * power})`);
    stroke(s.pts, 3.4 * dpr, `rgba(178,206,255,${0.44 * power})`);
    stroke(s.pts, 1.1 * dpr, `rgba(255,255,255,${0.95 * power})`);
    for (const f of s.forks) {
      stroke(f, 5 * dpr, `rgba(140,170,255,${0.1 * power})`);
      stroke(f, 1.8 * dpr, `rgba(214,232,255,${0.5 * power})`);
    }
    // the ground strike
    const gr = ctx.createRadialGradient(s.x, s.ground, 0, s.x, s.ground, 90 * dpr);
    gr.addColorStop(0, `rgba(255,246,220,${0.32 * power})`);
    gr.addColorStop(0.4, `rgba(190,214,255,${0.13 * power})`);
    gr.addColorStop(1, "rgba(160,190,255,0)");
    ctx.fillStyle = gr;
    ctx.fillRect(s.x - 90 * dpr, s.ground - 90 * dpr, 180 * dpr, 180 * dpr);
    ctx.restore();
  };

  const drawHorizon = () => {
    if (!preset.horizon) return;
    const y = horizonY();
    const p = prairiePx();
    const x0 = win.left * dpr;
    const x1 = (win.left + win.width) * dpr;
    // the lit band of sky under the storm
    const glow = ctx.createLinearGradient(0, y - p * 3.2, 0, y);
    glow.addColorStop(0, "rgba(255,176,110,0)");
    glow.addColorStop(1, "rgba(255,180,116,0.13)");
    ctx.fillStyle = glow;
    ctx.fillRect(x0, y - p * 3.2, x1 - x0, p * 3.2);
    // the prairie
    const ground = ctx.createLinearGradient(0, y, 0, y + p);
    ground.addColorStop(0, "rgba(34,36,26,0.7)");
    ground.addColorStop(1, "rgba(10,12,9,0.9)");
    ctx.fillStyle = ground;
    ctx.fillRect(x0, y, x1 - x0, p);
    // a few trees on the skyline
    ctx.fillStyle = "rgba(8,10,8,0.85)";
    for (let i = 0; i < 11; i += 1) {
      const x = x0 + (x1 - x0) * (0.03 + rnd() * 0.94);
      const hgt = p * (0.4 + rnd() * 0.55);
      ctx.beginPath();
      ctx.ellipse(x, y - hgt * 0.12, hgt * 0.2, hgt * 0.6, 0, 0, 6.28318);
      ctx.fill();
    }
  };

  const drawRain = (dt: number) => {
    if (!preset.rain) return;
    ctx.beginPath();
    for (const d of drops) {
      d.y += d.sp * dt;
      d.x -= d.sp * dt * 0.26;
      if (d.y > h) {
        d.y = -d.len;
        d.x = rnd() * (w + 120 * dpr) - 60 * dpr;
      }
      ctx.moveTo(d.x, d.y);
      ctx.lineTo(d.x + d.len * 0.26, d.y + d.len);
    }
    ctx.strokeStyle = "rgba(178,196,220,0.14)";
    ctx.lineWidth = Math.max(1, dpr * 0.8);
    ctx.stroke();
  };

  const frame = (now: number) => {
    raf = requestAnimationFrame(frame);
    const dt = Math.min(0.05, Math.max(0, (now - last) / 1000));
    last = now;
    elapsed += dt;
    ctx.clearRect(0, 0, w, h);

    const wx = win.left * dpr;
    const wy = win.top * dpr;
    const ww = win.width * dpr;
    const wh = win.height * dpr;

    ctx.save();
    ctx.beginPath();
    ctx.rect(wx, wy, ww, wh);
    ctx.clip();

    if (ceiling) {
      const drift = motion.matches ? 0 : Math.sin(elapsed * 0.045) * ww * 0.05;
      ctx.drawImage(ceiling, wx - ww * 0.4 + drift, wy);
    }

    let power = 0;
    if (preset.bolts && !motion.matches) {
      if (!strike && elapsed > next) {
        strikeNow();
        next = elapsed + 5 + rnd() * 11;
      }
      if (strike) {
        strike.t += dt;
        power = flashAt(strike.t);
        if (strike.t > 0.45) strike = null;
      }
    }
    if (power > 0 && strike) drawBolt(strike, power);

    drawHorizon();
    ctx.restore();

    drawRain(dt);

    if (power > 0) {
      const flash = ctx.createLinearGradient(0, 0, 0, h);
      flash.addColorStop(0, `rgba(196,216,255,${0.18 * power})`);
      flash.addColorStop(0.55, `rgba(150,178,235,${0.09 * power})`);
      flash.addColorStop(1, "rgba(120,150,220,0)");
      ctx.save();
      ctx.globalCompositeOperation = "lighter";
      ctx.fillStyle = flash;
      ctx.fillRect(0, 0, w, h);
      ctx.restore();
    }
  };

  const observer = new ResizeObserver(resize);
  observer.observe(canvas);
  loadPlate((img) => {
    plate = img;
    bake();
  });
  resize();
  raf = requestAnimationFrame(frame);

  return {
    setPreset(next_) {
      const changed = next_.ceiling !== preset.ceiling || next_.rain !== preset.rain;
      preset = next_;
      if (changed) {
        bake();
        seedRain();
      }
    },
    setWindow(next_) {
      const changed = Math.abs(next_.width - win.width) > 2 || Math.abs(next_.height - win.height) > 2;
      win = next_;
      if (changed) bake();
    },
    dispose() {
      cancelAnimationFrame(raf);
      observer.disconnect();
      drops = [];
      ceiling = null;
    },
  };
}
