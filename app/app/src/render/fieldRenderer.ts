/**
 * WebGL2 renderer for the zoomable field, with a cinematic post pipeline.
 *
 * The field is a periodic texture of the simulation grid; the camera is a
 * pan/zoom transform in metres. The colour map, the iso-contours and the
 * adaptive metric grid are drawn analytically in the fragment shader, so the
 * image stays crisp at any magnification -- from the whole domain down to a
 * single cell of the grid.
 *
 * The chain is: field -> HDR target -> bright pass -> separable blur ->
 * composite (bloom, ACES tonemap, colour grade, lens aberration, grain,
 * letterbox). The camera has inertia, so panning and zooming feel like a
 * physical rig rather than a slider.
 */
import type { FieldSnapshot } from "../physics/field2d";
import { BLUR_FRAG, BRIGHT_FRAG, COMPOSITE_FRAG, FRAG, STREAK_FRAG, VERT } from "./shaders";

export type FieldChannel = "omega" | "speed" | "deficit" | "u" | "v";

export const CHANNEL_LABEL: Record<FieldChannel, string> = {
  omega: "Vorticity",
  speed: "Speed",
  deficit: "Deficit",
  u: "U wind",
  v: "V wind",
};

export const CHANNEL_UNIT: Record<FieldChannel, string> = {
  omega: "1/s",
  speed: "m/s",
  deficit: "Pa",
  u: "m/s",
  v: "m/s",
};

export interface ViewState {
  /** domain centre, metres */
  cx: number;
  cy: number;
  /** metres per pixel */
  mpp: number;
}

/** The look of the picture. */
export interface Look {
  bloom: number;
  /** the anamorphic flare of the cinema lens */
  streak: number;
  exposure: number;
  letterbox: number;
  grain: number;
  chroma: number;
  vignette: number;
  /** motion of the flow streaks */
  flow: number;
}

export const CINEMATIC_LOOK: Look = {
  bloom: 0.38,
  streak: 0.26,
  exposure: 1.05,
  letterbox: 1,
  grain: 0.035,
  chroma: 0.0035,
  vignette: 0.55,
  flow: 0.4,
};

export const CLEAN_LOOK: Look = {
  bloom: 0.16,
  streak: 0.05,
  exposure: 1.0,
  letterbox: 0,
  grain: 0.012,
  chroma: 0.0015,
  vignette: 0.32,
  flow: 0.4,
};

interface Target {
  fbo: WebGLFramebuffer;
  tex: WebGLTexture;
  w: number;
  h: number;
}

function compile(gl: WebGL2RenderingContext, type: number, src: string): WebGLShader {
  const sh = gl.createShader(type);
  if (!sh) throw new Error("shader allocation failed");
  gl.shaderSource(sh, src);
  gl.compileShader(sh);
  if (!gl.getShaderParameter(sh, gl.COMPILE_STATUS)) {
    const log = gl.getShaderInfoLog(sh) ?? "unknown";
    gl.deleteShader(sh);
    throw new Error("shader compile failed: " + log);
  }
  return sh;
}

function link(gl: WebGL2RenderingContext, vsSrc: string, fsSrc: string): WebGLProgram {
  const vs = compile(gl, gl.VERTEX_SHADER, vsSrc);
  const fs = compile(gl, gl.FRAGMENT_SHADER, fsSrc);
  const program = gl.createProgram();
  if (!program) throw new Error("program allocation failed");
  gl.attachShader(program, vs);
  gl.attachShader(program, fs);
  gl.linkProgram(program);
  gl.deleteShader(vs);
  gl.deleteShader(fs);
  if (!gl.getProgramParameter(program, gl.LINK_STATUS)) {
    throw new Error("program link failed: " + gl.getProgramInfoLog(program));
  }
  return program;
}

export class FieldRenderer {
  readonly canvas: HTMLCanvasElement;
  private gl: WebGL2RenderingContext;
  private fieldProgram: WebGLProgram;
  private brightProgram: WebGLProgram;
  private blurProgram: WebGLProgram;
  private streakProgram: WebGLProgram;
  private compositeProgram: WebGLProgram;
  private fieldTex: WebGLTexture;
  private scene!: Target;
  private bloomA!: Target;
  private bloomB!: Target;
  private streakA!: Target;
  private streakB!: Target;
  private hdr: boolean;
  private view: ViewState = { cx: 0, cy: 0, mpp: 4 };
  private viewTarget: ViewState = { cx: 0, cy: 0, mpp: 4 };
  private range: [number, number] = [-1, 1];
  private texSize = 1;
  private domain = 1000;
  private colormap = 4;
  private contours = 1;
  private gridSpacing = 100;
  private flowScale = 60;
  private signed = 0;
  private gamma = 1;
  private data = new Float32Array(4);
  private raf = 0;
  private start = performance.now();
  private look: Look = { ...CINEMATIC_LOOK };
  private inertia = 0.22;
  /** the smoothed frame time and the quality tier it selects */
  private frameMs = 16;
  private lastFrame = 0;
  private quality = 1;

  constructor(canvas: HTMLCanvasElement) {
    this.canvas = canvas;
    const gl = canvas.getContext("webgl2", {
      antialias: false,
      preserveDrawingBuffer: false,
      powerPreference: "high-performance",
    });
    if (!gl) throw new Error("WebGL2 is not available in this browser");
    this.gl = gl;
    this.hdr = !!gl.getExtension("EXT_color_buffer_float");
    this.fieldProgram = link(gl, VERT, FRAG);
    this.brightProgram = link(gl, VERT, BRIGHT_FRAG);
    this.blurProgram = link(gl, VERT, BLUR_FRAG);
    this.streakProgram = link(gl, VERT, STREAK_FRAG);
    this.compositeProgram = link(gl, VERT, COMPOSITE_FRAG);

    const tex = gl.createTexture();
    if (!tex) throw new Error("texture allocation failed");
    this.fieldTex = tex;
    gl.bindTexture(gl.TEXTURE_2D, tex);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.NEAREST);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.REPEAT);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.REPEAT);
    gl.activeTexture(gl.TEXTURE0);
  }

  /** Upload a simulation snapshot and select the channel to display. */
  setData(snapshot: FieldSnapshot, channel: FieldChannel): void {
    const n = snapshot.n;
    const gl = this.gl;
    const src =
      channel === "omega" ? snapshot.omega
      : channel === "speed" ? snapshot.speed
      : channel === "deficit" ? snapshot.deficit
      : channel === "u" ? snapshot.u
      : snapshot.v;
    let lo = Infinity;
    let hi = -Infinity;
    for (let i = 0; i < src.length; i++) {
      const val = src[i];
      if (val < lo) lo = val;
      if (val > hi) hi = val;
    }
    if (!Number.isFinite(lo) || !Number.isFinite(hi)) {
      lo = 0;
      hi = 1;
    }
    if (hi - lo < 1e-9) {
      lo -= 0.5;
      hi += 0.5;
    }
    const signed = channel === "omega" || channel === "u" || channel === "v";
    if (signed) {
      const m = Math.max(Math.abs(lo), Math.abs(hi));
      lo = -m;
      hi = m;
    }
    this.range = [lo, hi];
    this.domain = snapshot.domainM;
    this.signed = signed ? 1 : 0;
    // signed fields are spiky: a gamma lift keeps the weak structures readable
    this.gamma = signed ? 0.8 : 1;
    this.flowScale = Math.max(1, snapshot.metrics.speedMax);

    if (this.data.length !== n * n * 4) this.data = new Float32Array(n * n * 4);
    const data = this.data;
    const u = snapshot.u;
    const v = snapshot.v;
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) {
        // transpose: GL row = y, GL column = x
        const dst = (j * n + i) * 4;
        const s = i * n + j;
        data[dst] = src[s];
        data[dst + 1] = u[s];
        data[dst + 2] = v[s];
        data[dst + 3] = 1;
      }
    }
    gl.activeTexture(gl.TEXTURE0);
    gl.bindTexture(gl.TEXTURE_2D, this.fieldTex);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA32F, n, n, 0, gl.RGBA, gl.FLOAT, data);
    this.texSize = n;
  }

  getRange(): [number, number] {
    return this.range;
  }

  getView(): ViewState {
    return { ...this.viewTarget };
  }

  setView(v: Partial<ViewState>, instant = false): void {
    Object.assign(this.viewTarget, v);
    if (instant) this.view = { ...this.viewTarget };
  }

  /** Zoom by a factor around a pixel position (CSS pixels). */
  zoomAt(px: number, py: number, factor: number): void {
    const before = this.screenToDomain(px, py);
    const mpp = Math.min(400, Math.max(0.02, this.viewTarget.mpp / factor));
    this.viewTarget.mpp = mpp;
    const after = this.screenToDomain(px, py);
    this.viewTarget.cx += before.x - after.x;
    this.viewTarget.cy += before.y - after.y;
  }

  panPixels(dx: number, dy: number): void {
    this.viewTarget.cx -= dx * this.viewTarget.mpp;
    this.viewTarget.cy += dy * this.viewTarget.mpp;
  }

  /** Frame the whole domain (the field is centred on the origin). */
  fit(): void {
    const w = this.canvas.clientWidth || 1;
    const h = this.canvas.clientHeight || 1;
    this.viewTarget.cx = 0;
    this.viewTarget.cy = 0;
    this.viewTarget.mpp = (this.domain / Math.max(w, h)) * 1.02;
  }

  /** Centre the view on the vortex axis. */
  centreOnAxis(): void {
    this.viewTarget.cx = 0;
    this.viewTarget.cy = 0;
  }

  screenToDomain(px: number, py: number): { x: number; y: number } {
    const w = this.canvas.clientWidth || 1;
    const h = this.canvas.clientHeight || 1;
    return {
      x: this.viewTarget.cx + (px - w / 2) * this.viewTarget.mpp,
      y: this.viewTarget.cy - (py - h / 2) * this.viewTarget.mpp,
    };
  }

  domainToScreen(x: number, y: number): { px: number; py: number } {
    const w = this.canvas.clientWidth || 1;
    const h = this.canvas.clientHeight || 1;
    return {
      px: (x - this.viewTarget.cx) / this.viewTarget.mpp + w / 2,
      py: h / 2 - (y - this.viewTarget.cy) / this.viewTarget.mpp,
    };
  }

  setColormap(id: number): void {
    this.colormap = id;
  }

  setContours(n: number): void {
    this.contours = n;
  }

  /** Switch between the clean instrument look and the cinema look. */
  setLook(look: Partial<Look>): void {
    this.look = { ...this.look, ...look };
  }

  getLook(): Look {
    return { ...this.look };
  }

  /** "Nice" grid spacing for the current zoom, in metres. */
  private updateGridSpacing(): void {
    const w = this.canvas.clientWidth || 1;
    const span = w * this.view.mpp;
    const target = span / 9;
    const steps = [1, 2, 5, 10, 20, 25, 50, 100, 200, 250, 500, 1000, 2000, 5000, 10000];
    let pick = steps[steps.length - 1];
    for (const s of steps) {
      if (s >= target) {
        pick = s;
        break;
      }
    }
    this.gridSpacing = pick;
  }

  private locs = new Map<WebGLProgram, Map<string, WebGLUniformLocation | null>>();

  private u(program: WebGLProgram, name: string): WebGLUniformLocation | null {
    let map = this.locs.get(program);
    if (!map) {
      map = new Map();
      this.locs.set(program, map);
    }
    if (!map.has(name)) map.set(name, this.gl.getUniformLocation(program, name));
    return map.get(name) ?? null;
  }

  private makeTarget(w: number, h: number): Target {
    const gl = this.gl;
    const tex = gl.createTexture();
    if (!tex) throw new Error("target texture failed");
    gl.bindTexture(gl.TEXTURE_2D, tex);
    const internal = this.hdr ? gl.RGBA16F : gl.RGBA8;
    const type = this.hdr ? gl.HALF_FLOAT : gl.UNSIGNED_BYTE;
    gl.texImage2D(gl.TEXTURE_2D, 0, internal, w, h, 0, gl.RGBA, type, null);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.LINEAR);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
    const fbo = gl.createFramebuffer();
    if (!fbo) throw new Error("framebuffer failed");
    gl.bindFramebuffer(gl.FRAMEBUFFER, fbo);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, tex, 0);
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    return { fbo, tex, w, h };
  }

  private disposeTarget(t?: Target): void {
    if (!t) return;
    this.gl.deleteFramebuffer(t.fbo);
    this.gl.deleteTexture(t.tex);
  }

  /** Resize the canvas and the offscreen targets. */
  resize(): void {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const w = Math.max(1, Math.floor((this.canvas.clientWidth || 1) * dpr));
    const h = Math.max(1, Math.floor((this.canvas.clientHeight || 1) * dpr));
    if (this.canvas.width !== w || this.canvas.height !== h) {
      this.canvas.width = w;
      this.canvas.height = h;
    }
    if (!this.scene || this.scene.w !== w || this.scene.h !== h) {
      this.disposeTarget(this.scene);
      this.disposeTarget(this.bloomA);
      this.disposeTarget(this.bloomB);
      this.disposeTarget(this.streakA);
      this.disposeTarget(this.streakB);
      this.scene = this.makeTarget(w, h);
      const bw = Math.max(1, Math.floor(w / 4));
      const bh = Math.max(1, Math.floor(h / 4));
      this.bloomA = this.makeTarget(bw, bh);
      this.bloomB = this.makeTarget(bw, bh);
      this.streakA = this.makeTarget(bw, bh);
      this.streakB = this.makeTarget(bw, bh);
    }
  }

  /** The camera has inertia: it eases towards the requested view. */
  private easeCamera(): void {
    const k = this.inertia;
    this.view.cx += (this.viewTarget.cx - this.view.cx) * k;
    this.view.cy += (this.viewTarget.cy - this.view.cy) * k;
    this.view.mpp += (this.viewTarget.mpp - this.view.mpp) * k;
    if (Math.abs(this.viewTarget.cx - this.view.cx) < 1e-4) this.view.cx = this.viewTarget.cx;
    if (Math.abs(this.viewTarget.cy - this.view.cy) < 1e-4) this.view.cy = this.viewTarget.cy;
    if (Math.abs(this.viewTarget.mpp - this.view.mpp) < 1e-6) this.view.mpp = this.viewTarget.mpp;
  }

  /** Draw one frame of the whole chain. */
  draw(): void {
    const gl = this.gl;
    this.resize();
    // the quality tier follows the measured frame time: a weak GPU gets the
    // cheaper interpolation instead of a slideshow
    const now = performance.now();
    if (this.lastFrame > 0) {
      const dt = Math.min(now - this.lastFrame, 500);
      this.frameMs = this.frameMs * 0.88 + dt * 0.12;
      if (this.frameMs > 45 && this.quality === 1) this.quality = 0;
      else if (this.frameMs < 22 && this.quality === 0) this.quality = 1;
    }
    this.lastFrame = now;
    this.easeCamera();
    this.updateGridSpacing();
    const W = this.canvas.width;
    const H = this.canvas.height;

    // 1. the field into the HDR target
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.scene.fbo);
    gl.viewport(0, 0, W, H);
    gl.useProgram(this.fieldProgram);
    gl.activeTexture(gl.TEXTURE0);
    gl.bindTexture(gl.TEXTURE_2D, this.fieldTex);
    gl.uniform1i(this.u(this.fieldProgram, "uTex"), 0);
    gl.uniform2f(this.u(this.fieldProgram, "uTexSize"), this.texSize, this.texSize);
    gl.uniform2f(this.u(this.fieldProgram, "uResolution"), W, H);
    gl.uniform2f(this.u(this.fieldProgram, "uCenter"), this.view.cx, this.view.cy);
    gl.uniform1f(this.u(this.fieldProgram, "uMpp"), this.view.mpp);
    gl.uniform1f(this.u(this.fieldProgram, "uDomain"), this.domain);
    gl.uniform2f(this.u(this.fieldProgram, "uRange"), this.range[0], this.range[1]);
    gl.uniform1i(this.u(this.fieldProgram, "uColormap"), this.colormap);
    gl.uniform1f(this.u(this.fieldProgram, "uContours"), this.contours);
    gl.uniform1f(this.u(this.fieldProgram, "uGrid"), this.gridSpacing);
    gl.uniform1f(this.u(this.fieldProgram, "uTime"), (performance.now() - this.start) / 1000);
    gl.uniform1f(this.u(this.fieldProgram, "uFlow"), this.look.flow);
    gl.uniform1f(this.u(this.fieldProgram, "uFlowScale"), this.flowScale);
    gl.uniform1f(this.u(this.fieldProgram, "uSigned"), this.signed);
    gl.uniform1f(this.u(this.fieldProgram, "uGamma"), this.gamma);
    // the cubic interpolation is worth its cost while a grid cell still
    // covers more than a few pixels on screen
    const cellPx = this.domain / Math.max(this.texSize, 1) / Math.max(this.view.mpp, 1e-6);
    gl.uniform1f(this.u(this.fieldProgram, "uCubic"), this.quality > 0 && cellPx > 4 ? 1 : 0);
    gl.drawArrays(gl.TRIANGLES, 0, 3);

    // 2. the bright pass into a quarter-resolution target
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.bloomA.fbo);
    gl.viewport(0, 0, this.bloomA.w, this.bloomA.h);
    gl.useProgram(this.brightProgram);
    gl.activeTexture(gl.TEXTURE0);
    gl.bindTexture(gl.TEXTURE_2D, this.scene.tex);
    gl.uniform1i(this.u(this.brightProgram, "uScene"), 0);
    gl.uniform2f(this.u(this.brightProgram, "uTexel"), 1 / W, 1 / H);
    gl.uniform1f(this.u(this.brightProgram, "uThreshold"), 0.34);
    gl.uniform1f(this.u(this.brightProgram, "uSoft"), 0.7);
    gl.drawArrays(gl.TRIANGLES, 0, 3);

    // 3. the separable blur
    gl.useProgram(this.blurProgram);
    gl.activeTexture(gl.TEXTURE0);
    gl.uniform1i(this.u(this.blurProgram, "uTex"), 0);
    gl.uniform2f(this.u(this.blurProgram, "uTexel"), 1 / this.bloomA.w, 1 / this.bloomA.h);
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.bloomB.fbo);
    gl.viewport(0, 0, this.bloomB.w, this.bloomB.h);
    gl.bindTexture(gl.TEXTURE_2D, this.bloomA.tex);
    gl.uniform2f(this.u(this.blurProgram, "uDir"), 1, 0);
    gl.drawArrays(gl.TRIANGLES, 0, 3);
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.bloomA.fbo);
    gl.viewport(0, 0, this.bloomA.w, this.bloomA.h);
    gl.bindTexture(gl.TEXTURE_2D, this.bloomB.tex);
    gl.uniform2f(this.u(this.blurProgram, "uDir"), 0, 1);
    gl.drawArrays(gl.TRIANGLES, 0, 3);

    // 3b. the anamorphic streak: a wide horizontal flare of the light sources
    gl.useProgram(this.streakProgram);
    gl.uniform1i(this.u(this.streakProgram, "uTex"), 0);
    gl.uniform2f(this.u(this.streakProgram, "uTexel"), 1 / this.streakA.w, 1 / this.streakA.h);
    gl.activeTexture(gl.TEXTURE0);
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.streakB.fbo);
    gl.viewport(0, 0, this.streakB.w, this.streakB.h);
    gl.bindTexture(gl.TEXTURE_2D, this.bloomA.tex);
    gl.uniform1f(this.u(this.streakProgram, "uStep"), 3.0);
    gl.drawArrays(gl.TRIANGLES, 0, 3);
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.streakA.fbo);
    gl.viewport(0, 0, this.streakA.w, this.streakA.h);
    gl.bindTexture(gl.TEXTURE_2D, this.streakB.tex);
    gl.uniform1f(this.u(this.streakProgram, "uStep"), 9.0);
    gl.drawArrays(gl.TRIANGLES, 0, 3);

    // 4. the film pass to the screen
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    gl.viewport(0, 0, W, H);
    gl.useProgram(this.compositeProgram);
    gl.activeTexture(gl.TEXTURE0);
    gl.bindTexture(gl.TEXTURE_2D, this.scene.tex);
    gl.uniform1i(this.u(this.compositeProgram, "uScene"), 0);
    gl.activeTexture(gl.TEXTURE1);
    gl.bindTexture(gl.TEXTURE_2D, this.streakA.tex);
    gl.uniform1i(this.u(this.compositeProgram, "uStreak"), 1);
    gl.activeTexture(gl.TEXTURE2);
    gl.bindTexture(gl.TEXTURE_2D, this.bloomA.tex);
    gl.uniform1i(this.u(this.compositeProgram, "uBloom"), 2);
    gl.uniform2f(this.u(this.compositeProgram, "uResolution"), W, H);
    gl.uniform1f(this.u(this.compositeProgram, "uBloomStrength"), this.look.bloom);
    gl.uniform1f(this.u(this.compositeProgram, "uStreakStrength"), this.look.streak);
    gl.uniform1f(this.u(this.compositeProgram, "uExposure"), this.look.exposure);
    gl.uniform1f(this.u(this.compositeProgram, "uLetterbox"), this.look.letterbox);
    gl.uniform1f(this.u(this.compositeProgram, "uGrain"), this.look.grain);
    gl.uniform1f(this.u(this.compositeProgram, "uChroma"), this.look.chroma);
    gl.uniform1f(this.u(this.compositeProgram, "uVignette"), this.look.vignette);
    gl.uniform1f(this.u(this.compositeProgram, "uTime"), (performance.now() - this.start) / 1000);
    gl.drawArrays(gl.TRIANGLES, 0, 3);

    // leave the sampler units clean for the next frame
    gl.activeTexture(gl.TEXTURE1);
    gl.bindTexture(gl.TEXTURE_2D, null);
    gl.activeTexture(gl.TEXTURE2);
    gl.bindTexture(gl.TEXTURE_2D, null);
    gl.activeTexture(gl.TEXTURE0);
  }

  /** Diagnostics: read the field texture and the scene target back. */
  probe(): Record<string, unknown> {
    const gl = this.gl;
    const out: Record<string, unknown> = {};
    out.err0 = gl.getError();
    out.texSize = this.texSize;
    out.range = this.range;
    out.domain = this.domain;
    out.signed = this.signed;
    out.colormap = this.colormap;

    // 1. the uploaded field texture
    const fbo = gl.createFramebuffer();
    gl.bindFramebuffer(gl.FRAMEBUFFER, fbo);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, this.fieldTex, 0);
    const status = gl.checkFramebufferStatus(gl.FRAMEBUFFER);
    out.fieldStatus = status === gl.FRAMEBUFFER_COMPLETE ? "complete" : status;
    if (out.fieldStatus === "complete") {
      const px = new Float32Array(4);
      gl.readPixels(0, 0, 1, 1, gl.RGBA, gl.FLOAT, px);
      out.texel00 = Array.from(px);
      out.errField = gl.getError();
      const n = this.texSize;
      gl.readPixels(n >> 1, n >> 1, 1, 1, gl.RGBA, gl.FLOAT, px);
      out.texelMid = Array.from(px);
      out.errField2 = gl.getError();
    }
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    gl.deleteFramebuffer(fbo);

    // 2. the scene target
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.scene.fbo);
    out.sceneStatus =
      gl.checkFramebufferStatus(gl.FRAMEBUFFER) === gl.FRAMEBUFFER_COMPLETE ? "complete" : "bad";
    const fmt = gl.getParameter(gl.IMPLEMENTATION_COLOR_READ_FORMAT) as number;
    const typ = gl.getParameter(gl.IMPLEMENTATION_COLOR_READ_TYPE) as number;
    out.readFormat = fmt;
    out.readType = typ;
    const buf = new Float32Array(4);
    gl.readPixels(this.scene.w >> 1, this.scene.h >> 1, 1, 1, gl.RGBA, gl.FLOAT, buf);
    out.sceneMid = Array.from(buf);
    out.errScene = gl.getError();
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    return out;
  }

  /** Start a continuous render loop (the flow field animates on its own). */
  startLoop(onFrame?: () => void): void {
    const tick = () => {
      this.raf = requestAnimationFrame(tick);
      this.draw();
      onFrame?.();
    };
    cancelAnimationFrame(this.raf);
    this.raf = requestAnimationFrame(tick);
  }

  stop(): void {
    cancelAnimationFrame(this.raf);
    const gl = this.gl;
    gl.deleteTexture(this.fieldTex);
    gl.deleteProgram(this.fieldProgram);
    gl.deleteProgram(this.brightProgram);
    gl.deleteProgram(this.blurProgram);
    gl.deleteProgram(this.streakProgram);
    gl.deleteProgram(this.compositeProgram);
    this.disposeTarget(this.scene);
    this.disposeTarget(this.bloomA);
    this.disposeTarget(this.bloomB);
    this.disposeTarget(this.streakA);
    this.disposeTarget(this.streakB);
  }
}
