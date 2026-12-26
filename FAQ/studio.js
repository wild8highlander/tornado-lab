/*
 * Tornado Lab · flipbook — live 3D constructors for single modules.
 * Canvas 2D + perspective orbit camera, zero dependencies.
 * Every law comes from physics.js (closed forms of lab/master_equation.py).
 */
(function (global) {
  'use strict';

  const P = global.FBPhysics;
  const TAU = Math.PI * 2;
  const MONO = 'ui-monospace, SFMono-Regular, Menlo, Consolas, monospace';

  /* ---------------- helpers ---------------- */
  const clamp = function (v, a, b) { return Math.min(b, Math.max(a, v)); };
  function fmt(v, sig) {
    sig = sig || 4;
    if (v == null || !isFinite(v)) return '—';
    const a = Math.abs(v);
    if (a !== 0 && (a < 1e-3 || a >= 1e5)) {
      const parts = v.toExponential(Math.max(1, sig - 1)).split('e');
      return parts[0] + 'e' + parts[1].replace('+', '');
    }
    return String(parseFloat(v.toPrecision(sig)));
  }
  function el(tag, cls, html) {
    const e = document.createElement(tag);
    if (cls) e.className = cls;
    if (html != null) e.innerHTML = html;
    return e;
  }
  function roundRect(ctx, x, y, w, h, r) {
    const rr = Math.min(r, w / 2, h / 2);
    ctx.beginPath();
    ctx.moveTo(x + rr, y); ctx.lineTo(x + w - rr, y);
    ctx.quadraticCurveTo(x + w, y, x + w, y + rr); ctx.lineTo(x + w, y + h - rr);
    ctx.quadraticCurveTo(x + w, y + h, x + w - rr, y + h); ctx.lineTo(x + rr, y + h);
    ctx.quadraticCurveTo(x, y + h, x, y + h - rr); ctx.lineTo(x, y + rr);
    ctx.quadraticCurveTo(x, y, x + rr, y); ctx.closePath();
  }
  const vsub = function (a, b) { return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]; };
  const vdot = function (a, b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
  const vcross = function (a, b) { return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]; };
  const vnorm = function (a) { const l = Math.sqrt(vdot(a, a)) || 1; return [a[0] / l, a[1] / l, a[2] / l]; };

  function hash(i, k) {
    const v = Math.sin(i * (12.9898 + k * 7.13) + k * 3.7) * 43758.5453;
    return v - Math.floor(v);
  }

  /* ---------------- orbit camera ---------------- */
  function makeView(w, h, o) {
    const yaw = o.yaw, pitch = o.pitch, dist = o.dist, zc = o.zc || 0, xy = o.xy || 1;
    const target = [0, 0, zc];
    const C = [dist * Math.cos(pitch) * Math.cos(yaw), dist * Math.cos(pitch) * Math.sin(yaw), zc + dist * Math.sin(pitch)];
    const f = vnorm(vsub(target, C));
    const r = vnorm(vcross(f, [0, 0, 1]));
    const u = vcross(r, f);
    const fov = Math.min(w * 1.02, h * 1.62) * (o.zoom || 1);
    const cx = w * 0.5, cy = h * 0.52;
    return {
      dist: dist, fov: fov, xy: xy, eye: C,
      p: function (pt) {
        const d = [pt[0] * xy - C[0], pt[1] * xy - C[1], pt[2] - C[2]];
        const vz = vdot(d, f);
        if (vz < 1) return null;
        const s = fov / vz;
        return { x: cx + vdot(d, r) * s, y: cy - vdot(d, u) * s, d: vz, s: s };
      },
    };
  }
  function fogOf(view, q) { return clamp(1.32 - q.d / (view.dist * 1.65), 0.32, 1); }

  /* ---------------- 2D drawing primitives over the 3D view ---------------- */
  function backdrop(ctx, w, h, time) {
    const g = ctx.createLinearGradient(0, 0, 0, h);
    g.addColorStop(0, '#081122'); g.addColorStop(0.52, '#070d1a'); g.addColorStop(1, '#04070f');
    ctx.fillStyle = g; ctx.fillRect(0, 0, w, h);
    const r1 = ctx.createRadialGradient(w * 0.26, h * 0.2, 0, w * 0.26, h * 0.2, Math.max(w, h) * 0.62);
    r1.addColorStop(0, 'rgba(95,211,243,0.10)'); r1.addColorStop(1, 'rgba(0,0,0,0)');
    ctx.fillStyle = r1; ctx.fillRect(0, 0, w, h);
    const r2 = ctx.createRadialGradient(w * 0.8, h * 0.9, 0, w * 0.8, h * 0.9, Math.max(w, h) * 0.55);
    r2.addColorStop(0, 'rgba(255,180,84,0.07)'); r2.addColorStop(1, 'rgba(0,0,0,0)');
    ctx.fillStyle = r2; ctx.fillRect(0, 0, w, h);
    // distant stars with a slow twinkle
    for (let i = 0; i < 64; i++) {
      const x = hash(i, 1) * w, y = hash(i, 2) * h * 0.82;
      const a = 0.12 + 0.22 * (0.5 + 0.5 * Math.sin(time * (0.6 + hash(i, 3)) + i));
      ctx.fillStyle = 'rgba(210,228,255,' + a.toFixed(3) + ')';
      const rr = 0.5 + hash(i, 4) * 1.1;
      ctx.beginPath(); ctx.arc(x, y, rr, 0, TAU); ctx.fill();
    }
  }

  function glass(ctx, w, h) {
    const vg = ctx.createRadialGradient(w * 0.5, h * 0.48, Math.min(w, h) * 0.34, w * 0.5, h * 0.5, Math.max(w, h) * 0.8);
    vg.addColorStop(0, 'rgba(0,0,0,0)'); vg.addColorStop(1, 'rgba(0,0,0,0.5)');
    ctx.fillStyle = vg; ctx.fillRect(0, 0, w, h);
  }

  function polyline(ctx, view, pts, color, width, alpha, dash) {
    ctx.save(); ctx.strokeStyle = color; ctx.globalAlpha = alpha == null ? 1 : alpha;
    ctx.lineWidth = width || 1.4; ctx.lineCap = 'round'; ctx.lineJoin = 'round'; ctx.setLineDash(dash || []);
    ctx.beginPath(); let pen = false;
    for (let i = 0; i < pts.length; i++) {
      const q = view.p(pts[i]);
      if (!q) { pen = false; continue; }
      if (!pen) { ctx.moveTo(q.x, q.y); pen = true; } else ctx.lineTo(q.x, q.y);
    }
    ctx.stroke(); ctx.restore();
  }

  function circlePts(c, rad, axis, n) {
    const out = [];
    let e1, e2;
    if (!axis) { e1 = [1, 0, 0]; e2 = [0, 1, 0]; }
    else {
      const a = vnorm(axis);
      const tmp = Math.abs(a[2]) < 0.9 ? [0, 0, 1] : [1, 0, 0];
      e1 = vnorm(vcross(a, tmp)); e2 = vcross(a, e1);
    }
    for (let i = 0; i <= n; i++) {
      const t = TAU * i / n, cs = Math.cos(t) * rad, sn = Math.sin(t) * rad;
      out.push([c[0] + e1[0] * cs + e2[0] * sn, c[1] + e1[1] * cs + e2[1] * sn, c[2] + e1[2] * cs + e2[2] * sn]);
    }
    return out;
  }

  function ring(ctx, view, c, rad, axis, rgb, width, alpha, dash) {
    polyline(ctx, view, circlePts(c, rad, axis, 56), 'rgba(' + rgb + ',1)', width, alpha, dash);
  }

  function disk(ctx, view, c, rad, fill, rgb, width, alpha) {
    const pts = circlePts(c, rad, null, 56);
    ctx.save(); ctx.beginPath(); let pen = false;
    for (let i = 0; i < pts.length; i++) {
      const q = view.p(pts[i]); if (!q) { pen = false; continue; }
      if (!pen) { ctx.moveTo(q.x, q.y); pen = true; } else ctx.lineTo(q.x, q.y);
    }
    if (fill) { ctx.fillStyle = fill; ctx.fill(); }
    if (rgb) { ctx.strokeStyle = 'rgba(' + rgb + ',1)'; ctx.globalAlpha = alpha == null ? 1 : alpha; ctx.lineWidth = width || 1.6; ctx.stroke(); }
    ctx.restore();
  }

  function tube(ctx, view, pts, radiusOf, opt) {
    const segs = [];
    for (let i = 0; i < pts.length - 1; i++) {
      const a = view.p(pts[i]), b = view.p(pts[i + 1]);
      if (!a || !b) continue;
      segs.push({ a: a, b: b, d: (a.d + b.d) / 2, i: i });
    }
    segs.sort(function (x, y) { return y.d - x.d; });
    ctx.save(); ctx.lineCap = 'round';
    for (let k = 0; k < segs.length; k++) {
      const s = segs[k];
      const rad = radiusOf((s.i + 0.5) / (pts.length - 1));
      const wpx = Math.max(1.1, rad * 2 * (s.a.s + s.b.s) * 0.5);
      ctx.strokeStyle = opt.color; ctx.globalAlpha = (opt.alpha == null ? 0.4 : opt.alpha) * fogOf(view, s) * 1.25;
      ctx.lineWidth = wpx;
      ctx.beginPath(); ctx.moveTo(s.a.x, s.a.y); ctx.lineTo(s.b.x, s.b.y); ctx.stroke();
    }
    ctx.restore();
  }

  function glowDot(ctx, q, size, rgb, alpha) {
    if (!q) return;
    const a = alpha == null ? 1 : alpha;
    const g = ctx.createRadialGradient(q.x, q.y, 0, q.x, q.y, size);
    g.addColorStop(0, 'rgba(' + rgb + ',' + (0.95 * a).toFixed(3) + ')');
    g.addColorStop(0.3, 'rgba(' + rgb + ',' + (0.42 * a).toFixed(3) + ')');
    g.addColorStop(1, 'rgba(' + rgb + ',0)');
    ctx.fillStyle = g; ctx.beginPath(); ctx.arc(q.x, q.y, size, 0, TAU); ctx.fill();
    ctx.fillStyle = 'rgba(255,255,255,' + (0.85 * a).toFixed(3) + ')';
    ctx.beginPath(); ctx.arc(q.x, q.y, Math.max(1.3, size * 0.17), 0, TAU); ctx.fill();
  }

  function arrow3(ctx, view, A, B, rgb, width, alpha) {
    const a = view.p(A), b = view.p(B); if (!a || !b) return;
    const ang = Math.atan2(b.y - a.y, b.x - a.x);
    const hs = clamp(14 * b.s, 6, 12);
    ctx.save(); ctx.strokeStyle = 'rgba(' + rgb + ',1)'; ctx.fillStyle = 'rgba(' + rgb + ',1)';
    ctx.globalAlpha = alpha == null ? 1 : alpha; ctx.lineWidth = width || 2; ctx.lineCap = 'round';
    ctx.beginPath(); ctx.moveTo(a.x, a.y); ctx.lineTo(b.x - Math.cos(ang) * hs * 0.6, b.y - Math.sin(ang) * hs * 0.6); ctx.stroke();
    ctx.beginPath(); ctx.moveTo(b.x, b.y);
    ctx.lineTo(b.x - Math.cos(ang - 0.42) * hs, b.y - Math.sin(ang - 0.42) * hs);
    ctx.lineTo(b.x - Math.cos(ang + 0.42) * hs, b.y - Math.sin(ang + 0.42) * hs);
    ctx.closePath(); ctx.fill(); ctx.restore();
  }

  function tag(ctx, view, pt, text, rgb, dx, dy) {
    const q = view.p(pt); if (!q) return;
    ctx.save(); ctx.font = '11px ' + MONO; ctx.textBaseline = 'middle';
    const tw = ctx.measureText(text).width;
    const x = q.x + (dx || 0), y = q.y + (dy || 0);
    const left = clamp((dx || 0) < 0 ? x - tw - 10 : x, 6, Math.max(6, ctx.canvas.width / (global.devicePixelRatio || 1) - tw - 16));
    ctx.fillStyle = 'rgba(6,10,20,0.74)'; roundRect(ctx, left - 5, y - 9, tw + 10, 18, 6); ctx.fill();
    ctx.fillStyle = 'rgba(' + rgb + ',0.95)'; ctx.textAlign = 'left';
    ctx.fillText(text, left, y);
    ctx.restore();
  }

  /* ---------------- shared scene pieces ---------------- */
  function mkParams(prm) {
    const p = P.defaultParams();
    if ('alphaDeg' in prm) p.alphaDeg = +prm.alphaDeg;
    if ('gamma1' in prm) p.gamma1 = +prm.gamma1;
    if ('kappaW' in prm) p.kappaW = +prm.kappaW;
    if ('r1' in prm) p.R1 = +prm.r1;
    if ('nu' in prm) p.nu = +prm.nu;
    if ('sigma' in prm) p.handedness = (+prm.sigma > 0 ? 1 : -1);
    return p;
  }

  function floorRadar(ctx, view, R, rgb, alpha) {
    rgb = rgb || '120,170,215'; alpha = alpha == null ? 0.2 : alpha;
    for (let k = 1; k <= 4; k++) {
      polyline(ctx, view, circlePts([0, 0, 0], R * k / 4, null, 64), 'rgba(' + rgb + ',1)', 1, alpha * (k === 4 ? 1 : 0.55));
    }
    for (let k = 0; k < 12; k++) {
      const a = TAU * k / 12;
      polyline(ctx, view, [[0, 0, 0], [R * Math.cos(a), R * Math.sin(a), 0]], 'rgba(' + rgb + ',1)', 1, alpha * 0.5);
    }
  }

  function helixWorld(p, t, N) {
    const out = [];
    for (let i = 0; i <= N; i++) {
      const z = p.H * i / N, a = P.screwAxis(z, t, p);
      out.push([a.x, a.y, z]);
    }
    return out;
  }

  function envelopeWire(ctx, view, p, t, opt) {
    opt = opt || {};
    const rings = opt.rings || 10, prof = opt.profiles || 14, N = 18;
    const rgb = opt.rgb || '255,180,84', a = opt.alpha == null ? 0.3 : opt.alpha;
    for (let j = 1; j <= rings; j++) {
      const z = p.H * j / rings, r = P.envelope(z, p, t);
      const last = j === rings;
      polyline(ctx, view, circlePts([0, 0, z], r, null, 64), 'rgba(' + rgb + ',1)', last ? 1.7 : 1, a * (last ? 1.5 : 0.75));
    }
    for (let k = 0; k < prof; k++) {
      const an = TAU * k / prof, pts = [];
      for (let i = 0; i <= N; i++) {
        const z = p.H * i / N, r = P.envelope(Math.max(z, 1e-6), p, t);
        pts.push([r * Math.cos(an), r * Math.sin(an), z]);
      }
      polyline(ctx, view, pts, 'rgba(' + rgb + ',1)', 1, a * 0.5);
    }
  }

  function drawTrunk(ctx, view, R, H, opt) {
    opt = opt || {};
    const a = opt.alpha == null ? 0.55 : opt.alpha;
    const rgb = opt.rgb || '95,211,243';
    const ax = [];
    for (let i = 0; i <= 20; i++) ax.push([0, 0, H * i / 20]);
    tube(ctx, view, ax, function () { return R; }, { color: 'rgba(' + rgb + ',1)', alpha: a * 0.3 });
    const step = opt.ringStep || 150;
    for (let z = 0; z <= H + 1; z += step) {
      const q = view.p([0, 0, z]); if (!q) continue;
      polyline(ctx, view, circlePts([0, 0, z], R, null, 48), 'rgba(' + rgb + ',1)', 1.1, a * 0.9 * fogOf(view, q));
    }
    for (let k = 0; k < 4; k++) {
      const t = k * Math.PI / 2 + 0.45;
      polyline(ctx, view, [[R * Math.cos(t), R * Math.sin(t), 0], [R * Math.cos(t), R * Math.sin(t), H]], 'rgba(' + rgb + ',1)', 1.3, a * 0.75);
    }
  }

  function helixDraw(ctx, view, p, t, opt) {
    opt = opt || {};
    const pts = helixWorld(p, t, opt.N || 200);
    const tc = opt.t || 0;
    if (opt.tube !== false) {
      tube(ctx, view, pts, function (f) { return P.lateralCoreRadius(Math.max(p.H * f, 1e-6), p, tc); },
        { color: 'rgba(' + (opt.tubeRgb || '95,211,243') + ',1)', alpha: opt.tubeAlpha == null ? 0.24 : opt.tubeAlpha });
    }
    const segs = [];
    for (let i = 0; i < pts.length - 1; i++) {
      const a = view.p(pts[i]), b = view.p(pts[i + 1]);
      if (!a || !b) continue;
      segs.push({ a: a, b: b, d: (a.d + b.d) / 2, i: i });
    }
    segs.sort(function (x, y) { return y.d - x.d; });
    ctx.save(); ctx.lineCap = 'round';
    for (let k = 0; k < segs.length; k++) {
      const s = segs[k];
      const rgb = opt.colorOf ? opt.colorOf((s.i + 0.5) / (pts.length - 1)) : (opt.rgb || '255,206,140');
      ctx.strokeStyle = 'rgba(' + rgb + ',1)'; ctx.globalAlpha = (opt.alpha == null ? 0.92 : opt.alpha) * fogOf(view, s);
      ctx.lineWidth = opt.width || 2.1;
      ctx.beginPath(); ctx.moveTo(s.a.x, s.a.y); ctx.lineTo(s.b.x, s.b.y); ctx.stroke();
    }
    ctx.restore();
    return pts;
  }

  function orbitTrail(ctx, view, p, t, zm, opt) {
    opt = opt || {};
    const om = P.precessionOmega(p) || 1e-9;
    const n = opt.n || 56, dt = (opt.span || 1.7) / n;
    const rgb = opt.rgb || '179,157,251';
    for (let j = 1; j <= n; j++) {
      const a = P.screwAxis(zm, t - j * dt / om, p);
      const q = view.p([a.x, a.y, zm]);
      if (!q) continue;
      const f = 1 - j / (n + 1);
      glowDot(ctx, q, 2 + 6 * f, rgb, 0.5 * f * fogOf(view, q));
    }
  }

  /* ---------------- scenes ---------------- */
  const SCENES = {
    field: {
      title: 'Поле · профиль Ламба–Озена u_θ(r)',
      caption: 'Частицы — не расчёт потока: их угловая скорость взята из замкнутой формы Ω₁(r) = Γ₁(1 − e^(−r²/R_c²)) / (2πr²). Стрелки в плоскости z = 330 м показывают u_θ(r) — длиннее там, где поток быстрее.',
      controls: [
        { key: 'gamma1', label: 'Γ₁ — циркуляция ствола, м²/с', min: 15000, max: 45000, step: 500, value: 33000, fmt: function (v) { return Math.round(v).toLocaleString('ru-RU') + ' м²/с'; } },
        { key: 'rc', label: 'R_c — радиус ядра, м', min: 20, max: 60, step: 1, value: 40, fmt: function (v) { return Math.round(v) + ' м'; } },
        { key: 'sigma', type: 'seg', label: 'Вращение', value: '1', options: [{ value: '1', label: 'циклон · +1' }, { value: '-1', label: 'антициклон · −1' }] },
      ],
      camera: function (prm) { return { yaw: -0.9, pitch: 0.10, dist: 1500 * (+prm.rc / 40), zc: 300, xy: 1.2 }; },
      draw: function (ctx, view, w, h, prm, time) {
        const gamma = +prm.gamma1, rc = +prm.rc, sig = +prm.sigma > 0 ? 1 : -1;
        const Z = 600, Rmax = 3.6 * rc;
        const om0 = gamma / (TAU * rc * rc);
        floorRadar(ctx, view, Rmax * 1.12, '120,170,215', 0.2);
        const ax = [];
        for (let i = 0; i <= 16; i++) ax.push([0, 0, Z * i / 16]);
        tube(ctx, view, ax, function () { return rc; }, { color: 'rgba(95,211,243,1)', alpha: 0.17 });
        [0, Z / 2, Z].forEach(function (z, k) {
          ring(ctx, view, [0, 0, z], rc, null, '130,220,250', k === 1 ? 1.6 : 1.2, 0.78);
        });
        const N = 120;
        for (let i = 0; i < N; i++) {
          const rf = 0.35 + 3.1 * Math.pow(hash(i, 1), 0.8);
          const z = Z * (0.06 + 0.88 * hash(i, 2));
          const r = rf * rc;
          const om = P.lambOseenAngularVelocity(r, gamma, rc);
          const ang = TAU * hash(i, 3) - sig * om * time * 0.55;
          const q = view.p([r * Math.cos(ang), r * Math.sin(ang), z]);
          if (!q) continue;
          const fg = fogOf(view, q), sp = clamp(om / om0, 0, 1);
          const rgb = sp > 0.55 ? '154,230,251' : sp > 0.18 ? '95,211,243' : '179,157,251';
          const aPrev = ang + sig * om * 0.55 * 0.14;
          polyline(ctx, view, [[r * Math.cos(aPrev), r * Math.sin(aPrev), z], [r * Math.cos(ang), r * Math.sin(ang), z]], 'rgba(' + rgb + ',1)', 1.4, 0.35 * fg);
          glowDot(ctx, q, 4 + 5 * sp, rgb, 0.55 * fg);
        }
        const uPeak = P.lambOseenPeak(gamma, rc).vPeak, zA = Z * 0.55, aA = 0.5;
        for (let k = 1; k <= 14; k++) {
          const r = Rmax * k / 14, u = P.lambOseen(r, gamma, rc), len = (u / uPeak) * Rmax * 0.62;
          const bx = r * Math.cos(aA), by = r * Math.sin(aA);
          const tx = -Math.sin(aA) * sig, ty = Math.cos(aA) * sig;
          arrow3(ctx, view, [bx, by, zA], [bx + tx * len, by + ty * len, zA], '255,180,84', 1.8, 0.85);
        }
        tag(ctx, view, [Rmax * Math.cos(aA), Rmax * Math.sin(aA), zA], 'u_θ(r)', '255,196,120', 10, -20);
        tag(ctx, view, [0, 0, Z], 'R_c = ' + fmt(rc, 4) + ' м', '154,230,251', 26, -16);
      },
      readouts: function (prm) {
        const gamma = +prm.gamma1, rc = +prm.rc;
        const pk = P.lambOseenPeak(gamma, rc);
        const omC = P.lambOseenAngularVelocity(rc, gamma, rc);
        return [
          { v: fmt(pk.vPeak, 5) + ' м/с', l: 'V_peak — пик Ламба–Озена', cls: 'accent' },
          { v: fmt(pk.rPeak, 4) + ' м', l: 'r_peak = 1.1209·R_c', cls: 'cyan' },
          { v: fmt(omC, 4) + ' рад/с', l: 'Ω₁(R_c) — кромка ядра' },
          { v: fmt(TAU / omC, 4) + ' с', l: 'оборот частицы на R_c' },
        ];
      },
    },

    axes: {
      title: 'Оси · спиральная ось A₂(z, t)',
      caption: 'Тяните сцену: ось бокового цилиндра A₂(z,t) накручена на ствол как коническая спираль. Пунктир — прямая наклонная ось той же длины по высоте; розовая окружность наверху — след оси ρ(H) = H·tanα. Поперечный масштаб ×1.7.',
      controls: [
        { key: 'alphaDeg', label: 'α — наклон оси, °', min: 4, max: 20, step: 0.5, value: 10, fmt: function (v) { return (+v).toFixed(1) + '°'; } },
        { key: 'gamma1', label: 'Γ₁ — циркуляция ствола, м²/с', min: 15000, max: 45000, step: 500, value: 33000, fmt: function (v) { return Math.round(v).toLocaleString('ru-RU') + ' м²/с'; } },
        { key: 'phase', label: 'Фаза Ω_p·t, °', min: 0, max: 720, step: 5, value: 0, fmt: function (v) { return Math.round(v) + '°'; } },
        { key: 'sigma', type: 'seg', label: 'Рука винта σ', value: '1', options: [{ value: '1', label: '+1' }, { value: '-1', label: '−1' }] },
      ],
      camera: function () { return { yaw: -0.85, pitch: 0.14, dist: 3050, zc: 565, xy: 1.7 }; },
      draw: function (ctx, view, w, h, prm, time) {
        const p = mkParams(prm);
        const om = P.precessionOmega(p) || 1e-9;
        const t = (+prm.phase) * Math.PI / 180 / om;
        floorRadar(ctx, view, P.straightAxisOffset(p.H, p) * 1.15 + p.R1, '120,170,215', 0.18);
        envelopeWire(ctx, view, p, 0, { rings: 9, profiles: 12, alpha: 0.22 });
        drawTrunk(ctx, view, p.R1, p.H, { alpha: 0.55 });
        const rhoH = P.straightAxisOffset(p.H, p), aTop = P.screwAxis(p.H, t, p);
        ring(ctx, view, [0, 0, p.H], rhoH, null, '179,157,251', 1.2, 0.45, [4, 5]);
        polyline(ctx, view, [[0, 0, 0], [aTop.x, aTop.y, p.H]], 'rgba(179,157,251,1)', 1.4, 0.75, [6, 6]);
        helixDraw(ctx, view, p, t, { t: 0, alpha: 0.95 });
        tag(ctx, view, [aTop.x, aTop.y, p.H], 'A₂(H, t)', '255,206,140', 12, -14);
        tag(ctx, view, [0, 0, p.H * 0.3], 'R₁ = ' + fmt(p.R1, 4) + ' м', '154,230,251', 24, -4);
        tag(ctx, view, [P.straightAxisOffset(p.H * 0.6, p) * 0.5, 0, p.H * 0.6], 'ρ = z·tanα', '198,184,255', 14, -12);
        const zm = p.H * 0.78, am = P.screwAxis(zm, t, p);
        glowDot(ctx, view.p([am.x, am.y, zm]), 14, '255,180,84', 0.9);
      },
      readouts: function (prm) {
        const p = mkParams(prm);
        return [
          { v: fmt(P.helixWavenumber(p), 5) + ' рад/м', l: 'k_h = 2/(H·tanα)', cls: 'accent' },
          { v: fmt(P.helixWavenumber(p) * p.H, 4), l: 'k_h·H = 2/tanα' },
          { v: fmt(P.straightAxisOffset(p.H, p), 5) + ' м', l: 'ρ(H) = H·tanα', cls: 'cyan' },
          { v: fmt(P.helixLength(p), 5) + ' м', l: 'L_helix (замкнутая форма)' },
        ];
      },
    },

    cores: {
      title: 'Ядра · рост R_c(t) по закону 4νt',
      caption: 'Две трубки — ядра двух цилиндров. Голубая растёт из R₁ = 40 м, тёплая — боковое ядро с радиусом R_c2(z,t) = √(R_c2(z,0)² + 4νt). Пунктир на полу — начальный радиус ствола. Поперечный масштаб ×1.7.',
      controls: [
        { key: 't', label: 'Время t, с', min: 0, max: 60, step: 0.5, value: 23.93, fmt: function (v) { return (+v).toFixed(1) + ' с'; } },
        { key: 'nu', label: 'ν_eff — вязкость, м²/с', min: 0.2, max: 3, step: 0.1, value: 1, fmt: function (v) { return (+v).toFixed(1) + ' м²/с'; } },
        { key: 'alphaDeg', label: 'α — наклон оси, °', min: 4, max: 20, step: 0.5, value: 10, fmt: function (v) { return (+v).toFixed(1) + '°'; } },
      ],
      camera: function () { return { yaw: -0.85, pitch: 0.14, dist: 3050, zc: 565, xy: 1.7 }; },
      draw: function (ctx, view, w, h, prm, time) {
        const p = mkParams(prm), t = +prm.t, nu = +prm.nu;
        const rc1 = P.coreRadius(p.R1, nu, t);
        floorRadar(ctx, view, P.straightAxisOffset(p.H, p) + p.R2 * 1.5 + 20, '120,170,215', 0.16);
        envelopeWire(ctx, view, p, t, { rings: 8, profiles: 12, alpha: 0.14 });
        ring(ctx, view, [0, 0, 0], p.R1, null, '255,180,84', 1.3, 0.7, [5, 5]);
        const ax = [];
        for (let i = 0; i <= 20; i++) ax.push([0, 0, p.H * i / 20]);
        tube(ctx, view, ax, function () { return rc1; }, { color: 'rgba(95,211,243,1)', alpha: 0.24 });
        [0, p.H / 3, 2 * p.H / 3, p.H].forEach(function (z) { ring(ctx, view, [0, 0, z], rc1, null, '154,230,251', z === 0 || z === p.H ? 1.6 : 1.1, 0.8); });
        const pts = helixWorld(p, 0, 110);
        tube(ctx, view, pts, function (f) { return P.lateralCoreRadius(Math.max(p.H * f, 1e-6), p, t); }, { color: 'rgba(255,190,110,1)', alpha: 0.3 });
        helixDraw(ctx, view, p, 0, { t: t, tube: false, alpha: 0.9, width: 2.0 });
        const zm = p.H * 0.5, am = P.screwAxis(zm, 0, p), rc2m = P.lateralCoreRadius(zm, p, t);
        ring(ctx, view, [am.x, am.y, zm], rc2m, vnorm([P.straightAxisOffset(zm + 1, p) - am.rho, 0, 1]), '255,206,140', 1.3, 0.7);
        ring(ctx, view, [0, 0, zm], rc1, null, '154,230,251', 1.1, 0.55, [4, 4]);
        tag(ctx, view, [rc1, 0, zm], 'R_c1(t) = ' + fmt(rc1, 4) + ' м', '154,230,251', 12, 10);
        tag(ctx, view, [am.x, am.y, zm], 'R_c2(H/2, t) = ' + fmt(rc2m, 4) + ' м', '255,206,140', 14, -12);
      },
      readouts: function (prm) {
        const p = mkParams(prm), t = +prm.t, nu = +prm.nu;
        const rc1 = P.coreRadius(p.R1, nu, t);
        return [
          { v: fmt(rc1, 5) + ' м', l: 'R_c1(t) — ядро ствола', cls: 'cyan' },
          { v: fmt(P.lateralCoreRadius(p.H / 2, p, t), 5) + ' м', l: 'R_c2(H/2, t) — боковое ядро', cls: 'accent' },
          { v: fmt(P.lateralCoreRadius(p.H, p, t), 5) + ' м', l: 'R_c2(H, t) — облачная база' },
          { v: fmt(4 * nu * t, 5) + ' м²', l: 'прирост R_c1² = 4νt' },
        ];
      },
    },

    phase: {
      title: 'Фаза · бегущая спираль ψ(z, t)',
      caption: 'Спираль A₂(z,t) поворачивается вокруг ствола и одновременно «завинчивается» вверх: яркие бусины — гребни фазы ψ = 2πn, они бегут вверх со скоростью Ω_p / k_h. Фиолетовое кольцо — след витка на z = 0.72·H. Поперечный масштаб ×1.7.',
      controls: [
        { key: 'phase', label: 'Время Ω_p·t, °', min: 0, max: 720, step: 5, value: 0, fmt: function (v) { return Math.round(v) + '°'; } },
        { key: 'kappaW', label: 'κ_w — доля прецессии', min: 0.03, max: 0.2, step: 0.01, value: 0.08, fmt: function (v) { return (+v).toFixed(2); } },
        { key: 'gamma1', label: 'Γ₁ — циркуляция ствола, м²/с', min: 15000, max: 45000, step: 500, value: 33000, fmt: function (v) { return Math.round(v).toLocaleString('ru-RU') + ' м²/с'; } },
        { key: 'sigma', type: 'seg', label: 'Рука винта σ', value: '1', options: [{ value: '1', label: '+1 — правый' }, { value: '-1', label: '−1 — левый' }] },
      ],
      camera: function () { return { yaw: -0.85, pitch: 0.15, dist: 3050, zc: 565, xy: 1.7 }; },
      draw: function (ctx, view, w, h, prm, time) {
        const p = mkParams(prm);
        const ph = (+prm.phase) * Math.PI / 180;
        const om = P.precessionOmega(p) || 1e-9;
        const t = ph / om, kh = P.helixWavenumber(p);
        floorRadar(ctx, view, P.straightAxisOffset(p.H, p) * 1.15 + p.R1, '120,170,215', 0.18);
        envelopeWire(ctx, view, p, 0, { rings: 9, profiles: 12, alpha: 0.2 });
        drawTrunk(ctx, view, p.R1, p.H, { alpha: 0.55 });
        for (let n = 0; n < 8; n++) {
          const z = (ph + TAU * n) / kh;
          if (z < 0.03 * p.H || z > 0.97 * p.H) continue;
          const a = P.screwAxis(z, t, p);
          ring(ctx, view, [a.x, a.y, z], p.R1 * 0.45, null, '255,180,84', 1.3, 0.75, [3, 4]);
          glowDot(ctx, view.p([a.x, a.y, z]), 17, '255,196,120', 0.85);
        }
        helixDraw(ctx, view, p, t, { t: 0, alpha: 0.92 });
        const zm = 0.72 * p.H, am = P.screwAxis(zm, t, p);
        ring(ctx, view, [0, 0, zm], am.rho, null, '179,157,251', 1.2, 0.45, [3, 4]);
        orbitTrail(ctx, view, p, t, zm, { rgb: '179,157,251', span: 2.0 });
        glowDot(ctx, view.p([am.x, am.y, zm]), 18, '190,170,255', 0.95);
        tag(ctx, view, [am.x, am.y, zm], 'ψ = ' + fmt(am.psi, 4) + ' рад', '210,196,255', 14, -14);
        tag(ctx, view, [0, 0, p.H], 'гребни фазы бегут вверх', '255,206,140', 14, -10);
      },
      readouts: function (prm) {
        const p = mkParams(prm);
        const om = P.precessionOmega(p), kh = P.helixWavenumber(p);
        const zm = 0.72 * p.H, psi = p.handedness * (kh * zm - (+prm.phase) * Math.PI / 180);
        return [
          { v: fmt(om, 4) + ' рад/с', l: 'Ω_p = κ_w·Γ₁/(2πR₁²)', cls: 'cyan' },
          { v: fmt(P.wobblePeriod(p), 5) + ' с', l: 'T_wobble = 2π/Ω_p', cls: 'accent' },
          { v: fmt(om / kh, 4) + ' м/с', l: 'фазовая скорость Ω_p/k_h' },
          { v: fmt(psi, 4) + ' рад', l: 'ψ на z = 0.72·H' },
        ];
      },
    },

    envelope: {
      title: 'Конверт · воронка R_env(z, t)',
      caption: 'Конверт — тело вращения радиуса R_env(z,t) = max(R₁, z·tanα + R_c2(z,t)). Сетка показывает, что намотка не раздувает конус: наклон остаётся tanα. Внутри — ствол и боковое ядро. Поперечный масштаб ×1.7.',
      controls: [
        { key: 'alphaDeg', label: 'α — наклон боковой оси, °', min: 4, max: 20, step: 0.5, value: 10, fmt: function (v) { return (+v).toFixed(1) + '°'; } },
        { key: 't', label: 'Время t, с', min: 0, max: 60, step: 1, value: 0, fmt: function (v) { return Math.round(v) + ' с'; } },
        { key: 'nu', label: 'ν_eff — вязкость, м²/с', min: 0.2, max: 3, step: 0.1, value: 1, fmt: function (v) { return (+v).toFixed(1) + ' м²/с'; } },
      ],
      camera: function () { return { yaw: -0.85, pitch: 0.18, dist: 3050, zc: 565, xy: 1.7 }; },
      draw: function (ctx, view, w, h, prm, time) {
        const p = mkParams(prm), t = +prm.t;
        const rTop = P.envelope(p.H, p, t);
        floorRadar(ctx, view, rTop * 1.08, '120,170,215', 0.18);
        envelopeWire(ctx, view, p, t, { rings: 14, profiles: 18, alpha: 0.5 });
        drawTrunk(ctx, view, p.R1, p.H, { alpha: 0.55 });
        helixDraw(ctx, view, p, 0, { t: t, tubeAlpha: 0.16, alpha: 0.5, width: 1.6 });
        ring(ctx, view, [0, 0, p.H], rTop, null, '255,196,120', 2.0, 0.95);
        const zq = p.H * 0.58, rq = P.envelope(zq, p, t);
        tag(ctx, view, [rq * Math.cos(-0.6), rq * Math.sin(-0.6), zq], 'R_env = ' + fmt(rq, 4) + ' м', '255,206,140', 12, -8);
        tag(ctx, view, [0, 0, p.H], 'R_env(H) = ' + fmt(rTop, 4) + ' м', '255,206,140', 16, -14);
        tag(ctx, view, [p.R1, 0, p.H * 0.2], 'R₁ = ' + fmt(p.R1, 4) + ' м', '154,230,251', 26, 0);
      },
      readouts: function (prm) {
        const p = mkParams(prm), t = +prm.t;
        return [
          { v: fmt(P.envelope(p.H, p, t), 5) + ' м', l: 'R_env(H, t) — облачная база', cls: 'accent' },
          { v: fmt(P.tanAlpha(p), 4), l: 'tan α — инвариант намотки' },
          { v: fmt(P.helixLength(p), 5) + ' м', l: 'L_helix — длина спиральной оси', cls: 'cyan' },
          { v: fmt(P.straightAxisLength(p), 5) + ' м', l: 'H/cosα — прямая наклонная ось' },
        ];
      },
    },

    corkscrew: {
      title: 'Шнек целиком · пять объектов в одной сцене',
      caption: 'Полная сборка: ствол, конверт, спиральная ось A₂(z,t), боковое ядро R_c2(z,t) и бегущая фаза ψ. Всё построено замкнутыми формами: k_h = 2/(H·tanα), ψ = σ(k_h z − Ω_p t), R_env = max(R₁, |A₂| + R_c2). Поперечный масштаб ×1.7.',
      controls: [
        { key: 'alphaDeg', label: 'α — наклон боковой оси, °', min: 4, max: 20, step: 0.5, value: 10, fmt: function (v) { return (+v).toFixed(1) + '°'; } },
        { key: 'phase', label: 'Фаза Ω_p·t, °', min: 0, max: 720, step: 5, value: 0, fmt: function (v) { return Math.round(v) + '°'; } },
        { key: 't', label: 'Время ядер t, с', min: 0, max: 60, step: 0.5, value: 0, fmt: function (v) { return (+v).toFixed(1) + ' с'; } },
        { key: 'sigma', type: 'seg', label: 'Рука винта σ', value: '1', options: [{ value: '1', label: '+1 — правый' }, { value: '-1', label: '−1 — левый' }] },
      ],
      camera: function () { return { yaw: -0.85, pitch: 0.15, dist: 3150, zc: 570, xy: 1.7 }; },
      draw: function (ctx, view, w, h, prm, time) {
        const p = mkParams(prm);
        const om = P.precessionOmega(p) || 1e-9;
        const ph = (+prm.phase) * Math.PI / 180;
        const tp = ph / om, tc = +prm.t, kh = P.helixWavenumber(p);
        const rTop = P.envelope(p.H, p, tc);
        floorRadar(ctx, view, rTop * 1.08, '120,170,215', 0.2);
        envelopeWire(ctx, view, p, tc, { rings: 11, profiles: 14, alpha: 0.3 });
        drawTrunk(ctx, view, p.R1, p.H, { alpha: 0.6 });
        for (let n = 0; n < 8; n++) {
          const z = (ph + TAU * n) / kh;
          if (z < 0.04 * p.H || z > 0.96 * p.H) continue;
          const a = P.screwAxis(z, tp, p);
          glowDot(ctx, view.p([a.x, a.y, z]), 15, '255,196,120', 0.8);
        }
        helixDraw(ctx, view, p, tp, { t: tc, alpha: 0.95 });
        const zm = 0.72 * p.H, am = P.screwAxis(zm, tp, p);
        ring(ctx, view, [0, 0, zm], am.rho, null, '179,157,251', 1.2, 0.42, [3, 4]);
        orbitTrail(ctx, view, p, tp, zm, { rgb: '179,157,251', span: 1.6, n: 40 });
        glowDot(ctx, view.p([am.x, am.y, zm]), 18, '190,170,255', 0.95);
        tag(ctx, view, [am.x, am.y, zm], 'A₂(z, t)', '210,196,255', 14, -12);
        tag(ctx, view, [0, 0, p.H], 'H = ' + Math.round(p.H) + ' м · R_env = ' + fmt(rTop, 4) + ' м', '255,206,140', 16, -14);
        tag(ctx, view, [p.R1, 0, p.H * 0.2], 'R₁ = ' + fmt(p.R1, 4) + ' м', '154,230,251', 28, 0);
      },
      readouts: function (prm) {
        const p = mkParams(prm);
        const wm = P.maxPumping(p, 0);
        return [
          { v: fmt(P.precessionOmega(p), 5) + ' рад/с', l: 'Ω_p — прецессия', cls: 'cyan' },
          { v: fmt(P.wobblePeriod(p), 5) + ' с', l: 'T_wobble', cls: 'accent' },
          { v: fmt(P.helixLength(p), 5) + ' м', l: 'L_helix' },
          { v: fmt(P.envelope(p.H, p, +prm.t), 5) + ' м', l: 'R_env(H, t)' },
          { v: fmt(wm.w, 5) + ' м/с', l: 'w_cs,max при z/H = ' + wm.zOverH.toFixed(3) },
        ];
      },
    },

    t2: {
      title: 'T2 · два цилиндра и их конверт на трёх этажах',
      caption: 'Три горизонтальных среза z/H = 0.12, 0.50, 0.88. На каждом — диск ствола R₁ (голубой), диск бокового ядра R_c2(z,t) (бирюзовый), общий конверт R_env(z,t) (оранжевый пунктир) и плечо |A₂| = z·tanα (сиреневый пунктир). Поперечный масштаб ×1.7.',
      controls: [
        { key: 'alphaDeg', label: 'α — наклон оси, °', min: 4, max: 20, step: 0.5, value: 10, fmt: function (v) { return (+v).toFixed(1) + '°'; } },
        { key: 't', label: 'Время t, с', min: 0, max: 60, step: 1, value: 0, fmt: function (v) { return Math.round(v) + ' с'; } },
        { key: 'nu', label: 'ν_eff — вязкость, м²/с', min: 0.2, max: 3, step: 0.1, value: 1, fmt: function (v) { return (+v).toFixed(1) + ' м²/с'; } },
      ],
      camera: function () { return { yaw: -0.85, pitch: 0.33, dist: 3150, zc: 545, xy: 1.7 }; },
      draw: function (ctx, view, w, h, prm, time) {
        const p = mkParams(prm), t = +prm.t;
        floorRadar(ctx, view, P.straightAxisOffset(p.H, p) + p.R2 * 1.6 + 10, '120,170,215', 0.16);
        envelopeWire(ctx, view, p, t, { rings: 7, profiles: 10, alpha: 0.17 });
        polyline(ctx, view, [[0, 0, 0], [0, 0, p.H]], 'rgba(130,220,250,1)', 1.3, 0.6, [5, 6]);
        helixDraw(ctx, view, p, 0, { t: t, tube: false, alpha: 0.5, width: 1.4 });
        [0.12, 0.5, 0.88].forEach(function (f) {
          const z = f * p.H, a = P.screwAxis(z, 0, p);
          const rc2 = P.lateralCoreRadius(z, p, t), renv = P.envelope(z, p, t);
          disk(ctx, view, [0, 0, z], p.R1, 'rgba(95,211,243,0.10)', '154,230,251', 1.8, 0.95);
          disk(ctx, view, [a.x, a.y, z], rc2, 'rgba(94,234,212,0.13)', '94,234,212', 1.7, 0.95);
          ring(ctx, view, [0, 0, z], renv, null, '255,180,84', 1.6, 0.9, [6, 5]);
          polyline(ctx, view, [[0, 0, z], [a.x, a.y, z]], 'rgba(179,157,251,1)', 1.2, 0.65, [4, 4]);
          glowDot(ctx, view.p([a.x, a.y, z]), 8, '255,180,84', 0.9);
          tag(ctx, view, [renv * Math.cos(2.45), renv * Math.sin(2.45), z], 'z/H = ' + f.toFixed(2) + ' · ' + Math.round(z) + ' м', '255,206,140', -10, -12);
        });
      },
      readouts: function (prm) {
        const p = mkParams(prm), t = +prm.t, zm = p.H / 2;
        return [
          { v: fmt(P.straightAxisOffset(zm, p), 5) + ' м', l: '|A₂| = z·tanα на H/2', cls: 'cyan' },
          { v: fmt(P.lateralCoreRadius(zm, p, t), 5) + ' м', l: 'R_c2(H/2, t)' },
          { v: fmt(P.envelope(zm, p, t), 5) + ' м', l: 'R_env(H/2, t)', cls: 'accent' },
          { v: fmt(P.envelope(p.H, p, t), 5) + ' м', l: 'R_env(H, t) — база' },
        ];
      },
    },

    w: {
      title: 'W · прецессия оси вокруг ствола',
      caption: 'Ось на высоте z = 0.72·H обходит ствол по окружности радиуса ρ(z) с частотой Ω_p = κ_w·Γ₁/(2πR₁²). След показывает последний оборот, дуга со стрелкой — направление прецессии. Поперечный масштаб ×1.7.',
      controls: [
        { key: 'phase', label: 'Фаза Ω_p·t, °', min: 0, max: 720, step: 5, value: 0, fmt: function (v) { return Math.round(v) + '°'; } },
        { key: 'kappaW', label: 'κ_w — доля прецессии', min: 0.03, max: 0.2, step: 0.01, value: 0.08, fmt: function (v) { return (+v).toFixed(2); } },
        { key: 'gamma1', label: 'Γ₁ — циркуляция ствола, м²/с', min: 15000, max: 45000, step: 500, value: 33000, fmt: function (v) { return Math.round(v).toLocaleString('ru-RU') + ' м²/с'; } },
        { key: 'r1', label: 'R₁ — радиус ствола, м', min: 20, max: 80, step: 1, value: 40, fmt: function (v) { return Math.round(v) + ' м'; } },
        { key: 'sigma', type: 'seg', label: 'Рука винта σ', value: '1', options: [{ value: '1', label: '+1' }, { value: '-1', label: '−1' }] },
      ],
      camera: function () { return { yaw: -0.85, pitch: 0.16, dist: 3050, zc: 565, xy: 1.7 }; },
      draw: function (ctx, view, w, h, prm, time) {
        const p = mkParams(prm);
        const om = P.precessionOmega(p) || 1e-9, ph = (+prm.phase) * Math.PI / 180, t = ph / om;
        floorRadar(ctx, view, P.straightAxisOffset(p.H, p) * 1.15 + p.R1, '120,170,215', 0.18);
        envelopeWire(ctx, view, p, 0, { rings: 9, profiles: 12, alpha: 0.18 });
        drawTrunk(ctx, view, p.R1, p.H, { alpha: 0.6, ringStep: 200 });
        helixDraw(ctx, view, p, t, { t: 0, tubeAlpha: 0.18, alpha: 0.65, width: 1.7 });
        const zm = 0.72 * p.H, am = P.screwAxis(zm, t, p), rho = am.rho;
        ring(ctx, view, [0, 0, zm], rho, null, '179,157,251', 1.3, 0.5, [3, 4]);
        orbitTrail(ctx, view, p, t, zm, { rgb: '179,157,251', span: 2.2, n: 64 });
        // direction arc with an arrow
        if (rho > 1) {
          const arc = [], rr = rho * 1.22;
          for (let i = 0; i <= 22; i++) {
            const ang = am.psi + p.handedness * (-1.05 + 1.05 * i / 22);
            arc.push([rr * Math.cos(ang), rr * Math.sin(ang), zm]);
          }
          polyline(ctx, view, arc, 'rgba(255,180,84,1)', 2, 0.85);
          const a1 = arc[20], a2 = arc[22];
          arrow3(ctx, view, a1, [a2[0] + (a2[0] - a1[0]) * 0.9, a2[1] + (a2[1] - a1[1]) * 0.9, zm], '255,180,84', 2, 0.9);
        }
        glowDot(ctx, view.p([am.x, am.y, zm]), 18, '190,170,255', 0.95);
        tag(ctx, view, [am.x, am.y, zm], 'Ω_p = ' + fmt(om, 4) + ' рад/с', '210,196,255', 14, -14);
        tag(ctx, view, [0, 0, p.H], 'T_wobble = ' + fmt(P.wobblePeriod(p), 5) + ' с', '255,206,140', 14, -10);
      },
      readouts: function (prm) {
        const p = mkParams(prm);
        const ladder = P.phiLadder(p).map(function (x) { return fmt(x.wobblePeriod, 4); }).join(' / ');
        return [
          { v: fmt(P.precessionOmega(p), 5) + ' рад/с', l: 'Ω_p = κ_w·Γ₁/(2πR₁²)', cls: 'cyan' },
          { v: fmt(P.wobblePeriod(p), 5) + ' с', l: 'T_wobble = 2π/Ω_p', cls: 'accent' },
          { v: fmt(P.trembleFrequency(p), 4) + ' рад/с', l: 'ω_t = 6Ω_p — тремор' },
          { v: fmt(P.flexuralWaveFrequency(p), 4) + ' рад/с', l: 'ω_w = 0.8Ω_p — изгиб' },
          { v: ladder + ' с', l: 'T_wobble на φ-лестнице: 1 / φ / φ²' },
        ];
      },
    },

    k: {
      title: 'K · изгибная волна Кельвина на стволе',
      caption: 'Змеиная волна η(z,t) = A_s·d₀(z)·sin(k_s z − ω_w t), k_s = πk/H, A_s = 0.10, ω_w = 0.8Ω_p. Для наглядности ω_w ускорена ×5. Сиреневые точки — узлы волны, штриховая линия — прямая ось ствола.',
      controls: [
        { key: 'alphaDeg', label: 'α — наклон оси, ° (двигает n_res)', min: 4, max: 20, step: 0.5, value: 10, fmt: function (v) { return (+v).toFixed(1) + '°'; } },
        { key: 'mode', type: 'seg', label: 'Мода k', value: '2', options: [{ value: '1', label: 'k = 1' }, { value: '2', label: 'k = 2' }, { value: '3', label: 'k = 3' }, { value: '4', label: 'k = 4' }] },
      ],
      camera: function () { return { yaw: -0.85, pitch: 0.15, dist: 3050, zc: 565, xy: 1.7 }; },
      motion: function (prm, time) {
        const p = mkParams(prm), k = +prm.mode;
        return { wave: { a: P.A_SNAKE * 2 * P.tanAlpha(p), ks: Math.PI * k / p.H, om: P.flexuralWaveFrequency(p) * 5, t: time } };
      },
      draw: function (ctx, view, w, h, prm, time) {
        const p = mkParams(prm), k = +prm.mode, ta = P.tanAlpha(p);
        const ks = Math.PI * k / p.H, omW = P.flexuralWaveFrequency(p) * 5;
        const amp = function (z) { return P.A_SNAKE * 2 * z * ta; };
        const disp = function (z, tt) { return amp(z) * Math.sin(ks * z - omW * tt); };
        const fg = Math.cos(ks * p.H - omW * time);
        const Rmax = P.straightAxisOffset(p.H, p) * 1.1 + p.R1;
        floorRadar(ctx, view, Rmax, '120,170,215', 0.16);
        envelopeWire(ctx, view, p, 0, { rings: 8, profiles: 10, alpha: 0.13 });
        polyline(ctx, view, [[0, 0, 0], [0, 0, p.H]], 'rgba(130,220,250,1)', 1.3, 0.5, [6, 6]);
        const N = 140, pts = [];
        for (let i = 0; i <= N; i++) { const z = p.H * i / N; pts.push([disp(z, time), 0, z]); }
        const Rt = p.R1 * 0.6;
        tube(ctx, view, pts, function () { return Rt; }, { color: 'rgba(95,211,243,1)', alpha: 0.16 });
        for (let z = 0; z <= p.H + 1; z += 100) {
          const dx = (amp(z + 1) * Math.sin(ks * (z + 1) - omW * time) - amp(z - 1) * Math.sin(ks * (z - 1) - omW * time)) / 2;
          const ax = vnorm([dx, 0, 1]);
          ring(ctx, view, [disp(z, time), 0, z], Rt, ax, '95,211,243', 1.1, 0.45);
        }
        for (let i = 0; i < N; i++) {
          const a = view.p(pts[i]), b = view.p(pts[i + 1]); if (!a || !b) continue;
          ctx.save(); ctx.strokeStyle = 'rgba(255,206,140,1)'; ctx.globalAlpha = 0.92 * fogOf(view, { d: (a.d + b.d) / 2 }); ctx.lineWidth = 2.2; ctx.lineCap = 'round';
          ctx.beginPath(); ctx.moveTo(a.x, a.y); ctx.lineTo(b.x, b.y); ctx.stroke(); ctx.restore();
        }
        for (let n = 0; n <= k; n++) {
          const zn = (Math.PI * n + omW * time) / ks;
          if (zn < 0.01 * p.H || zn > 0.99 * p.H) continue;
          glowDot(ctx, view.p([0, 0, zn]), 9, '179,157,251', 0.9);
        }
        tag(ctx, view, [disp(p.H, time), 0, p.H], 'k = ' + k + ' · ω_k = ' + fmt(P.kelvinLiaOmega(k), 4) + ' рад/с', '255,206,140', 12, -14);
        if (k === 1) tag(ctx, view, [0, 0, p.H * 0.34], 'основная мода', '154,230,251', 22, 0);
      },
      readouts: function (prm) {
        const p = mkParams(prm), k = +prm.mode;
        return [
          { v: fmt(P.kelvinLiaOmega(k), 5) + ' рад/с', l: 'ω_k — мода k = ' + k, cls: 'cyan' },
          { v: fmt(P.kelvinLiaOmega(1), 5) + ' рад/с', l: 'ω₁ — основная мода' },
          { v: fmt(P.braggResonanceKelvin(p), 5), l: 'n_res = 2/(π tanα)', cls: 'accent' },
          { v: fmt(P.kelvinQualityFactor(P.GAMMA_PI_CERTIFIED), 5), l: 'Q₁ = ω₁ / γ_π' },
        ];
      },
    },

    h: {
      title: 'H · хирость: вращение превращается в тягу',
      caption: 'Цвет спирали — хирость χ(z) = sinβ·cosβ (сиреневый — мало, оранжевый — максимум ½ на H/2). На выбранной высоте z* — живые векторы: касательный u_θ2 (голубой) и осевой насос w_cs = σ·χ·u_θ2 (оранжевый). Поперечный масштаб ×1.7.',
      controls: [
        { key: 'zfrac', label: 'Высота среза z/H', min: 0.05, max: 0.95, step: 0.01, value: 0.42, fmt: function (v) { return (+v).toFixed(2); } },
        { key: 'gamma1', label: 'Γ₁ — циркуляция ствола, м²/с', min: 15000, max: 45000, step: 500, value: 33000, fmt: function (v) { return Math.round(v).toLocaleString('ru-RU') + ' м²/с'; } },
        { key: 'sigma', type: 'seg', label: 'Рука винта σ', value: '1', options: [{ value: '1', label: '+1 — вверх' }, { value: '-1', label: '−1 — вниз' }] },
      ],
      camera: function () { return { yaw: -0.85, pitch: 0.15, dist: 3050, zc: 565, xy: 1.7 }; },
      motion: function (prm, time) {
        const p = mkParams(prm);
        return { spin: -p.handedness * P.precessionOmega(p) * time * 1.2 };
      },
      draw: function (ctx, view, w, h, prm, time) {
        const p = mkParams(prm), t = time * 1.2;
        floorRadar(ctx, view, P.straightAxisOffset(p.H, p) * 1.15 + p.R1, '120,170,215', 0.16);
        envelopeWire(ctx, view, p, 0, { rings: 8, profiles: 10, alpha: 0.14 });
        drawTrunk(ctx, view, p.R1, p.H, { alpha: 0.42, ringStep: 200 });
        helixDraw(ctx, view, p, t, {
          t: 0, alpha: 0.95, width: 2.4,
          colorOf: function (f) {
            const chi = P.chirality(Math.max(p.H * f, 1e-6), p), s = clamp(chi * 2, 0, 1);
            return Math.round(179 + 76 * s) + ',' + Math.round(157 + 23 * s) + ',' + Math.round(251 - 167 * s);
          },
        });
        const zs = clamp(+prm.zfrac, 0.03, 0.97) * p.H, a = P.screwAxis(zs, t, p), rho = a.rho;
        const rc2 = P.lateralCoreRadius(zs, p, 0);
        const uTh2 = P.lambOseenPeak(P.gamma2(p), rc2).vPeak;
        const wcs = P.pumpingVelocity(zs, p, 0);
        ring(ctx, view, [0, 0, zs], p.R1, null, '179,157,251', 1.2, 0.5, [4, 4]);
        ring(ctx, view, [0, 0, zs], rho, null, '179,157,251', 1.0, 0.32, [2, 5]);
        const tx = -Math.sin(a.psi) * p.handedness, ty = Math.cos(a.psi) * p.handedness;
        const Lu = Math.max(p.R1 * 1.7 * (uTh2 / 83.8), 8);
        const Lw = (wcs / 33.726) * p.H * 0.24;
        arrow3(ctx, view, [a.x, a.y, zs], [a.x + tx * Lu, a.y + ty * Lu, zs], '95,211,243', 2.4, 0.95);
        if (Math.abs(Lw) > 1) arrow3(ctx, view, [a.x, a.y, zs], [a.x, a.y, zs + Lw], '255,180,84', 2.6, 0.95);
        glowDot(ctx, view.p([a.x, a.y, zs]), 18, '255,196,120', 0.95);
        tag(ctx, view, [a.x + tx * Lu, a.y + ty * Lu, zs], 'u_θ2 = ' + fmt(uTh2, 4) + ' м/с', '154,230,251', 10, 12);
        if (Math.abs(Lw) > 1) tag(ctx, view, [a.x, a.y, zs + Lw], 'w_cs = ' + fmt(wcs, 4) + ' м/с', '255,206,140', 12, -12);
        tag(ctx, view, [0, 0, p.H], 'z/H = ' + (+prm.zfrac).toFixed(2) + ' · χ = ' + fmt(P.chirality(zs, p), 4), '255,206,140', 14, -12);
      },
      readouts: function (prm) {
        const p = mkParams(prm), zs = clamp(+prm.zfrac, 0.03, 0.97) * p.H;
        const rc2 = P.lateralCoreRadius(zs, p, 0);
        return [
          { v: fmt(P.chirality(zs, p), 5), l: 'χ(z*) = sinβ·cosβ', cls: 'accent' },
          { v: fmt(P.thrustRatio(zs, p), 5), l: 'cotβ(z*) = 2z/H — тяга/снос', cls: 'cyan' },
          { v: fmt(P.pumpingVelocity(zs, p, 0), 5) + ' м/с', l: 'w_cs(z*) — осевой насос' },
          { v: fmt(P.lambOseenPeak(P.gamma2(p), rc2).vPeak, 5) + ' м/с', l: 'u_θ2(z*) — пик бокового ядра' },
          { v: fmt(P.meanChirality(), 5), l: '⟨χ⟩ = ln 5 / 4 по всей высоте' },
        ];
      },
    },

  };

  /* ---------------- mount ---------------- */
  function roHtml(items) {
    return items.map(function (r) {
      return '<div class="ro ' + (r.cls || '') + '"><b>' + r.v + '</b><span>' + r.l + '</span></div>';
    }).join('');
  }

  function mount(host, id) {
    const spec = SCENES[id];
    if (!spec) return null;
    host.innerHTML = '';
    const root = el('section', 'studio');
    root.dataset.studio = id;
    const head = el('div', 'studio-head',
      '<div><div class="studio-kicker">3D-конструктор модуля</div><h2>' + spec.title + '</h2></div>' +
      '<div class="studio-badge"><i></i>LIVE · 3D</div>');
    const wrap = el('div', 'studio-canvas-wrap');
    const stage = el('div', 'studio-stage');
    const cvBg = document.createElement('canvas');
    cvBg.className = 'studio-layer studio-bg';
    cvBg.setAttribute('aria-hidden', 'true');
    const cvGl = document.createElement('canvas');
    cvGl.className = 'studio-layer studio-gl';
    cvGl.setAttribute('aria-hidden', 'true');
    const cv = document.createElement('canvas');
    cv.className = 'studio-canvas';
    cv.setAttribute('aria-label', 'Живой 3D-конструктор: ' + spec.title);
    stage.appendChild(cvBg); stage.appendChild(cvGl); stage.appendChild(cv);
    wrap.appendChild(stage);
    wrap.appendChild(el('div', 'studio-hint', 'тяните — поворот · колесо — зум · двойной клик — сброс'));
    const ppEl = el('div', 'studio-passport', '');
    const roEl = el('div', 'studio-readouts');
    const ctl = el('div', 'studio-controls');
    root.appendChild(head); root.appendChild(wrap); root.appendChild(ppEl); root.appendChild(roEl); root.appendChild(ctl);
    if (spec.caption) root.appendChild(el('div', 'studio-cap', spec.caption));
    host.appendChild(root);

    const prm = {};
    (spec.controls || []).forEach(function (c) { prm[c.key] = c.value; });
    const bgCtx = cvBg.getContext('2d');
    const ctx = cv.getContext('2d');
    const reduced = global.matchMedia && global.matchMedia('(prefers-reduced-motion: reduce)').matches;

    let W = 0, H = 0, dpr = 1;
    let yaw = 0, pitch = 0.14, zoom = 1;
    let time = 0, lastTs = 0, raf = 0, visible = true, dragging = false, auto = !reduced, destroyed = false;
    let roTimer = 0;

    /* ---- Sculta solids layer: live WASM bodies under the vector scheme ---- */
    const solidDefs = !!(global.FBSolids && global.FBMesh3D && global.FBBridge && global.FBSolids.has(id));
    let glr = null, solidParts = null, solidKey = '', solidWant = '', solidStamp = 0, solidStats = null, solidErr = null;
    let solidFade = 1, engineState = solidDefs ? global.FBBridge.state() : 'none';
    if (solidDefs) {
      try { glr = global.FBMesh3D.create(cvGl); } catch (err) { console.warn('mesh3d: ' + err.message); glr = null; }
      if (!glr) cvGl.style.display = 'none';
      global.FBBridge.onState(function (s) { engineState = s; updatePassport(); });
    }

    function fmtNum(v) { return Math.round(v).toLocaleString('ru-RU'); }
    function plural(k, one, few, many) {
      const m10 = k % 10, m100 = k % 100;
      if (m10 === 1 && m100 !== 11) return one;
      if (m10 >= 2 && m10 <= 4 && (m100 < 12 || m100 > 14)) return few;
      return many;
    }
    function updatePassport() {
      if (!ppEl) return;
      if (!solidDefs) { ppEl.innerHTML = ''; return; }
      if (!glr) {
        ppEl.innerHTML = '<span class="pp-chip err">WebGL недоступен</span><span class="pp-note">объёмные тела не рисуются — схема работает линиями.</span>';
        return;
      }
      if (solidErr) {
        ppEl.innerHTML = '<span class="pp-chip err">Sculta</span><span class="pp-note">тело не собрано: ' + String(solidErr.message || solidErr).replace(/[<>]/g, '').slice(0, 120) + '</span>';
        return;
      }
      if (solidStats) {
        const st = solidStats;
        const ok = st.closed === st.total;
        ppEl.title = 'Тела собраны движком Sculta (WASM) из замкнутых форм: ' + st.parts.join(', ');
        ppEl.innerHTML = '<span class="pp-chip on">Sculta WASM</span>' +
          '<span class="pp-txt"><b>' + st.total + '</b> ' + plural(st.total, 'тело', 'тела', 'тел') + ' · <b>' + fmtNum(st.tris) + '</b> тр · ' +
          (ok ? 'все замкнуты (watertight)' : 'замкнуты ' + st.closed + '/' + st.total) + ' · сборка <b>' + st.ms + '</b> мс</span>';
        return;
      }
      if (engineState === 'failed') {
        ppEl.innerHTML = '<span class="pp-chip err">Sculta: без WASM</span><span class="pp-note">откройте страницу через http-сервер (python3 -m http.server) — тогда появятся объёмные тела; схема работает и так.</span>';
        return;
      }
      ppEl.innerHTML = '<span class="pp-chip">Sculta WASM</span><span class="pp-note">загрузка движка и сборка тел…</span>';
    }
    function startBuild(k) {
      if (k === solidKey || !solidDefs || !glr) return;
      let script = '';
      try { script = global.FBSolids.script(id, prm); } catch (err) { console.warn(err); return; }
      if (!script) return;
      solidKey = k;
      global.FBBridge.build(script, k).then(function (res) {
        if (destroyed || solidKey !== k) return;
        solidParts = res.parts; solidStats = res.stats; solidErr = null; solidFade = 0;
        glr.set(res.parts);
        updatePassport();
      }).catch(function (err) {
        if (destroyed) return;
        engineState = global.FBBridge.state();
        if (engineState !== 'failed') solidErr = err;
        console.warn('sculta build failed: ' + (err && err.message));
        updatePassport();
      });
    }

    function resetCam() {
      const c = spec.camera(prm);
      yaw = c.yaw; pitch = c.pitch; zoom = 1; auto = !reduced;
    }
    resetCam();

    function resize() {
      const rc = stage.getBoundingClientRect();
      const w = Math.max(260, rc.width), h = Math.max(200, rc.height);
      dpr = Math.min(global.devicePixelRatio || 1, 2);
      if (W !== w || H !== h) {
        W = w; H = h;
        [cvBg, cvGl, cv].forEach(function (c) { c.width = Math.round(w * dpr); c.height = Math.round(h * dpr); });
      }
    }

    function paint() {
      if (W < 10) return;
      bgCtx.setTransform(dpr, 0, 0, dpr, 0, 0);
      bgCtx.clearRect(0, 0, W, H);
      backdrop(bgCtx, W, H, time);
      const c = spec.camera(prm);
      if (glr) {
        if (solidParts && solidParts.length) {
          const mo = spec.motion ? spec.motion(prm, time) : null;
          glr.draw({
            w: W, h: H, yaw: yaw, pitch: pitch, zoom: zoom, dist: c.dist, zc: c.zc, xy: c.xy || 1,
            spin: mo && mo.spin ? mo.spin : 0, wave: mo && mo.wave ? mo.wave : null, fade: solidFade,
          });
        } else {
          glr.clear();
        }
      }
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.clearRect(0, 0, W, H);
      const view = makeView(W, H, { yaw: yaw, pitch: pitch, dist: c.dist, zc: c.zc, xy: c.xy || 1, zoom: zoom });
      try { spec.draw(ctx, view, W, H, prm, time); } catch (err) { console.error('studio ' + id + ' failed', err); }
      glass(ctx, W, H);
    }

    function refreshReadouts() {
      if (!roEl) return;
      try { roEl.innerHTML = roHtml(spec.readouts(prm)); } catch (err) { console.error(err); }
    }

    function loop(ts) {
      if (destroyed) return;
      raf = global.requestAnimationFrame(loop);
      if (!visible || document.hidden) { lastTs = 0; return; }
      const dt = lastTs ? Math.min(0.05, (ts - lastTs) / 1000) : 0;
      lastTs = ts;
      resize();
      time += dt;
      if (auto && !dragging) yaw += dt * 0.055;
      if (solidDefs && glr && engineState !== 'failed' && !solidErr) {
        let k = '';
        try { k = global.FBSolids.key(id, prm); } catch (err) { k = ''; }
        if (k && k !== solidKey && k !== solidWant) { solidWant = k; solidStamp = time; }
        if (solidWant && time - solidStamp >= 0.12) { const kk = solidWant; solidWant = ''; startBuild(kk); }
      }
      if (solidFade < 1) solidFade = Math.min(1, solidFade + dt / 0.28);
      paint();
      roTimer += dt;
      if (roTimer > 0.3) { roTimer = 0; refreshReadouts(); }
    }

    /* controls */
    (spec.controls || []).forEach(function (c) {
      if (c.type === 'seg') {
        const row = el('div', 'seg-row');
        row.appendChild(el('span', '', c.label));
        const seg = el('div', 'seg');
        c.options.forEach(function (o) {
          const bt = el('button', '', o.label); bt.type = 'button';
          bt.classList.toggle('on', String(prm[c.key]) === String(o.value));
          bt.addEventListener('click', function () {
            prm[c.key] = o.value;
            Array.prototype.forEach.call(seg.children, function (x) { x.classList.toggle('on', x === bt); });
            refreshReadouts();
          });
          seg.appendChild(bt);
        });
        row.appendChild(seg);
        ctl.appendChild(row);
      } else {
        const wrapEl = el('div', 'param');
        const outFmt = c.fmt || function (v) { return String(v); };
        wrapEl.appendChild(el('div', 'param-head', '<label>' + c.label + '</label><output>' + outFmt(prm[c.key]) + '</output>'));
        const inp = document.createElement('input');
        inp.type = 'range'; inp.min = c.min; inp.max = c.max; inp.step = c.step; inp.value = prm[c.key];
        inp.setAttribute('aria-label', c.label);
        inp.addEventListener('input', function () {
          prm[c.key] = parseFloat(inp.value);
          const o = wrapEl.querySelector('output');
          if (o) o.textContent = outFmt(prm[c.key]);
          refreshReadouts();
        });
        wrapEl.appendChild(inp);
        ctl.appendChild(wrapEl);
      }
    });

    /* pointer orbit */
    let lastX = 0, lastY = 0;
    cv.addEventListener('pointerdown', function (e) {
      dragging = true; auto = false; lastX = e.clientX; lastY = e.clientY;
      cv.classList.add('dragging');
      try { cv.setPointerCapture(e.pointerId); } catch (err) { /* ignore */ }
    });
    cv.addEventListener('pointermove', function (e) {
      if (!dragging) return;
      yaw += (e.clientX - lastX) * 0.008;
      pitch = clamp(pitch - (e.clientY - lastY) * 0.005, -0.03, 1.15);
      lastX = e.clientX; lastY = e.clientY;
    });
    const endDrag = function () { dragging = false; cv.classList.remove('dragging'); };
    cv.addEventListener('pointerup', endDrag);
    cv.addEventListener('pointercancel', endDrag);
    cv.addEventListener('dblclick', function () { resetCam(); });
    cv.addEventListener('wheel', function (e) {
      e.preventDefault();
      zoom = clamp(zoom * (e.deltaY > 0 ? 0.92 : 1.085), 0.6, 1.9);
    }, { passive: false });

    let ro = null, io = null;
    if (global.ResizeObserver) {
      ro = new ResizeObserver(function () { resize(); });
      ro.observe(wrap);
    }
    if (global.IntersectionObserver) {
      io = new IntersectionObserver(function (entries) {
        visible = entries.some(function (en) { return en.isIntersecting; });
      }, { rootMargin: '120px 0px' });
      io.observe(root);
    }
    resize();
    refreshReadouts();
    if (solidDefs) {
      updatePassport();
      if (glr) global.FBBridge.load().catch(function () { /* passport shows the state */ });
    }
    raf = global.requestAnimationFrame(loop);

    return {
      id: id,
      root: root,
      destroy: function () {
        destroyed = true;
        global.cancelAnimationFrame(raf);
        if (ro) ro.disconnect();
        if (io) io.disconnect();
        if (glr) glr.destroy();
        glr = null;
      },
    };
  }

  global.FBStudio = {
    has: function (id) { return !!SCENES[id]; },
    mount: mount,
    scenes: Object.keys(SCENES),
  };
})(typeof window !== 'undefined' ? window : globalThis);
