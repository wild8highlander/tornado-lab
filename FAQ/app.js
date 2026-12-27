/* Tornado Lab · flipbook — scene constructor, page router, charts. Zero dependencies. */
(function () {
  'use strict';

  const P = window.FBPhysics;
  const C = window.FBC;
  const L = window.FBLang;
  const FX = window.FBFx;
  function tr(k, fb) { return L ? L.t(k, fb) : (fb || k); }
  function isEn() { return !!(L && L.get() === 'en'); }
  const $ = (s, r) => (r || document).querySelector(s);
  const $$ = (s, r) => Array.from((r || document).querySelectorAll(s));
  const MONO = 'ui-monospace, SFMono-Regular, Menlo, Consolas, monospace';
  const SANS = 'system-ui, -apple-system, "Segoe UI", Roboto, Arial, sans-serif';
  const TAU = Math.PI * 2;

  /* ---------------- small helpers ---------------- */
  function el(tag, cls, html) {
    const e = document.createElement(tag);
    if (cls) e.className = cls;
    if (html != null) e.innerHTML = html;
    return e;
  }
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
  function clamp(v, a, b) { return Math.min(b, Math.max(a, v)); }
  function frac(x) { return x - Math.floor(x); }
  function roundRect(ctx, x, y, w, h, r) {
    const rr = Math.min(r, w / 2, h / 2);
    ctx.beginPath();
    ctx.moveTo(x + rr, y);
    ctx.lineTo(x + w - rr, y);
    ctx.quadraticCurveTo(x + w, y, x + w, y + rr);
    ctx.lineTo(x + w, y + h - rr);
    ctx.quadraticCurveTo(x + w, y + h, x + w - rr, y + h);
    ctx.lineTo(x + rr, y + h);
    ctx.quadraticCurveTo(x, y + h, x, y + h - rr);
    ctx.lineTo(x, y + rr);
    ctx.quadraticCurveTo(x, y, x + rr, y);
    ctx.closePath();
  }
  function fitCanvas(canvas) {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const rect = canvas.getBoundingClientRect();
    const w = Math.max(280, rect.width || (canvas.parentElement ? canvas.parentElement.clientWidth : 640) || 640);
    const h = Math.max(180, rect.height || 300);
    if (canvas.width !== Math.round(w * dpr) || canvas.height !== Math.round(h * dpr)) {
      canvas.width = Math.round(w * dpr);
      canvas.height = Math.round(h * dpr);
    }
    const ctx = canvas.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, h);
    return { ctx: ctx, w: w, h: h };
  }

  /* ---------------- constructor state ---------------- */
  const DEFAULT_TERMS = { N_rot: true, B_b: true, C: true, N: false, Ppi: false, visc: true };
  const DEFAULT_LAYERS = { field: true, axes: true, cores: true, phase: true, envelope: true, labels: true };

  const state = {
    params: P.defaultParams(),
    terms: Object.assign({}, DEFAULT_TERMS),
    layers: Object.assign({}, DEFAULT_LAYERS),
    t: 0,
    playing: true,
    yaw: -0.65,
    autoOrbit: true,
    dragging: false,
  };

  const TERM_META = [
    { id: 'N_rot', label: 'u×ω', name: 'N_rot — перенос завихренности (P[u×ω])' },
    { id: 'B_b', label: 's·B_b(u)', name: 'B_b — гир-кик Bθ (Phase-Gyre)' },
    { id: 'C', label: 'C(u; f)', name: 'C(f) — Кориолис, f = 1/Ro' },
    { id: 'N', label: 'N(u)', name: 'N — иглы-заклёпки' },
    { id: 'Ppi', label: 'P_π(u; γ)', name: 'P_π — π-иглы-стабилизатор' },
    { id: 'visc', label: '−νΔu', name: 'L_visc — вязкость, ν = 1/Re' },
  ];
  const LAYER_META = [
    { id: 'field', name: 'Поле u, ω', sub: 'частицы и перенос', page: 'field' },
    { id: 'axes', name: 'Оси · спираль A₂(z,t)', sub: 'наклонная ось на стволе', page: 'axes' },
    { id: 'cores', name: 'Ядра · R_c(t)', sub: 'трубки ядер и рост 4νt', page: 'cores' },
    { id: 'phase', name: 'Фаза · ψ(z,t)', sub: 'маркер и кольцо прецессии', page: 'phase' },
    { id: 'envelope', name: 'Конверт · R_env(z,t)', sub: 'max(R₁, |A₂| + R_c2)', page: 'envelope' },
    { id: 'labels', name: 'Подписи-точки', sub: 'клик открывает страницу', page: null },
  ];
  const PARAM_SPECS = [
    { key: 'alphaDeg', label: 'α — наклон боковой оси', min: 4, max: 20, step: 0.5, fmt: v => v.toFixed(1) + '°' },
    { key: 'H', label: 'H — высота ствола (облачная база)', min: 600, max: 1800, step: 50, fmt: v => Math.round(v) + ' м' },
    { key: 'R1', label: 'R₁ — радиус ствола', min: 20, max: 80, step: 1, fmt: v => Math.round(v) + ' м' },
    { key: 'R2', label: 'R₂ — радиус бокового ядра', min: 10, max: 50, step: 1, fmt: v => Math.round(v) + ' м' },
    { key: 'gamma1', label: 'Γ₁ — циркуляция ствола', min: 15000, max: 45000, step: 500, fmt: v => Math.round(v).toLocaleString('ru-RU') + ' м²/с' },
    { key: 'nu', label: 'ν_eff — эффективная вязкость', min: 0.2, max: 3, step: 0.1, fmt: v => v.toFixed(1) + ' м²/с' },
    { key: 'kappaW', label: 'κ_w — доля прецессии', min: 0.03, max: 0.2, step: 0.01, fmt: v => v.toFixed(2) },
  ];

  const PRESETS = [
    { id: 'base', label: 'Базовый дизайн', apply: function () {
      state.params = P.defaultParams();
      state.terms = Object.assign({}, DEFAULT_TERMS);
      state.layers = Object.assign({}, DEFAULT_LAYERS);
      state.t = 0; state.playing = true; state.yaw = -0.65; state.autoOrbit = true;
    } },
    { id: 'wide', label: 'Широкий конус α = 18°', apply: function () {
      PRESETS[0].apply(); state.params.alphaDeg = 18; state.params.R1 = 50; state.params.R2 = 30;
    } },
    { id: 'thin', label: 'Тонкий шнек α = 7°', apply: function () {
      PRESETS[0].apply(); state.params.alphaDeg = 7;
    } },
    { id: 'fast', label: 'Быстрый вихрь', apply: function () {
      PRESETS[0].apply(); state.params.gamma1 = 45000; state.params.R1 = 30; state.params.R2 = 20; state.params.kappaW = 0.12;
    } },
    { id: 'full', label: 'Полный оператор', apply: function () {
      state.terms = { N_rot: true, B_b: true, C: true, N: true, Ppi: true, visc: true };
      state.layers = { field: true, axes: true, cores: true, phase: true, envelope: true, labels: true };
      state.playing = true;
    } },
    { id: 'env', label: 'Только конверт T2', apply: function () {
      state.terms = { N_rot: false, B_b: false, C: false, N: false, Ppi: false, visc: false };
      state.layers = { field: false, axes: false, cores: true, phase: false, envelope: true, labels: true };
      state.playing = false; state.t = 0;
    } },
  ];

  function applyPreset(id) {
    const pr = PRESETS.find(function (x) { return x.id === id; });
    if (!pr) return;
    pr.apply();
    syncBuilder();
    go('#/scene');
  }

  /* ---------------- builder panel ---------------- */
  function termSpan(id, txt) {
    return '<span class="ft ' + (state.terms[id] ? 'on' : 'off') + '" data-t="' + id + '">' + txt + '</span>';
  }

  function buildBuilder() {
    const b = $('#builder');
    b.innerHTML = '';
    b.appendChild(el('div', 'b-head', '<h2>' + tr('builder.title', 'Конструктор сцены') + '</h2><span>M(q; k)</span>'));

    // operator
    const secF = el('div', 'b-section');
    secF.appendChild(el('div', 'b-title', tr('builder.operator') + ' <small>' + tr('builder.operatorSub') + '</small>'));
    const fbox = el('div', 'b-formula'); fbox.id = 'builderFormula'; secF.appendChild(fbox);
    const chips = el('div', 'term-chips'); chips.style.marginTop = '8px';
    TERM_META.forEach(function (t) {
      const tm = tr('terms.' + t.id, t);
      const c = el('button', 'chip', '<span class="dot"></span>' + (tm.label || t.label));
      c.type = 'button'; c.dataset.term = t.id; c.title = (tm.name || t.name);
      c.addEventListener('click', function () { state.terms[t.id] = !state.terms[t.id]; syncBuilder(); });
      chips.appendChild(c);
    });
    secF.appendChild(chips);
    b.appendChild(secF);

    // objects
    const secL = el('div', 'b-section');
    secL.appendChild(el('div', 'b-title', tr('builder.objects') + ' <small>' + tr('builder.objectsSub') + '</small>'));
    const list = el('div', 'layer-list');
    LAYER_META.forEach(function (L) {
      const row = el('div', 'layer-row');
      const input = document.createElement('input');
      input.type = 'checkbox'; input.id = 'layer-' + L.id; input.dataset.layer = L.id;
      input.addEventListener('change', function () { state.layers[L.id] = input.checked; syncBuilder(); });
      const sw = el('label', 'switch'); sw.setAttribute('for', input.id);
      const lm = tr('layers.' + L.id, L);
      const nameEl = el('label', 'layer-name', (lm.name || L.name) + '<small>' + (lm.sub || L.sub) + '</small>');
      nameEl.setAttribute('for', input.id); nameEl.style.cursor = 'pointer';
      row.appendChild(input); row.appendChild(sw); row.appendChild(nameEl);
      if (L.page) {
        const goEl = el('a', 'layer-go', tr('builder.pageLink', 'страница →'));
        goEl.href = '#/page/' + L.page;
        row.appendChild(goEl);
      }
      list.appendChild(row);
    });
    secL.appendChild(list);
    b.appendChild(secL);

    // parameters
    const secP = el('div', 'b-section');
    secP.appendChild(el('div', 'b-title', tr('builder.params') + ' <small>' + tr('builder.paramsSub') + '</small>'));
    PARAM_SPECS.forEach(function (spec) {
      const wrapEl = el('div', 'param');
      const pm = tr('params.' + spec.key, { label: spec.label });
      wrapEl.appendChild(el('div', 'param-head', '<label for="p-' + spec.key + '">' + (pm.label || spec.label) + '</label><output id="o-' + spec.key + '"></output>'));
      const inp = document.createElement('input');
      inp.type = 'range'; inp.id = 'p-' + spec.key;
      inp.min = spec.min; inp.max = spec.max; inp.step = spec.step;
      inp.addEventListener('input', function () { state.params[spec.key] = parseFloat(inp.value); syncBuilder(); });
      wrapEl.appendChild(inp);
      secP.appendChild(wrapEl);
    });
    const sig = el('div', 'param');
    sig.appendChild(el('div', 'param-head', '<label>' + tr('builder.sigmaLabel') + '</label><output id="o-sigma"></output>'));
    const seg = el('div', 'seg');
    [{ v: '1', l: tr('builder.sigmaPos') }, { v: '-1', l: tr('builder.sigmaNeg') }].forEach(function (o) {
      const bt = el('button', '', o.l);
      bt.type = 'button'; bt.dataset.sigma = o.v;
      bt.addEventListener('click', function () { state.params.handedness = parseInt(o.v, 10); syncBuilder(); });
      seg.appendChild(bt);
    });
    sig.appendChild(seg);
    secP.appendChild(sig);

    const time = el('div', 'param');
    time.appendChild(el('div', 'param-head', '<label for="p-t">' + tr('builder.timeLabel') + '</label><output id="o-t"></output>'));
    const tinp = document.createElement('input');
    tinp.type = 'range'; tinp.id = 'p-t'; tinp.min = 0; tinp.max = 60; tinp.step = 0.1;
    tinp.addEventListener('input', function () { state.t = parseFloat(tinp.value); state.playing = false; syncBuilder(); });
    time.appendChild(tinp);
    const prow = el('div', 'presets'); prow.style.marginTop = '8px';
    const playBtn = el('button', 'btn primary', 'Пауза'); playBtn.type = 'button'; playBtn.id = 'playBtn';
    playBtn.addEventListener('click', function () { state.playing = !state.playing; syncBuilder(); });
    prow.appendChild(playBtn);
    time.appendChild(prow);
    secP.appendChild(time);
    b.appendChild(secP);

    // presets
    const secR = el('div', 'b-section');
    secR.appendChild(el('div', 'b-title', tr('builder.presets')));
    const pr = el('div', 'presets');
    PRESETS.forEach(function (p) {
      const bt = el('button', 'btn', tr('presets.' + p.id, p.label));
      bt.type = 'button';
      bt.addEventListener('click', function () { p.apply(); syncBuilder(); });
      pr.appendChild(bt);
    });
    secR.appendChild(pr);
    b.appendChild(secR);

    // readouts
    const secO = el('div', 'b-section');
    secO.appendChild(el('div', 'b-title', tr('builder.readouts') + ' <small>' + tr('builder.readoutsSub') + '</small>'));
    const ro = el('div', 'readouts'); ro.id = 'readouts';
    secO.appendChild(ro);
    b.appendChild(secO);

    b.appendChild(el('div', 'b-note', tr('builder.note')));
    const reset = el('button', 'btn ghost', tr('builder.reset'));
    reset.type = 'button'; reset.style.marginTop = '10px';
    reset.addEventListener('click', function () { PRESETS[0].apply(); syncBuilder(); });
    b.appendChild(reset);
  }

  function buildReadouts() {
    const p = state.params;
    const nu = state.terms.visc ? p.nu : 0;
    const pe = Object.assign({}, p, { nu: nu });
    const kh = P.helixWavenumber(p);
    const om = P.precessionOmega(p);
    const tw = P.wobblePeriod(p);
    const wm = P.maxPumping(p, 0);
    const rc1 = P.coreRadius(p.R1, nu, state.t);
    const rc2m = P.lateralCoreRadius(p.H / 2, pe, state.t);
    const lh = P.helixLength(p);
    const ls = P.straightAxisLength(p);
    const nres = P.braggResonanceKelvin(p);
    const vp = P.lambOseenPeak(p.gamma1, p.R1);
    const envH = P.envelope(p.H, pe, state.t);
    return [
      { v: fmt(kh, 4), l: tr('readoutLabels.kh'), cls: 'accent' },
      { v: fmt(kh * p.H, 4), l: tr('readoutLabels.khH') },
      { v: fmt(om, 4), l: tr('readoutLabels.om'), cls: 'cyan' },
      { v: fmt(tw, 4), l: tr('readoutLabels.tw') },
      { v: fmt(wm.w, 4), l: tr('readoutLabels.wm') + wm.zOverH.toFixed(3) },
      { v: '0.5', l: tr('readoutLabels.chimax') },
      { v: fmt(P.meanChirality(), 4), l: tr('readoutLabels.chimean') },
      { v: '1', l: tr('readoutLabels.cotb') },
      { v: fmt(rc1, 4), l: tr('readoutLabels.rc1') },
      { v: fmt(rc2m, 4), l: tr('readoutLabels.rc2') },
      { v: fmt(envH, 4), l: tr('readoutLabels.envH') },
      { v: fmt(lh, 5) + ' / ' + fmt(ls, 5), l: tr('readoutLabels.lhl') },
      { v: fmt(nres, 4), l: tr('readoutLabels.nres') },
      { v: fmt(P.BURGERS_ROTT_RPEAK_OVER_RC, 4), l: tr('readoutLabels.rpeak') },
      { v: fmt(vp.vPeak, 5) + ' ' + tr('units.ms'), l: tr('readoutLabels.vpeak') + fmt(vp.rPeak, 4) + ' ' + tr('units.m') },
      { v: fmt(P.gamma2(p), 5), l: tr('readoutLabels.gamma2') },
    ];
  }

  function syncBuilder() {
    const p = state.params;
    const ops = '<span class="ft ' + (state.terms.N_rot ? 'on' : 'off') + '">∂u</span>/∂t = '
      + termSpan('N_rot', 'P[u×ω]') + ' + ' + termSpan('B_b', 's·B_b(u)') + ' + '
      + termSpan('C', 'C(u; f)') + ' + ' + termSpan('N', 'N(u)') + ' + '
      + termSpan('Ppi', 'P_π(u; γ)') + ' ' + termSpan('visc', '− νΔu');
    const obj = function (layer, txt) {
      return '<span class="objline ' + (state.layers[layer] ? 'on' : 'off') + '" data-layer="' + layer + '">' + txt + '</span>';
    };
    const objHtml = obj('axes', 'Оси: dA₂/dt = u₁(A₂)')
      + obj('cores', 'Ядра: dR_ci²/dt = 4ν')
      + obj('phase', 'Фаза: ψ(z, t) = k_h z − σΩ_p t')
      + obj('envelope', 'Конверт: R_env = max(R₁, |A₂| + R_c2)');
    const bf = $('#builderFormula');
    if (bf) bf.innerHTML = ops + objHtml;
    const sf = $('#stageFormula');
    if (sf) sf.innerHTML = ops;
    const pinsBox = $('#pins');
    if (pinsBox) pinsBox.classList.toggle('off', !state.layers.labels);

    $$('.chip', $('#builder')).forEach(function (c) { c.classList.toggle('on', !!state.terms[c.dataset.term]); });
    $$('.layer-row input', $('#builder')).forEach(function (i) { i.checked = !!state.layers[i.dataset.layer]; });
    PARAM_SPECS.forEach(function (spec) {
      const inp = $('#p-' + spec.key); const out = $('#o-' + spec.key);
      if (inp) inp.value = p[spec.key];
      if (out) out.textContent = spec.fmt(p[spec.key]);
    });
    const osig = $('#o-sigma');
    if (osig) osig.textContent = p.handedness > 0 ? '+1 · правый винт' : '−1 · левый винт';
    $$('.seg button[data-sigma]', $('#builder')).forEach(function (b) { b.classList.toggle('on', parseInt(b.dataset.sigma, 10) === p.handedness); });
    const tinp = $('#p-t'); const ot = $('#o-t');
    if (tinp) tinp.value = state.t.toFixed(1);
    if (ot) ot.textContent = state.t.toFixed(1) + ' с';
    const pb = $('#playBtn');
    if (pb) pb.textContent = state.playing ? 'Пауза' : 'Запустить время';
    const ro = $('#readouts');
    if (ro) ro.innerHTML = buildReadouts().map(function (r) {
      return '<div class="ro ' + (r.cls || '') + '"><b>' + r.v + '</b><span>' + r.l + '</span></div>';
    }).join('');
  }

  function syncTimeUI() {
    const tinp = $('#p-t'); const ot = $('#o-t');
    if (tinp && document.activeElement !== tinp) tinp.value = state.t.toFixed(1);
    if (ot) ot.textContent = state.t.toFixed(1) + ' с';
  }

  /* ---------------- scene ---------------- */
  let grainTile = null, grainPat = null;
  function makeGrainTile() {
    try {
      const g = document.createElement('canvas'); g.width = 160; g.height = 160;
      const gx = g.getContext('2d'); const id = gx.createImageData(160, 160);
      for (let i = 0; i < id.data.length; i += 4) {
        const v = 88 + Math.floor(Math.random() * 80);
        id.data[i] = v; id.data[i + 1] = v; id.data[i + 2] = v; id.data[i + 3] = 255;
      }
      gx.putImageData(id, 0, 0); return g;
    } catch (e) { return null; }
  }
  const PARTICLES = [];
  for (let i = 0; i < 96; i++) {
    PARTICLES.push({
      z: 0.05 + 0.82 * frac(Math.sin(i * 12.9898 + 1) * 43758.5453),
      rf: 0.55 + 1.9 * frac(Math.sin(i * 78.233 + 2) * 12543.123),
      a0: TAU * frac(Math.sin(i * 39.425 + 3) * 97531.77),
      rad: 0.9 + 1.4 * frac(Math.sin(i * 5.71 + 4) * 3171.11),
    });
  }

  const scene = {
    canvas: null, ctx: null, wrap: null, pinsBox: null, pinEls: {}, W: 0, H: 0, dpr: 1,
    raf: 0, lastTs: 0, visible: false, metaEl: null, roTimer: 0, enterT: 0, clock: 0, reduced: false,
    init: function () {
      this.reduced = !!(window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches);
      this.canvas = $('#scene'); this.ctx = this.canvas.getContext('2d');
      this.wrap = $('#stage'); this.pinsBox = $('#pins'); this.metaEl = $('#stageMeta');
      const self = this;
      Object.keys(C.pinLabels).forEach(function (id) {
        const b = el('button', 'pin pin-' + id, '<span class="pin-dot"></span><span class="pin-label">' + (tr('pinLabels.' + id, C.pinLabels[id])) + '</span>');
        b.type = 'button'; b.dataset.page = id; b.title = 'Открыть страницу: ' + (tr('pinLabels.' + id, C.pinLabels[id]));
        b.addEventListener('click', function (ev) {
          ev.stopPropagation();
          if (FX && FX.portalDive) FX.portalDive(ev.clientX, ev.clientY, function () { go('#/page/' + id); });
          else go('#/page/' + id);
        });
        self.pinsBox.appendChild(b);
        self.pinEls[id] = b;
      });
      let lastX = 0;
      this.canvas.addEventListener('pointerdown', function (e) {
        state.dragging = true; state.autoOrbit = false; lastX = e.clientX;
        self.canvas.classList.add('dragging');
        try { self.canvas.setPointerCapture(e.pointerId); } catch (err) { /* ignore */ }
      });
      this.canvas.addEventListener('pointermove', function (e) {
        if (!state.dragging) return;
        const dx = e.clientX - lastX; lastX = e.clientX;
        state.yaw += dx * 0.008;
      });
      const end = function () { state.dragging = false; self.canvas.classList.remove('dragging'); };
      this.canvas.addEventListener('pointerup', end);
      this.canvas.addEventListener('pointercancel', end);
      this.canvas.addEventListener('dblclick', function () { state.yaw = -0.65; state.autoOrbit = true; });
      if (window.ResizeObserver) new ResizeObserver(function () { self.resize(); }).observe(this.wrap);
      window.addEventListener('resize', function () { self.resize(); });
      this.start();
    },
    resize: function () {
      const r = this.wrap.getBoundingClientRect();
      if (r.width < 10 || r.height < 10) return;
      this.dpr = Math.min(window.devicePixelRatio || 1, 2);
      this.W = r.width; this.H = r.height;
      this.canvas.width = Math.round(r.width * this.dpr);
      this.canvas.height = Math.round(r.height * this.dpr);
    },
    setVisible: function (v) {
      this.visible = v;
      if (v) { this.resize(); this.lastTs = 0; this.enterT = 0; }
    },
    start: function () {
      if (this.raf) return;
      const self = this;
      const loop = function (ts) {
        self.raf = requestAnimationFrame(loop);
        if (!self.visible || document.hidden) { self.lastTs = 0; return; }
        const dt = self.lastTs ? Math.min(0.05, (ts - self.lastTs) / 1000) : 0;
        self.lastTs = ts;
        self.tick(dt);
      };
      this.raf = requestAnimationFrame(loop);
    },
    tick: function (dt) {
      this.clock += dt;
      if (this.enterT < 1) this.enterT = Math.min(1, this.enterT + dt / (this.reduced ? 0.15 : 1.7));
      if (state.playing && !state.dragging) {
        state.t += dt * 4;
        if (state.t >= 60) state.t -= 60;
        syncTimeUI();
        this.roTimer += dt;
        if (this.roTimer > 0.15) { this.roTimer = 0; const ro = $('#readouts'); if (ro) ro.innerHTML = buildReadouts().map(function (r) { return '<div class="ro ' + (r.cls || '') + '"><b>' + r.v + '</b><span>' + r.l + '</span></div>'; }).join(''); }
      }
      if (state.autoOrbit && !state.dragging) state.yaw += dt * 0.055;
      this.draw();
    },
    draw: function () {
      const ctx = this.ctx; if (!ctx || this.W < 10) return;
      const W = this.W, H = this.H, dpr = this.dpr;
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.clearRect(0, 0, W, H);

      const p = state.params, L = state.layers, T = state.terms;
      const t = state.t;
      const nuEff = T.visc ? p.nu : 0;
      const pe = Object.assign({}, p, { nu: nuEff });
      const tanA = P.tanAlpha(p);
      const groundY = H * 0.90, topY = H * 0.16;
      const s = (groundY - topY) / p.H;
      const hx = 2.0;
      const cx = W * (W > 860 ? 0.47 : 0.5);
      const yaw = state.yaw;
      const enter = clamp(this.enterT || 0, 0, 1);
      const enterEase = 1 - Math.pow(1 - enter, 3);
      const zoom = 1 + 0.18 * (1 - enterEase);
      const clock = this.clock || 0;

      function project(x, y, z) {
        const xr = x * Math.cos(yaw) - y * Math.sin(yaw);
        const yr = x * Math.sin(yaw) + y * Math.cos(yaw);
        return { x: cx + (xr * s * hx) * zoom, y: groundY - (z * s + yr * s * 0.30) * zoom, depth: yr };
      }
      function ring(r, z, n) {
        ctx.beginPath();
        for (let i = 0; i <= n; i++) {
          const a = TAU * i / n;
          const q = project(r * Math.cos(a), r * Math.sin(a), z);
          if (i === 0) ctx.moveTo(q.x, q.y); else ctx.lineTo(q.x, q.y);
        }
      }
      function arrow3(ax, ay, az, bx, by, bz, color, width, head) {
        const A = project(ax, ay, az), B = project(bx, by, bz);
        const ang = Math.atan2(B.y - A.y, B.x - A.x);
        const hs = head || 7;
        ctx.strokeStyle = color; ctx.fillStyle = color; ctx.lineWidth = width || 1.6; ctx.lineCap = 'round';
        ctx.beginPath(); ctx.moveTo(A.x, A.y); ctx.lineTo(B.x - Math.cos(ang) * hs * 0.6, B.y - Math.sin(ang) * hs * 0.6); ctx.stroke();
        ctx.beginPath();
        ctx.moveTo(B.x, B.y);
        ctx.lineTo(B.x - Math.cos(ang - 0.42) * hs, B.y - Math.sin(ang - 0.42) * hs);
        ctx.lineTo(B.x - Math.cos(ang + 0.42) * hs, B.y - Math.sin(ang + 0.42) * hs);
        ctx.closePath(); ctx.fill();
      }

      /* background */
      const bg = ctx.createLinearGradient(0, 0, 0, H);
      bg.addColorStop(0, '#0c1526'); bg.addColorStop(0.55, '#0a1322'); bg.addColorStop(1, '#070b15');
      ctx.fillStyle = bg; ctx.fillRect(0, 0, W, H);
      const glow = ctx.createRadialGradient(cx, groundY - 0.45 * H, 8, cx, groundY - 0.45 * H, Math.max(W, H) * 0.62);
      glow.addColorStop(0, 'rgba(95,211,243,0.11)'); glow.addColorStop(0.55, 'rgba(95,211,243,0.03)'); glow.addColorStop(1, 'rgba(0,0,0,0)');
      ctx.fillStyle = glow; ctx.fillRect(0, 0, W, H);

      /* stars */
      for (let i = 0; i < 70; i++) {
        const sx = (Math.sin(i * 91.7 + 1.3) * 0.5 + 0.5) * W;
        const sy = (Math.sin(i * 47.3 + 2.1) * 0.5 + 0.5) * H * 0.72;
        const sa = 0.10 + 0.22 * (0.5 + 0.5 * Math.sin(clock * (0.7 + (i % 5) * 0.2) + i));
        ctx.fillStyle = 'rgba(210,228,255,' + sa.toFixed(3) + ')';
        ctx.beginPath(); ctx.arc(sx, sy, 0.6 + (i % 3) * 0.35, 0, TAU); ctx.fill();
      }
      /* warm glow at the cloud base */
      if (L.envelope) {
        const rTop = P.envelope(p.H, pe, t) * s * hx * zoom;
        const cg = ctx.createRadialGradient(cx, topY, rTop * 0.1, cx, topY, Math.max(rTop * 1.9, 60));
        cg.addColorStop(0, 'rgba(255,180,84,0.20)'); cg.addColorStop(0.55, 'rgba(255,180,84,0.06)'); cg.addColorStop(1, 'rgba(255,180,84,0)');
        ctx.fillStyle = cg; ctx.fillRect(0, 0, W, H);
      }

      /* height grid */
      ctx.font = '11px ' + MONO; ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
      for (let i = 0; i <= 4; i++) {
        const z = p.H * i / 4; const y = groundY - z * s;
        ctx.strokeStyle = i === 0 ? 'rgba(140,170,210,0.22)' : 'rgba(140,170,210,0.09)';
        ctx.lineWidth = 1;
        ctx.beginPath(); ctx.moveTo(72, y); ctx.lineTo(W - 16, y); ctx.stroke();
        ctx.fillStyle = '#7d91ad';
        ctx.fillText(Math.round(z) + ' м', 64, y);
      }

      /* ground ring of the trunk */
      ctx.strokeStyle = 'rgba(95,211,243,0.20)'; ctx.lineWidth = 1; ring(p.R1, 0, 56); ctx.stroke();
      ctx.strokeStyle = 'rgba(140,170,210,0.10)';
      ring(P.envelope(p.H * 0.5, pe, t), 0, 56); ctx.stroke();

      /* envelope */
      if (L.envelope) {
        const N = 64; const right = [], left = [];
        for (let i = 0; i <= N; i++) {
          const z = p.H * i / N;
          const r = P.envelope(Math.max(z, 1e-6), pe, t);
          const y = groundY - z * s;
          right.push([cx + r * s * hx, y]);
          left.push([cx - r * s * hx, y]);
        }
        ctx.beginPath();
        ctx.moveTo(right[0][0], right[0][1]);
        right.forEach(function (q) { ctx.lineTo(q[0], q[1]); });
        for (let i = left.length - 1; i >= 0; i--) ctx.lineTo(left[i][0], left[i][1]);
        ctx.closePath();
        const eg = ctx.createLinearGradient(0, topY, 0, groundY);
        eg.addColorStop(0, 'rgba(255,180,84,0.16)'); eg.addColorStop(1, 'rgba(255,180,84,0.03)');
        ctx.fillStyle = eg; ctx.fill();
        ctx.strokeStyle = 'rgba(255,180,84,0.78)'; ctx.lineWidth = 1.4; ctx.setLineDash([6, 5]);
        ctx.beginPath(); right.forEach(function (q, i) { if (i) ctx.lineTo(q[0], q[1]); else ctx.moveTo(q[0], q[1]); }); ctx.stroke();
        ctx.beginPath(); left.forEach(function (q, i) { if (i) ctx.lineTo(q[0], q[1]); else ctx.moveTo(q[0], q[1]); }); ctx.stroke();
        ctx.setLineDash([]);
      }

      /* helix samples */
      const NH = 240; const hpts = [];
      const tHelix = L.phase ? t : 0;
      for (let i = 0; i <= NH; i++) {
        const z = p.H * i / NH;
        const a = P.screwAxis(z, tHelix, p);
        const q = project(a.x, a.y, z);
        hpts.push(q);
      }
      const rc1 = P.coreRadius(p.R1, nuEff, t);

      const drawHelix = function (front) {
        if (!L.axes) return;
        for (let i = 0; i < NH; i++) {
          const a = hpts[i], b = hpts[i + 1];
          const mid = (a.depth + b.depth) / 2;
          if ((mid >= 0) !== front) continue;
          const z = p.H * (i + 0.5) / NH;
          if (L.cores) {
            const rc2 = P.lateralCoreRadius(z, pe, t);
            ctx.strokeStyle = front ? 'rgba(95,211,243,0.34)' : 'rgba(95,211,243,0.12)';
            ctx.lineWidth = clamp(2 * rc2 * s * hx, 1.6, 90);
            ctx.lineCap = 'round';
            ctx.beginPath(); ctx.moveTo(a.x, a.y); ctx.lineTo(b.x, b.y); ctx.stroke();
          }
          ctx.strokeStyle = front ? 'rgba(255,224,160,0.95)' : 'rgba(255,200,120,0.34)';
          ctx.lineWidth = front ? 2.2 : 1.4;
          ctx.beginPath(); ctx.moveTo(a.x, a.y); ctx.lineTo(b.x, b.y); ctx.stroke();
        }
      };

      drawHelix(false);

      /* field particles (back half drawn before the trunk; front half after) */
      const drawField = function (front) {
        if (!L.field) return;
        for (let i = 0; i < PARTICLES.length; i++) {
          const pt = PARTICLES[i];
          const z = pt.z * p.H;
          const rr = P.straightAxisOffset(z, p) * 0.9 + pt.rf * p.R1 * 1.25;
          const om = P.lambOseenAngularVelocity(Math.max(rr, p.R1 * 0.5), p.gamma1, rc1);
          const ang = pt.a0 - p.handedness * om * t * 0.22;
          const q = project(rr * Math.cos(ang), rr * Math.sin(ang), z);
          if ((q.depth >= 0) !== front) continue;
          const a = front ? 0.8 : 0.28;
          ctx.fillStyle = 'rgba(150,230,255,' + a + ')';
          ctx.beginPath(); ctx.arc(q.x, q.y, front ? pt.rad : pt.rad * 0.8, 0, TAU); ctx.fill();
        }
      };
      drawField(false);

      /* trunk cylinder */
      const xl = cx - rc1 * s * hx, xr = cx + rc1 * s * hx;
      if (L.cores) {
        const tg = ctx.createLinearGradient(xl, 0, xr, 0);
        tg.addColorStop(0, 'rgba(95,211,243,0.10)');
        tg.addColorStop(0.5, 'rgba(150,228,255,0.36)');
        tg.addColorStop(1, 'rgba(95,211,243,0.10)');
        ctx.fillStyle = tg;
        ctx.fillRect(xl, topY, xr - xl, groundY - topY);
        ctx.strokeStyle = 'rgba(130,220,250,0.72)'; ctx.lineWidth = 1.5;
        ctx.beginPath(); ctx.moveTo(xl, topY); ctx.lineTo(xl, groundY); ctx.moveTo(xr, topY); ctx.lineTo(xr, groundY); ctx.stroke();
        // initial core trace (shows how much the core has grown by 4 nu t)
        const x0 = p.R1 * s * hx;
        ctx.strokeStyle = 'rgba(95,211,243,0.35)'; ctx.setLineDash([4, 4]); ctx.lineWidth = 1;
        ctx.beginPath(); ctx.moveTo(cx - x0, topY); ctx.lineTo(cx - x0, groundY); ctx.moveTo(cx + x0, topY); ctx.lineTo(cx + x0, groundY); ctx.stroke();
        ctx.setLineDash([]);
      } else {
        ctx.strokeStyle = 'rgba(95,211,243,0.25)'; ctx.lineWidth = 1; ctx.setLineDash([3, 5]);
        ctx.beginPath(); ctx.moveTo(cx, topY); ctx.lineTo(cx, groundY); ctx.stroke();
        ctx.setLineDash([]);
      }

      drawHelix(true);
      drawField(true);

      /* term glyphs on the field layer */
      if (L.field) {
        if (T.B_b) {
          for (let k = 0; k < 3; k++) {
            const th = 0.5 + k * 2.2;
            const z = 0.36 * p.H;
            const r = P.straightAxisOffset(z, p) + 2.0 * p.R1;
            const ax = r * Math.cos(th), ay = r * Math.sin(th);
            const tx = -Math.sin(th), ty = Math.cos(th);
            arrow3(ax, ay, z, ax + tx * p.R1 * 1.0, ay + ty * p.R1 * 1.0, z + p.R1 * 0.85, 'rgba(255,180,84,0.85)', 1.6, 6);
          }
          const qb = project(P.straightAxisOffset(0.36 * p.H, p) + 2.0 * p.R1 + 8, -0.4 * p.R1, 0.36 * p.H);
          ctx.font = '11px ' + MONO; ctx.textAlign = 'left'; ctx.textBaseline = 'middle'; ctx.fillStyle = 'rgba(255,180,84,0.9)';
          ctx.fillText('B_b · гир-кик', clamp(qb.x, 96, W - 116), qb.y);
        }
        if (T.C) {
          for (let k = 0; k < 2; k++) {
            const th = 1.7 + k * 2.6;
            const z = 0.60 * p.H;
            const r = P.straightAxisOffset(z, p) + 2.55 * p.R1;
            const ax = r * Math.cos(th), ay = r * Math.sin(th);
            const tx = -Math.sin(th), ty = Math.cos(th);
            arrow3(ax, ay, z, ax + tx * p.R1 * 1.1 + Math.cos(th) * p.R1 * 0.5, ay + ty * p.R1 * 1.1 + Math.sin(th) * p.R1 * 0.5, z, 'rgba(179,157,251,0.85)', 1.6, 6);
          }
        }
        if (T.N) {
          ctx.lineWidth = 1.2;
          for (let i = 0; i < 16; i++) {
            const th = i * 2.399963 + 0.4;
            const z0 = (0.06 + (i % 7) * 0.125) * p.H;
            const len = 0.085 * p.H;
            ctx.strokeStyle = 'rgba(94,234,212,0.75)';
            ctx.beginPath();
            for (let j = 0; j <= 10; j++) {
              const f = j / 10; const z = z0 + len * f;
              const rr = rc1 * 1.16; const ang = th + 5.2 * f;
              const q = project(rr * Math.cos(ang), rr * Math.sin(ang), z);
              if (j === 0) ctx.moveTo(q.x, q.y); else ctx.lineTo(q.x, q.y);
            }
            ctx.stroke();
          }
        }
        if (T.Ppi) {
          ctx.strokeStyle = 'rgba(179,157,251,0.6)'; ctx.lineWidth = 1.3; ctx.setLineDash([3, 3]);
          for (let j = 1; j <= 8; j++) {
            const z = p.H * j / 9;
            ring(rc1 * 1.45, z, 40); ctx.stroke();
          }
          ctx.setLineDash([]);
        }
        if (T.N_rot) {
          ctx.strokeStyle = 'rgba(95,211,243,0.5)'; ctx.lineWidth = 1.3;
          for (let j = 0; j < 2; j++) {
            const z = (0.24 + j * 0.42) * p.H;
            const rr = P.straightAxisOffset(z, p) + 1.9 * p.R1;
            const a0 = 0.5 + j * 2.0;
            ctx.beginPath();
            for (let m = 0; m <= 18; m++) {
              const ang = a0 - p.handedness * (m / 18) * 1.15;
              const q = project(rr * Math.cos(ang), rr * Math.sin(ang), z);
              if (m === 0) ctx.moveTo(q.x, q.y); else ctx.lineTo(q.x, q.y);
            }
            ctx.stroke();
          }
        }
      }

      /* phase marker */
      if (L.phase) {
        const zm = 0.72 * p.H;
        const a = P.screwAxis(zm, t, p);
        const q = project(a.x, a.y, zm);
        ctx.strokeStyle = 'rgba(179,157,251,0.55)'; ctx.lineWidth = 1.2; ctx.setLineDash([3, 4]);
        ring(a.rho, zm, 64); ctx.stroke();
        ctx.setLineDash([]);
        const c0 = project(0, 0, zm);
        ctx.strokeStyle = 'rgba(179,157,251,0.7)'; ctx.lineWidth = 1.2;
        ctx.beginPath(); ctx.moveTo(c0.x, c0.y); ctx.lineTo(q.x, q.y); ctx.stroke();
        const g2 = ctx.createRadialGradient(q.x, q.y, 0, q.x, q.y, 14);
        g2.addColorStop(0, 'rgba(220,200,255,0.9)'); g2.addColorStop(1, 'rgba(179,157,251,0)');
        ctx.fillStyle = g2; ctx.beginPath(); ctx.arc(q.x, q.y, 14, 0, TAU); ctx.fill();
        ctx.fillStyle = '#e9ddff'; ctx.beginPath(); ctx.arc(q.x, q.y, 4, 0, TAU); ctx.fill();
      }

      /* pins */
      const anchors = {};
      (function () {
        const fz = 0.12 * p.H;
        const fr = P.straightAxisOffset(fz, p) + 2.5 * p.R1;
        const qf = project(-fr * Math.cos(yaw * 0.35), -fr * Math.sin(yaw * 0.35), fz);
        anchors.field = qf;
      })();
      (function () {
        const z = 0.42 * p.H; const a = P.screwAxis(z, tHelix, p); anchors.axes = project(a.x, a.y, z);
      })();
      (function () { anchors.cores = project(rc1, 0, 0.16 * p.H); })();
      (function () {
        const z = 0.87 * p.H; const a = P.screwAxis(z, tHelix, p); anchors.phase = project(a.x, a.y, z);
      })();
      (function () {
        const z = 0.62 * p.H; const r = P.envelope(z, pe, t);
        anchors.envelope = { x: cx + r * s * hx * zoom, y: groundY - z * s * zoom };
      })();
      ['field', 'axes', 'cores', 'phase', 'envelope'].forEach(function (id) {
        const btn = this.pinEls[id]; if (!btn) return;
        const q = anchors[id];
        const x = clamp(q.x + (id === 'field' ? -46 : id === 'envelope' ? 34 : 0), 54, W - 54);
        const y = clamp(q.y + (id === 'field' ? 12 : id === 'envelope' ? -4 : id === 'phase' ? -14 : id === 'axes' ? 10 : 0), 92, H - 26);
        btn.style.left = x.toFixed(1) + 'px';
        btn.style.top = y.toFixed(1) + 'px';
      }, this);

      /* meta line */
      if (this.metaEl) {
        this.metaEl.textContent = 'H ' + Math.round(p.H) + ' м · R₁ ' + Math.round(p.R1) + ' м · α ' + p.alphaDeg.toFixed(1) + '° · t ' + t.toFixed(1) + ' с · σ ' + (p.handedness > 0 ? '+1' : '−1');
      }

      /* cinematic finish: vignette, letterbox, film grain */
      const vg = ctx.createRadialGradient(W * 0.5, H * 0.46, Math.min(W, H) * 0.34, W * 0.5, H * 0.5, Math.max(W, H) * 0.8);
      vg.addColorStop(0, 'rgba(0,0,0,0)'); vg.addColorStop(1, 'rgba(0,0,0,0.5)');
      ctx.fillStyle = vg; ctx.fillRect(0, 0, W, H);
      const lt = ctx.createLinearGradient(0, 0, 0, 56);
      lt.addColorStop(0, 'rgba(3,6,12,0.70)'); lt.addColorStop(1, 'rgba(3,6,12,0)');
      ctx.fillStyle = lt; ctx.fillRect(0, 0, W, 56);
      const lb = ctx.createLinearGradient(0, H - 86, 0, H);
      lb.addColorStop(0, 'rgba(3,6,12,0)'); lb.addColorStop(1, 'rgba(3,6,12,0.78)');
      ctx.fillStyle = lb; ctx.fillRect(0, H - 86, W, 86);
      if (!grainTile) grainTile = makeGrainTile();
      if (grainTile) {
        if (!grainPat) grainPat = ctx.createPattern(grainTile, 'repeat');
        const gx = Math.floor(Math.sin(clock * 37.0) * 36), gy = Math.floor(Math.cos(clock * 29.0) * 36);
        ctx.save(); ctx.globalAlpha = 0.055; ctx.globalCompositeOperation = 'overlay';
        ctx.translate(gx, gy); ctx.fillStyle = grainPat; ctx.fillRect(-gx, -gy, W, H); ctx.restore();
      }
      if (enter < 1) {
        ctx.fillStyle = 'rgba(4,7,14,' + (0.78 * (1 - enterEase)).toFixed(3) + ')';
        ctx.fillRect(0, 0, W, H);
      }
    },
  };

  /* ---------------- charts ---------------- */
  function tickFmt(v) {
    if (v === 0) return '0';
    const a = Math.abs(v);
    if (a >= 100000) return (v / 1000).toFixed(0) + 'k';
    if (a >= 10000) return (v / 1000).toFixed(1) + 'k';
    if (a >= 1) return String(parseFloat(v.toFixed(a >= 100 ? 0 : a >= 10 ? 1 : 2)));
    if (a >= 0.01) return String(parseFloat(v.toFixed(3)));
    return fmt(v, 2);
  }

  function drawChart(canvas, cfg) {
    const fit = fitCanvas(canvas);
    const ctx = fit.ctx, w = fit.w, h = fit.h;
    const pad = Object.assign({ l: 62, r: 18, t: 22, b: 44 }, cfg.pad || {});
    const area = { x: pad.l, y: pad.t, w: w - pad.l - pad.r, h: h - pad.t - pad.b };
    const xMin = cfg.xMin, xMax = cfg.xMax, yMin = cfg.yMin, yMax = cfg.yMax;
    const X = function (v) { return area.x + (v - xMin) / (xMax - xMin) * area.w; };
    const Y = function (v) { return area.y + area.h - (v - yMin) / (yMax - yMin) * area.h; };
    ctx.fillStyle = 'rgba(9,15,28,0.72)';
    roundRect(ctx, area.x, area.y, area.w, area.h, 12); ctx.fill();
    const yTicks = cfg.yTicks || 4, xTicks = cfg.xTicks || 5;
    ctx.font = '11px ' + MONO;
    for (let i = 0; i <= yTicks; i++) {
      const v = yMin + (yMax - yMin) * i / yTicks; const y = Y(v);
      ctx.strokeStyle = i === 0 ? 'rgba(140,170,210,0.25)' : 'rgba(140,170,210,0.10)'; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(area.x, y); ctx.lineTo(area.x + area.w, y); ctx.stroke();
      ctx.fillStyle = '#8ea2bd'; ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
      ctx.fillText(cfg.yFmt ? cfg.yFmt(v) : tickFmt(v), area.x - 8, y);
    }
    for (let i = 0; i <= xTicks; i++) {
      const v = xMin + (xMax - xMin) * i / xTicks; const x = X(v);
      ctx.strokeStyle = 'rgba(140,170,210,0.07)';
      ctx.beginPath(); ctx.moveTo(x, area.y); ctx.lineTo(x, area.y + area.h); ctx.stroke();
      ctx.fillStyle = '#8ea2bd'; ctx.textAlign = 'center'; ctx.textBaseline = 'top';
      ctx.fillText(cfg.xFmt ? cfg.xFmt(v) : tickFmt(v), x, area.y + area.h + 8);
    }
    if (cfg.xLabel) {
      ctx.fillStyle = '#b9c7da'; ctx.font = '12px ' + SANS; ctx.textAlign = 'center'; ctx.textBaseline = 'bottom';
      ctx.fillText(cfg.xLabel, area.x + area.w / 2, h - 2);
    }
    if (cfg.yLabel) {
      ctx.save(); ctx.translate(13, area.y + area.h / 2); ctx.rotate(-Math.PI / 2);
      ctx.fillStyle = '#b9c7da'; ctx.font = '12px ' + SANS; ctx.textAlign = 'center'; ctx.textBaseline = 'top';
      ctx.fillText(cfg.yLabel, 0, 0); ctx.restore();
    }
    ctx.save(); roundRect(ctx, area.x, area.y, area.w, area.h, 12); ctx.clip();
    (cfg.vLines || []).forEach(function (v) {
      const x = X(v.x);
      ctx.strokeStyle = v.color || 'rgba(255,180,84,0.78)'; ctx.lineWidth = 1.4; ctx.setLineDash(v.dash || [5, 4]);
      ctx.beginPath(); ctx.moveTo(x, area.y); ctx.lineTo(x, area.y + area.h); ctx.stroke(); ctx.setLineDash([]);
      if (v.label) {
        ctx.font = '11px ' + MONO; ctx.fillStyle = v.color || 'rgba(255,204,148,0.96)';
        const tw = ctx.measureText(v.label).width;
        const lx = v.x > (xMin + xMax) / 2 ? x - tw - 8 : x + 8;
        ctx.textAlign = 'left'; ctx.textBaseline = 'top';
        ctx.fillText(v.label, clamp(lx, area.x + 4, area.x + area.w - tw - 4), area.y + (v.top != null ? v.top : 8));
      }
    });
    (cfg.hLines || []).forEach(function (v) {
      const y = Y(v.y);
      ctx.strokeStyle = v.color || 'rgba(140,170,210,0.45)'; ctx.lineWidth = 1.2; ctx.setLineDash(v.dash || [4, 4]);
      ctx.beginPath(); ctx.moveTo(area.x, y); ctx.lineTo(area.x + area.w, y); ctx.stroke(); ctx.setLineDash([]);
      if (v.label) {
        ctx.font = '11px ' + MONO; ctx.fillStyle = v.color || '#9fb2cc';
        ctx.textAlign = 'right'; ctx.textBaseline = 'bottom';
        ctx.fillText(v.label, area.x + area.w - 8, y - 4);
      }
    });
    (cfg.series || []).forEach(function (sr) {
      if (!sr.pts.length) return;
      if (sr.fill) {
        const base = Y(sr.fillBase != null ? sr.fillBase : clamp(0, yMin, yMax));
        ctx.beginPath(); ctx.moveTo(X(sr.pts[0][0]), base);
        sr.pts.forEach(function (pt) { ctx.lineTo(X(pt[0]), Y(pt[1])); });
        ctx.lineTo(X(sr.pts[sr.pts.length - 1][0]), base); ctx.closePath();
        ctx.fillStyle = sr.fill; ctx.fill();
      }
      ctx.beginPath();
      sr.pts.forEach(function (pt, i) { const x = X(pt[0]), y = Y(pt[1]); if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y); });
      ctx.strokeStyle = sr.color || '#5fd3f3'; ctx.lineWidth = sr.width || 2.2;
      ctx.lineJoin = 'round'; ctx.lineCap = 'round';
      ctx.setLineDash(sr.dash || []); ctx.stroke(); ctx.setLineDash([]);
    });
    ctx.restore();
    (cfg.markers || []).forEach(function (m) {
      const x = clamp(X(m.x), area.x + 4, area.x + area.w - 4);
      const y = clamp(Y(m.y), area.y + 4, area.y + area.h - 4);
      ctx.fillStyle = m.color || '#ffb454';
      ctx.beginPath(); ctx.arc(x, y, 4.2, 0, TAU); ctx.fill();
      ctx.strokeStyle = 'rgba(8,13,24,0.9)'; ctx.lineWidth = 1.5; ctx.stroke();
      if (m.label) {
        ctx.font = '11px ' + MONO; ctx.fillStyle = m.color || '#ffd9a3';
        const tw = ctx.measureText(m.label).width;
        const align = m.align || 'left';
        const lx = align === 'right' ? x - 8 - tw : align === 'center' ? x - tw / 2 : x + 8;
        const ly = clamp(y + (m.dy != null ? m.dy : -17), area.y + 6, area.y + area.h - 16);
        ctx.textAlign = 'left'; ctx.textBaseline = 'top';
        ctx.fillText(m.label, clamp(lx, area.x + 6, area.x + area.w - tw - 6), ly);
      }
    });
    return { ctx: ctx, w: w, h: h, area: area, X: X, Y: Y };
  }

  function roHtml(items) {
    return items.map(function (r) {
      return '<div class="ro ' + (r.cls || '') + '"><b>' + r.v + '</b><span>' + r.l + '</span></div>';
    }).join('');
  }

  function arcArrow(ctx, cx, cy, r, a0, a1, color, cw, width) {
    ctx.strokeStyle = color; ctx.fillStyle = color; ctx.lineWidth = width || 1.8; ctx.lineCap = 'round';
    ctx.beginPath(); ctx.arc(cx, cy, r, a0, a1, cw); ctx.stroke();
    const tip = a1;
    const tx = cx + r * Math.cos(tip), ty = cy + r * Math.sin(tip);
    const dir = cw ? -1 : 1;
    const ang = tip + dir * Math.PI / 2;
    const hs = 8;
    ctx.beginPath();
    ctx.moveTo(tx + Math.cos(ang) * hs, ty + Math.sin(ang) * hs);
    ctx.lineTo(tx + Math.cos(ang + 2.5) * hs, ty + Math.sin(ang + 2.5) * hs);
    ctx.lineTo(tx + Math.cos(ang - 2.5) * hs, ty + Math.sin(ang - 2.5) * hs);
    ctx.closePath(); ctx.fill();
  }

  /* ---------------- page hero visuals ---------------- */
  const VISUALS = {
    field: {
      draw: function (canvas, prm, out) {
        const gamma1 = +prm.gamma1, rc = +prm.r1;
        const xMax = 4.2 * rc;
        const pk = P.lambOseenPeak(gamma1, rc);
        if (prm.mode === 'omega') {
          const om0 = gamma1 / (2 * Math.PI * rc * rc);
          const pts = [];
          for (let i = 0; i <= 220; i++) {
            const r = xMax * i / 220;
            pts.push([r, r < 1e-6 ? om0 : P.lambOseenAngularVelocity(r, gamma1, rc)]);
          }
          drawChart(canvas, {
            xMin: 0, xMax: xMax, yMin: 0, yMax: om0 * 1.16,
            xLabel: 'r — расстояние от оси, м', yLabel: 'Ω₁(r), рад/с',
            series: [{ pts: pts, color: '#5fd3f3', width: 2.4, fill: 'rgba(95,211,243,0.10)' }],
            vLines: [{ x: rc, label: 'R_c = ' + fmt(rc, 4) + ' м', color: 'rgba(255,180,84,0.85)' }],
            markers: [
              { x: rc, y: P.lambOseenAngularVelocity(rc, gamma1, rc), label: 'Ω₁(R_c) = ' + fmt(P.lambOseenAngularVelocity(rc, gamma1, rc), 4) + ' рад/с', color: '#ffb454', dy: -18 },
            ],
          });
          out.innerHTML = roHtml([
            { v: fmt(om0, 4) + ' рад/с', l: 'Ω₁(0) = Γ₁/(2πR_c²)', cls: 'cyan' },
            { v: fmt(P.lambOseenAngularVelocity(rc, gamma1, rc), 4) + ' рад/с', l: 'Ω₁(R_c) — на кромке ядра', cls: 'accent' },
            { v: fmt(P.lambOseenAngularVelocity(2 * rc, gamma1, rc), 4) + ' рад/с', l: 'Ω₁(2R_c) — вдвое дальше' },
            { v: fmt(2 * Math.PI / P.lambOseenAngularVelocity(rc, gamma1, rc), 4) + ' с', l: 'период оборота на R_c' },
          ]);
          return;
        }
        const pts = [];
        for (let i = 0; i <= 220; i++) {
          const r = xMax * i / 220;
          pts.push([r, P.lambOseen(r, gamma1, rc)]);
        }
        drawChart(canvas, {
          xMin: 0, xMax: xMax, yMin: 0, yMax: pk.vPeak * 1.16,
          xLabel: 'r — расстояние от оси, м', yLabel: 'u_θ(r), м/с',
          series: [{ pts: pts, color: '#5fd3f3', width: 2.4, fill: 'rgba(95,211,243,0.10)' }],
          vLines: [{ x: pk.rPeak, label: 'r_peak = 1.1209·R_c', color: 'rgba(255,180,84,0.85)', top: 26 }],
          markers: [{ x: pk.rPeak, y: pk.vPeak, label: 'V_peak = ' + fmt(pk.vPeak, 5) + ' м/с', color: '#ffb454', dy: -18 }],
        });
        out.innerHTML = roHtml([
          { v: fmt(pk.vPeak, 5) + ' м/с', l: 'V_peak — пик Ламба–Озена', cls: 'accent' },
          { v: fmt(pk.rPeak, 4) + ' м', l: 'r_peak = √x* · R_c, x* = ' + fmt(P.BURGERS_ROTT_X, 4), cls: 'cyan' },
          { v: fmt(P.lambOseen(2 * rc, gamma1, rc), 4) + ' м/с', l: 'u_θ на r = 2R_c' },
          { v: fmt(P.lambOseenAngularVelocity(rc, gamma1, rc), 4) + ' рад/с', l: 'Ω₁(R_c) = u_θ(R_c)/R_c' },
        ]);
      },
    },

    axes: {
      draw: function (canvas, prm, out) {
        const p = Object.assign(P.defaultParams(), { gamma1: +prm.gamma1, R1: +prm.r1 });
        const om0 = p.gamma1 / (2 * Math.PI * p.R1 * p.R1);
        const rhoMid = P.straightAxisOffset(p.H / 2, p);
        const xMax = Math.max(4 * p.R1, rhoMid * 1.5);
        const pts = [];
        for (let i = 0; i <= 220; i++) {
          const r = xMax * i / 220;
          pts.push([r, r < 1e-6 ? om0 : P.lambOseenAngularVelocity(r, p.gamma1, p.R1)]);
        }
        const omMid = P.lambOseenAngularVelocity(rhoMid, p.gamma1, p.R1);
        const phaseRad = (+prm.phase) * Math.PI / 180;
        const psiMid = p.handedness * (P.helixWavenumber(p) * p.H / 2 - phaseRad);
        drawChart(canvas, {
          xMin: 0, xMax: xMax, yMin: 0, yMax: om0 * 1.16,
          xLabel: 'r — расстояние от оси, м', yLabel: 'Ω₁(r), рад/с',
          series: [{ pts: pts, color: '#5fd3f3', width: 2.4, fill: 'rgba(95,211,243,0.10)' }],
          vLines: [
            { x: p.R1, label: 'R₁ = ' + fmt(p.R1, 4) + ' м', color: 'rgba(255,180,84,0.85)' },
            { x: rhoMid, label: 'ρ(H/2) = ' + fmt(rhoMid, 4) + ' м', color: 'rgba(179,157,251,0.9)', top: 26 },
          ],
          markers: [
            { x: rhoMid, y: omMid, label: 'Ω₁(ρ) = ' + fmt(omMid, 4) + ' рад/с', color: '#b39dfb', dy: 8, align: 'left' },
          ],
        });
        out.innerHTML = roHtml([
          { v: fmt(omMid, 4) + ' рад/с', l: 'Ω₁ на радиусе оси ρ(H/2) = z·tanα', cls: 'cyan' },
          { v: fmt(omMid / P.precessionOmega(p), 4) + ' ×', l: 'во столько раз быстрее прецессии Ω_p', cls: 'accent' },
          { v: fmt(khSafe(p), 5) + ' рад/м', l: 'k_h = 2/(H·tanα)' },
          { v: fmt(psiMid, 4) + ' рад', l: 'ψ(H/2) при Ω_p·t = ' + (+prm.phase) + '°' },
        ]);
      },
    },

    cores: {
      draw: function (canvas, prm, out) {
        const t = +prm.t, nu = +prm.nu;
        const T = 60;
        const p = P.defaultParams();
        const rc2s = 1.25 * p.R2;
        const c1 = [], c2 = [];
        for (let i = 0; i <= 120; i++) {
          const tt = T * i / 120;
          c1.push([tt, P.coreRadius(p.R1, nu, tt)]);
          c2.push([tt, Math.sqrt(rc2s * rc2s + 4 * nu * tt)]);
        }
        const yMax = Math.max(c1[120][1], c2[120][1]) * 1.10;
        const v1 = P.coreRadius(p.R1, nu, t), v2 = Math.sqrt(rc2s * rc2s + 4 * nu * t);
        const Tv = P.wobblePeriod(p);
        drawChart(canvas, {
          xMin: 0, xMax: T, yMin: 0, yMax: yMax, xTicks: 6,
          xLabel: 't — время, с', yLabel: 'радиус ядра, м',
          series: [
            { pts: c1, color: '#5fd3f3', width: 2.4, fill: 'rgba(95,211,243,0.08)' },
            { pts: c2, color: '#9ae6fb', width: 2.0, dash: [6, 4] },
          ],
          vLines: [{ x: t, color: 'rgba(255,180,84,0.85)', label: 't = ' + t.toFixed(1) + ' с' }],
          markers: [
            { x: t, y: v1, label: 'R_c1 = ' + fmt(v1, 4) + ' м', color: '#ffb454', dy: -18 },
            { x: t, y: v2, label: 'R_c2 = ' + fmt(v2, 4) + ' м', color: '#ffb454', dy: 9, align: 'left' },
          ],
        });
        out.innerHTML = roHtml([
          { v: fmt(v1, 4) + ' м', l: 'R_c1(t) — ядро ствола', cls: 'cyan' },
          { v: fmt(v2, 4) + ' м', l: 'R_c2(H/2, t) — боковое ядро' },
          { v: fmt(4 * nu * t, 4) + ' м²', l: 'прирост R_c1² = 4νt', cls: 'accent' },
          { v: fmt(P.coreRadius(p.R1, nu, Tv), 5) + ' м', l: 'R_c1 при T_w = 23.926 с' },
        ]);
      },
    },

    phase: {
      draw: function (canvas, prm, out) {
        const fit = fitCanvas(canvas);
        const ctx = fit.ctx, w = fit.w, h = fit.h;
        ctx.fillStyle = 'rgba(9,15,28,0.72)'; roundRect(ctx, 0, 0, w, h, 14); ctx.fill();
        const p = Object.assign(P.defaultParams(), {
          kappaW: +prm.kappaW, gamma1: +prm.gamma1,
          handedness: (+prm.sigma > 0 ? 1 : -1),
        });
        const zm = 0.72 * p.H;
        const rho = P.straightAxisOffset(zm, p);
        const rc2 = P.lateralCoreRadius(zm, p, 0);
        const envR = P.envelope(zm, p, 0);
        const kh = P.helixWavenumber(p);
        const om = P.precessionOmega(p);
        const Tw = P.wobblePeriod(p);
        const phaseRad = (+prm.phase) * Math.PI / 180;
        const cx = w * 0.5, cy = h * 0.47;
        const R = Math.min(w, h) * 0.36;
        const sc = R / (envR * 1.04);

        // crosshair
        ctx.strokeStyle = 'rgba(140,170,210,0.14)'; ctx.lineWidth = 1;
        ctx.beginPath(); ctx.moveTo(cx - R * 1.04, cy); ctx.lineTo(cx + R * 1.04, cy); ctx.moveTo(cx, cy - R * 1.04); ctx.lineTo(cx, cy + R * 1.04); ctx.stroke();
        // envelope
        ctx.strokeStyle = 'rgba(255,180,84,0.8)'; ctx.lineWidth = 1.4; ctx.setLineDash([6, 5]);
        ctx.beginPath(); ctx.arc(cx, cy, envR * sc, 0, TAU); ctx.stroke(); ctx.setLineDash([]);
        // trunk
        ctx.fillStyle = 'rgba(95,211,243,0.18)'; ctx.strokeStyle = 'rgba(95,211,243,0.9)'; ctx.lineWidth = 1.6;
        ctx.beginPath(); ctx.arc(cx, cy, p.R1 * sc, 0, TAU); ctx.fill(); ctx.stroke();
        // lateral core circle at its current position + orbit ring
        ctx.strokeStyle = 'rgba(179,157,251,0.5)'; ctx.lineWidth = 1.2; ctx.setLineDash([3, 4]);
        ctx.beginPath(); ctx.arc(cx, cy, rho * sc, 0, TAU); ctx.stroke(); ctx.setLineDash([]);
        // precession trail
        for (let j = 1; j <= 60; j++) {
          const ph = p.handedness * (kh * zm - (phaseRad - j * 0.045));
          const x = cx + rho * sc * Math.cos(ph), y = cy - rho * sc * Math.sin(ph);
          ctx.fillStyle = 'rgba(179,157,251,' + (0.55 * (1 - j / 61)).toFixed(3) + ')';
          ctx.beginPath(); ctx.arc(x, y, 2.2 + 2.8 * (1 - j / 61), 0, TAU); ctx.fill();
        }
        // lateral core now
        const psi = p.handedness * (kh * zm - phaseRad);
        const ax = cx + rho * sc * Math.cos(psi), ay = cy - rho * sc * Math.sin(psi);
        ctx.strokeStyle = 'rgba(179,157,251,0.85)'; ctx.lineWidth = 1.4;
        ctx.beginPath(); ctx.moveTo(cx, cy); ctx.lineTo(ax, ay); ctx.stroke();
        ctx.fillStyle = 'rgba(95,211,243,0.55)'; ctx.strokeStyle = 'rgba(160,236,255,0.95)'; ctx.lineWidth = 1.5;
        ctx.beginPath(); ctx.arc(ax, ay, Math.max(5, rc2 * sc), 0, TAU); ctx.fill(); ctx.stroke();
        ctx.fillStyle = '#ffb454'; ctx.beginPath(); ctx.arc(ax, ay, 4, 0, TAU); ctx.fill();
        // rotation arrow
        const cw = p.handedness > 0;
        arcArrow(ctx, cx, cy, R * 1.02, cw ? -0.9 : 0.9, cw ? -2.2 : 2.2, 'rgba(255,180,84,0.9)', cw, 2);
        // labels
        ctx.font = '11px ' + MONO; ctx.fillStyle = '#9fb2cc'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
        ctx.fillText('топ-вид · z = 0.72·H', 16, 14);
        ctx.fillText('R_env = ' + fmt(envR, 4) + ' м', 16, 30);
        ctx.fillStyle = '#ffd9a3';
        ctx.fillText('ψ = ' + fmt(psi, 4) + ' рад', 16, h - 28);
        ctx.fillStyle = '#c9bcff';
        ctx.textAlign = 'right';
        ctx.fillText('σ = ' + (p.handedness > 0 ? '+1' : '−1') + ' · Ω_p·t = ' + (+prm.phase) + '°', w - 16, h - 28);
        out.innerHTML = roHtml([
          { v: fmt(om, 4) + ' рад/с', l: 'Ω_p = κ_w·Γ₁/(2πR₁²)', cls: 'cyan' },
          { v: fmt(Tw, 5) + ' с', l: 'T_wobble = 2π/Ω_p', cls: 'accent' },
          { v: fmt(om / kh, 4) + ' м/с', l: 'фазовая скорость Ω_p/k_h' },
          { v: fmt(kh, 5) + ' рад/м', l: 'k_h = 2/(H·tanα)' },
        ]);
      },
    },

    envelope: {
      draw: function (canvas, prm, out) {
        const p = Object.assign(P.defaultParams(), { alphaDeg: +prm.alphaDeg, nu: +prm.nu });
        const t = +prm.t;
        const env = [], rho2 = [];
        for (let i = 0; i <= 120; i++) {
          const z = p.H * i / 120;
          env.push([P.envelope(Math.max(z, 1e-6), p, t), z]);
          rho2.push([P.straightAxisOffset(z, p) + P.lateralCoreRadius(z, p, t), z]);
        }
        const xMax = P.envelope(p.H, p, t) * 1.08;
        const eMid = P.envelope(p.H / 2, p, t), eTop = P.envelope(p.H, p, t);
        drawChart(canvas, {
          xMin: 0, xMax: xMax, yMin: 0, yMax: p.H, yTicks: 4, xTicks: 5,
          xLabel: 'радиус R, м', yLabel: 'высота z, м',
          series: [
            { pts: rho2, color: 'rgba(154,230,251,0.75)', width: 1.6, dash: [5, 4] },
            { pts: env, color: '#ffb454', width: 2.6, fill: 'rgba(255,180,84,0.10)' },
          ],
          vLines: [{ x: p.R1, label: 'R₁ = ' + fmt(p.R1, 4) + ' м', color: 'rgba(95,211,243,0.8)' }],
          markers: [
            { x: eMid, y: p.H / 2, label: 'R_env(H/2) = ' + fmt(eMid, 4) + ' м', color: '#ffb454', dy: 8, align: 'left' },
            { x: eTop, y: p.H, label: 'R_env(H) = ' + fmt(eTop, 4) + ' м', color: '#ffb454', dy: -18, align: 'right' },
          ],
        });
        out.innerHTML = roHtml([
          { v: fmt(P.tanAlpha(p), 4), l: 'tan α — наклон конверта', cls: 'accent' },
          { v: fmt(eTop, 4) + ' м', l: 'R_env(H, t) — облачная база', cls: 'cyan' },
          { v: fmt(P.helixLength(p), 5) + ' м', l: 'L_helix (замкнутая форма)' },
          { v: fmt(P.straightAxisLength(p), 5) + ' м', l: 'H/cosα — прямая наклонная ось' },
        ]);
      },
    },

    t2: {
      draw: function (canvas, prm, out) {
        const fit = fitCanvas(canvas);
        const ctx = fit.ctx, w = fit.w, h = fit.h;
        ctx.fillStyle = 'rgba(9,15,28,0.72)'; roundRect(ctx, 0, 0, w, h, 14); ctx.fill();
        const p = Object.assign(P.defaultParams(), { alphaDeg: +prm.alphaDeg, nu: +prm.nu });
        const t = +prm.t;
        const fs = [0.12, 0.5, 0.88];
        const pw = w / fs.length;
        const topH = 36, bottomH = 44;
        const ang = -Math.PI * 0.22;
        fs.forEach(function (fz, i) {
          const z = fz * p.H;
          const rho = P.straightAxisOffset(z, p);
          const rc2 = P.lateralCoreRadius(z, p, t);
          const renv = P.envelope(z, p, t);
          const ox = pw * i + pw / 2;
          const oy = topH + (h - topH - bottomH) * 0.5;
          const Rmax = Math.max(renv, rho + rc2, p.R1) * 1.12;
          const Rpx = Math.min(pw * 0.43, (h - topH - bottomH) * 0.46);
          const sc = Rpx / Rmax;
          if (i > 0) {
            ctx.strokeStyle = 'rgba(140,170,210,0.14)'; ctx.lineWidth = 1;
            ctx.beginPath(); ctx.moveTo(pw * i, 16); ctx.lineTo(pw * i, h - 16); ctx.stroke();
          }
          // envelope circle
          ctx.strokeStyle = 'rgba(255,180,84,0.82)'; ctx.setLineDash([5, 4]); ctx.lineWidth = 1.4;
          ctx.beginPath(); ctx.arc(ox, oy, renv * sc, 0, TAU); ctx.stroke(); ctx.setLineDash([]);
          // trunk circle
          ctx.fillStyle = 'rgba(95,211,243,0.22)'; ctx.strokeStyle = 'rgba(95,211,243,0.95)'; ctx.lineWidth = 1.6;
          ctx.beginPath(); ctx.arc(ox, oy, p.R1 * sc, 0, TAU); ctx.fill(); ctx.stroke();
          // lateral core
          const lx = ox + rho * sc * Math.cos(ang), ly = oy + rho * sc * Math.sin(ang);
          ctx.strokeStyle = 'rgba(140,170,210,0.5)'; ctx.setLineDash([3, 3]); ctx.lineWidth = 1;
          ctx.beginPath(); ctx.moveTo(ox, oy); ctx.lineTo(lx, ly); ctx.stroke(); ctx.setLineDash([]);
          ctx.fillStyle = 'rgba(95,211,243,0.44)'; ctx.strokeStyle = 'rgba(160,236,255,0.95)'; ctx.lineWidth = 1.5;
          ctx.beginPath(); ctx.arc(lx, ly, Math.max(3, rc2 * sc), 0, TAU); ctx.fill(); ctx.stroke();
          ctx.fillStyle = '#ffb454'; ctx.beginPath(); ctx.arc(lx, ly, 3.2, 0, TAU); ctx.fill();
          // texts
          ctx.font = '11px ' + MONO; ctx.textAlign = 'center'; ctx.textBaseline = 'top';
          ctx.fillStyle = '#cfe0f5';
          ctx.fillText('z = ' + Math.round(z) + ' м  (z/H = ' + fz.toFixed(2) + ')', ox, 12);
          ctx.fillStyle = '#8ea2bd';
          ctx.fillText('|A₂| = z·tanα = ' + fmt(rho, 4) + ' м', ox, h - bottomH + 6);
          ctx.fillText('R_c2 = ' + fmt(rc2, 4) + ' м · R_env = ' + fmt(renv, 4) + ' м', ox, h - bottomH + 22);
        });
        out.innerHTML = roHtml([
          { v: fmt(P.tanAlpha(p), 4), l: 'наклон конверта tan α', cls: 'accent' },
          { v: fmt(P.straightAxisOffset(p.H / 2, p), 4) + ' м', l: '|A₂| на середине высоты', cls: 'cyan' },
          { v: fmt(P.envelope(p.H, p, t), 4) + ' м', l: 'R_env(H, t) — облачная база' },
          { v: fmt(P.helixLength(p), 5) + ' м', l: 'L_helix (asinh) = квадратура' },
          { v: fmt(P.straightAxisLength(p), 5) + ' м', l: 'H / cosα — прямая ось' },
          { v: fmt(P.lateralCoreRadius(p.H / 2, p, t), 4) + ' м', l: 'R_c2(H/2, t)' },
        ]);
      },
    },

    chirality: {
      draw: function (canvas, prm, out) {
        const p = Object.assign(P.defaultParams(), { handedness: (+prm.sigma > 0 ? 1 : -1) });
        const mode = prm.mode || 'chi';
        if (mode === 'cot') {
          const pts = [];
          for (let i = 0; i <= 120; i++) { const zh = i / 120; pts.push([zh, P.thrustRatio(zh * p.H, p)]); }
          drawChart(canvas, {
            xMin: 0, xMax: 1, yMin: 0, yMax: 2.25, xTicks: 4,
            xLabel: 'z/H — безразмерная высота', yLabel: 'cot β = |F_z| / |F_θ|',
            series: [{ pts: pts, color: '#ffb454', width: 2.6, fill: 'rgba(255,180,84,0.10)' }],
            hLines: [{ y: 1, label: 'паритет сил · ⟨cot β⟩ = 1', color: 'rgba(179,157,251,0.75)' }],
            markers: [{ x: 0.5, y: 1, label: 'z = H/2: cot β = 1', color: '#ffb454', dy: -18 }],
          });
          out.innerHTML = roHtml([
            { v: '0 → 2', l: 'cot β от земли до облачной базы', cls: 'accent' },
            { v: '1', l: 'паритет на z = H/2', cls: 'cyan' },
            { v: fmt(P.chirality(p.H / 2, p), 2), l: 'χ(H/2) = ½ (β* = 45°)' },
            { v: fmt(P.thrustRatio(p.H, p), 2), l: 'cot β на z = H' },
          ]);
          return;
        }
        if (mode === 'wcs') {
          const pts = [];
          let best = { zh: 0, w: 0 };
          for (let i = 1; i <= 240; i++) {
            const z = p.H * i / 240;
            const wv = P.pumpingVelocity(z, p, 0);
            pts.push([z / p.H, wv]);
            if (Math.abs(wv) > Math.abs(best.w)) best = { zh: z / p.H, w: wv };
          }
          const neg = p.handedness < 0;
          drawChart(canvas, {
            xMin: 0, xMax: 1, yMin: neg ? -38 : 0, yMax: neg ? 0 : 38, xTicks: 4,
            xLabel: 'z/H — безразмерная высота', yLabel: 'w_cs(z) = σ·χ·u_θ2, м/с',
            series: [{ pts: pts, color: '#ffb454', width: 2.6, fill: 'rgba(255,180,84,0.10)', fillBase: 0 }],
            markers: [{ x: best.zh, y: best.w, label: 'max |w_cs| = ' + fmt(Math.abs(best.w), 5) + ' м/с при z/H = ' + best.zh.toFixed(3), color: '#ffb454', dy: neg ? 10 : -18 }],
          });
          out.innerHTML = roHtml([
            { v: fmt(Math.abs(best.w), 5) + ' м/с', l: 'max |w_cs|' + (neg ? ' (σ = −1: вниз)' : ' (σ = +1: вверх)'), cls: 'accent' },
            { v: best.zh.toFixed(3), l: 'z/H максимума насоса', cls: 'cyan' },
            { v: '41.43 м/с', l: 'оценка ½·u_θ2(0)' },
            { v: fmt(P.chirality(0.42 * p.H, p), 4), l: 'χ при z/H = 0.42' },
          ]);
          return;
        }
        const pts = [];
        for (let i = 0; i <= 120; i++) { const zh = i / 120; pts.push([zh, P.chirality(zh * p.H, p)]); }
        drawChart(canvas, {
          xMin: 0, xMax: 1, yMin: 0, yMax: 0.6, xTicks: 4, yTicks: 4,
          xLabel: 'z/H — безразмерная высота', yLabel: 'χ(z) = sin β · cos β',
          series: [{ pts: pts, color: '#ffb454', width: 2.6, fill: 'rgba(255,180,84,0.10)' }],
          vLines: [{ x: 0.5, label: 'β* = 45°', color: 'rgba(255,180,84,0.5)' }],
          hLines: [{ y: P.meanChirality(), label: '⟨χ⟩ = ln 5 / 4 = 0.4024', color: 'rgba(154,230,251,0.75)' }],
          markers: [{ x: 0.5, y: 0.5, label: 'χ_max = ½ при z = H/2', color: '#ffb454', dy: -18 }],
        });
        out.innerHTML = roHtml([
          { v: '0.5', l: 'χ_max при β* = 45° (z = H/2)', cls: 'accent' },
          { v: fmt(P.meanChirality(), 5), l: '⟨χ⟩ = ln 5 / 4', cls: 'cyan' },
          { v: fmt(P.helixWavenumber(p) * p.H, 5), l: 'k_h·H = 2 / tanα' },
          { v: fmt(P.braggResonanceKelvin(p), 5), l: 'n_res = 2 / (π tanα)' },
        ]);
      },
    },

    precession: {
      draw: function (canvas, prm, out) {
        const fit = fitCanvas(canvas);
        const ctx = fit.ctx, w = fit.w, h = fit.h;
        ctx.fillStyle = 'rgba(9,15,28,0.72)'; roundRect(ctx, 0, 0, w, h, 14); ctx.fill();
        const p = Object.assign(P.defaultParams(), { kappaW: +prm.kappaW, gamma1: +prm.gamma1, R1: +prm.r1 });
        const om = P.precessionOmega(p), Tw = P.wobblePeriod(p), kh = P.helixWavenumber(p);
        const leftW = w * 0.44;
        const zm = 0.72 * p.H;
        const rho = P.straightAxisOffset(zm, p), envR = P.envelope(zm, p, 0);
        const cx = leftW * 0.52, cy = h * 0.54;
        const R = Math.min(leftW * 0.38, h * 0.33);
        const sc = R / (envR * 1.04);
        ctx.strokeStyle = 'rgba(255,180,84,0.8)'; ctx.lineWidth = 1.4; ctx.setLineDash([6, 5]);
        ctx.beginPath(); ctx.arc(cx, cy, envR * sc, 0, TAU); ctx.stroke(); ctx.setLineDash([]);
        ctx.fillStyle = 'rgba(95,211,243,0.18)'; ctx.strokeStyle = 'rgba(95,211,243,0.9)'; ctx.lineWidth = 1.6;
        ctx.beginPath(); ctx.arc(cx, cy, p.R1 * sc, 0, TAU); ctx.fill(); ctx.stroke();
        ctx.strokeStyle = 'rgba(179,157,251,0.5)'; ctx.lineWidth = 1.2; ctx.setLineDash([3, 4]);
        ctx.beginPath(); ctx.arc(cx, cy, rho * sc, 0, TAU); ctx.stroke(); ctx.setLineDash([]);
        const phaseRad = (+prm.phase) * Math.PI / 180;
        const psi = kh * zm - phaseRad;
        for (let j = 1; j <= 50; j++) {
          const ph = kh * zm - (phaseRad - j * 0.05);
          const x = cx + rho * sc * Math.cos(ph), y = cy - rho * sc * Math.sin(ph);
          ctx.fillStyle = 'rgba(179,157,251,' + (0.5 * (1 - j / 51)).toFixed(3) + ')';
          ctx.beginPath(); ctx.arc(x, y, 2 + 2.6 * (1 - j / 51), 0, TAU); ctx.fill();
        }
        const ax = cx + rho * sc * Math.cos(psi), ay = cy - rho * sc * Math.sin(psi);
        ctx.strokeStyle = 'rgba(179,157,251,0.85)'; ctx.lineWidth = 1.4;
        ctx.beginPath(); ctx.moveTo(cx, cy); ctx.lineTo(ax, ay); ctx.stroke();
        ctx.fillStyle = '#ffb454'; ctx.beginPath(); ctx.arc(ax, ay, 4.6, 0, TAU); ctx.fill();
        arcArrow(ctx, cx, cy, R * 1.0, -0.9, -2.2, 'rgba(255,180,84,0.9)', true, 2);
        ctx.font = '11px ' + MONO; ctx.fillStyle = '#9fb2cc'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
        ctx.fillText('топ-вид · z = 0.72·H', 16, 14);
        ctx.fillText('ρ = ' + fmt(rho, 4) + ' м', 16, 30);

        // ladder bars
        const ladder = P.phiLadder(p);
        const rx0 = leftW + w * 0.05, rw = w - rx0 - 22;
        const rTop = 54, rBot = h - 26;
        const rowH = (rBot - rTop) / 3;
        const maxT = Math.max(ladder[2].wobblePeriod, Tw) * 1.38;
        const names = ['S = 1', 'S = φ', 'S = φ²'];
        ctx.font = '11px ' + MONO; ctx.fillStyle = '#9fb2cc'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
        ctx.fillText('φ-лестница: T_wobble · S', rx0, 16);
        ladder.forEach(function (d, i) {
          const y = rTop + rowH * (i + 0.5);
          const bw = Math.max(4, rw * d.wobblePeriod / maxT);
          ctx.font = '11px ' + MONO; ctx.fillStyle = '#9fb2cc'; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
          ctx.fillText(names[i], rx0, y - 7);
          const grd = ctx.createLinearGradient(rx0, 0, rx0 + bw, 0);
          grd.addColorStop(0, 'rgba(95,211,243,0.9)'); grd.addColorStop(1, 'rgba(255,180,84,0.92)');
          ctx.fillStyle = grd; roundRect(ctx, rx0, y - 5, bw, 10, 5); ctx.fill();
          ctx.fillStyle = '#e8eef8'; ctx.font = '11px ' + MONO; ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
          ctx.fillText(fmt(d.wobblePeriod, 5) + ' с', rx0 + bw + 8, y);
        });
        out.innerHTML = roHtml([
          { v: fmt(om, 5) + ' рад/с', l: 'Ω_p = κ_w·Γ₁/(2πR₁²)', cls: 'cyan' },
          { v: fmt(Tw, 5) + ' с', l: 'T_wobble = 2π/Ω_p', cls: 'accent' },
          { v: fmt(P.trembleFrequency(p), 4) + ' рад/с', l: 'тремор ω_t = 6Ω_p (' + fmt(P.trembleFrequency(p) / TAU, 3) + ' Гц)' },
          { v: fmt(P.flexuralWaveFrequency(p), 4) + ' рад/с', l: 'изгибная волна ω_w = 0.8Ω_p' },
          { v: '23.93 / 38.71 / 62.64 с', l: 'периоды на лестнице ×1, ×φ, ×φ²' },
          { v: fmt(P.lambOseenPeak(P.gamma2(p), p.R2).vPeak, 5) + ' м/с', l: 'V_peak2 — инвариант лестницы' },
        ]);
      },
    },

    kelvin: {
      draw: function (canvas, prm, out) {
        const fit = fitCanvas(canvas);
        const ctx = fit.ctx, w = fit.w, h = fit.h;
        ctx.fillStyle = 'rgba(9,15,28,0.72)'; roundRect(ctx, 0, 0, w, h, 14); ctx.fill();
        const pad = { l: 62, r: 20, t: 32, b: 46 };
        const area = { x: pad.l, y: pad.t, w: w - pad.l - pad.r, h: h - pad.t - pad.b };
        const K = 12;
        const vals = [];
        let vmax = 0;
        for (let k = 1; k <= K; k++) { const v = P.kelvinLiaOmega(k); vals.push(v); if (v > vmax) vmax = v; }
        const yMax = vmax * 1.14;
        const xMin = 0.4, xMax = K + 0.6;
        const X = function (k) { return area.x + (k - xMin) / (xMax - xMin) * area.w; };
        const Y = function (v) { return area.y + area.h - v / yMax * area.h; };
        ctx.font = '11px ' + MONO;
        for (let i = 0; i <= 4; i++) {
          const v = yMax * i / 4; const y = Y(v);
          ctx.strokeStyle = i === 0 ? 'rgba(140,170,210,0.25)' : 'rgba(140,170,210,0.10)'; ctx.lineWidth = 1;
          ctx.beginPath(); ctx.moveTo(area.x, y); ctx.lineTo(area.x + area.w, y); ctx.stroke();
          ctx.fillStyle = '#8ea2bd'; ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
          ctx.fillText(tickFmt(v), area.x - 8, y);
        }
        for (let k = 1; k <= K; k++) {
          const x = X(k); const v = vals[k - 1];
          ctx.fillStyle = '#8ea2bd'; ctx.textAlign = 'center'; ctx.textBaseline = 'top';
          ctx.font = '11px ' + MONO;
          ctx.fillText(String(k), x, area.y + area.h + 8);
          const bw = Math.min(24, area.w / K * 0.52);
          const grd = ctx.createLinearGradient(0, Y(v), 0, area.y + area.h);
          grd.addColorStop(0, 'rgba(154,230,251,0.95)'); grd.addColorStop(1, 'rgba(95,211,243,0.22)');
          ctx.fillStyle = grd;
          roundRect(ctx, x - bw / 2, Y(v), bw, area.y + area.h - Y(v), 4); ctx.fill();
        }
        ctx.fillStyle = '#b9c7da'; ctx.font = '12px ' + SANS; ctx.textAlign = 'center'; ctx.textBaseline = 'bottom';
        ctx.fillText('k — номер моды Кельвина', area.x + area.w / 2, h - 2);
        ctx.save(); ctx.translate(13, area.y + area.h / 2); ctx.rotate(-Math.PI / 2);
        ctx.fillStyle = '#b9c7da'; ctx.font = '12px ' + SANS; ctx.textAlign = 'center'; ctx.textBaseline = 'top';
        ctx.fillText('ω_k, рад/с', 0, 0); ctx.restore();

        const p = Object.assign(P.defaultParams(), { alphaDeg: +prm.alphaDeg });
        const nres = P.braggResonanceKelvin(p);
        const nx = X(nres);
        ctx.save(); roundRect(ctx, area.x, area.y, area.w, area.h, 12); ctx.clip();
        if (nx >= area.x && nx <= area.x + area.w) {
          ctx.strokeStyle = 'rgba(255,180,84,0.95)'; ctx.lineWidth = 1.6; ctx.setLineDash([5, 4]);
          ctx.beginPath(); ctx.moveTo(nx, area.y); ctx.lineTo(nx, area.y + area.h); ctx.stroke(); ctx.setLineDash([]);
        }
        ctx.restore();
        ctx.font = '11px ' + MONO;
        const label = 'n_res = ' + fmt(nres, 4);
        const tw = ctx.measureText(label).width;
        ctx.fillStyle = '#ffd9a3'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
        ctx.fillText(label, clamp(nx > area.x + area.w * 0.6 ? nx - tw - 8 : nx + 8, area.x + 6, area.x + area.w - tw - 6), area.y + 8);
        ctx.fillStyle = '#9fb2cc'; ctx.textAlign = 'left';
        ctx.fillText('α = ' + (+prm.alphaDeg).toFixed(1) + '°' + (nres > 3 && nres < 4 ? ' · между модами 3 и 4' : nres >= 4 ? ' · n_res ≥ 4' : ' · n_res < 3'), 16, 16);
        out.innerHTML = roHtml([
          { v: fmt(nres, 5), l: 'n_res = 2 / (π tan α)', cls: 'accent' },
          { v: fmt(P.kelvinLiaOmega(1), 5) + ' рад/с', l: 'ω₁ — основная мода', cls: 'cyan' },
          { v: fmt(P.piNeedleGammaCertified(), 5) + ' с⁻¹', l: 'γ_π — сертификат Π-игл' },
          { v: fmt(P.kelvinQualityFactor(P.GAMMA_PI_CERTIFIED), 5), l: 'Q₁ = ω₁ / γ_π' },
        ]);
      },
    },

    schematic: {
      draw: function (canvas, prm, out) {
        const fit = fitCanvas(canvas);
        const ctx = fit.ctx, w = fit.w, h = fit.h;
        ctx.fillStyle = 'rgba(9,15,28,0.72)'; roundRect(ctx, 0, 0, w, h, 14); ctx.fill();
        const p = P.defaultParams();
        const groundY = h * 0.88, topY = h * 0.10;
        const s = (groundY - topY) / p.H;
        const hx = 2.0, cx = w * 0.46, yaw = -0.55;
        function project(x, y, z) {
          const xr = x * Math.cos(yaw) - y * Math.sin(yaw);
          const yr = x * Math.sin(yaw) + y * Math.cos(yaw);
          return { x: cx + xr * s * hx, y: groundY - z * s - yr * s * 0.30, depth: yr };
        }
        // height grid
        ctx.font = '11px ' + MONO; ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
        for (let i = 0; i <= 2; i++) {
          const z = p.H * i / 2; const y = groundY - z * s;
          ctx.strokeStyle = i === 0 ? 'rgba(140,170,210,0.22)' : 'rgba(140,170,210,0.09)';
          ctx.beginPath(); ctx.moveTo(84, y); ctx.lineTo(w - 16, y); ctx.stroke();
          ctx.fillStyle = '#7d91ad'; ctx.fillText(Math.round(z) + ' м', 78, y);
        }
        // envelope
        const N = 64; const right = [], left = [];
        for (let i = 0; i <= N; i++) {
          const z = p.H * i / N;
          const r = P.envelope(Math.max(z, 1e-6), p, 0);
          const y = groundY - z * s;
          right.push([cx + r * s * hx, y]); left.push([cx - r * s * hx, y]);
        }
        ctx.beginPath(); ctx.moveTo(right[0][0], right[0][1]);
        right.forEach(function (q) { ctx.lineTo(q[0], q[1]); });
        for (let i = left.length - 1; i >= 0; i--) ctx.lineTo(left[i][0], left[i][1]);
        ctx.closePath();
        const eg = ctx.createLinearGradient(0, topY, 0, groundY);
        eg.addColorStop(0, 'rgba(255,180,84,0.16)'); eg.addColorStop(1, 'rgba(255,180,84,0.03)');
        ctx.fillStyle = eg; ctx.fill();
        ctx.strokeStyle = 'rgba(255,180,84,0.8)'; ctx.lineWidth = 1.4; ctx.setLineDash([6, 5]);
        ctx.beginPath(); right.forEach(function (q, i) { if (i) ctx.lineTo(q[0], q[1]); else ctx.moveTo(q[0], q[1]); }); ctx.stroke();
        ctx.beginPath(); left.forEach(function (q, i) { if (i) ctx.lineTo(q[0], q[1]); else ctx.moveTo(q[0], q[1]); }); ctx.stroke();
        ctx.setLineDash([]);
        // helix
        const NH = 260; const hp = [];
        for (let i = 0; i <= NH; i++) {
          const z = p.H * i / NH; const a = P.screwAxis(z, 0, p);
          hp.push(project(a.x, a.y, z));
        }
        const drawPart = function (front) {
          for (let i = 0; i < NH; i++) {
            const a = hp[i], b = hp[i + 1]; const mid = (a.depth + b.depth) / 2;
            if ((mid >= 0) !== front) continue;
            const z = p.H * (i + 0.5) / NH;
            const rc2 = P.lateralCoreRadius(z, p, 0);
            ctx.strokeStyle = front ? 'rgba(95,211,243,0.34)' : 'rgba(95,211,243,0.12)';
            ctx.lineWidth = clamp(2 * rc2 * s * hx, 1.6, 90); ctx.lineCap = 'round';
            ctx.beginPath(); ctx.moveTo(a.x, a.y); ctx.lineTo(b.x, b.y); ctx.stroke();
            ctx.strokeStyle = front ? 'rgba(255,224,160,0.95)' : 'rgba(255,200,120,0.34)';
            ctx.lineWidth = front ? 2.2 : 1.4;
            ctx.beginPath(); ctx.moveTo(a.x, a.y); ctx.lineTo(b.x, b.y); ctx.stroke();
          }
        };
        drawPart(false);
        const xl = cx - p.R1 * s * hx, xr = cx + p.R1 * s * hx;
        const tg = ctx.createLinearGradient(xl, 0, xr, 0);
        tg.addColorStop(0, 'rgba(95,211,243,0.10)'); tg.addColorStop(0.5, 'rgba(150,228,255,0.36)'); tg.addColorStop(1, 'rgba(95,211,243,0.10)');
        ctx.fillStyle = tg; ctx.fillRect(xl, topY, xr - xl, groundY - topY);
        ctx.strokeStyle = 'rgba(130,220,250,0.72)'; ctx.lineWidth = 1.5;
        ctx.beginPath(); ctx.moveTo(xl, topY); ctx.lineTo(xl, groundY); ctx.moveTo(xr, topY); ctx.lineTo(xr, groundY); ctx.stroke();
        drawPart(true);
        // callouts
        ctx.font = '11px ' + MONO; ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
        ctx.fillStyle = 'rgba(154,230,251,0.95)';
        ctx.fillText('R₁ = 40 м', xr + 10, groundY - 24);
        ctx.fillStyle = 'rgba(255,208,140,0.95)';
        const zq = 0.62 * p.H; const rq = P.envelope(zq, p, 0);
        ctx.fillText('R_env(z) = ' + fmt(P.envelope(p.H, p, 0), 4) + ' м на H', cx + rq * s * hx + 10, groundY - zq * s - 6);
        ctx.fillText('ρ(z) = z·tanα', cx + p.H * P.tanAlpha(p) * 0.52 * s * hx + 14, groundY - 0.55 * p.H * s - 22);
        ctx.fillStyle = '#e8eef8';
        ctx.fillText('H = 1200 м', 16, 18);
        ctx.fillStyle = '#9fb2cc';
        ctx.fillText('k_h = ' + fmt(P.helixWavenumber(p), 5) + ' рад/м · α = 10° · Γ₂ = Γ₁/φ', 16, h - 14);
        out.innerHTML = roHtml([
          { v: fmt(P.precessionOmega(p), 5) + ' рад/с', l: 'Ω_p — прецессия', cls: 'cyan' },
          { v: fmt(P.wobblePeriod(p), 5) + ' с', l: 'T_wobble', cls: 'accent' },
          { v: fmt(P.helixLength(p), 5) + ' м', l: 'L_helix' },
          { v: fmt(P.braggResonanceKelvin(p), 5), l: 'n_res' },
          { v: fmt(P.maxPumping(p, 0).w, 5) + ' м/с', l: 'max w_cs' },
          { v: fmt(P.lambOseenPeak(p.gamma1, p.R1).vPeak, 5) + ' м/с', l: 'V_peak1' },
        ]);
      },
    },
  };

  function khSafe(p) { return P.helixWavenumber(p); }

  function escHtml(s) {
    return String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
  }

  /* ---------------- hero mounting ---------------- */
  let heroObservers = [];

  function mountHero(host, spec) {
    const canvas = $('.hero-canvas', host);
    const out = $('.hero-readouts', host);
    const controlsEl = $('.hero-controls', host);
    if (!canvas) return;
    const prm = {};
    (spec.controls || []).forEach(function (c) { prm[c.key] = c.value; });
    const draw = function () {
      const vis = spec.visual ? VISUALS[spec.visual] : null;
      if (!vis) return;
      try { vis.draw(canvas, prm, out); } catch (err) { console.error('visual ' + spec.visual + ' failed', err); }
    };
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
            $$('button', seg).forEach(function (x) { x.classList.toggle('on', x === bt); });
            draw();
          });
          seg.appendChild(bt);
        });
        row.appendChild(seg);
        controlsEl.appendChild(row);
      } else {
        const wrapEl = el('div', 'param');
        const outFmt = c.fmt || function (v) { return String(v); };
        wrapEl.appendChild(el('div', 'param-head', '<label>' + c.label + '</label><output>' + outFmt(prm[c.key]) + '</output>'));
        const inp = document.createElement('input');
        inp.type = 'range'; inp.min = c.min; inp.max = c.max; inp.step = c.step; inp.value = prm[c.key];
        inp.setAttribute('aria-label', c.label);
        inp.addEventListener('input', function () {
          prm[c.key] = parseFloat(inp.value);
          const o = $('output', wrapEl);
          if (o) o.textContent = outFmt(prm[c.key]);
          draw();
        });
        wrapEl.appendChild(inp);
        controlsEl.appendChild(wrapEl);
      }
    });
    if (window.ResizeObserver) {
      let raf = 0;
      const ro = new ResizeObserver(function () { cancelAnimationFrame(raf); raf = requestAnimationFrame(draw); });
      ro.observe(canvas);
      heroObservers.push(ro);
    }
    draw();
    requestAnimationFrame(function () { requestAnimationFrame(draw); });
  }

  /* ---------------- reveal on scroll, 3D studio host ---------------- */
  let revealObserver = null;
  let studioInstance = null;
  function wireReveal(root) {
    if (revealObserver) { revealObserver.disconnect(); revealObserver = null; }
    if (!window.IntersectionObserver || (window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches)) return;
    const els = $$('.block, .tile, .letter-card, .verify-card, .flow-card, .note-card, .faq-group', root);
    if (!els.length) return;
    revealObserver = new IntersectionObserver(function (entries) {
      entries.forEach(function (en) {
        if (en.isIntersecting) { en.target.classList.add('in'); revealObserver.unobserve(en.target); }
      });
    }, { rootMargin: '0px 0px -6% 0px', threshold: 0.04 });
    els.forEach(function (e, i) { e.classList.add('reveal'); e.style.transitionDelay = Math.min(i, 6) * 45 + 'ms'; revealObserver.observe(e); });
  }

  /* ---------------- page rendering ---------------- */
  function renderBlocks(blocks) {
    const frag = document.createDocumentFragment();
    (blocks || []).forEach(function (b) {
      const wrapEl = el('div', 'block');
      if (b.h) wrapEl.appendChild(el('h2', '', b.h));
      if (b.p) wrapEl.appendChild(el('p', '', b.p));
      if (b.formula) wrapEl.appendChild(el('div', 'formula', escHtml(b.formula)));
      frag.appendChild(wrapEl);
    });
    return frag;
  }

  function renderPageFaq(items) {
    const wrapEl = el('div', 'page-faq');
    wrapEl.appendChild(el('h2', '', 'Коротко о главном'));
    (items || []).forEach(function (it) {
      const d = el('details', 'faq-item');
      d.appendChild(el('summary', '', it.q));
      d.appendChild(el('div', 'faq-a', '<p>' + it.a + '</p>'));
      wrapEl.appendChild(d);
    });
    return wrapEl;
  }

  function renderLinks(links) {
    if (!links || !links.length) return null;
    const wrapEl = el('div', 'page-links');
    wrapEl.appendChild(el('div', 'lbl', 'Перевернуть дальше'));
    links.forEach(function (lk) {
      if (lk.to) {
        const a = el('a', 'flip-btn', lk.label);
        a.href = '#/page/' + lk.to;
        wrapEl.appendChild(a);
      } else if (lk.preset) {
        const b = el('button', 'flip-btn ghost', lk.label);
        b.type = 'button';
        b.addEventListener('click', function () { applyPreset(lk.preset); });
        wrapEl.appendChild(b);
      }
    });
    return wrapEl;
  }

  function pageTail(frag, page) {
    frag.appendChild(renderPageFaq(page.faq));
    const links = renderLinks(page.links);
    if (links) frag.appendChild(links);
    if (page.source) frag.appendChild(el('footer', 'page-src', 'Источник: ' + page.source));
    return frag;
  }

  function specialLetters(page) {
    const frag = document.createDocumentFragment();
    const fams = [];
    C.letters.forEach(function (l) { if (fams.indexOf(l.famRu) === -1) fams.push(l.famRu); });
    let activeFam = 'all';
    frag.appendChild(el('div', 'tiles',
      '<div class="tile"><b>20</b><span>букв в операторе M(q; k)</span></div>' +
      '<div class="tile"><b>3</b><span>эквивалентные формы записи</span></div>' +
      '<div class="tile"><b>4</b><span>буквы шнека: T2 · W · K · H</span></div>' +
      '<div class="tile ok"><b>12 <em>/ 12</em></b><span>проверок сборки — ok</span></div>'));
    const filter = el('div', 'letter-filter');
    const grid = el('div', 'letters-grid');
    const drawCards = function () {
      grid.innerHTML = '';
      C.letters.forEach(function (l) {
        if (activeFam !== 'all' && l.famRu !== activeFam) return;
        const card = el('div', 'letter-card' + (l.key ? ' key' : ''));
        card.innerHTML = '<div class="l-top"><span class="l-term">' + l.term + '</span>' + (l.key ? '<span class="l-key">ШНЕК</span>' : '') + '</div>' +
          '<div class="l-fam">' + l.famRu + '</div>' +
          '<div class="l-formula">' + escHtml(l.formula) + '</div>' +
          '<div class="l-what">' + l.what + '</div>' +
          '<div class="l-meta"><b>ручки k:</b> ' + escHtml(l.controls) + '</div>' +
          '<div class="l-meta"><b>модули:</b> ' + escHtml(l.modules) + '</div>';
        grid.appendChild(card);
      });
    };
    const allBtn = { id: 'all', label: 'Все · 20' };
    [allBtn].concat(fams.map(function (f) { return { id: f, label: f }; })).forEach(function (f) {
      const b = el('button', '', f.label); b.type = 'button'; b.classList.toggle('on', f.id === 'all');
      b.addEventListener('click', function () {
        activeFam = f.id;
        $$('button', filter).forEach(function (x) { x.classList.toggle('on', x === b); });
        drawCards();
      });
      filter.appendChild(b);
    });
    drawCards();
    frag.appendChild(filter);
    frag.appendChild(grid);
    const body = el('div', 'page-body'); body.appendChild(renderBlocks(page.blocks)); frag.appendChild(body);
    return pageTail(frag, page);
  }

  function specialVerify(page) {
    const frag = document.createDocumentFragment();
    frag.appendChild(el('div', 'tiles',
      '<div class="tile ok"><b>17 <em>/ 17</em></b><span>тождеств шнека · all_ok</span></div>' +
      '<div class="tile ok"><b>12 <em>/ 12</em></b><span>проверок сборки · all_ok</span></div>' +
      '<div class="tile ok"><b>33</b><span>теста lab/tests/</span></div>' +
      '<div class="tile ok"><b>34</b><span>проверки npm run selftest</span></div>'));
    const c1 = el('div', 'verify-card');
    c1.innerHTML = '<h2>Шнек · 17 тождеств</h2><div class="sub">lab/data/two_cylinder_corkscrew.json → verification · <span class="ok-badge">all_ok = true</span></div>' +
      '<table class="vtable">' + C.checksCorkscrew.map(function (c) {
        return '<tr><td class="lt">' + escHtml(c.letter) + '</td><td>' + c.text + (c.note ? '<span class="note">' + escHtml(c.note) + '</span>' : '') + '</td><td class="rs"><span class="ok-badge">ok</span></td></tr>';
      }).join('') + '</table>';
    frag.appendChild(c1);
    const c2 = el('div', 'verify-card');
    c2.innerHTML = '<h2>Сборка букв · 12 проверок</h2><div class="sub">lab/data/master_equation_assembly.json → verification · <span class="ok-badge">all_ok = true</span></div>' +
      '<table class="vtable">' + C.checksAssembly.map(function (c) {
        return '<tr><td class="lt">' + escHtml(c.letter) + '</td><td>' + c.text + '<span class="note">' + escHtml(c.result) + '</span></td><td class="rs"><span class="ok-badge">ok</span></td></tr>';
      }).join('') + '</table>';
    frag.appendChild(c2);
    const body = el('div', 'page-body'); body.style.marginTop = '18px'; body.appendChild(renderBlocks(page.blocks)); frag.appendChild(body);
    return pageTail(frag, page);
  }

  function specialScripts(page) {
    const frag = document.createDocumentFragment();
    const S = C.scriptsMap;
    frag.appendChild(el('div', 'tiles',
      '<div class="tile"><b>1</b><span>код с одной задачей — ядро lab/master_equation.py</span></div>' +
      '<div class="tile"><b>20</b><span>букв оператора</span></div>' +
      '<div class="tile ok"><b>33 + 34</b><span>теста Python + проверки браузерного двойника</span></div>' +
      '<div class="tile"><b>21</b><span>эксперимент в исследовательском пакете</span></div>'));
    const flow = el('div', 'flow');
    const core = el('div', 'flow-card core');
    core.innerHTML = '<h3>' + S.core.title + '</h3><span class="file">' + S.core.file + '</span><ul>' + S.core.points.map(function (p) { return '<li>' + p + '</li>'; }).join('') + '</ul>';
    flow.appendChild(core);
    const art = el('div', 'flow-card');
    art.innerHTML = '<h3>Артефакты · lab/data/</h3><span class="file">пишет lab/master_equation.py</span><div style="display:flex;flex-direction:column;gap:8px">' + S.artifacts.map(function (a) {
      return '<div class="pair"><b>' + a.file + '</b><span>' + a.what + '</span></div>';
    }).join('') + '</div>';
    flow.appendChild(art);
    const anc = el('div', 'flow-card');
    anc.innerHTML = '<h3>Якоря · с чем сверяются буквы</h3><span class="file">lab/data/*.json</span><div style="display:flex;flex-direction:column;gap:8px">' + C.anchors.filter(function (a) { return !/master_equation_assembly|two_cylinder_corkscrew/.test(a.file); }).map(function (a) {
      return '<div class="pair"><b>' + a.file + '</b><span>' + a.what + ' · <code>' + a.producer + '</code></span></div>';
    }).join('') + '</div>';
    flow.appendChild(anc);
    const ens = el('div', 'flow-card');
    ens.innerHTML = '<h3>' + S.ensemble.title + '</h3><span class="file">один блок — одна папка</span><div style="display:flex;flex-direction:column;gap:8px">' + S.ensemble.items.map(function (it) {
      return '<div class="pair"><b>' + it[0] + '</b><span>' + it[1] + '</span></div>';
    }).join('') + '</div>';
    flow.appendChild(ens);
    const br = el('div', 'flow-card');
    br.innerHTML = '<h3>' + S.browser.title + '</h3><span class="file">Vite + React + three.js + WebGL2</span><ul>' + S.browser.points.map(function (p) { return '<li>' + p + '</li>'; }).join('') + '</ul>';
    flow.appendChild(br);
    const ts = el('div', 'flow-card');
    ts.innerHTML = '<h3>' + S.tests.title + '</h3><span class="file">' + S.tests.file + '</span><ul>' + S.tests.points.map(function (p) { return '<li>' + p + '</li>'; }).join('') + '</ul>';
    flow.appendChild(ts);
    const rs = el('div', 'flow-card');
    rs.innerHTML = '<h3>' + S.research.title + '</h3><span class="file">lab/tornado_master_equation_lab/</span><ul>' + S.research.points.map(function (p) { return '<li>' + p + '</li>'; }).join('') + '</ul>';
    flow.appendChild(rs);
    frag.appendChild(flow);
    const cmdCard = el('div', 'verify-card');
    cmdCard.innerHTML = '<h2>Команды</h2>' +
      '<code class="cmd">python -m pip install -r lab/requirements.txt</code>' +
      '<code class="cmd">python -m lab.master_equation            # построить + проверить + записать протоколы</code>' +
      '<code class="cmd">python -m lab.master_equation --no-write # только проверить и напечатать</code>' +
      '<code class="cmd">cd lab &amp;&amp; PYTHONPATH=. python -m pytest tests -q   # 33 теста</code>' +
      '<code class="cmd">cd app &amp;&amp; npm ci &amp;&amp; npm run selftest         # 34 проверки браузерного двойника</code>' +
      '<div class="sub" style="margin:8px 0 0">' + S.seal + '</div>';
    frag.appendChild(cmdCard);
    const body = el('div', 'page-body'); body.appendChild(renderBlocks(page.blocks)); frag.appendChild(body);
    return pageTail(frag, page);
  }

  function specialAbout(page) {
    const frag = document.createDocumentFragment();
    const grid = el('div', 'note-grid');
    grid.innerHTML = '<div class="note-card"><b>1 · Смотрите сцену</b><span>Тяните мышью — поворот. Клик по точке «Поле / Оси / Ядра / Фаза / Конверт» открывает страницу-объяснение. Двойной клик — сброс камеры.</span></div>' +
      '<div class="note-card"><b>2 · Собирайте сцену</b><span>Справа — конструктор: включайте объекты и члены оператора, двигайте ползунки. Сцена и числа пересчитываются формулами в реальном времени.</span></div>' +
      '<div class="note-card"><b>3 · Читайте FAQ</b><span>Короткие ответы на 23 вопроса. У каждого — ссылка на визуальную страницу, где то же самое показано графиком и формулой.</span></div>';
    frag.appendChild(grid);
    const body = el('div', 'page-body'); body.appendChild(renderBlocks(page.blocks)); frag.appendChild(body);
    return pageTail(frag, page);
  }

  function renderSpecial(kind, page) {
    if (kind === 'letters') return specialLetters(page);
    if (kind === 'verify') return specialVerify(page);
    if (kind === 'scripts') return specialScripts(page);
    if (kind === 'about') return specialAbout(page);
    return renderBlocks(page.blocks);
  }

  function renderPage(id) {
    const page = C.pages[id];
    const host = $('#pageView');
    if (!page) { go('#/scene'); return; }
    heroObservers.forEach(function (ro) { ro.disconnect(); });
    heroObservers = [];
    if (studioInstance) { studioInstance.destroy(); studioInstance = null; }
    if (revealObserver) { revealObserver.disconnect(); revealObserver = null; }
    host.innerHTML = '';
    const metaEn = (isEn() && L.PAGE_META_EN && L.PAGE_META_EN[id]) ? L.PAGE_META_EN[id] : null;
    const pTitle = metaEn ? metaEn.title : page.title;
    const pKicker = metaEn ? metaEn.kicker : page.kicker;
    const pLead = metaEn ? metaEn.lead : page.lead;
    const crumbs = el('nav', 'crumbs', '<a href="#/scene">' + tr('page.crumbHome') + '</a><span class="sep">›</span><a href="#/faq">' + tr('page.crumbFaq') + '</a><span class="sep">›</span><span>' + escHtml(pTitle) + '</span>');
    if (FX && FX.createSourceChip) crumbs.appendChild(FX.createSourceChip(page.source || 'lab/master_equation.py'));
    host.appendChild(crumbs);
    const article = el('article', 'page');
    article.appendChild(el('header', 'page-head', '<div class="kicker">' + escHtml(pKicker) + '</div><h1>' + escHtml(pTitle) + '</h1><p class="lead">' + escHtml(pLead) + '</p>'));
    if (page.special) {
      article.appendChild(renderSpecial(page.special, page));
    } else {
      if (page.hero) {
        const hero = el('div', 'hero');
        if (page.hero.visual) {
          const cv = document.createElement('canvas');
          cv.className = 'hero-canvas';
          hero.appendChild(cv);
        }
        hero.appendChild(el('div', 'hero-readouts'));
        hero.appendChild(el('div', 'hero-controls'));
        if (page.hero.caption) hero.appendChild(el('div', 'hero-cap', page.hero.caption));
        article.appendChild(hero);
        mountHero(hero, page.hero);
      }
      if (window.FBStudio && window.FBStudio.has(id)) {
        const studioHost = el('div', 'studio-host');
        article.appendChild(studioHost);
        studioInstance = window.FBStudio.mount(studioHost, id);
      }
      const body = el('div', 'page-body');
      body.appendChild(renderBlocks(page.blocks));
      article.appendChild(body);
      article.appendChild(renderPageFaq(page.faq));
      const links = renderLinks(page.links);
      if (links) article.appendChild(links);
      if (page.source) article.appendChild(el('footer', 'page-src', tr('page.sourceLabel') + page.source));
      if (L && L.FLIPBOOK_ORDER) {
        const idx = L.FLIPBOOK_ORDER.indexOf(id);
        if (idx !== -1) {
          const pager = el('nav', 'fb-pager');
          const prevId = idx > 0 ? L.FLIPBOOK_ORDER[idx - 1] : null;
          const nextId = idx < L.FLIPBOOK_ORDER.length - 1 ? L.FLIPBOOK_ORDER[idx + 1] : null;
          const prevA = el('a', '', prevId ? tr('hud.prevCard') : tr('hud.backToScene'));
          prevA.href = prevId ? ('#/page/' + prevId) : '#/scene';
          pager.appendChild(prevA);
          if (nextId) {
            const nextA = el('a', '', tr('hud.nextCard'));
            nextA.href = '#/page/' + nextId;
            pager.appendChild(nextA);
          } else {
            const endA = el('a', '', tr('hud.backToScene') + ' ↺');
            endA.href = '#/scene';
            pager.appendChild(endA);
          }
          article.appendChild(pager);
        }
      }
    }
    host.appendChild(article);
    wireReveal(article);
    window.scrollTo(0, 0);
  }

  /* ---------------- FAQ view ---------------- */
  function renderFaq() {
    const host = $('#faqView');
    host.innerHTML = '';
    const groups = [];
    C.faq.forEach(function (f) { if (groups.indexOf(f.group) === -1) groups.push(f.group); });
    const tilesHtml = (L.ui().faq.tiles || []).map(function (t) {
      return '<div class="tile' + (t[2] ? ' ok' : '') + '"><b>' + t[0] + '</b><span>' + t[1] + '</span></div>';
    }).join('');
    const hero = el('div', 'faq-hero');
    hero.innerHTML = '<div class="kicker">' + tr('faq.kicker') + '</div>' +
      '<h1>' + tr('faq.title') + '</h1>' +
      '<p class="lead">' + tr('faq.lead') + '</p>' +
      '<div class="tiles">' + tilesHtml + '</div>';
    host.appendChild(hero);
    const tools = el('div', 'faq-tools');
    const search = el('label', 'search');
    search.innerHTML = '<svg width="16" height="16" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2"><circle cx="11" cy="11" r="7"/><path d="M20 20l-3.5-3.5"/></svg>';
    const inp = document.createElement('input');
    inp.type = 'search';
    inp.placeholder = tr('faq.searchPlaceholder');
    inp.setAttribute('aria-label', tr('faq.searchAria'));
    search.appendChild(inp);
    tools.appendChild(search);
    host.appendChild(tools);
    const listHost = el('div');
    host.appendChild(listHost);

    const build = function () {
      const q = inp.value.trim().toLowerCase();
      listHost.innerHTML = '';
      let shown = 0;
      groups.forEach(function (g) {
        const items = C.faq.filter(function (f) {
          if (f.group !== g) return false;
          const idx = C.faq.indexOf(f);
          const enItem = (isEn() && L.FAQ_EN && L.FAQ_EN[idx]) ? L.FAQ_EN[idx] : null;
          const fq = enItem ? enItem.q : f.q;
          const fa = enItem ? enItem.a : f.a;
          const fg = (isEn() && L.FAQ_GROUP_EN && L.FAQ_GROUP_EN[g]) ? L.FAQ_GROUP_EN[g] : g;
          if (!q) return true;
          return (fq + ' ' + fa + ' ' + fg).toLowerCase().indexOf(q) !== -1;
        });
        if (!items.length) return;
        const sec = el('section', 'faq-group');
        const gLabel = (isEn() && L.FAQ_GROUP_EN && L.FAQ_GROUP_EN[g]) ? L.FAQ_GROUP_EN[g] : g;
        sec.appendChild(el('h2', '', gLabel));
        items.forEach(function (f) {
          shown++;
          const idx = C.faq.indexOf(f);
          const enItem = (isEn() && L.FAQ_EN && L.FAQ_EN[idx]) ? L.FAQ_EN[idx] : null;
          const d = el('details', 'faq-item');
          d.appendChild(el('summary', '', enItem ? enItem.q : f.q));
          const a = el('div', 'faq-a', '<p>' + (enItem ? enItem.a : f.a) + '</p>');
          if (f.page) {
            const goEl = el('a', 'go', tr('faq.openPage'));
            goEl.href = '#/page/' + f.page;
            a.appendChild(goEl);
          }
          d.appendChild(a);
          sec.appendChild(d);
        });
        listHost.appendChild(sec);
      });
      if (!shown) listHost.appendChild(el('div', 'faq-empty', tr('faq.empty')));
    };
    inp.addEventListener('input', build);
    build();
    wireReveal(host);
    window.scrollTo(0, 0);
  }

  /* ---------------- router ---------------- */
  function go(hash) {
    if (location.hash === hash) onRoute();
    else location.hash = hash;
  }

  function applyStaticI18n() {
    const ui = L ? L.ui() : null;
    if (!ui) return;
    const setTxt = function (id, txt) { const n = document.getElementById(id); if (n) n.textContent = txt; };
    const setHtml = function (id, html) { const n = document.getElementById(id); if (n) n.innerHTML = html; };
    setTxt('brandSub', ui.brandSub);
    setTxt('introSub', ui.introSub);
    setTxt('topNote', ui.topNote);
    setTxt('stageTitle', ui.stageTitle);
    setTxt('stageSub', ui.stageSub);
    setTxt('liveBadge', ui.liveBadge);
    setHtml('stageCaption', ui.stageCaption);
    $$('#nav a').forEach(function (a) {
      const k = a.dataset.route;
      if (ui.nav && ui.nav[k]) a.textContent = ui.nav[k];
    });
    Object.keys(scene.pinEls || {}).forEach(function (id) {
      const lbl = tr('pinLabels.' + id, C.pinLabels[id]);
      const sp = scene.pinEls[id].querySelector('.pin-label');
      if (sp) sp.textContent = lbl;
      scene.pinEls[id].title = (isEn() ? 'Open module: ' : 'Открыть страницу: ') + lbl;
    });
    if (FX && FX.updateHudButtons) FX.updateHudButtons();
  }

  function makeSnapshot() {
    return {
      params: Object.assign({}, state.params),
      terms: Object.assign({}, state.terms),
      layers: Object.assign({}, state.layers),
      t: state.t,
    };
  }

  function restoreSnapshot(snap) {
    if (!snap) return;
    if (snap.params) state.params = Object.assign({}, state.params, snap.params);
    if (snap.terms) state.terms = Object.assign({}, snap.terms);
    if (snap.layers) state.layers = Object.assign({}, snap.layers);
    if (typeof snap.t === 'number') state.t = snap.t;
    syncBuilder();
  }

  function onRoute() {
    const rawHash = location.hash || '#/scene';
    const hash = rawHash.split('?')[0];
    const isScene = hash === '#/scene' || hash === '#/' || hash === '#';
    const isFaq = hash === '#/faq';
    const pageMatch = hash.match(/^#\/page\/([\w-]+)/);
    if (FX) {
      FX.recordVisit(hash, makeSnapshot());
    }
    $('#view-scene').hidden = !isScene;
    $('#view-faq').hidden = !isFaq;
    $('#view-page').hidden = !pageMatch;
    scene.setVisible(isScene);
    if (isScene) {
      syncBuilder();
      scene.resize();
      window.scrollTo(0, 0);
    } else if (isFaq) {
      renderFaq();
    } else if (pageMatch) {
      renderPage(pageMatch[1]);
    } else {
      location.hash = '#/scene';
      return;
    }
    const routeKey = isScene ? 'scene' : isFaq ? 'faq' : pageMatch[1];
    $$('#nav a').forEach(function (a) { a.classList.toggle('active', a.dataset.route === routeKey); });
  }

  function init() {
    buildBuilder();
    syncBuilder();
    scene.init();

    /* cinematic intro: only once per tab, skipped for reduced motion */
    const intro = $('#cineIntro');
    if (intro) {
      let seen = false;
      try { seen = !!sessionStorage.getItem('tl-cine'); sessionStorage.setItem('tl-cine', '1'); } catch (err) { seen = false; }
      if (seen || (window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches)) intro.remove();
      else setTimeout(function () { if (intro.parentNode) intro.remove(); }, 2700);
    }

    /* scroll progress line */
    const sp = $('#scrollProgress');
    const setProgress = function () {
      if (!sp) return;
      const d = document.documentElement;
      const max = d.scrollHeight - window.innerHeight;
      const f = max > 25 ? clamp(window.scrollY / max, 0, 1) : 0;
      sp.style.transform = 'scaleX(' + f.toFixed(4) + ')';
    };
    window.addEventListener('scroll', setProgress, { passive: true });
    window.addEventListener('resize', setProgress);
    window.addEventListener('hashchange', function () { setTimeout(setProgress, 90); });
    setProgress();

    /* Restore optional URL query parameters for shareable permalinks */
    try {
      const qStr = (location.hash.split('?')[1] || '');
      const spParams = new URLSearchParams(qStr);
      if (spParams.has('a')) state.params.alphaDeg = clamp(parseFloat(spParams.get('a')) || state.params.alphaDeg, 4, 20);
      if (spParams.has('H')) state.params.H = clamp(parseFloat(spParams.get('H')) || state.params.H, 600, 1800);
      if (spParams.has('R1')) state.params.R1 = clamp(parseFloat(spParams.get('R1')) || state.params.R1, 20, 80);
      if (spParams.has('g')) state.params.gamma1 = clamp(parseFloat(spParams.get('g')) || state.params.gamma1, 15000, 45000);
      if (spParams.has('s')) state.params.handedness = parseInt(spParams.get('s'), 10) < 0 ? -1 : 1;
    } catch (err) { /* ignore malformed params */ }

    applyStaticI18n();
    if (L) {
      L.onChange(function () {
        applyStaticI18n();
        buildBuilder();
        syncBuilder();
        onRoute();
      });
    }

    const langBtn = document.getElementById('langToggleBtn');
    if (langBtn && L) langBtn.addEventListener('click', function () { L.toggle(); if (FX) FX.playTick(); });

    if (FX) {
      FX.mountHud();
      FX.wireShortcuts();
      const bTrail = document.getElementById('hudTrailBtn');
      const bLasso = document.getElementById('hudLassoBtn');
      const bSound = document.getElementById('hudSoundBtn');
      const bFocus = document.getElementById('hudFocusBtn');
      const bShare = document.getElementById('hudShareBtn');
      const bKeys = document.getElementById('hudKeysBtn');
      if (bTrail) bTrail.addEventListener('click', function () { FX.toggleTrail(); });
      if (bLasso) bLasso.addEventListener('click', function () { FX.setLasso(!FX.isLassoOn()); });
      if (bSound) bSound.addEventListener('click', function () { FX.setSound(!FX.isSoundOn()); });
      if (bFocus) bFocus.addEventListener('click', function () { FX.toggleFocus(); });
      if (bShare) bShare.addEventListener('click', function () { FX.copyShareLink(); });
      if (bKeys) bKeys.addEventListener('click', function () { FX.toggleShortcuts(); });
    }

    /* Expose public API for flipbook-fx.js */
    window.FBApp = {
      go: go,
      getState: function () { return state; },
      restoreSnapshot: restoreSnapshot,
      refreshRoute: onRoute,
      togglePlay: function () { state.playing = !state.playing; syncBuilder(); },
      applyLanguage: applyStaticI18n,
    };

    window.addEventListener('hashchange', onRoute);
    if (!location.hash) history.replaceState(null, '', '#/scene');
    onRoute();
    document.addEventListener('keydown', function (e) {
      if (e.key === 'Escape' && location.hash.split('?')[0] !== '#/scene') go('#/scene');
    });
  }

  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', init);
  else init();
})();
