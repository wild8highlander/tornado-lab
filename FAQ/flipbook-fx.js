/*
 * Tornado Lab · Flipbook v2 — Signature flipbook.page effects & HUD:
 * - Portal dive transition (zoom-through from clicked hotspot)
 * - Freehand Lasso / Region Inspect (Shift+drag or toolbar toggle)
 * - Film-strip Time-Scrubber exploration trail (hotkey T)
 * - Synthesized Web Audio page-flip / click chimes (toggleable)
 * - Citation / source anchor popover chip
 * - Permalink share + toast notifications
 * - Scene Focus Mode (hotkey F)
 * - Keyboard shortcuts modal (hotkey ?)
 */
(function () {
  'use strict';

  const L = window.FBLang;
  const P = window.FBPhysics;

  /* ---------------- Audio Engine (Web Audio API, zero external files) ---------------- */
  let audioCtx = null;
  let soundOn = false;
  try { soundOn = localStorage.getItem('tl-sound') === '1'; } catch (e) { /* ignore */ }

  function ensureAudio() {
    if (!audioCtx && (window.AudioContext || window.webkitAudioContext)) {
      const AC = window.AudioContext || window.webkitAudioContext;
      audioCtx = new AC();
    }
    if (audioCtx && audioCtx.state === 'suspended') {
      try { audioCtx.resume(); } catch (e) { /* ignore */ }
    }
    return audioCtx;
  }

  function playFlip() {
    if (!soundOn) return;
    const ctx = ensureAudio();
    if (!ctx) return;
    try {
      const now = ctx.currentTime;
      const bufSize = Math.floor(ctx.sampleRate * 0.09);
      const buf = ctx.createBuffer(1, bufSize, ctx.sampleRate);
      const data = buf.getChannelData(0);
      for (let i = 0; i < bufSize; i++) {
        data[i] = (Math.random() * 2 - 1) * Math.sin((i / bufSize) * Math.PI);
      }
      const src = ctx.createBufferSource();
      src.buffer = buf;
      const filter = ctx.createBiquadFilter();
      filter.type = 'bandpass';
      filter.frequency.setValueAtTime(900, now);
      filter.frequency.exponentialRampToValueAtTime(2800, now + 0.09);
      filter.Q.value = 1.4;
      const gain = ctx.createGain();
      gain.gain.setValueAtTime(0.001, now);
      gain.gain.linearRampToValueAtTime(0.09, now + 0.02);
      gain.gain.exponentialRampToValueAtTime(0.001, now + 0.09);
      src.connect(filter).connect(gain).connect(ctx.destination);
      src.start(now);
    } catch (e) { /* ignore */ }
  }

  function playDive() {
    if (!soundOn) return;
    const ctx = ensureAudio();
    if (!ctx) return;
    try {
      const now = ctx.currentTime;
      const osc = ctx.createOscillator();
      const gain = ctx.createGain();
      osc.type = 'sine';
      osc.frequency.setValueAtTime(280, now);
      osc.frequency.exponentialRampToValueAtTime(640, now + 0.16);
      gain.gain.setValueAtTime(0.001, now);
      gain.gain.linearRampToValueAtTime(0.06, now + 0.03);
      gain.gain.exponentialRampToValueAtTime(0.001, now + 0.22);
      osc.connect(gain).connect(ctx.destination);
      osc.start(now);
      osc.stop(now + 0.24);
    } catch (e) { /* ignore */ }
  }

  function playTick() {
    if (!soundOn) return;
    const ctx = ensureAudio();
    if (!ctx) return;
    try {
      const now = ctx.currentTime;
      const osc = ctx.createOscillator();
      const gain = ctx.createGain();
      osc.type = 'triangle';
      osc.frequency.setValueAtTime(520, now);
      osc.frequency.exponentialRampToValueAtTime(340, now + 0.04);
      gain.gain.setValueAtTime(0.04, now);
      gain.gain.exponentialRampToValueAtTime(0.001, now + 0.045);
      osc.connect(gain).connect(ctx.destination);
      osc.start(now);
      osc.stop(now + 0.05);
    } catch (e) { /* ignore */ }
  }

  function setSound(on) {
    soundOn = !!on;
    try { localStorage.setItem('tl-sound', soundOn ? '1' : '0'); } catch (e) { /* ignore */ }
    if (soundOn) { ensureAudio(); playTick(); }
    updateHudButtons();
  }

  /* ---------------- Toast ---------------- */
  let toastTimer = null;
  function toast(msg, kind) {
    let el = document.getElementById('fbToast');
    if (!el) {
      el = document.createElement('div');
      el.id = 'fbToast';
      el.className = 'fb-toast';
      el.setAttribute('role', 'status');
      document.body.appendChild(el);
    }
    el.textContent = msg;
    el.className = 'fb-toast show' + (kind ? ' ' + kind : '');
    if (toastTimer) clearTimeout(toastTimer);
    toastTimer = setTimeout(function () { el.classList.remove('show'); }, 2400);
  }

  /* ---------------- Portal Dive Transition ---------------- */
  function portalDive(x, y, onMidpoint) {
    const reduced = window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches;
    if (reduced) {
      if (onMidpoint) onMidpoint();
      return;
    }
    playDive();
    const cx = typeof x === 'number' ? x : window.innerWidth / 2;
    const cy = typeof y === 'number' ? y : window.innerHeight / 2;
    const ov = document.createElement('div');
    ov.className = 'fb-portal';
    ov.style.setProperty('--px', cx + 'px');
    ov.style.setProperty('--py', cy + 'px');
    document.body.appendChild(ov);
    requestAnimationFrame(function () { ov.classList.add('active'); });
    setTimeout(function () {
      if (onMidpoint) onMidpoint();
      ov.classList.add('out');
      setTimeout(function () { if (ov.parentNode) ov.remove(); }, 340);
    }, 180);
  }

  /* ---------------- Exploration Trail (Time-Scrubber) ---------------- */
  const trail = [];
  let trailIdx = -1;
  let trailOpen = false;
  let suppressRecord = false;

  const TRAIL_COLORS = {
    scene: '#ffb454',
    faq: '#5fd3f3',
    field: '#5fd3f3',
    axes: '#ffb454',
    cores: '#ff9666',
    phase: '#b39dfb',
    envelope: '#4ade80',
    corkscrew: '#ffd27a',
    t2: '#4ade80',
    w: '#b39dfb',
    k: '#60a5fa',
    h: '#f472b6',
    letters: '#ffb454',
    verify: '#4ade80',
    scripts: '#94a3b8',
    about: '#94a3b8',
  };

  function getRouteInfo(hash) {
    const h = hash || '#/scene';
    const clean = h.split('?')[0];
    if (clean === '#/scene' || clean === '#/' || clean === '#') {
      return { key: 'scene', hash: '#/scene', title: L.t('nav.scene', 'Scene') };
    }
    if (clean === '#/faq') {
      return { key: 'faq', hash: '#/faq', title: 'FAQ' };
    }
    const m = clean.match(/^#\/page\/([\w-]+)/);
    if (m) {
      const id = m[1];
      const metaEn = L.PAGE_META_EN[id];
      const pageRu = window.FBC && window.FBC.pages && window.FBC.pages[id];
      const title = (L.get() === 'en' && metaEn)
        ? metaEn.title.split('—')[0].trim()
        : (pageRu ? pageRu.title.split('—')[0].trim() : id);
      return { key: id, hash: '#/page/' + id, title: title };
    }
    return { key: 'scene', hash: '#/scene', title: L.t('nav.scene', 'Scene') };
  }

  function recordVisit(hash, snapshot) {
    if (suppressRecord) { suppressRecord = false; return; }
    const info = getRouteInfo(hash);
    const last = trail[trailIdx];
    if (last && last.hash === info.hash) return;
    // Truncate forward history when branching
    if (trailIdx < trail.length - 1) trail.splice(trailIdx + 1);
    trail.push({
      hash: info.hash,
      key: info.key,
      title: info.title,
      color: TRAIL_COLORS[info.key] || '#5fd3f3',
      ts: new Date().toLocaleTimeString(L.t('locale', 'ru-RU'), { hour: '2-digit', minute: '2-digit', second: '2-digit' }),
      snapshot: snapshot || null,
    });
    if (trail.length > 30) trail.shift();
    trailIdx = trail.length - 1;
    renderTrail();
  }

  function jumpTrail(i) {
    if (i < 0 || i >= trail.length) return;
    trailIdx = i;
    const item = trail[i];
    suppressRecord = true;
    playFlip();
    if (window.FBApp && item.snapshot) window.FBApp.restoreSnapshot(item.snapshot);
    if (location.hash.split('?')[0] === item.hash) {
      if (window.FBApp) window.FBApp.refreshRoute();
    } else {
      location.hash = item.hash;
    }
    renderTrail();
  }

  function stepTrail(delta) {
    const next = trailIdx + delta;
    if (next >= 0 && next < trail.length) jumpTrail(next);
  }

  function toggleTrail(force) {
    trailOpen = typeof force === 'boolean' ? force : !trailOpen;
    const drawer = document.getElementById('fbTrailDrawer');
    if (drawer) {
      drawer.classList.toggle('open', trailOpen);
      drawer.setAttribute('aria-hidden', trailOpen ? 'false' : 'true');
    }
    if (trailOpen) renderTrail();
    updateHudButtons();
  }

  function renderTrail() {
    const drawer = document.getElementById('fbTrailDrawer');
    if (!drawer) return;
    const strip = drawer.querySelector('.fb-trail-strip');
    const scrub = drawer.querySelector('.fb-trail-scrub');
    const countEl = drawer.querySelector('.fb-trail-count');
    const titleEl = drawer.querySelector('.fb-trail-title');
    const subEl = drawer.querySelector('.fb-trail-sub');
    const clearBtn = drawer.querySelector('.fb-trail-clear');
    if (titleEl) titleEl.textContent = L.t('hud.trailHeader');
    if (subEl) subEl.textContent = L.t('hud.trailSub');
    if (clearBtn) clearBtn.textContent = L.t('hud.trailClear');
    if (countEl) countEl.textContent = trail.length ? (trailIdx + 1) + ' / ' + trail.length : '0';

    if (!strip) return;
    strip.innerHTML = '';
    if (!trail.length) {
      const empty = document.createElement('div');
      empty.className = 'fb-trail-empty';
      empty.textContent = L.t('hud.trailEmpty');
      strip.appendChild(empty);
      if (scrub) { scrub.min = 0; scrub.max = 0; scrub.value = 0; scrub.disabled = true; }
      return;
    }

    trail.forEach(function (item, idx) {
      const card = document.createElement('button');
      card.type = 'button';
      card.className = 'fb-trail-card' + (idx === trailIdx ? ' active' : '');
      card.style.setProperty('--tc', item.color);
      card.innerHTML =
        '<span class="fb-tc-dot"></span>' +
        '<span class="fb-tc-idx">' + String(idx + 1).padStart(2, '0') + '</span>' +
        '<span class="fb-tc-title">' + esc(item.title) + '</span>' +
        '<span class="fb-tc-time">' + esc(item.ts) + '</span>';
      card.addEventListener('click', function () { jumpTrail(idx); });
      strip.appendChild(card);
    });

    if (scrub) {
      scrub.disabled = trail.length < 2;
      scrub.min = 0;
      scrub.max = Math.max(0, trail.length - 1);
      scrub.value = trailIdx;
    }

    const active = strip.querySelector('.fb-trail-card.active');
    if (active && active.scrollIntoView) {
      active.scrollIntoView({ behavior: 'smooth', inline: 'center', block: 'nearest' });
    }
  }

  /* ---------------- Freehand Lasso / Region Inspect ---------------- */
  let lassoEnabled = false;
  let lassoDrawing = false;
  let lassoPts = [];
  let lassoCanvas = null;

  function setLasso(on) {
    lassoEnabled = !!on;
    const stage = document.getElementById('stage');
    if (stage) stage.classList.toggle('lasso-mode', lassoEnabled);
    if (lassoCanvas) lassoCanvas.classList.toggle('active', lassoEnabled);
    let hint = document.getElementById('fbLassoHint');
    if (lassoEnabled && stage && !hint) {
      hint = document.createElement('div');
      hint.id = 'fbLassoHint';
      hint.className = 'fb-lasso-hint';
      stage.appendChild(hint);
    }
    if (hint) {
      hint.textContent = L.t('hud.lassoActive');
      hint.hidden = !lassoEnabled;
    }
    if (lassoEnabled) toast(L.t('hud.lassoActive'));
    updateHudButtons();
  }

  function initLasso() {
    const stage = document.getElementById('stage');
    if (!stage || document.getElementById('fbLassoCanvas')) return;
    lassoCanvas = document.createElement('canvas');
    lassoCanvas.id = 'fbLassoCanvas';
    lassoCanvas.className = 'fb-lasso-canvas';
    lassoCanvas.setAttribute('aria-hidden', 'true');
    stage.appendChild(lassoCanvas);

    function resizeLasso() {
      const rect = stage.getBoundingClientRect();
      const dpr = Math.min(window.devicePixelRatio || 1, 2);
      lassoCanvas.width = Math.max(1, Math.round(rect.width * dpr));
      lassoCanvas.height = Math.max(1, Math.round(rect.height * dpr));
      const ctx = lassoCanvas.getContext('2d');
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    }

    function drawLassoPath(pts, closing) {
      resizeLasso();
      const ctx = lassoCanvas.getContext('2d');
      ctx.clearRect(0, 0, lassoCanvas.width, lassoCanvas.height);
      if (pts.length < 2) return;
      ctx.save();
      ctx.beginPath();
      ctx.moveTo(pts[0].x, pts[0].y);
      for (let i = 1; i < pts.length; i++) ctx.lineTo(pts[i].x, pts[i].y);
      if (closing) ctx.closePath();
      ctx.fillStyle = 'rgba(255, 180, 84, 0.10)';
      ctx.fill();
      ctx.strokeStyle = 'rgba(255, 180, 84, 0.92)';
      ctx.lineWidth = 2.2;
      ctx.setLineDash([7, 5]);
      ctx.lineCap = 'round';
      ctx.lineJoin = 'round';
      ctx.shadowColor = 'rgba(255, 180, 84, 0.55)';
      ctx.shadowBlur = 12;
      ctx.stroke();
      ctx.restore();
    }

    function clearLassoCanvas() {
      if (!lassoCanvas) return;
      const ctx = lassoCanvas.getContext('2d');
      ctx.clearRect(0, 0, lassoCanvas.width, lassoCanvas.height);
    }

    function findTargetPin(pts) {
      if (!pts.length) return null;
      let cx = 0, cy = 0;
      pts.forEach(function (p) { cx += p.x; cy += p.y; });
      cx /= pts.length; cy /= pts.length;
      const stageRect = stage.getBoundingClientRect();
      const pins = Array.prototype.slice.call(stage.querySelectorAll('.pin'));
      let best = null, bestDist = Infinity;
      pins.forEach(function (pin) {
        const r = pin.getBoundingClientRect();
        const px = r.left + r.width / 2 - stageRect.left;
        const py = r.top + r.height / 2 - stageRect.top;
        const d = Math.hypot(px - cx, py - cy);
        if (d < bestDist) { bestDist = d; best = { id: pin.dataset.page || pin.dataset.id, x: r.left + r.width / 2, y: r.top + r.height / 2 }; }
      });
      if (!best) return null;
      return best;
    }

    stage.addEventListener('pointerdown', function (e) {
      if (e.target.closest('.pin') || e.target.closest('.fb-inspect-card')) return;
      if (!lassoEnabled && !e.shiftKey) return;
      e.preventDefault();
      e.stopPropagation();
      lassoDrawing = true;
      lassoCanvas.classList.add('active');
      const r = stage.getBoundingClientRect();
      lassoPts = [{ x: e.clientX - r.left, y: e.clientY - r.top }];
      drawLassoPath(lassoPts, false);
    }, true);

    window.addEventListener('pointermove', function (e) {
      if (!lassoDrawing) return;
      const r = stage.getBoundingClientRect();
      lassoPts.push({ x: e.clientX - r.left, y: e.clientY - r.top });
      drawLassoPath(lassoPts, false);
    });

    window.addEventListener('pointerup', function () {
      if (!lassoDrawing) return;
      lassoDrawing = false;
      drawLassoPath(lassoPts, true);
      const target = findTargetPin(lassoPts);
      playTick();
      if (target && target.id) {
        showInspectCard(target.id, target.x, target.y);
      }
      setTimeout(function () {
        clearLassoCanvas();
        if (!lassoEnabled) lassoCanvas.classList.remove('active');
      }, 420);
      if (lassoEnabled) setLasso(false);
    });

    window.addEventListener('resize', resizeLasso);
    resizeLasso();
  }

  function showInspectCard(pinId, clientX, clientY) {
    removeInspectCard();
    const ui = L.ui();
    const label = (ui.pinLabels && ui.pinLabels[pinId]) || pinId;
    const summary = (ui.pinSummaries && ui.pinSummaries[pinId]) || '';
    const metrics = getLiveMetricForPin(pinId);

    const card = document.createElement('div');
    card.id = 'fbInspectCard';
    card.className = 'fb-inspect-card';
    card.innerHTML =
      '<button type="button" class="fb-ic-close" aria-label="' + esc(ui.hud.close) + '">×</button>' +
      '<div class="fb-ic-kicker">' + esc(ui.hud.inspectTitle) + '</div>' +
      '<h3>' + esc(label) + '</h3>' +
      '<p>' + esc(summary) + '</p>' +
      (metrics ? '<div class="fb-ic-metric">' + esc(metrics) + '</div>' : '') +
      '<button type="button" class="btn primary fb-ic-dive">' + esc(ui.hud.dive) + '</button>';

    document.body.appendChild(card);

    // Smart viewport positioning
    const cw = 290;
    const ch = 190;
    const x = Math.min(Math.max(16, (clientX || window.innerWidth / 2) - cw / 2), window.innerWidth - cw - 16);
    const y = Math.min(Math.max(72, (clientY || window.innerHeight / 2) - ch - 18), window.innerHeight - ch - 16);
    card.style.left = x + 'px';
    card.style.top = y + 'px';

    card.querySelector('.fb-ic-close').addEventListener('click', removeInspectCard);
    card.querySelector('.fb-ic-dive').addEventListener('click', function () {
      const rx = clientX || x + cw / 2;
      const ry = clientY || y + ch / 2;
      removeInspectCard();
      portalDive(rx, ry, function () {
        if (window.FBApp) window.FBApp.go('#/page/' + pinId);
      });
    });
  }

  function removeInspectCard() {
    const old = document.getElementById('fbInspectCard');
    if (old) old.remove();
  }

  function getLiveMetricForPin(pinId) {
    if (!window.FBApp || !P) return '';
    const st = window.FBApp.getState();
    const p = st.params;
    const nu = st.terms.visc ? p.nu : 0;
    const pe = Object.assign({}, p, { nu: nu });
    if (pinId === 'field') return 'V_peak = ' + P.lambOseenPeak(p.gamma1, p.R1).vPeak.toFixed(1) + ' m/s · Γ₁ = ' + Math.round(p.gamma1);
    if (pinId === 'axes') return 'k_h = ' + P.helixWavenumber(p).toFixed(5) + ' rad/m · α = ' + p.alphaDeg.toFixed(1) + '°';
    if (pinId === 'cores') return 'R_c1 = ' + P.coreRadius(p.R1, nu, st.t).toFixed(2) + ' m · t = ' + st.t.toFixed(1) + ' s';
    if (pinId === 'phase') return 'Ω_p = ' + P.precessionOmega(p).toFixed(4) + ' rad/s · T = ' + P.wobblePeriod(p).toFixed(2) + ' s';
    if (pinId === 'envelope') return 'R_env(H) = ' + P.envelope(p.H, pe, st.t).toFixed(1) + ' m';
    return '';
  }

  /* ---------------- Focus Mode ---------------- */
  let focusOn = false;
  function toggleFocus(force) {
    focusOn = typeof force === 'boolean' ? force : !focusOn;
    document.body.classList.toggle('fb-focus-mode', focusOn);
    setTimeout(function () {
      window.dispatchEvent(new Event('resize'));
    }, 260);
    updateHudButtons();
  }

  /* ---------------- Permalink Share ---------------- */
  function copyShareLink() {
    const base = location.href.split('#')[0];
    const route = (location.hash || '#/scene').split('?')[0];
    const parts = ['lang=' + L.get()];
    if (window.FBApp) {
      const p = window.FBApp.getState().params;
      parts.push('a=' + p.alphaDeg.toFixed(1));
      parts.push('H=' + Math.round(p.H));
      parts.push('R1=' + Math.round(p.R1));
      parts.push('g=' + Math.round(p.gamma1));
      parts.push('s=' + p.handedness);
    }
    const url = base + route + '?' + parts.join('&');
    const done = function () { toast(L.t('hud.copied'), 'ok'); playTick(); };
    if (navigator.clipboard && navigator.clipboard.writeText) {
      navigator.clipboard.writeText(url).then(done).catch(fallbackCopy);
    } else {
      fallbackCopy();
    }
    function fallbackCopy() {
      try {
        const ta = document.createElement('textarea');
        ta.value = url;
        ta.style.position = 'fixed';
        ta.style.opacity = '0';
        document.body.appendChild(ta);
        ta.select();
        document.execCommand('copy');
        ta.remove();
        done();
      } catch (e) {
        toast(L.t('hud.copyFail'), 'err');
      }
    }
  }

  /* ---------------- Shortcuts Modal ---------------- */
  function toggleShortcuts(force) {
    let modal = document.getElementById('fbKeysModal');
    const wantOpen = typeof force === 'boolean' ? force : !(modal && modal.classList.contains('open'));
    if (!wantOpen) {
      if (modal) modal.classList.remove('open');
      return;
    }
    if (!modal) {
      modal = document.createElement('div');
      modal.id = 'fbKeysModal';
      modal.className = 'fb-modal';
      modal.innerHTML = '<div class="fb-modal-card" role="dialog" aria-modal="true"></div>';
      modal.addEventListener('click', function (e) {
        if (e.target === modal) modal.classList.remove('open');
      });
      document.body.appendChild(modal);
    }
    const ui = L.ui();
    const rows = ui.hud.shortcuts.map(function (r) {
      return '<div class="fb-key-row"><kbd>' + esc(r[0]) + '</kbd><span>' + esc(r[1]) + '</span></div>';
    }).join('');
    modal.querySelector('.fb-modal-card').innerHTML =
      '<div class="fb-modal-head"><h3>' + esc(ui.hud.shortcutsTitle) + '</h3>' +
      '<button type="button" class="fb-ic-close" aria-label="' + esc(ui.hud.close) + '">×</button></div>' +
      '<div class="fb-key-list">' + rows + '</div>';
    modal.querySelector('.fb-ic-close').addEventListener('click', function () { modal.classList.remove('open'); });
    modal.classList.add('open');
  }

  /* ---------------- Citation Chip Helper ---------------- */
  function createSourceChip(sourceText) {
    const wrap = document.createElement('div');
    wrap.className = 'fb-cite-wrap';
    const btn = document.createElement('button');
    btn.type = 'button';
    btn.className = 'fb-cite-chip';
    btn.innerHTML = '<span aria-hidden="true">📎</span> ' + esc(L.t('hud.sourceChip'));
    const pop = document.createElement('div');
    pop.className = 'fb-cite-pop';
    pop.hidden = true;
    pop.innerHTML = '<b>' + esc(L.t('page.sourceLabel').replace(/:\s*$/, '')) + '</b><div>' + esc(sourceText || 'lab/master_equation.py') + '</div>';
    btn.addEventListener('click', function (e) {
      e.stopPropagation();
      pop.hidden = !pop.hidden;
      playTick();
    });
    document.addEventListener('click', function () { pop.hidden = true; });
    wrap.appendChild(btn);
    wrap.appendChild(pop);
    return wrap;
  }

  /* ---------------- Build Persistent HUD & Trail Drawer ---------------- */
  function mountHud() {
    if (!document.getElementById('fbTrailDrawer')) {
      const drawer = document.createElement('aside');
      drawer.id = 'fbTrailDrawer';
      drawer.className = 'fb-trail-drawer';
      drawer.setAttribute('aria-hidden', 'true');
      drawer.innerHTML =
        '<div class="fb-trail-head">' +
          '<div><b class="fb-trail-title"></b> <span class="fb-trail-count">0</span> <small class="fb-trail-sub"></small></div>' +
          '<div class="fb-trail-actions">' +
            '<input type="range" class="fb-trail-scrub" min="0" max="0" value="0" aria-label="Time scrubber">' +
            '<button type="button" class="btn ghost fb-trail-clear"></button>' +
            '<button type="button" class="fb-ic-close fb-trail-close" aria-label="Close">×</button>' +
          '</div>' +
        '</div>' +
        '<div class="fb-trail-strip"></div>';
      drawer.querySelector('.fb-trail-scrub').addEventListener('input', function (e) {
        jumpTrail(parseInt(e.target.value, 10));
      });
      drawer.querySelector('.fb-trail-clear').addEventListener('click', function () {
        trail.length = 0;
        trailIdx = -1;
        renderTrail();
      });
      drawer.querySelector('.fb-trail-close').addEventListener('click', function () { toggleTrail(false); });
      document.body.appendChild(drawer);
    }

    initLasso();
    updateHudButtons();
  }

  function updateHudButtons() {
    const ui = L.ui();
    const bTrail = document.getElementById('hudTrailBtn');
    const bLasso = document.getElementById('hudLassoBtn');
    const bSound = document.getElementById('hudSoundBtn');
    const bFocus = document.getElementById('hudFocusBtn');
    const bShare = document.getElementById('hudShareBtn');
    const bKeys = document.getElementById('hudKeysBtn');
    const bLang = document.getElementById('langToggleBtn');

    if (bTrail) { bTrail.classList.toggle('active', trailOpen); bTrail.title = ui.hud.trailTitle; bTrail.querySelector('span').textContent = ui.hud.trail; }
    if (bLasso) { bLasso.classList.toggle('active', lassoEnabled); bLasso.title = ui.hud.lassoTitle; bLasso.querySelector('span').textContent = ui.hud.lasso; }
    if (bSound) { bSound.classList.toggle('active', soundOn); bSound.title = ui.hud.soundTitle; bSound.querySelector('span').textContent = ui.hud.sound; }
    if (bFocus) { bFocus.classList.toggle('active', focusOn); bFocus.title = ui.hud.focusTitle; bFocus.querySelector('span').textContent = ui.hud.focus; }
    if (bShare) { bShare.title = ui.hud.shareTitle; bShare.querySelector('span').textContent = ui.hud.share; }
    if (bKeys) { bKeys.title = ui.hud.keysTitle; }
    if (bLang) {
      bLang.title = ui.hud.langSwitchTitle;
      bLang.dataset.lang = L.get();
      bLang.innerHTML = '<b class="' + (L.get() === 'ru' ? 'on' : '') + '">RU</b><span class="sep">/</span><b class="' + (L.get() === 'en' ? 'on' : '') + '">EN</b>';
    }
    renderTrail();
  }

  function esc(s) {
    return String(s == null ? '' : s)
      .replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
  }

  /* ---------------- Global Shortcuts ---------------- */
  function wireShortcuts() {
    document.addEventListener('keydown', function (e) {
      const tag = (e.target && e.target.tagName || '').toLowerCase();
      if (tag === 'input' || tag === 'textarea' || tag === 'select' || e.metaKey || e.ctrlKey || e.altKey) return;
      if (e.key === 't' || e.key === 'T' || e.key === 'е' || e.key === 'Е') {
        e.preventDefault(); toggleTrail();
      } else if (e.key === 'd' || e.key === 'D' || e.key === 'в' || e.key === 'В') {
        e.preventDefault(); setLasso(!lassoEnabled);
      } else if (e.key === 'l' || e.key === 'L' || e.key === 'д' || e.key === 'Д') {
        e.preventDefault(); L.toggle();
      } else if (e.key === 'f' || e.key === 'F' || e.key === 'а' || e.key === 'А') {
        e.preventDefault(); toggleFocus();
      } else if (e.key === '?' || (e.shiftKey && e.key === '/')) {
        e.preventDefault(); toggleShortcuts();
      } else if (e.key === 'ArrowLeft') {
        if (trail.length > 1) { e.preventDefault(); stepTrail(-1); }
      } else if (e.key === 'ArrowRight') {
        if (trail.length > 1) { e.preventDefault(); stepTrail(1); }
      } else if (e.key === ' ') {
        if ((location.hash || '#/scene').split('?')[0] === '#/scene' && window.FBApp) {
          e.preventDefault();
          window.FBApp.togglePlay();
        }
      } else if (e.key === 'Escape') {
        removeInspectCard();
        toggleShortcuts(false);
        if (trailOpen) { toggleTrail(false); return; }
        if (lassoEnabled) { setLasso(false); return; }
        if (focusOn) { toggleFocus(false); return; }
      }
    });
  }

  L.onChange(function () {
    updateHudButtons();
    removeInspectCard();
  });

  window.FBFx = {
    mountHud: mountHud,
    wireShortcuts: wireShortcuts,
    portalDive: portalDive,
    playFlip: playFlip,
    playDive: playDive,
    playTick: playTick,
    setSound: setSound,
    isSoundOn: function () { return soundOn; },
    toggleTrail: toggleTrail,
    recordVisit: recordVisit,
    setLasso: setLasso,
    isLassoOn: function () { return lassoEnabled; },
    toggleFocus: toggleFocus,
    copyShareLink: copyShareLink,
    toggleShortcuts: toggleShortcuts,
    createSourceChip: createSourceChip,
    toast: toast,
    updateHudButtons: updateHudButtons,
  };
})();
