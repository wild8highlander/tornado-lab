/*
 * Tornado Lab · Flipbook v3 — Pro Interactive Layer:
 * - Hover Spotlight Preview Cards on 3D scene pins
 * - Guided Flipbook Auto-Tour / Story Mode (hotkey A)
 * - High-Res PNG Snapshot Export with telemetry footer
 * - Spotlight Command Palette (Cmd+K / Ctrl+K / '/')
 * - Live Dual-Curve Mini Telemetry Profile (Lamb-Oseen u_θ(r) + Envelope R_env(z))
 */
(function () {
  'use strict';

  const L = window.FBLang;
  const P = window.FBPhysics;
  const FX = window.FBFx;
  const C = window.FBC;

  function isEn() { return !!(L && L.get() === 'en'); }
  function esc(s) {
    return String(s == null ? '' : s)
      .replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
  }

  /* Localized strings for v3 features */
  function txt(key) {
    const en = isEn();
    const map = {
      tourBtn: en ? 'Tour' : 'Тур',
      tourTitle: en ? 'Guided 5-step story tour (A)' : 'Авто-тур по 5 объектам (A)',
      snapBtn: en ? 'Snap' : 'Снимок',
      snapTitle: en ? 'Export PNG snapshot with live telemetry' : 'Скачать PNG-снимок с телеметрией',
      cmdBtn: en ? 'Search' : 'Поиск',
      cmdTitle: en ? 'Command palette (Ctrl+K or /)' : 'Палитра команд (Ctrl+K или /)',
      snapOk: en ? 'PNG snapshot saved!' : 'PNG-снимок сохранён!',
      snapFail: en ? 'Snapshot export failed' : 'Не удалось сохранить снимок',
      tourStep: en ? 'Step' : 'Шаг',
      tourPause: en ? 'Pause' : 'Пауза',
      tourPlay: en ? 'Resume' : 'Далее',
      tourDive: en ? 'Open module →' : 'В модуль →',
      tourExit: en ? 'Exit' : 'Выход',
      cmdPlaceholder: en ? 'Jump to page, letter, preset, FAQ, or action…' : 'Перейти к странице, букве, пресету, FAQ или действию…',
      cmdEmpty: en ? 'No matching results.' : 'Ничего не найдено.',
      cmdGroups: {
        actions: en ? 'Actions' : 'Действия',
        pages: en ? 'Modules & Pages' : 'Модули и страницы',
        presets: en ? 'Scene Presets' : 'Пресеты сцены',
        letters: en ? 'Operator Letters' : 'Буквы оператора',
        faq: en ? 'FAQ' : 'FAQ',
      },
      sparkTitle: en ? 'Live Profiles' : 'Живые профили',
      sparkSub: en ? 'u_θ(r) & R_env(z)' : 'u_θ(r) и R_env(z)',
      hoverHint: en ? 'Click to dive · Shift+drag to lasso' : 'Клик — погружение · Shift+драг — лассо',
    };
    return map[key];
  }

  /* Formulas for the 5 core scene objects */
  const PIN_FORMULAS = {
    field: 'u_θ(r) = (Γ₁ / 2πr)(1 − e^{−r²/R_c²})',
    axes: 'A₂(z,t) = z·tan α · e^{i(k_h z − Ω_p t)}',
    cores: 'R_c²(t) = R_c0² + 4νt',
    phase: 'ψ(z,t) = σ(k_h z − Ω_p t)',
    envelope: 'R_env(z,t) = max(R₁, |A₂(z)| + R_c2)',
  };

  const PIN_COLORS = {
    field: '#ffb454',
    axes: '#5fd3f3',
    cores: '#ff9666',
    phase: '#b39dfb',
    envelope: '#4ade80',
  };

  const TOUR_ORDER = ['field', 'axes', 'cores', 'phase', 'envelope'];
  const TOUR_YAWS = { field: -0.65, axes: -0.15, cores: 0.55, phase: 1.25, envelope: -1.15 };

  /* ---------------- 1. Hover Spotlight Preview Cards on Pins ---------------- */
  let hoverEl = null;
  let hoverHideTimer = null;

  function ensureHoverCard() {
    if (!hoverEl) {
      hoverEl = document.createElement('div');
      hoverEl.id = 'fbPinHover';
      hoverEl.className = 'fb-pin-hover';
      hoverEl.setAttribute('aria-hidden', 'true');
      document.body.appendChild(hoverEl);
    }
    return hoverEl;
  }

  function livePinMetric(pinId) {
    if (!window.FBApp || !P) return '';
    const st = window.FBApp.getState();
    const p = st.params;
    const nu = st.terms.visc ? p.nu : 0;
    const pe = Object.assign({}, p, { nu: nu });
    if (pinId === 'field') return 'V_peak = ' + P.lambOseenPeak(p.gamma1, p.R1).vPeak.toFixed(1) + ' m/s · Γ₁ = ' + Math.round(p.gamma1);
    if (pinId === 'axes') return 'k_h = ' + P.helixWavenumber(p).toFixed(5) + ' rad/m · α = ' + p.alphaDeg.toFixed(1) + '°';
    if (pinId === 'cores') return 'R_c1 = ' + P.coreRadius(p.R1, nu, st.t).toFixed(2) + ' m · R_c2 = ' + P.lateralCoreRadius(p.H / 2, pe, st.t).toFixed(2) + ' m';
    if (pinId === 'phase') return 'Ω_p = ' + P.precessionOmega(p).toFixed(4) + ' rad/s · T = ' + P.wobblePeriod(p).toFixed(2) + ' s';
    if (pinId === 'envelope') return 'R_env(H) = ' + P.envelope(p.H, pe, st.t).toFixed(1) + ' m';
    return '';
  }

  function showPinHover(pinEl) {
    if (tourActive) return;
    const id = pinEl.dataset.page;
    if (!id) return;
    if (hoverHideTimer) { clearTimeout(hoverHideTimer); hoverHideTimer = null; }
    const card = ensureHoverCard();
    const ui = L.ui();
    const label = (ui.pinLabels && ui.pinLabels[id]) || id;
    const summary = (ui.pinSummaries && ui.pinSummaries[id]) || '';
    const color = PIN_COLORS[id] || '#5fd3f3';
    card.style.setProperty('--hc', color);
    card.innerHTML =
      '<div class="fb-ph-head"><span class="fb-ph-dot"></span><b>' + esc(label) + '</b></div>' +
      '<div class="fb-ph-formula">' + esc(PIN_FORMULAS[id] || '') + '</div>' +
      '<p>' + esc(summary) + '</p>' +
      '<div class="fb-ph-metric">' + esc(livePinMetric(id)) + '</div>' +
      '<div class="fb-ph-hint">' + esc(txt('hoverHint')) + '</div>';

    const r = pinEl.getBoundingClientRect();
    const cw = 264;
    let x = r.right + 12;
    if (x + cw > window.innerWidth - 14) x = r.left - cw - 12;
    x = Math.max(12, Math.min(x, window.innerWidth - cw - 12));
    const y = Math.max(68, Math.min(r.top - 24, window.innerHeight - 190));
    card.style.left = x + 'px';
    card.style.top = y + 'px';
    card.classList.add('show');
  }

  function hidePinHover() {
    if (hoverHideTimer) clearTimeout(hoverHideTimer);
    hoverHideTimer = setTimeout(function () {
      if (hoverEl) hoverEl.classList.remove('show');
    }, 90);
  }

  function wirePinHovers() {
    const box = document.getElementById('pins');
    if (!box || box.dataset.proHover) return;
    box.dataset.proHover = '1';
    box.addEventListener('pointerover', function (e) {
      const pin = e.target.closest('.pin');
      if (pin) showPinHover(pin);
    });
    box.addEventListener('pointerout', function (e) {
      if (e.target.closest('.pin')) hidePinHover();
    });
    box.addEventListener('click', hidePinHover);
  }

  /* ---------------- 2. Guided Auto-Tour / Story Mode ---------------- */
  let tourActive = false;
  let tourPaused = false;
  let tourIdx = 0;
  let tourTimer = null;
  let tourProgressTimer = null;
  const TOUR_MS = 5200;
  let tourBanner = null;

  function ensureTourBanner() {
    if (!tourBanner) {
      tourBanner = document.createElement('div');
      tourBanner.id = 'fbTourBanner';
      tourBanner.className = 'fb-tour-banner';
      document.body.appendChild(tourBanner);
    }
    return tourBanner;
  }

  function focusTourStep(idx) {
    tourIdx = (idx + TOUR_ORDER.length) % TOUR_ORDER.length;
    const id = TOUR_ORDER[tourIdx];
    const ui = L.ui();
    const label = (ui.pinLabels && ui.pinLabels[id]) || id;
    const summary = (ui.pinSummaries && ui.pinSummaries[id]) || '';
    const color = PIN_COLORS[id] || '#ffb454';

    // Highlight active pin on stage
    document.querySelectorAll('#pins .pin').forEach(function (el) {
      el.classList.toggle('tour-focus', el.dataset.page === id);
    });

    // Gently steer camera yaw if app exposes state
    if (window.FBApp) {
      const st = window.FBApp.getState();
      if (typeof TOUR_YAWS[id] === 'number') {
        st.yaw = TOUR_YAWS[id];
        st.autoOrbit = false;
      }
    }

    const banner = ensureTourBanner();
    banner.style.setProperty('--tc', color);
    banner.innerHTML =
      '<div class="fb-tb-progress"><i id="fbTourFill"></i></div>' +
      '<div class="fb-tb-row">' +
        '<div class="fb-tb-meta">' +
          '<div class="fb-tb-kicker">' + esc(txt('tourStep')) + ' ' + (tourIdx + 1) + ' / ' + TOUR_ORDER.length + ' · ' + esc(label) + '</div>' +
          '<div class="fb-tb-formula">' + esc(PIN_FORMULAS[id] || '') + '</div>' +
          '<div class="fb-tb-desc">' + esc(summary) + '</div>' +
          '<div class="fb-tb-metric">' + esc(livePinMetric(id)) + '</div>' +
        '</div>' +
        '<div class="fb-tb-actions">' +
          '<button type="button" class="btn ghost" id="tbPrev" aria-label="Previous">‹</button>' +
          '<button type="button" class="btn ghost" id="tbPause">' + esc(tourPaused ? txt('tourPlay') : txt('tourPause')) + '</button>' +
          '<button type="button" class="btn ghost" id="tbNext" aria-label="Next">›</button>' +
          '<button type="button" class="btn primary" id="tbDive">' + esc(txt('tourDive')) + '</button>' +
          '<button type="button" class="fb-ic-close" id="tbExit" aria-label="' + esc(txt('tourExit')) + '">×</button>' +
        '</div>' +
      '</div>';
    banner.classList.add('open');

    banner.querySelector('#tbPrev').addEventListener('click', function () { focusTourStep(tourIdx - 1); restartTourClock(); });
    banner.querySelector('#tbNext').addEventListener('click', function () { focusTourStep(tourIdx + 1); restartTourClock(); });
    banner.querySelector('#tbPause').addEventListener('click', function () {
      tourPaused = !tourPaused;
      this.textContent = tourPaused ? txt('tourPlay') : txt('tourPause');
      if (tourPaused) stopTourClock();
      else restartTourClock();
    });
    banner.querySelector('#tbDive').addEventListener('click', function () {
      stopTour();
      if (FX && FX.portalDive) FX.portalDive(window.innerWidth / 2, window.innerHeight / 2, function () { window.FBApp.go('#/page/' + id); });
      else if (window.FBApp) window.FBApp.go('#/page/' + id);
    });
    banner.querySelector('#tbExit').addEventListener('click', stopTour);

    if (FX && FX.playTick) FX.playTick();
  }

  function stopTourClock() {
    if (tourTimer) { clearTimeout(tourTimer); tourTimer = null; }
    if (tourProgressTimer) { clearInterval(tourProgressTimer); tourProgressTimer = null; }
  }

  function restartTourClock() {
    stopTourClock();
    if (!tourActive || tourPaused) return;
    const start = Date.now();
    const fill = document.getElementById('fbTourFill');
    if (fill) fill.style.width = '0%';
    tourProgressTimer = setInterval(function () {
      const f = Math.min(1, (Date.now() - start) / TOUR_MS);
      const el = document.getElementById('fbTourFill');
      if (el) el.style.width = (f * 100).toFixed(1) + '%';
    }, 60);
    tourTimer = setTimeout(function () {
      focusTourStep(tourIdx + 1);
      restartTourClock();
    }, TOUR_MS);
  }

  function startTour() {
    if ((location.hash || '#/scene').split('?')[0] !== '#/scene' && window.FBApp) {
      window.FBApp.go('#/scene');
    }
    hidePinHover();
    tourActive = true;
    tourPaused = false;
    focusTourStep(0);
    restartTourClock();
    updateProButtons();
  }

  function stopTour() {
    tourActive = false;
    tourPaused = false;
    stopTourClock();
    if (tourBanner) tourBanner.classList.remove('open');
    document.querySelectorAll('#pins .pin').forEach(function (el) {
      el.classList.remove('tour-focus');
    });
    if (window.FBApp) window.FBApp.getState().autoOrbit = true;
    updateProButtons();
  }

  function toggleTour() {
    if (tourActive) stopTour();
    else startTour();
  }

  /* ---------------- 3. PNG Snapshot Export ---------------- */
  function exportSnapshot() {
    const src = document.getElementById('scene');
    if (!src || !window.FBApp || !P) {
      if (FX) FX.toast(txt('snapFail'), 'err');
      return;
    }
    try {
      const st = window.FBApp.getState();
      const p = st.params;
      const out = document.createElement('canvas');
      const padBottom = 62;
      out.width = src.width;
      out.height = src.height + padBottom;
      const ctx = out.getContext('2d');
      ctx.fillStyle = '#070b15';
      ctx.fillRect(0, 0, out.width, out.height);
      ctx.drawImage(src, 0, 0);

      // Subtle footer bar with live telemetry
      ctx.fillStyle = 'rgba(13, 22, 40, 0.96)';
      ctx.fillRect(0, src.height, out.width, padBottom);
      ctx.strokeStyle = 'rgba(255, 180, 84, 0.35)';
      ctx.lineWidth = 2;
      ctx.beginPath(); ctx.moveTo(0, src.height); ctx.lineTo(out.width, src.height); ctx.stroke();

      const kh = P.helixWavenumber(p).toFixed(5);
      const om = P.precessionOmega(p).toFixed(4);
      const tw = P.wobblePeriod(p).toFixed(2);
      const leftTxt = 'TORNADO LAB · φ MASTER EQUATION';
      const rightTxt = 'α=' + p.alphaDeg.toFixed(1) + '°  H=' + Math.round(p.H) + 'm  R₁=' + Math.round(p.R1) + 'm  Γ₁=' + Math.round(p.gamma1) + '  k_h=' + kh + '  Ω_p=' + om + '  T=' + tw + 's';
      ctx.fillStyle = '#ffb454';
      ctx.font = 'bold 18px system-ui, -apple-system, sans-serif';
      ctx.fillText(leftTxt, 24, src.height + 38);
      ctx.fillStyle = '#c7d3e6';
      ctx.font = '15px ui-monospace, Menlo, Consolas, monospace';
      const m = ctx.measureText(rightTxt);
      ctx.fillText(rightTxt, Math.max(24, out.width - m.width - 24), src.height + 38);

      const url = out.toDataURL('image/png');
      const a = document.createElement('a');
      a.href = url;
      a.download = 'tornado-lab-alpha' + p.alphaDeg.toFixed(0) + '-t' + Math.round(st.t) + '.png';
      document.body.appendChild(a);
      a.click();
      a.remove();
      if (FX) { FX.playTick(); FX.toast(txt('snapOk'), 'ok'); }
    } catch (e) {
      if (FX) FX.toast(txt('snapFail'), 'err');
    }
  }

  /* ---------------- 4. Command Palette (Ctrl+K / Cmd+K / '/') ---------------- */
  let cmdModal = null;
  let cmdItems = [];
  let cmdSel = 0;

  function buildCmdIndex() {
    const items = [];
    const ui = L.ui();
    const en = isEn();

    // Actions
    items.push({ group: txt('cmdGroups').actions, title: en ? 'Switch language RU ↔ EN' : 'Переключить язык RU ↔ EN', sub: 'L', run: function () { L.toggle(); } });
    items.push({ group: txt('cmdGroups').actions, title: en ? 'Start / stop 5-step story tour' : 'Запустить / остановить авто-тур (5 шагов)', sub: 'A', run: toggleTour });
    items.push({ group: txt('cmdGroups').actions, title: en ? 'Toggle film-strip trail' : 'Открыть ленту времени (Time-Scrubber)', sub: 'T', run: function () { if (FX) FX.toggleTrail(); } });
    items.push({ group: txt('cmdGroups').actions, title: en ? 'Toggle lasso region inspect' : 'Включить лассо-инспектор области', sub: 'D', run: function () { if (FX) FX.setLasso(!FX.isLassoOn()); } });
    items.push({ group: txt('cmdGroups').actions, title: en ? 'Export PNG snapshot' : 'Скачать PNG-снимок сцены', sub: 'PNG', run: exportSnapshot });
    items.push({ group: txt('cmdGroups').actions, title: en ? 'Toggle focus mode' : 'Режим фокуса на сцене', sub: 'F', run: function () { if (FX) FX.toggleFocus(); } });
    items.push({ group: txt('cmdGroups').actions, title: en ? 'Copy permalink with state' : 'Скопировать ссылку с параметрами', sub: 'URL', run: function () { if (FX) FX.copyShareLink(); } });

    // Pages
    if (C && C.pages) {
      Object.keys(C.pages).forEach(function (id) {
        const metaEn = L.PAGE_META_EN && L.PAGE_META_EN[id];
        const title = (en && metaEn) ? metaEn.title : C.pages[id].title;
        const sub = (en && metaEn) ? metaEn.kicker : C.pages[id].kicker;
        items.push({
          group: txt('cmdGroups').pages,
          title: title,
          sub: sub,
          run: function () {
            if (FX && FX.portalDive) FX.portalDive(window.innerWidth / 2, window.innerHeight / 2, function () { window.FBApp.go('#/page/' + id); });
            else window.FBApp.go('#/page/' + id);
          },
        });
      });
    }

    // Letters
    if (C && C.letters) {
      C.letters.forEach(function (lt) {
        items.push({
          group: txt('cmdGroups').letters,
          title: lt.term,
          sub: lt.formula.split('\n')[0],
          run: function () { window.FBApp.go('#/page/letters'); },
        });
      });
    }

    // FAQ
    if (C && C.faq) {
      C.faq.forEach(function (f, i) {
        const enItem = en && L.FAQ_EN && L.FAQ_EN[i];
        items.push({
          group: txt('cmdGroups').faq,
          title: enItem ? enItem.q : f.q,
          sub: f.page ? ('→ ' + f.page) : '',
          run: function () { window.FBApp.go(f.page ? ('#/page/' + f.page) : '#/faq'); },
        });
      });
    }

    return items;
  }

  function renderCmdList(query) {
    if (!cmdModal) return;
    const list = cmdModal.querySelector('.fb-cmd-list');
    const q = (query || '').trim().toLowerCase();
    const all = buildCmdIndex();
    cmdItems = !q ? all.slice(0, 18) : all.filter(function (it) {
      return (it.title + ' ' + it.sub + ' ' + it.group).toLowerCase().indexOf(q) !== -1;
    }).slice(0, 22);
    cmdSel = Math.min(cmdSel, Math.max(0, cmdItems.length - 1));
    list.innerHTML = '';
    if (!cmdItems.length) {
      list.innerHTML = '<div class="fb-cmd-empty">' + esc(txt('cmdEmpty')) + '</div>';
      return;
    }
    let lastGroup = '';
    cmdItems.forEach(function (it, idx) {
      if (it.group !== lastGroup) {
        lastGroup = it.group;
        const g = document.createElement('div');
        g.className = 'fb-cmd-group';
        g.textContent = lastGroup;
        list.appendChild(g);
      }
      const btn = document.createElement('button');
      btn.type = 'button';
      btn.className = 'fb-cmd-item' + (idx === cmdSel ? ' sel' : '');
      btn.innerHTML = '<span class="fb-cmd-title">' + esc(it.title) + '</span><span class="fb-cmd-sub">' + esc(it.sub) + '</span>';
      btn.addEventListener('click', function () {
        closeCmd();
        it.run();
      });
      list.appendChild(btn);
    });
  }

  function openCmd() {
    if (!cmdModal) {
      cmdModal = document.createElement('div');
      cmdModal.id = 'fbCmdModal';
      cmdModal.className = 'fb-modal';
      cmdModal.innerHTML =
        '<div class="fb-modal-card fb-cmd-card" role="dialog" aria-modal="true">' +
          '<div class="fb-cmd-input-wrap">' +
            '<svg width="16" height="16" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2"><circle cx="11" cy="11" r="7"/><path d="M20 20l-3.5-3.5"/></svg>' +
            '<input type="search" id="fbCmdInput" autocomplete="off">' +
            '<kbd>Esc</kbd>' +
          '</div>' +
          '<div class="fb-cmd-list"></div>' +
        '</div>';
      cmdModal.addEventListener('click', function (e) { if (e.target === cmdModal) closeCmd(); });
      const inp = cmdModal.querySelector('#fbCmdInput');
      inp.addEventListener('input', function () { cmdSel = 0; renderCmdList(inp.value); });
      inp.addEventListener('keydown', function (e) {
        if (e.key === 'ArrowDown') {
          e.preventDefault();
          cmdSel = Math.min(cmdItems.length - 1, cmdSel + 1);
          highlightCmd();
        } else if (e.key === 'ArrowUp') {
          e.preventDefault();
          cmdSel = Math.max(0, cmdSel - 1);
          highlightCmd();
        } else if (e.key === 'Enter' && cmdItems[cmdSel]) {
          e.preventDefault();
          const fn = cmdItems[cmdSel].run;
          closeCmd();
          fn();
        } else if (e.key === 'Escape') {
          closeCmd();
        }
      });
      document.body.appendChild(cmdModal);
    }
    const inp = cmdModal.querySelector('#fbCmdInput');
    inp.placeholder = txt('cmdPlaceholder');
    inp.value = '';
    cmdSel = 0;
    renderCmdList('');
    cmdModal.classList.add('open');
    setTimeout(function () { inp.focus(); }, 20);
  }

  function highlightCmd() {
    if (!cmdModal) return;
    cmdModal.querySelectorAll('.fb-cmd-item').forEach(function (el, i) {
      el.classList.toggle('sel', i === cmdSel);
      if (i === cmdSel && el.scrollIntoView) el.scrollIntoView({ block: 'nearest' });
    });
  }

  function closeCmd() {
    if (cmdModal) cmdModal.classList.remove('open');
  }

  /* ---------------- 5. Live Dual-Curve Telemetry Mini-Chart ---------------- */
  function renderSparkline() {
    const builder = document.getElementById('builder');
    if (!builder || !window.FBApp || !P) return;
    let host = document.getElementById('fbSparkCard');
    if (!host) {
      host = document.createElement('div');
      host.id = 'fbSparkCard';
      host.className = 'b-section fb-spark-section';
      host.innerHTML =
        '<div class="b-title"><span id="fbSparkTitle"></span> <small id="fbSparkSub"></small></div>' +
        '<canvas id="fbSparkCanvas" class="fb-spark-canvas"></canvas>';
      const roSec = document.getElementById('readouts');
      if (roSec && roSec.parentNode) roSec.parentNode.insertBefore(host, roSec);
      else builder.appendChild(host);
    }
    const tEl = document.getElementById('fbSparkTitle');
    const sEl = document.getElementById('fbSparkSub');
    if (tEl) tEl.textContent = txt('sparkTitle');
    if (sEl) sEl.textContent = txt('sparkSub');

    const cv = document.getElementById('fbSparkCanvas');
    if (!cv) return;
    const w = Math.max(220, cv.clientWidth || 280);
    const h = 92;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    if (cv.width !== Math.round(w * dpr) || cv.height !== Math.round(h * dpr)) {
      cv.width = Math.round(w * dpr);
      cv.height = Math.round(h * dpr);
    }
    const ctx = cv.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, h);

    const st = window.FBApp.getState();
    const p = st.params;
    const nu = st.terms.visc ? p.nu : 0;
    const pe = Object.assign({}, p, { nu: nu });

    // Subtle baseline grid
    ctx.strokeStyle = 'rgba(140, 170, 210, 0.12)';
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(0, h - 14); ctx.lineTo(w, h - 14);
    ctx.moveTo(0, h * 0.5); ctx.lineTo(w, h * 0.5);
    ctx.stroke();

    const midX = w * 0.48;

    // Left curve: Lamb-Oseen tangential velocity u_θ(r)
    const rc1 = Math.max(1, P.coreRadius(p.R1, nu, st.t));
    const maxR = rc1 * 4;
    let maxV = 1;
    const ptsV = [];
    for (let i = 0; i <= 40; i++) {
      const r = (i / 40) * maxR;
      const v = r < 0.01 ? 0 : (p.gamma1 / (2 * Math.PI * r)) * (1 - Math.exp(-(r * r) / (rc1 * rc1)));
      if (v > maxV) maxV = v;
      ptsV.push([i / 40, v]);
    }
    ctx.beginPath();
    ptsV.forEach(function (pt, idx) {
      const x = 6 + pt[0] * (midX - 16);
      const y = (h - 16) - (pt[1] / maxV) * (h - 34);
      if (idx === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
    });
    ctx.strokeStyle = '#ffb454';
    ctx.lineWidth = 2;
    ctx.stroke();

    // Right curve: Envelope radius R_env(z)
    let maxE = 1;
    const ptsE = [];
    for (let i = 0; i <= 40; i++) {
      const z = (i / 40) * p.H;
      const e = P.envelope(z, pe, st.t);
      if (e > maxE) maxE = e;
      ptsE.push([i / 40, e]);
    }
    ctx.beginPath();
    ptsE.forEach(function (pt, idx) {
      const x = midX + 8 + pt[0] * (w - midX - 14);
      const y = (h - 16) - (pt[1] / maxE) * (h - 34);
      if (idx === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
    });
    ctx.strokeStyle = '#5fd3f3';
    ctx.lineWidth = 2;
    ctx.stroke();

    // Tiny labels
    ctx.font = '10px ui-monospace, Menlo, Consolas, monospace';
    ctx.fillStyle = '#ffb454';
    ctx.fillText('u_θ max ' + maxV.toFixed(0) + ' m/s', 6, 12);
    ctx.fillStyle = '#5fd3f3';
    ctx.fillText('R_env ' + maxE.toFixed(0) + ' m', midX + 8, 12);
    ctx.fillStyle = 'rgba(142, 162, 189, 0.75)';
    ctx.fillText('r →', midX - 28, h - 3);
    ctx.fillText('z →', w - 26, h - 3);
  }

  /* ---------------- 6. Inject v3 Buttons into HUD Bar ---------------- */
  function injectProHud() {
    const bar = document.getElementById('fbHudBar');
    if (!bar || document.getElementById('hudTourBtn')) return;
    const keysBtn = document.getElementById('hudKeysBtn');

    const tourBtn = document.createElement('button');
    tourBtn.type = 'button'; tourBtn.id = 'hudTourBtn'; tourBtn.className = 'fb-hud-btn';
    tourBtn.innerHTML = '<svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2"><polygon points="6 4 20 12 6 20 6 4"/></svg><span></span>';
    tourBtn.addEventListener('click', toggleTour);

    const snapBtn = document.createElement('button');
    snapBtn.type = 'button'; snapBtn.id = 'hudSnapBtn'; snapBtn.className = 'fb-hud-btn';
    snapBtn.innerHTML = '<svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2"><path d="M23 19a2 2 0 0 1-2 2H3a2 2 0 0 1-2-2V8a2 2 0 0 1 2-2h4l2-3h6l2 3h4a2 2 0 0 1 2 2z"/><circle cx="12" cy="13" r="4"/></svg><span></span>';
    snapBtn.addEventListener('click', exportSnapshot);

    const cmdBtn = document.createElement('button');
    cmdBtn.type = 'button'; cmdBtn.id = 'hudCmdBtn'; cmdBtn.className = 'fb-hud-btn';
    cmdBtn.innerHTML = '<svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2"><circle cx="11" cy="11" r="7"/><path d="M20 20l-3.5-3.5"/></svg><span></span>';
    cmdBtn.addEventListener('click', openCmd);

    bar.insertBefore(tourBtn, bar.firstChild);
    bar.insertBefore(cmdBtn, keysBtn || null);
    bar.insertBefore(snapBtn, keysBtn || null);
    updateProButtons();
  }

  function updateProButtons() {
    const bTour = document.getElementById('hudTourBtn');
    const bSnap = document.getElementById('hudSnapBtn');
    const bCmd = document.getElementById('hudCmdBtn');
    if (bTour) { bTour.classList.toggle('active', tourActive); bTour.title = txt('tourTitle'); bTour.querySelector('span').textContent = txt('tourBtn'); }
    if (bSnap) { bSnap.title = txt('snapTitle'); bSnap.querySelector('span').textContent = txt('snapBtn'); }
    if (bCmd) { bCmd.title = txt('cmdTitle'); bCmd.querySelector('span').textContent = txt('cmdBtn'); }
  }

  /* ---------------- Global Init & Shortcuts ---------------- */
  function initPro() {
    injectProHud();
    wirePinHovers();
    renderSparkline();

    // Update sparkline smoothly whenever user interacts with builder
    const builder = document.getElementById('builder');
    if (builder) {
      builder.addEventListener('input', renderSparkline);
      builder.addEventListener('click', function () { setTimeout(renderSparkline, 30); });
    }
    window.addEventListener('resize', renderSparkline);

    // Keyboard shortcuts: Ctrl+K / Cmd+K / '/', A for Tour
    document.addEventListener('keydown', function (e) {
      const tag = (e.target && e.target.tagName || '').toLowerCase();
      if ((e.metaKey || e.ctrlKey) && (e.key === 'k' || e.key === 'K' || e.key === 'л' || e.key === 'Л')) {
        e.preventDefault();
        openCmd();
        return;
      }
      if (tag === 'input' || tag === 'textarea' || tag === 'select' || e.metaKey || e.ctrlKey || e.altKey) return;
      if (e.key === '/') {
        e.preventDefault();
        openCmd();
      } else if (e.key === 'a' || e.key === 'A' || e.key === 'ф' || e.key === 'Ф') {
        e.preventDefault();
        toggleTour();
      } else if (e.key === 'Escape' && tourActive) {
        stopTour();
      }
    });

    if (L && L.onChange) {
      L.onChange(function () {
        updateProButtons();
        setTimeout(renderSparkline, 40);
        if (tourActive) focusTourStep(tourIdx);
      });
    }
  }

  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', function () { setTimeout(initPro, 60); });
  else setTimeout(initPro, 60);

  window.FBPro = {
    startTour: startTour,
    stopTour: stopTour,
    toggleTour: toggleTour,
    exportSnapshot: exportSnapshot,
    openCmd: openCmd,
    renderSparkline: renderSparkline,
  };
})();
