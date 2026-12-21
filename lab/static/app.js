/* Phi-Gyre Tornado Lab — dependency-free browser interface. */
(() => {
  'use strict';

  const $ = (id) => document.getElementById(id);
  const PHI = (1 + Math.sqrt(5)) / 2;
  const COLORS = { cyan: '#55d9e8', violet: '#ad8cff', orange: '#ffb86b', green: '#73e2b2', muted: '#8ca3b8', faint: '#5e778e' };
  let data = null;
  let playing = false;
  let timer = null;
  let busy = false;
  let lastFrame = performance.now();
  let mooreFrame = null;          // storm-frame velocity from the Moore preset (R2)
  let currentSliceKey = 'wz';
  const view = { yaw: 0.72, pitch: 0.34, zoom: 1.0, dragging: false, lastX: 0, lastY: 0 };

  const modeHelp = {
    gyre: 'Поворот скорости вокруг локальной оси завихренности.',
    control: 'Базовый DNS-прогон без фазового управления.',
    pulsed: 'Гиря включается в окне t ∈ [0.75, 2.15].'
  };

  const branchHelp = {
    ns: 'Все ветки растут из одного φ-seed; метрики нормированы на общий набор инвариантов.',
    boussinesq: 'Плавучесть b и фоновая стратификация N² — безразмерные.',
    compressible: 'Консервативный сжимаемый идеальный газ, периодический бокс, безразмерный.',
    atmospheric_fv: 'SI-ветка: конечные объёмы, зондирование OUN 72357, влага из точки росы, скрытая теплота, шторм-относительный фрейм Moore-2013.'
  };

  function fmt(value, digits = 4) {
    if (value === null || value === undefined || !Number.isFinite(Number(value))) return '—';
    const n = Number(value);
    if (Math.abs(n) >= 1000 || (Math.abs(n) > 0 && Math.abs(n) < 0.001)) return n.toExponential(2);
    return n.toFixed(digits);
  }

  function signed(value, digits = 4) {
    const n = Number(value || 0);
    return `${n >= 0 ? '+' : ''}${fmt(n, digits)}`;
  }

  async function api(url, options = {}) {
    const response = await fetch(url, options);
    let payload;
    try { payload = await response.json(); } catch (_) { payload = { error: 'Некорректный ответ сервера' }; }
    if (!response.ok) throw new Error(payload.error || `HTTP ${response.status}`);
    return payload;
  }

  function showError(message) {
    const banner = $('errorBanner');
    banner.hidden = false;
    banner.textContent = message;
    $('engineStatus').textContent = 'Ошибка ядра';
  }

  function clearError() {
    $('errorBanner').hidden = true;
  }

  function setData(next) {
    data = next;
    clearError();
    updateReadouts();
  }

  function updateReadouts() {
    if (!data) return;
    const m = data.metrics || {};
    const branchLabel = (data.branch || 'ns').toUpperCase();
    const isAtm = data.branch === 'atmospheric_fv';
    $('modelTime').textContent = `t = ${fmt(m.time || 0, 3)}${isAtm ? ' с' : ''}`;
    $('engineStatus').textContent = `${branchLabel} ${data.scheme.grid} · шаг ${m.step || 0}`;
    $('gridBadge').textContent = data.scheme.grid;
    $('schemeBadge').textContent = (data.scheme.units === 'SI' ? 'SI · ' : '') + String(data.scheme.time_integrator || '').replace('Heun ', '');
    $('particleCount').textContent = `${(data.particles || []).length} трассеров`;
    $('energyMetric').textContent = fmt(m.energy, 5);
    $('enstrophyMetric').textContent = fmt(m.enstrophy, 5);
    $('vorticityMetric').textContent = fmt(m.vorticity_max, 4);
    $('bkmMetric').textContent = fmt(m.bkm_integral, 4);
    $('dissipationMetric').textContent = fmt(m.dissipation, 5);
    $('divergenceMetric').textContent = fmt(m.divergence_max, 2);
    $('gyreEnergyMetric').textContent = isAtm ? '—' : signed(m.gyre_cumulative_energy_delta, 5);
    $('gyreAngleMetric').textContent = isAtm ? '—' : `${fmt((m.gyre_average_angle || 0) * 180 / Math.PI, 3)}°`;
    // Stage-6 SI readouts.
    $('siBlock').hidden = !isAtm;
    if (isAtm) {
      $('speedMaxMetric').textContent = fmt(m.speed_max_ms, 2);
      $('qvSurfaceMetric').textContent = fmt(m.surface_mixing_ratio_g_kg, 2);
      $('columnWvMetric').textContent = fmt(m.column_water_vapour_mm, 2);
      $('condensateMetric').textContent = fmt(m.condensate_max_g_kg, 3);
    }
  }

  function controlsConfig() {
    const branch = $('branch').value;
    if (branch === 'atmospheric_fv') {
      const soundingUtc = $('soundingUtc').value;
      const cfg = {
        grid: Number($('grid').value),
        velocity_scale_ms: Number($('velocityScale').value),
        rotation: $('atmRotation').checked,
        les_enabled: $('atmLes').checked,
        moisture: $('atmMoisture').checked,
        condensation: $('atmCondensation').checked,
        ambient_wind: $('atmAmbientWind').checked,
        seed: Number($('seed').value) || 424242
      };
      if (soundingUtc) {
        cfg.sounding_csv = 'empirical/data/curated/moore_soundings.csv';
        cfg.sounding_utc = soundingUtc;
      }
      if (mooreFrame) {
        cfg.frame_velocity_east_ms = mooreFrame.east_ms;
        cfg.frame_velocity_north_ms = mooreFrame.north_ms;
        cfg.frame_bearing_deg = mooreFrame.bearing_deg;
        cfg.seed_cyclonic = true;
      }
      return cfg;
    }
    return {
      grid: Number($('grid').value),
      re: Number($('re').value),
      rossby: 1.0,
      rotation: $('rotation').checked,
      theta_deg: Number($('theta').value),
      gain: Number($('gain').value),
      mode: $('mode').value,
      kick_every: 2,
      gate: 0.25,
      delta: 0.05,
      dt: 0.025,
      tornado_seed: Number($('tornadoSeed').value),
      circulation_scale: 0.035,
      seed: Number($('seed').value) || 424242
    };
  }

  function applyBranchVisibility() {
    const isAtm = $('branch').value === 'atmospheric_fv';
    $('nsControls').hidden = isAtm;
    $('atmControls').hidden = !isAtm;
    $('sliceQuantity').hidden = !isAtm;
    $('branchHelp').textContent = branchHelp[$('branch').value];
    if (isAtm) {
      if (Number($('grid').value) > 48) $('grid').value = '48';
    } else if (Number($('grid').value) > 32) {
      $('grid').value = '32';  // spectral branches cap at 32^3
    }
  }

  async function resetLab() {
    if (busy) return;
    busy = true;
    try {
      const next = await api('/api/reset', {
        method: 'POST', headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ branch: $('branch').value, config: controlsConfig() })
      });
      setData(next);
    } catch (error) { showError(error.message); }
    finally { busy = false; }
  }

  async function advance(steps = null) {
    if (busy || !data) return;
    busy = true;
    const count = steps || Number($('speed').value) || 1;
    try {
      const next = await api('/api/step', {
        method: 'POST', headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ steps: count })
      });
      setData(next);
    } catch (error) {
      showError(error.message);
      pause();
    } finally { busy = false; }
  }

  function play() {
    if (playing) return;
    playing = true;
    $('playButton').classList.add('paused');
    $('playIcon').textContent = 'Ⅱ';
    $('playLabel').textContent = 'Пауза';
    timer = window.setInterval(() => advance(), 120);
  }

  function pause() {
    playing = false;
    if (timer) window.clearInterval(timer);
    timer = null;
    $('playButton').classList.remove('paused');
    $('playIcon').textContent = '▶';
    $('playLabel').textContent = 'Запустить';
  }

  function togglePlay() { playing ? pause() : play(); }

  function bindControls() {
    const rangeBindings = [
      ['re', 'reValue', (v) => v],
      ['theta', 'thetaValue', (v) => `${Number(v).toFixed(2)}°`],
      ['gain', 'gainValue', (v) => Number(v).toFixed(2)],
      ['tornadoSeed', 'tornadoSeedValue', (v) => Number(v).toFixed(2)]
    ];
    rangeBindings.forEach(([id, output, format]) => {
      const input = $(id);
      const update = () => { $(output).textContent = format(input.value); };
      input.addEventListener('input', update); update();
    });
    $('mode').addEventListener('change', () => { $('modeHelp').textContent = modeHelp[$('mode').value]; });
    $('branch').addEventListener('change', () => { applyBranchVisibility(); });
    $('sliceQuantity').addEventListener('change', () => {
      currentSliceKey = $('sliceQuantity').value;
      const opt = $('sliceQuantity').selectedOptions[0];
      $('sliceLabel').textContent = opt ? opt.textContent : 'ωz';
    });
    $('moorePresetButton').addEventListener('click', applyMoorePreset);
    $('applyButton').addEventListener('click', resetLab);
    $('resetButton').addEventListener('click', resetLab);
    $('playButton').addEventListener('click', togglePlay);
    $('stepButton').addEventListener('click', () => advance(1));
    $('speed').addEventListener('change', () => { if (playing) { pause(); play(); } });
    window.addEventListener('keydown', (event) => {
      if (event.code === 'Space' && !['INPUT', 'SELECT', 'TEXTAREA'].includes(document.activeElement.tagName)) {
        event.preventDefault(); togglePlay();
      }
    });
  }

  function fitCanvas(canvas) {
    const rect = canvas.getBoundingClientRect();
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const width = Math.max(1, Math.round(rect.width));
    const height = Math.max(1, Math.round(rect.height));
    if (canvas.width !== Math.round(width * dpr) || canvas.height !== Math.round(height * dpr)) {
      canvas.width = Math.round(width * dpr); canvas.height = Math.round(height * dpr);
    }
    const ctx = canvas.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, width, height);
    return { ctx, w: width, h: height };
  }

  function projectPoint(point, w, h) {
    let x = point[0] - 0.5, y = point[1] - 0.5, z = point[2] - 0.5;
    const cy = Math.cos(view.yaw), sy = Math.sin(view.yaw);
    const x1 = x * cy - y * sy;
    const y1 = x * sy + y * cy;
    const cp = Math.cos(view.pitch), sp = Math.sin(view.pitch);
    const depth = y1 * cp - z * sp;
    const vertical = y1 * sp + z * cp;
    const perspective = 1 / (1 + 0.30 * depth);
    const scale = Math.min(w, h) * 0.52 * view.zoom * perspective;
    return { x: w / 2 + x1 * scale, y: h / 2 - vertical * scale, depth, scale };
  }

  async function applyMoorePreset() {
    if (busy) return;
    busy = true;
    try {
      const preset = await api(`/api/preset/moore?grid=${Number($('grid').value)}`);
      mooreFrame = {
        east_ms: preset.frame_velocity.east_ms,
        north_ms: preset.frame_velocity.north_ms,
        bearing_deg: preset.frame_velocity.bearing_deg
      };
      $('branch').value = 'atmospheric_fv';
      applyBranchVisibility();
      $('soundingUtc').value = preset.config.sounding_utc || '';
      $('velocityScale').value = preset.config.velocity_scale_ms;
      $('velocityScaleValue').textContent = Number(preset.config.velocity_scale_ms).toFixed(1);
      $('atmRotation').checked = true;
      $('atmLes').checked = Boolean(preset.config.les_enabled);
      $('atmMoisture').checked = Boolean(preset.config.moisture);
      $('atmCondensation').checked = Boolean(preset.config.condensation);
      $('atmAmbientWind').checked = Boolean(preset.config.ambient_wind);
      const next = await api('/api/reset', {
        method: 'POST', headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ branch: 'atmospheric_fv', config: preset.config })
      });
      setData(next);
      pause();
    } catch (error) { showError(error.message); }
    finally { busy = false; }
  }

  function drawVortex() {
    const canvas = $('vortexCanvas');
    const { ctx, w, h } = fitCanvas(canvas);
    // Subtle reference grid on the periodic box floor.
    ctx.save();
    ctx.strokeStyle = 'rgba(85,217,232,0.075)'; ctx.lineWidth = 1;
    for (let i = 1; i < 6; i++) {
      const t = i / 6;
      const a = projectPoint([t, 0.03, 0.04], w, h), b = projectPoint([t, 0.97, 0.04], w, h);
      const c = projectPoint([0.03, t, 0.04], w, h), d = projectPoint([0.97, t, 0.04], w, h);
      ctx.beginPath(); ctx.moveTo(a.x, a.y); ctx.lineTo(b.x, b.y); ctx.stroke();
      ctx.beginPath(); ctx.moveTo(c.x, c.y); ctx.lineTo(d.x, d.y); ctx.stroke();
    }
    // Vertical tornado axis.
    const axisBottom = projectPoint([0.5, 0.5, 0.04], w, h);
    const axisTop = projectPoint([0.5, 0.5, 0.96], w, h);
    ctx.setLineDash([4, 7]); ctx.strokeStyle = 'rgba(173,140,255,0.35)';
    ctx.beginPath(); ctx.moveTo(axisBottom.x, axisBottom.y); ctx.lineTo(axisTop.x, axisTop.y); ctx.stroke(); ctx.setLineDash([]);
    // Funnel rings make the vertical structure legible even at low DNS resolution.
    for (let j = 0; j < 8; j++) {
      const z = 0.12 + j * 0.105;
      const radius = 0.07 + z * 0.16;
      ctx.beginPath();
      for (let k = 0; k <= 48; k++) {
        const a = k / 48 * Math.PI * 2;
        const p = projectPoint([0.5 + radius * Math.cos(a), 0.5 + radius * Math.sin(a), z], w, h);
        if (k === 0) ctx.moveTo(p.x, p.y); else ctx.lineTo(p.x, p.y);
      }
      ctx.strokeStyle = `rgba(85,217,232,${0.035 + j * 0.008})`; ctx.lineWidth = 1; ctx.stroke();
    }
    ctx.restore();
    if (!data) return;

    const particles = data.particles.map((p, i) => ({ p, i, q: projectPoint(p, w, h) }));
    particles.sort((a, b) => a.q.depth - b.q.depth);
    particles.forEach(({ p, i, q }) => {
      const depthAlpha = Math.max(0.18, Math.min(0.95, 0.62 - q.depth * 0.35));
      const hue = 184 + p[2] * 55;
      const size = Math.max(0.7, Math.min(2.8, q.scale * 0.018 + (i % 5) * 0.12));
      ctx.beginPath(); ctx.arc(q.x, q.y, size, 0, Math.PI * 2);
      ctx.fillStyle = `hsla(${hue}, 85%, ${62 + (i % 4) * 5}%, ${depthAlpha})`;
      if (i % 13 === 0) { ctx.shadowColor = COLORS.cyan; ctx.shadowBlur = 8; }
      ctx.fill(); ctx.shadowBlur = 0;
    });

    // Mark the four initial vortex centers; they are geometry anchors, not
    // asserted Lagrangian trajectories of the DNS solution.
    if (data.geometry && data.geometry.centers) {
      const gammas = data.geometry.circulations || [13, 13, 21, 21];
      data.geometry.centers.forEach((center, i) => {
        const q = projectPoint(center, w, h);
        ctx.beginPath(); ctx.arc(q.x, q.y, 4, 0, Math.PI * 2);
        ctx.fillStyle = i % 2 ? COLORS.violet : COLORS.orange; ctx.fill();
        ctx.font = '9px monospace'; ctx.fillStyle = 'rgba(231,240,248,.75)';
        ctx.fillText(`Γ${gammas[i]}`, q.x + 7, q.y - 6);
      });
    }
  }

  function drawMetrics() {
    const { ctx, w, h } = fitCanvas($('metricsChart'));
    const pad = { l: 30, r: 10, t: 12, b: 22 };
    ctx.strokeStyle = 'rgba(148,183,214,.12)'; ctx.lineWidth = 1;
    ctx.font = '9px monospace'; ctx.fillStyle = COLORS.faint;
    for (let i = 0; i <= 4; i++) {
      const y = pad.t + (h - pad.t - pad.b) * i / 4;
      ctx.beginPath(); ctx.moveTo(pad.l, y); ctx.lineTo(w - pad.r, y); ctx.stroke();
      ctx.fillText((1 - i / 4).toFixed(1), 4, y + 3);
    }
    if (!data || !data.history || data.history.length < 2) {
      ctx.fillStyle = COLORS.faint; ctx.font = '11px sans-serif'; ctx.fillText('Запустите расчёт для кривых', pad.l + 15, h / 2); return;
    }
    const history = data.history;
    const series = [
      { key: 'energy', color: COLORS.cyan },
      { key: 'enstrophy', color: COLORS.violet },
      { key: 'vorticity_max', color: COLORS.orange }
    ];
    const t0 = history[0].time, t1 = history[history.length - 1].time || t0 + 1;
    series.forEach((s) => {
      const values = history.map((d) => Number(d[s.key]) || 0);
      const min = Math.min(...values), max = Math.max(...values), range = max - min || 1;
      ctx.beginPath(); ctx.strokeStyle = s.color; ctx.lineWidth = 1.6;
      values.forEach((value, i) => {
        const x = pad.l + (history[i].time - t0) / (t1 - t0 || 1) * (w - pad.l - pad.r);
        const y = pad.t + (1 - (value - min) / range) * (h - pad.t - pad.b);
        if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
      });
      ctx.stroke();
    });
    ctx.fillStyle = COLORS.faint; ctx.font = '9px monospace';
    ctx.fillText(`t=${fmt(t0, 2)}`, pad.l, h - 6); ctx.fillText(`t=${fmt(t1, 2)}`, w - 55, h - 6);
  }

  function drawSlice() {
    const canvas = $('sliceCanvas');
    const { ctx, w, h } = fitCanvas(canvas);
    if (!data || !data.fields || !data.fields.slice) return;
    // Stage-6: the SI branch offers several quantities on the common grid.
    let values = data.fields.slice;
    if (data.branch === 'atmospheric_fv' && data.fields.slices && data.fields.slices[currentSliceKey]) {
      values = data.fields.slices[currentSliceKey].data;
    }
    if (!values || !values.length) return;
    const rows = values.length, cols = values[0] ? values[0].length : 0;
    if (!rows || !cols) return;
    let maxAbs = 1e-8;
    values.flat().forEach((v) => { maxAbs = Math.max(maxAbs, Math.abs(Number(v) || 0)); });
    const image = ctx.createImageData(cols, rows);
    for (let y = 0; y < rows; y++) for (let x = 0; x < cols; x++) {
      const v = Number(values[y][x]) || 0;
      const t = Math.max(-1, Math.min(1, v / maxAbs));
      // Blue negative / pale zero / orange positive diverging colormap.
      let r, g, b;
      if (t < 0) { const a = -t; r = 20 + 30 * (1 - a); g = 55 + 100 * (1 - a); b = 105 + 120 * (1 - a); }
      else { const a = t; r = 195 + 60 * a; g = 190 + 25 * (1 - a); b = 175 - 90 * a; }
      const index = (y * cols + x) * 4;
      image.data[index] = r; image.data[index + 1] = g; image.data[index + 2] = b; image.data[index + 3] = 255;
    }
    const off = document.createElement('canvas'); off.width = cols; off.height = rows;
    off.getContext('2d').putImageData(image, 0, 0);
    ctx.imageSmoothingEnabled = false; ctx.drawImage(off, 0, 0, w, h);
  }

  function drawFibonacci() {
    const { ctx, w, h } = fitCanvas($('fibonacciCanvas'));
    const pad = { l: 28, r: 12, t: 12, b: 22 };
    const f = [1, 1]; for (let i = 2; i < 14; i++) f.push(f[i - 1] + f[i - 2]);
    // ratios[n] = F_{n+1}/F_n, starting with F_2/F_1 = 1.
    const ratios = f.slice(1, -1).map((v, i) => f[i + 2] / v);
    const min = Math.min(...ratios, PHI) - 0.01, max = Math.max(...ratios, PHI) + 0.01;
    ctx.strokeStyle = 'rgba(148,183,214,.12)'; ctx.lineWidth = 1;
    for (let i = 0; i < 3; i++) { const y = pad.t + i * (h - pad.t - pad.b) / 2; ctx.beginPath(); ctx.moveTo(pad.l, y); ctx.lineTo(w - pad.r, y); ctx.stroke(); }
    const x = (i) => pad.l + i / (ratios.length - 1) * (w - pad.l - pad.r);
    const y = (v) => pad.t + (1 - (v - min) / (max - min)) * (h - pad.t - pad.b);
    ctx.setLineDash([4, 4]); ctx.strokeStyle = 'rgba(255,184,107,.65)'; ctx.beginPath(); ctx.moveTo(pad.l, y(PHI)); ctx.lineTo(w - pad.r, y(PHI)); ctx.stroke(); ctx.setLineDash([]);
    ctx.beginPath(); ctx.strokeStyle = COLORS.violet; ctx.lineWidth = 1.7;
    ratios.forEach((v, i) => { if (i === 0) ctx.moveTo(x(i), y(v)); else ctx.lineTo(x(i), y(v)); }); ctx.stroke();
    ratios.forEach((v, i) => { ctx.beginPath(); ctx.arc(x(i), y(v), 2.2, 0, Math.PI * 2); ctx.fillStyle = COLORS.violet; ctx.fill(); });
    ctx.font = '9px monospace'; ctx.fillStyle = COLORS.orange; ctx.fillText(`φ=${PHI.toFixed(4)}`, w - 68, y(PHI) - 5);
    ctx.fillStyle = COLORS.faint; ctx.fillText('n', w - 18, h - 6);
  }

  function bindViewport() {
    const canvas = $('vortexCanvas');
    canvas.addEventListener('pointerdown', (event) => {
      view.dragging = true; view.lastX = event.clientX; view.lastY = event.clientY; canvas.setPointerCapture(event.pointerId);
    });
    canvas.addEventListener('pointermove', (event) => {
      if (!view.dragging) return;
      view.yaw += (event.clientX - view.lastX) * 0.008;
      view.pitch = Math.max(-1.1, Math.min(1.1, view.pitch + (event.clientY - view.lastY) * 0.006));
      view.lastX = event.clientX; view.lastY = event.clientY;
    });
    canvas.addEventListener('pointerup', () => { view.dragging = false; });
    canvas.addEventListener('pointercancel', () => { view.dragging = false; });
    canvas.addEventListener('wheel', (event) => {
      event.preventDefault(); view.zoom = Math.max(0.55, Math.min(2.2, view.zoom - event.deltaY * 0.001));
    }, { passive: false });
  }

  function frame(now) {
    const dt = Math.min(50, now - lastFrame); lastFrame = now;
    if (playing && !view.dragging) view.yaw += dt * 0.00012;
    drawVortex(); drawMetrics(); drawSlice(); drawFibonacci();
    requestAnimationFrame(frame);
  }

  async function init() {
    bindControls(); bindViewport();
    try { setData(await api('/api/state')); }
    catch (error) { showError(`Не удалось подключиться к Python-ядру: ${error.message}`); }
    requestAnimationFrame(frame);
  }

  init();
})();
