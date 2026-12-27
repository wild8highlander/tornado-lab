/*
 * Tornado Lab — Purely decorative visual shell layer (NO physics calculations).
 * Styled after the user-provided supercell reference photograph:
 * storm-teal cloud shelf, warm sunlit rain-curtain glow, deep prairie slate.
 */
(function () {
  'use strict';

  const L = window.FBLang;
  function isEn() { return !!(L && L.get() === 'en'); }

  let enabled = true;
  try {
    const saved = localStorage.getItem('tl-visual-shell');
    if (saved === '0') enabled = false;
  } catch (e) { /* ignore storage restrictions */ }

  let opacity = 0.42;
  try {
    const savedOp = parseFloat(localStorage.getItem('tl-shell-opacity'));
    if (!isNaN(savedOp) && savedOp >= 0.12 && savedOp <= 0.85) opacity = savedOp;
  } catch (e) { /* ignore */ }

  function labels() {
    const en = isEn();
    return {
      btn: en ? 'Shell' : 'Оболочка',
      btnTitle: en ? 'Toggle decorative visual shell (no calculations)' : 'Включить / выключить визуальную оболочку (без расчётов)',
      badge: en ? 'VISUAL SHELL · NO CALCULATIONS' : 'ВИЗУАЛЬНАЯ ОБОЛОЧКА · БЕЗ РАСЧЁТОВ',
      sectionTitle: en ? 'Visual shell' : 'Визуальная оболочка',
      sectionSub: en ? 'no calculations' : 'без расчётов',
      toggleName: en ? 'Atmospheric supercell skin' : 'Атмосферное оформление',
      toggleSub: en ? 'Color grading & backdrop only; formulas unchanged' : 'Только свет и фон по образцу фото; формулы не меняются',
      opacityLabel: en ? 'Backdrop intensity' : 'Насыщенность фона',
    };
  }

  function applyState() {
    document.body.classList.toggle('vs-shell-on', enabled);
    document.documentElement.style.setProperty('--vs-opacity', opacity.toFixed(2));
    try {
      localStorage.setItem('tl-visual-shell', enabled ? '1' : '0');
      localStorage.setItem('tl-shell-opacity', opacity.toFixed(2));
    } catch (e) { /* ignore */ }

    const badge = document.getElementById('vsBadge');
    if (badge) {
      badge.textContent = labels().badge;
      badge.hidden = !enabled;
    }

    const hudBtn = document.getElementById('hudShellBtn');
    if (hudBtn) {
      hudBtn.classList.toggle('active', enabled);
      hudBtn.title = labels().btnTitle;
      const sp = hudBtn.querySelector('span');
      if (sp) sp.textContent = labels().btn;
    }

    const cb = document.getElementById('vsToggleCb');
    if (cb) cb.checked = enabled;

    const slider = document.getElementById('vsOpacityRange');
    const out = document.getElementById('vsOpacityOut');
    if (slider) slider.value = Math.round(opacity * 100);
    if (out) out.textContent = Math.round(opacity * 100) + '%';

    const titleEl = document.getElementById('vsSecTitle');
    const subEl = document.getElementById('vsSecSub');
    const nameEl = document.getElementById('vsToggleName');
    const descEl = document.getElementById('vsToggleSub');
    const opLbl = document.getElementById('vsOpacityLabel');
    const lb = labels();
    if (titleEl) titleEl.textContent = lb.sectionTitle;
    if (subEl) subEl.textContent = lb.sectionSub;
    if (nameEl) nameEl.textContent = lb.toggleName;
    if (descEl) descEl.textContent = lb.toggleSub;
    if (opLbl) opLbl.textContent = lb.opacityLabel;
  }

  function injectStageLayers() {
    const stage = document.getElementById('stage');
    if (!stage) return;

    if (!document.getElementById('vsBackdrop')) {
      const bg = document.createElement('div');
      bg.id = 'vsBackdrop';
      bg.className = 'vs-backdrop';
      bg.setAttribute('aria-hidden', 'true');
      bg.innerHTML =
        '<img src="assets/supercell-ref.jpg" alt="" class="vs-photo" loading="eager">' +
        '<div class="vs-wash"></div>' +
        '<div class="vs-mist"></div>';
      stage.insertBefore(bg, stage.firstChild);
    }

    if (!document.getElementById('vsBadge')) {
      const badge = document.createElement('div');
      badge.id = 'vsBadge';
      badge.className = 'vs-badge';
      badge.setAttribute('aria-hidden', 'true');
      stage.appendChild(badge);
    }
  }

  function injectHudButton() {
    const bar = document.getElementById('fbHudBar');
    if (!bar || document.getElementById('hudShellBtn')) return;
    const btn = document.createElement('button');
    btn.type = 'button';
    btn.id = 'hudShellBtn';
    btn.className = 'fb-hud-btn';
    btn.innerHTML =
      '<svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2">' +
        '<path d="M12 2.69l5.66 5.66a8 8 0 1 1-11.31 0z"/>' +
      '</svg><span></span>';
    btn.addEventListener('click', function () {
      enabled = !enabled;
      applyState();
      if (window.FBFx && window.FBFx.playTick) window.FBFx.playTick();
    });
    const keysBtn = document.getElementById('hudKeysBtn');
    bar.insertBefore(btn, keysBtn || null);
  }

  function injectBuilderControl() {
    const builder = document.getElementById('builder');
    if (!builder || document.getElementById('vsBuilderSection')) return;

    const sec = document.createElement('div');
    sec.id = 'vsBuilderSection';
    sec.className = 'b-section vs-section';
    sec.innerHTML =
      '<div class="b-title"><span id="vsSecTitle"></span> <small id="vsSecSub"></small></div>' +
      '<div class="layer-row vs-row">' +
        '<input type="checkbox" id="vsToggleCb">' +
        '<label class="switch" for="vsToggleCb"></label>' +
        '<label class="layer-name" for="vsToggleCb" style="cursor:pointer">' +
          '<span id="vsToggleName"></span>' +
          '<small id="vsToggleSub"></small>' +
        '</label>' +
      '</div>' +
      '<div class="param vs-opacity-wrap">' +
        '<div class="param-head"><label for="vsOpacityRange" id="vsOpacityLabel"></label><output id="vsOpacityOut"></output></div>' +
        '<input type="range" id="vsOpacityRange" min="15" max="80" step="1">' +
      '</div>';

    // Place cleanly right below the operator/first section so it's easy to discover
    const firstSec = builder.querySelector('.b-section');
    if (firstSec && firstSec.nextSibling) builder.insertBefore(sec, firstSec.nextSibling);
    else builder.appendChild(sec);

    sec.querySelector('#vsToggleCb').addEventListener('change', function () {
      enabled = this.checked;
      applyState();
      if (window.FBFx && window.FBFx.playTick) window.FBFx.playTick();
    });

    sec.querySelector('#vsOpacityRange').addEventListener('input', function () {
      opacity = Math.max(0.12, Math.min(0.85, parseInt(this.value, 10) / 100));
      applyState();
    });
  }

  function initShell() {
    injectStageLayers();
    injectHudButton();
    injectBuilderControl();
    applyState();

    // Re-inject builder toggle cleanly after language switch rebuilds builder DOM
    if (L && L.onChange) {
      L.onChange(function () {
        setTimeout(function () {
          injectBuilderControl();
          applyState();
        }, 30);
      });
    }
  }

  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', function () { setTimeout(initShell, 90); });
  else setTimeout(initShell, 90);

  window.FBVisualShell = {
    setEnabled: function (on) { enabled = !!on; applyState(); },
    isEnabled: function () { return enabled; },
    applyState: applyState,
  };
})();
