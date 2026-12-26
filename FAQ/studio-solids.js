/*
 * Tornado Lab · flipbook — Sculta-Pipe scripts for the live 3D solids.
 *
 * Every body is a closed solid built by the Sculta engine (sculta-3d WASM)
 * from the same closed forms as physics.js: the pipe core R1, the envelope
 * funnel R_env(z,t), the conical helix A2(z,t), the lateral core R_c2(z,t),
 * the phase beads and the chirality-coloured spiral.
 *
 * Works in a browser (window.FBSolids) and in Node (module.exports) so that
 * sculta/verify.mjs can check the same scripts with the same engine.
 */
(function (global, factory) {
  if (typeof module !== 'undefined' && module.exports) module.exports = factory(require('./physics.js'));
  else global.FBSolids = factory(global.FBPhysics);
})(typeof window !== 'undefined' ? window : globalThis, function (P) {
  'use strict';

  function n(v) {
    if (!isFinite(v)) return '0';
    const s = (+v).toFixed(3);
    return s.indexOf('.') >= 0 ? s.replace(/0+$/, '').replace(/\.$/, '') : s;
  }

  function mkP(prm) {
    const p = P.defaultParams();
    if (prm.alphaDeg != null) p.alphaDeg = +prm.alphaDeg;
    if (prm.gamma1 != null) p.gamma1 = +prm.gamma1;
    if (prm.kappaW != null) p.kappaW = +prm.kappaW;
    if (prm.r1 != null) p.R1 = +prm.r1;
    if (prm.nu != null) p.nu = +prm.nu;
    if (prm.sigma != null) p.handedness = +prm.sigma > 0 ? 1 : -1;
    return p;
  }

  const C_FUNNEL = '(1, 0.66, 0.28)';
  const C_TRUNK = '(0.33, 0.8, 0.95)';
  const C_CORE2 = '(0.34, 0.9, 0.84)';
  const C_GOLD = '(1, 0.74, 0.4)';
  const C_VIOLET = '(0.7, 0.62, 0.98)';

  function head(p, o) {
    return [
      'H = ' + n(p.H),
      'r1 = ' + n(p.R1),
      'r2 = ' + n(p.R2),
      'ta = tan(' + n(p.alphaDeg) + ' * pi / 180)',
      'nu = ' + n(p.nu),
      't = ' + n(o.t || 0),
      'sig = ' + (p.handedness < 0 ? -1 : 1),
      'kh = 2 / (H * ta)',
      'ph = ' + n(o.ph || 0),
      'def r2z(z) = r2 * (1 + 0.5 * z / H)',
      'def rc2(z) = sqrt(r2z(z) * r2z(z) + 4 * nu * t)',
      'def renv(z) = max(r1, z * ta + rc2(z))',
      'def psi(z) = sig * (kh * z - ph)',
      'def ax(z) = z * ta * cos(psi(z))',
      'def ay(z) = z * ta * sin(psi(z))',
    ].join('\n');
  }

  /* Envelope funnel: lathe of R_env(z), hollowed with a 6 m wall, open top. */
  function funnel(a) {
    return [
      'prof = [(renv(H * i / 28), H * i / 28) for i in range(29)]',
      'funnel = revolve(prof, segs=48) | shell(6, open_top=true) | mat("funnel", color=' + C_FUNNEL + ', metallic=0.15, roughness=0.45, alpha=' + n(a) + ')',
    ].join('\n');
  }

  /* Main trunk: hollow pipe, radius can be an expression (R_c1(t)). */
  function trunk(radius, a) {
    return 'trunk = pipe(' + radius + ', max(' + radius + ' - 8, 1), H, z0=0) | mat("trunk", color=' + C_TRUNK + ', metallic=0.55, roughness=0.28, alpha=' + n(a) + ')';
  }

  /* Helical axis A2(z,t) as a round rod. */
  function rod(N, r, a) {
    return [
      'path = [(ax(H * i / ' + N + '), ay(H * i / ' + N + '), H * i / ' + N + ') for i in range(' + (N + 1) + ')]',
      'rod = tube(path, r=' + n(r) + ') | mat("axis", color=' + C_GOLD + ', metallic=0.65, roughness=0.25, alpha=' + n(a == null ? 1 : a) + ')',
    ].join('\n');
  }

  /* Lateral core R_c2(z,t): swept round profile, tapered along the helix. */
  function core2(a, N, segs) {
    return [
      'cpath = [(ax(H * i / ' + N + '), ay(H * i / ' + N + '), H * i / ' + N + ') for i in range(' + (N + 1) + ')]',
      'core2 = sweep(circle2d(rc2(0), segs=' + segs + '), cpath, scale_end=rc2(H) / rc2(0)) | mat("core2", color=' + C_CORE2 + ', metallic=0.3, roughness=0.35, alpha=' + n(a) + ')',
    ].join('\n');
  }

  /* Phase crests psi = 2*pi*n: emissive spheres on the helix. */
  function beads(rad) {
    return [
      'cl = [sphere(' + n(rad) + ', segs=16, rings=10, at=(ax((ph + 2 * pi * j) / kh), ay((ph + 2 * pi * j) / kh), (ph + 2 * pi * j) / kh)) for j in range(8) if (ph + 2 * pi * j) / kh > 0.05 * H and (ph + 2 * pi * j) / kh < 0.95 * H]',
      // At some phases no crest falls inside the funnel: keep the pipe valid with a hidden speck.
      'beads = (cl if len(cl) > 0 else [sphere(0.05, segs=6, rings=4, at=(0, 0, 0.97 * H))]) | mat("beads", color=(1, 0.78, 0.45), metallic=0.2, roughness=0.3, emissive=(1, 0.62, 0.22), emissive_strength=2.2)',
    ].join('\n');
  }

  function sg(prm) { return +prm.sigma > 0 ? 1 : -1; }

  const D = {};

  D.field = {
    key: function (prm) { return 'field|' + n(prm.rc); },
    script: function (prm) {
      const rc = +prm.rc;
      return 'core = pipe(' + n(rc) + ', ' + n(rc * 0.8) + ', 600, z0=0) | mat("core", color=' + C_TRUNK + ', metallic=0.55, roughness=0.28, alpha=0.9)\n' +
        'halo = torus(' + n(rc * 1.08) + ', ' + n(Math.max(rc * 0.05, 1.2)) + ', segs=64, rings=12, at=(0, 0, 600)) | mat("halo", color=' + C_GOLD + ', metallic=0.3, roughness=0.35, alpha=0.6)';
    },
  };

  D.axes = {
    key: function (prm) { return 'axes|' + n(prm.alphaDeg) + '|' + n(prm.phase) + '|' + sg(prm); },
    script: function (prm) {
      const p = mkP(prm), ph = (+prm.phase) * Math.PI / 180;
      return [head(p, { ph: ph, t: 0 }), funnel(0.24), trunk('r1', 0.82), rod(96, 5, 1)].join('\n');
    },
  };

  D.cores = {
    key: function (prm) { return 'cores|' + n(prm.t) + '|' + n(prm.nu) + '|' + n(prm.alphaDeg); },
    script: function (prm) {
      const p = mkP(prm);
      return [head(p, { ph: 0, t: +prm.t }), funnel(0.15), trunk('sqrt(r1 * r1 + 4 * nu * t)', 0.8), core2(0.5, 56, 20)].join('\n');
    },
  };

  D.phase = {
    key: function (prm) { return 'phase|' + n(prm.phase) + '|' + sg(prm); },
    script: function (prm) {
      const p = mkP(prm), ph = (+prm.phase) * Math.PI / 180;
      return [head(p, { ph: ph, t: 0 }), funnel(0.2), trunk('r1', 0.82), rod(96, 5, 1), core2(0.3, 56, 20), beads(13)].join('\n');
    },
  };

  D.envelope = {
    key: function (prm) { return 'envelope|' + n(prm.alphaDeg) + '|' + n(prm.t) + '|' + n(prm.nu); },
    script: function (prm) {
      const p = mkP(prm);
      return [head(p, { ph: 0, t: +prm.t }), funnel(0.42), trunk('r1', 0.76), core2(0.4, 56, 20), rod(96, 4, 1)].join('\n');
    },
  };

  D.corkscrew = {
    key: function (prm) { return 'corkscrew|' + n(prm.alphaDeg) + '|' + n(prm.phase) + '|' + n(prm.t) + '|' + sg(prm); },
    script: function (prm) {
      const p = mkP(prm), ph = (+prm.phase) * Math.PI / 180;
      return [head(p, { ph: ph, t: +prm.t }), funnel(0.26), trunk('r1', 0.84), rod(96, 5, 1), core2(0.48, 56, 20), beads(13),
        'cloud = pipe(renv(H), max(renv(H) - 26, 1), 12, at=(0, 0, H)) | mat("cloud", color=(1, 0.86, 0.68), metallic=0.1, roughness=0.5, alpha=0.24)'].join('\n');
    },
  };

  D.t2 = {
    key: function (prm) { return 't2|' + n(prm.alphaDeg) + '|' + n(prm.t) + '|' + n(prm.nu); },
    script: function (prm) {
      const p = mkP(prm), fl = [0.12, 0.5, 0.88];
      const out = [head(p, { ph: 0, t: +prm.t }), funnel(0.13), trunk('r1', 0.7), rod(72, 3.5, 0.9)];
      out.push('plates1 = cyl(r1, 10, at=[(0, 0, H * 0.12), (0, 0, H * 0.5), (0, 0, H * 0.88)]) | mat("plates1", color=' + C_TRUNK + ', metallic=0.55, roughness=0.28, alpha=0.85)');
      out.push('plates2 = [' + fl.map(function (f) {
        return 'cyl(rc2(H * ' + f + '), 10, at=(ax(H * ' + f + '), ay(H * ' + f + '), H * ' + f + '))';
      }).join(', ') + '] | mat("plates2", color=' + C_CORE2 + ', metallic=0.3, roughness=0.35, alpha=0.85)');
      out.push('rings = [' + fl.map(function (f) {
        return 'pipe(renv(H * ' + f + '), max(renv(H * ' + f + ') - 9, 1), 10, at=(0, 0, H * ' + f + '))';
      }).join(', ') + '] | mat("rings", color=' + C_FUNNEL + ', metallic=0.2, roughness=0.4, alpha=0.8)');
      return out.join('\n');
    },
  };

  D.w = {
    key: function (prm) { return 'w|' + n(prm.phase) + '|' + n(prm.r1) + '|' + sg(prm); },
    script: function (prm) {
      const p = mkP(prm), ph = (+prm.phase) * Math.PI / 180;
      return [head(p, { ph: ph, t: 0 }), funnel(0.16), trunk('r1', 0.82), rod(96, 4, 0.95),
        'zm = 0.72 * H',
        'orbit = torus(zm * ta, 5, segs=72, rings=10, at=(0, 0, zm)) | mat("orbit", color=' + C_VIOLET + ', metallic=0.3, roughness=0.4, alpha=0.62)',
        'mark = sphere(16, segs=20, rings=12, at=(ax(zm), ay(zm), zm)) | mat("mark", color=(0.82, 0.74, 1), metallic=0.1, roughness=0.3, emissive=(0.5, 0.4, 1), emissive_strength=2.4)'].join('\n');
    },
  };

  /* K: straight segmented tube; the Kelvin bend is applied by the WebGL shader. */
  D.k = {
    key: function (prm) { return 'k|' + n(prm.alphaDeg) + '|' + n(prm.mode); },
    script: function (prm) {
      const p = mkP(prm);
      return [head(p, { ph: 0, t: 0 }), funnel(0.12),
        'kpath = [(0, 0, H * i / 48) for i in range(49)]',
        'kwave = tube(kpath, r=r1 * 0.6) | mat("kwave", color=' + C_TRUNK + ', metallic=0.5, roughness=0.3, alpha=0.86)'].join('\n');
    },
  };

  /* H: spiral split into six arcs, each coloured by chirality chi(z). */
  D.h = {
    key: function (prm) { return 'h|' + sg(prm); },
    script: function (prm) {
      const p = mkP(prm);
      const out = [head(p, { ph: 0, t: 0 }), funnel(0.13), trunk('r1', 0.55)];
      const M = 6, S = 12, TOT = M * S;
      for (let i = 0; i < M; i++) {
        const zm = p.H * (i + 0.5) / M;
        const s = Math.max(0, Math.min(1, P.chirality(zm, p) * 2));
        const cr = n((179 + 76 * s) / 255), cg = n((157 + 23 * s) / 255), cb = n((251 - 167 * s) / 255);
        out.push('p' + i + ' = [(ax(H * k / ' + TOT + '), ay(H * k / ' + TOT + '), H * k / ' + TOT + ') for k in range(' + (i * S) + ', ' + ((i + 1) * S + 1) + ')]');
        out.push('spiral' + i + ' = tube(p' + i + ', r=5) | mat("spiral' + i + '", color=(' + cr + ', ' + cg + ', ' + cb + '), metallic=0.45, roughness=0.3)');
      }
      return out.join('\n');
    },
  };

  const ids = Object.keys(D);
  function has(id) { return Object.prototype.hasOwnProperty.call(D, id); }

  return {
    ids: ids,
    has: has,
    key: function (id, prm) { return has(id) ? D[id].key(prm) : ''; },
    script: function (id, prm) { return has(id) ? D[id].script(prm) : ''; },
  };
});
