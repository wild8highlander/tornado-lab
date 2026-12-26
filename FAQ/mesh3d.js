/*
 * Tornado Lab · flipbook — WebGL layer for the Sculta solids.
 *
 * Draws the closed meshes built by the Sculta engine (GLB from WASM) with
 * smooth normals, two studio lights, a specular highlight, a rim light and
 * the same depth fog as the vector layer. The camera math matches makeView()
 * in studio.js: same eye, same basis, same focal length, same 0.52 height
 * offset, so both layers line up pixel for pixel.
 *
 * Per-part shader flags (by part name):
 *   spiral*  — spin around the Z axis (H page: the helix turns with Omega_p*t)
 *   kwave    — Kelvin bend eta(z,t) = A*2*z*tan(a)*sin(k_s z - omega t) (K page)
 */
(function (global) {
  'use strict';

  const VS = [
    'attribute vec3 aPos;',
    'attribute vec3 aNor;',
    'uniform vec3 uEye, uRight, uUp, uFwd;',
    'uniform vec2 uRes;',
    'uniform float uFov, uXy, uNear, uFar;',
    'uniform vec2 uMode;',
    'uniform float uSpin;',
    'uniform vec4 uWave;',
    'varying vec3 vPos;',
    'varying vec3 vNor;',
    'void main() {',
    '  vec3 p = aPos;',
    '  vec3 n = aNor;',
    '  if (uMode.x > 0.5) {',
    '    float c = cos(uSpin), s = sin(uSpin);',
    '    p = vec3(p.x * c - p.y * s, p.x * s + p.y * c, p.z);',
    '    n = vec3(n.x * c - n.y * s, n.x * s + n.y * c, n.z);',
    '  }',
    '  if (uMode.y > 0.5) {',
    '    float ph = uWave.y * p.z - uWave.z * uWave.w;',
    '    float dw = uWave.x * (sin(ph) + p.z * uWave.y * cos(ph));',
    '    p.x += uWave.x * p.z * sin(ph);',
    '    n = normalize(vec3(n.x, n.y, n.z - n.x * dw));',
    '  }',
    '  p.xy *= uXy;',
    '  n.xy /= uXy;',
    '  vec3 d = p - uEye;',
    '  float e = dot(d, uRight), u = dot(d, uUp), z = dot(d, uFwd);',
    '  float xc = (2.0 * uFov / uRes.x) * e;',
    '  float yc = (2.0 * uFov / uRes.y) * u - 0.04 * z;',
    '  float nz = (2.0 * z - (uFar + uNear)) / (uFar - uNear);',
    '  gl_Position = vec4(xc, yc, nz, z);',
    '  vPos = vec3(e, u, z);',
    '  vNor = vec3(dot(n, uRight), dot(n, uUp), dot(n, uFwd));',
    '}',
  ].join('\n');

  const FS = [
    'precision mediump float;',
    'varying vec3 vPos;',
    'varying vec3 vNor;',
    'uniform vec3 uColor, uEmis, uFogCol;',
    'uniform float uMetal, uRough, uAlpha, uDist;',
    'void main() {',
    '  vec3 N = normalize(vNor);',
    '  if (!gl_FrontFacing) N = -N;',
    '  vec3 V = normalize(-vPos);',
    '  vec3 L1 = normalize(vec3(-0.42, 0.72, -0.55));',
    '  vec3 L2 = normalize(vec3(0.72, -0.12, -0.48));',
    '  float d1 = max(dot(N, L1), 0.0), d2 = max(dot(N, L2), 0.0);',
    '  float sh = mix(96.0, 10.0, clamp(uRough, 0.05, 1.0));',
    '  float s1 = pow(max(dot(N, normalize(L1 + V)), 0.0), sh) * (0.35 + 0.65 * uMetal);',
    '  float s2 = pow(max(dot(N, normalize(L2 + V)), 0.0), sh) * 0.25 * uMetal;',
    '  float rim = pow(1.0 - max(dot(N, V), 0.0), 2.8);',
    '  vec3 col = uColor * (0.14 + 0.98 * d1 * vec3(1.0, 0.95, 0.88) + 0.32 * d2 * vec3(0.5, 0.72, 1.0));',
    '  col += vec3(1.0, 0.94, 0.84) * s1 + vec3(0.55, 0.78, 1.0) * s2;',
    '  col += uColor * rim * 0.35 + vec3(0.3, 0.65, 1.0) * rim * 0.22;',
    '  col += uEmis;',
    '  col = col / (1.0 + col * 0.38);',
    '  col = pow(clamp(col, 0.0, 1.0), vec3(0.4545));',
    '  float fog = clamp(1.32 - vPos.z / (uDist * 1.65), 0.32, 1.0);',
    '  col = mix(uFogCol, col, fog);',
    '  gl_FragColor = vec4(col, clamp(uAlpha, 0.0, 1.0));',
    '}',
  ].join('\n');

  /* ---------------- GLB (glTF 2.0 binary) -> lab parts (Z-up) ---------------- */
  function readAccessor(acc, bv, bin, ai) {
    const a = acc[ai], v = bv[a.bufferView];
    const n = a.count * ({ SCALAR: 1, VEC2: 2, VEC3: 3, VEC4: 4 }[a.type] || 1);
    const size = a.componentType === 5126 ? 4 : a.componentType === 5123 ? 2 : a.componentType === 5125 ? 4 : 0;
    if (!size) throw new Error('unsupported accessor type ' + a.componentType);
    const start = (v.byteOffset || 0) + (a.byteOffset || 0);
    const copy = new Uint8Array(n * size);
    copy.set(new Uint8Array(bin, start, n * size));
    if (a.componentType === 5126) return new Float32Array(copy.buffer);
    if (a.componentType === 5123) return new Uint16Array(copy.buffer);
    return new Uint32Array(copy.buffer);
  }

  function parseGLB(buffer) {
    const dv = new DataView(buffer);
    if (dv.getUint32(0, true) !== 0x46546C67) throw new Error('not a GLB file');
    const jlen = dv.getUint32(12, true);
    const json = JSON.parse(new TextDecoder('utf-8').decode(new Uint8Array(buffer, 20, jlen)));
    const bo = 20 + jlen;
    const blen = bo + 8 <= buffer.byteLength ? dv.getUint32(bo, true) : 0;
    const bin = bo + 8 <= buffer.byteLength ? buffer.slice(bo + 8, bo + 8 + blen) : new ArrayBuffer(0);
    const bv = json.bufferViews || [], acc = json.accessors || [], mats = json.materials || [];
    const parts = [], stats = [];
    (json.nodes || []).forEach(function (node) {
      if (node.mesh == null) return;
      const mesh = json.meshes[node.mesh] || {};
      (mesh.primitives || []).forEach(function (prim) {
        const mat = mats[prim.material] || {};
        const pbr = mat.pbrMetallicRoughness || {};
        const col = pbr.baseColorFactor || [0.7, 0.7, 0.7, 1];
        const em = mat.emissiveFactor || [0, 0, 0];
        const ext = mat.extensions && mat.extensions.KHR_materials_emissive_strength;
        const es = ext && ext.emissiveStrength ? ext.emissiveStrength : 1;
        const pos = readAccessor(acc, bv, bin, prim.attributes.POSITION);
        const nor = prim.attributes.NORMAL != null ? readAccessor(acc, bv, bin, prim.attributes.NORMAL) : null;
        if (!nor) throw new Error('GLB part without normals: ' + node.name);
        // glTF is Y-up: (x, y, z) -> lab Z-up (x, -z, y)
        const P3 = new Float32Array(pos.length), N3 = new Float32Array(nor.length);
        let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity, z0 = Infinity, z1 = -Infinity;
        for (let i = 0; i < pos.length; i += 3) {
          const px = pos[i], py = -pos[i + 2], pz = pos[i + 1];
          P3[i] = px; P3[i + 1] = py; P3[i + 2] = pz;
          N3[i] = nor[i]; N3[i + 1] = -nor[i + 2]; N3[i + 2] = nor[i + 1];
          if (px < x0) x0 = px; if (px > x1) x1 = px;
          if (py < y0) y0 = py; if (py > y1) y1 = py;
          if (pz < z0) z0 = pz; if (pz > z1) z1 = pz;
        }
        const idx = prim.indices != null ? readAccessor(acc, bv, bin, prim.indices) : null;
        const sc = (node.extras && node.extras.sculta) || {};
        const tris = Math.round((idx ? idx.length : pos.length / 3) / 3);
        parts.push({
          name: node.name || mat.name || 'part',
          pos: P3, nor: N3, idx: idx, count: idx ? idx.length : pos.length / 3,
          idxType: idx && idx instanceof Uint32Array ? 'uint' : 'ushort',
          color: [col[0], col[1], col[2]], alpha: col[3] == null ? 1 : col[3],
          metal: pbr.metallicFactor == null ? 0 : pbr.metallicFactor,
          rough: pbr.roughnessFactor == null ? 0.5 : pbr.roughnessFactor,
          emis: [em[0] * es, em[1] * es, em[2] * es],
          tris: tris, center: [(x0 + x1) / 2, (y0 + y1) / 2, (z0 + z1) / 2],
          watertight: !!sc.watertight, nm: sc.non_manifold_edges || 0,
        });
        stats.push({ name: node.name || 'part', tris: tris, watertight: !!sc.watertight, nm: sc.non_manifold_edges || 0 });
      });
    });
    const wt = stats.filter(function (s) { return s.watertight && !s.nm; }).length;
    return {
      parts: parts,
      stats: {
        parts: stats.map(function (s) { return s.name; }),
        tris: stats.reduce(function (a, s) { return a + s.tris; }, 0),
        closed: wt, total: stats.length,
      },
    };
  }

  /* ---------------- WebGL renderer ---------------- */
  const vsub = function (a, b) { return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]; };
  const vcross = function (a, b) { return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]; };
  const vnorm = function (a) { const l = Math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]) || 1; return [a[0] / l, a[1] / l, a[2] / l]; };

  function compile(gl, type, src) {
    const sh = gl.createShader(type);
    gl.shaderSource(sh, src); gl.compileShader(sh);
    if (!gl.getShaderParameter(sh, gl.COMPILE_STATUS)) {
      const log = gl.getShaderInfoLog(sh);
      gl.deleteShader(sh);
      throw new Error('shader: ' + log);
    }
    return sh;
  }

  function create(canvas) {
    let gl = null;
    try {
      gl = canvas.getContext('webgl', { alpha: true, antialias: true, premultipliedAlpha: false, depth: true, powerPreference: 'high-performance' }) ||
        canvas.getContext('experimental-webgl', { alpha: true, antialias: true });
    } catch (e) { gl = null; }
    if (!gl) return null;

    let prog = null;
    try {
      const vs = compile(gl, gl.VERTEX_SHADER, VS), fs = compile(gl, gl.FRAGMENT_SHADER, FS);
      prog = gl.createProgram();
      gl.attachShader(prog, vs); gl.attachShader(prog, fs); gl.linkProgram(prog);
      if (!gl.getProgramParameter(prog, gl.LINK_STATUS)) throw new Error('link: ' + gl.getProgramInfoLog(prog));
      gl.deleteShader(vs); gl.deleteShader(fs);
    } catch (e) {
      if (global.console) console.warn('FBMesh3D: ' + e.message);
      return null;
    }
    gl.useProgram(prog);
    const A = { pos: gl.getAttribLocation(prog, 'aPos'), nor: gl.getAttribLocation(prog, 'aNor') };
    const U = {};
    ['uEye', 'uRight', 'uUp', 'uFwd', 'uRes', 'uFov', 'uXy', 'uNear', 'uFar', 'uMode', 'uSpin', 'uWave',
      'uColor', 'uEmis', 'uFogCol', 'uMetal', 'uRough', 'uAlpha', 'uDist'].forEach(function (k) {
      U[k] = gl.getUniformLocation(prog, k);
    });
    const uintOK = !!gl.getExtension('OES_element_index_uint');

    let cur = null, prev = null;

    function upload(parts) {
      const out = [];
      (parts || []).forEach(function (p) {
        if (p.idxType === 'uint' && !uintOK) return;
        const bPos = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, bPos); gl.bufferData(gl.ARRAY_BUFFER, p.pos, gl.STATIC_DRAW);
        const bNor = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, bNor); gl.bufferData(gl.ARRAY_BUFFER, p.nor, gl.STATIC_DRAW);
        const bIdx = gl.createBuffer(); gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, bIdx);
        gl.bufferData(gl.ELEMENT_ARRAY_BUFFER, p.idx || p.pos, gl.STATIC_DRAW);
        out.push({
          name: p.name, bPos: bPos, bNor: bNor, bIdx: bIdx, count: p.count,
          type: p.idxType === 'uint' ? gl.UNSIGNED_INT : gl.UNSIGNED_SHORT,
          indexed: !!p.idx, color: p.color, alpha: p.alpha, metal: p.metal, rough: p.rough, emis: p.emis, center: p.center,
        });
      });
      return out;
    }
    function drop(set) {
      if (!set) return;
      set.forEach(function (p) { gl.deleteBuffer(p.bPos); gl.deleteBuffer(p.bNor); gl.deleteBuffer(p.bIdx); });
    }
    function setDepth(set) { /* no-op: depth comes from bbox center on CPU */ }

    function drawPart(p, passAlpha, yaw, pitch, zoom, o) {
      gl.uniform3f(U.uColor, p.color[0], p.color[1], p.color[2]);
      gl.uniform3f(U.uEmis, p.emis[0], p.emis[1], p.emis[2]);
      gl.uniform1f(U.uMetal, p.metal);
      gl.uniform1f(U.uRough, p.rough);
      gl.uniform1f(U.uAlpha, p.alpha * passAlpha);
      const spin = /^spiral/.test(p.name) ? 1 : 0;
      const wave = p.name === 'kwave' ? 1 : 0;
      gl.uniform2f(U.uMode, spin, wave);
      gl.bindBuffer(gl.ARRAY_BUFFER, p.bPos);
      gl.enableVertexAttribArray(A.pos);
      gl.vertexAttribPointer(A.pos, 3, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ARRAY_BUFFER, p.bNor);
      gl.enableVertexAttribArray(A.nor);
      gl.vertexAttribPointer(A.nor, 3, gl.FLOAT, false, 0, 0);
      gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, p.bIdx);
      if (p.indexed) gl.drawElements(gl.TRIANGLES, p.count, p.type, 0);
      else gl.drawArrays(gl.TRIANGLES, 0, p.count);
    }

    function passLayer(parts, fade, opaque, cam) {
      const list = parts.filter(function (p) { return opaque ? p.alpha >= 0.9 : p.alpha < 0.9; });
      if (!list.length) return;
      gl.depthMask(opaque);
      if (!opaque) {
        list.forEach(function (p) {
          const dx = p.center[0] * cam.xy - cam.eye[0], dy = p.center[1] * cam.xy - cam.eye[1], dz = p.center[2] - cam.eye[2];
          p._d = dx * dx + dy * dy + dz * dz;
        });
        list.sort(function (a, b) { return b._d - a._d; });
      }
      list.forEach(function (p) { drawPart(p, fade, cam.yaw, cam.pitch, cam.zoom, cam); });
    }

    function draw(o) {
      const w = o.w, h = o.h;
      gl.viewport(0, 0, canvas.width, canvas.height);
      gl.clearColor(0, 0, 0, 0);
      gl.depthMask(true);
      gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
      if (!cur || !cur.length) return;

      const yaw = o.yaw, pitch = o.pitch, dist = o.dist, zc = o.zc || 0;
      const eye = [dist * Math.cos(pitch) * Math.cos(yaw), dist * Math.cos(pitch) * Math.sin(yaw), zc + dist * Math.sin(pitch)];
      const f = vnorm(vsub([0, 0, zc], eye));
      const r = vnorm(vcross(f, [0, 0, 1]));
      const u = vcross(r, f);
      const fov = Math.min(w * 1.02, h * 1.62) * (o.zoom || 1);

      gl.useProgram(prog);
      gl.uniform3f(U.uEye, eye[0], eye[1], eye[2]);
      gl.uniform3f(U.uRight, r[0], r[1], r[2]);
      gl.uniform3f(U.uUp, u[0], u[1], u[2]);
      gl.uniform3f(U.uFwd, f[0], f[1], f[2]);
      gl.uniform2f(U.uRes, w, h);
      gl.uniform1f(U.uFov, fov);
      gl.uniform1f(U.uXy, o.xy || 1);
      gl.uniform1f(U.uNear, 2);
      gl.uniform1f(U.uFar, dist * 8 + 4000);
      gl.uniform1f(U.uDist, dist);
      gl.uniform1f(U.uSpin, o.spin || 0);
      const wv = o.wave;
      gl.uniform4f(U.uWave, wv ? wv.a : 0, wv ? wv.ks : 1, wv ? wv.om : 0, wv ? wv.t : 0);
      gl.uniform3f(U.uFogCol, 0.035, 0.058, 0.11);

      gl.enable(gl.DEPTH_TEST);
      gl.depthFunc(gl.LEQUAL);
      gl.disable(gl.CULL_FACE);
      gl.enable(gl.BLEND);
      gl.blendFuncSeparate(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA, gl.ONE, gl.ONE_MINUS_SRC_ALPHA);

      const fade = o.fade == null ? 1 : Math.max(0, Math.min(1, o.fade));
      const cam = { yaw: yaw, pitch: pitch, zoom: o.zoom || 1, xy: o.xy || 1, eye: eye };
      const layers = [];
      if (prev && prev.length && fade < 1) layers.push({ set: prev, a: 1 - fade });
      layers.push({ set: cur, a: fade });

      layers.forEach(function (l) { passLayer(l.set, l.a, true, cam); });
      layers.forEach(function (l) { passLayer(l.set, l.a, false, cam); });
      gl.depthMask(true);
      gl.bindBuffer(gl.ARRAY_BUFFER, null);
      gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, null);
    }

    return {
      draw: draw,
      clear: function () {
        gl.viewport(0, 0, canvas.width, canvas.height);
        gl.clearColor(0, 0, 0, 0);
        gl.depthMask(true);
        gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
      },
      set: function (parts) {
        const next = upload(parts);
        drop(prev);
        prev = cur;
        cur = next;
      },
      destroy: function () {
        drop(cur); drop(prev);
        cur = null; prev = null;
        if (prog) gl.deleteProgram(prog);
        prog = null;
      },
    };
  }

  global.FBMesh3D = { create: create, parseGLB: parseGLB };
})(typeof window !== 'undefined' ? window : globalThis);
