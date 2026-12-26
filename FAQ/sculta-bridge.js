/*
 * Tornado Lab · flipbook — bridge to the Sculta WASM engine (sculta/sculta.wasm).
 *
 * Loads the vendored sculta-3d edge module on demand, evaluates a Sculta-Pipe
 * script in a fresh session, exports the scene as GLB and parses it into
 * lab parts (FBMesh3D.parseGLB). Results are cached by parameter key.
 *
 * Needs http(s): browsers block fetch() of local files under file://, so the
 * page falls back to the vector-only drawing there (the three-layer canvas
 * still works).
 */
(function (global) {
  'use strict';

  let engine = null, enginePromise = null, state = 'idle', lastError = null;
  const listeners = [];
  const cache = new Map();
  const CACHE_MAX = 24;

  function setState(s, e) {
    state = s;
    lastError = e || null;
    listeners.slice().forEach(function (fn) { try { fn(s, e); } catch (err) { /* ignore */ } });
  }

  function load() {
    if (engine) return Promise.resolve(engine);
    if (enginePromise) return enginePromise;
    setState('loading');
    enginePromise = (async function () {
      const base = document.baseURI;
      const edgeUrl = new URL('sculta/sculta-edge.mjs', base).href;
      let mod;
      try {
        mod = await import(edgeUrl);
      } catch (impErr) {
        // Some static servers send .mjs as octet-stream: load the same file as a blob module.
        const er = await fetch(edgeUrl);
        if (!er.ok) throw impErr;
        const blob = new Blob([await er.text()], { type: 'text/javascript' });
        const blobUrl = URL.createObjectURL(blob);
        try { mod = await import(blobUrl); } finally { URL.revokeObjectURL(blobUrl); }
      }
      let bytes;
      if (location.protocol === 'file:') throw new Error('file:// — fetch недоступен');
      const res = await fetch(new URL('sculta/sculta.wasm', base).href);
      if (!res.ok) throw new Error('sculta.wasm: HTTP ' + res.status);
      bytes = new Uint8Array(await res.arrayBuffer());
      const eng = await mod.loadSculta(bytes);
      engine = eng;
      setState('ready');
      return eng;
    })().catch(function (err) {
      enginePromise = null;
      setState('failed', err);
      throw err;
    });
    return enginePromise;
  }

  function build(script, key, retry) {
    if (cache.has(key)) {
      const hit = cache.get(key);
      cache.delete(key); cache.set(key, hit);
      return Promise.resolve(hit);
    }
    return load().then(function (eng) {
      const t0 = (global.performance && performance.now) ? performance.now() : Date.now();
      let sess = null;
      try {
        sess = eng.createSession();
        sess.eval(script, { strict: true });
        const glb = sess.exportSceneBytes('glb');
        const ab = glb.buffer.slice(glb.byteOffset, glb.byteOffset + glb.byteLength);
        const parsed = global.FBMesh3D.parseGLB(ab);
        parsed.stats.ms = Math.round(((global.performance && performance.now) ? performance.now() : Date.now()) - t0);
        parsed.stats.bytes = ab.byteLength;
        cache.set(key, parsed);
        if (cache.size > CACHE_MAX) cache.delete(cache.keys().next().value);
        return parsed;
      } catch (err) {
        // A trapped WASM instance poisons the engine cache: drop it and retry once.
        if (!retry && err && err.name === 'RuntimeError') {
          engine = null; enginePromise = null; state = 'idle';
          return build(script, key, true);
        }
        throw err;
      } finally {
        if (sess) { try { sess.free(); } catch (e) { /* ignore */ } }
      }
    });
  }

  global.FBBridge = {
    load: load,
    build: build,
    state: function () { return state; },
    error: function () { return lastError; },
    onState: function (fn) { listeners.push(fn); },
    clear: function () { cache.clear(); },
  };
})(typeof window !== 'undefined' ? window : globalThis);
