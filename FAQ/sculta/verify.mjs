/*
 * sculta/verify.mjs — checks the lab's Sculta-Pipe scripts with the real engine.
 *
 * It rebuilds every module body (studio-solids.js) at the extreme slider
 * values with sculta-3d and fails if a build errors or a part is not
 * watertight (has holes / non-manifold edges).
 *
 * The page itself does not need Node: it loads sculta/sculta.wasm directly.
 * Use this script only to re-check or to debug the scripts:
 *
 *   npm i sculta-3d          # once, anywhere (zero dependencies)
 *   node sculta/verify.mjs
 *
 * Node resolves sculta-3d from ../node_modules or NODE_PATH. If it is
 * installed elsewhere, pass the module path:
 *   SCULTA_PKG=/path/to/sculta-3d/lib/index.mjs node sculta/verify.mjs
 */
import { createRequire } from 'node:module';
import { fileURLToPath } from 'node:url';
import path from 'node:path';

const here = path.dirname(fileURLToPath(import.meta.url));
const require = createRequire(path.join(here, '..', 'studio-solids.js'));
const Solids = require('./studio-solids.js');
const { exportMesh } = await import(process.env.SCULTA_PKG || 'sculta-3d');

const BASE = {
  alphaDeg: 10, phase: 0, gamma1: 33000, kappaW: 0.08, r1: 40, nu: 1,
  t: 0, sigma: '1', rc: 40, mode: '2', zfrac: 0.42,
};
const VARIANTS = [
  {},
  { alphaDeg: 4 }, { alphaDeg: 20 },
  { t: 60 }, { nu: 3 }, { nu: 0.2 },
  { phase: 360 }, { phase: 720 },
  { r1: 80 }, { r1: 20 },
  { mode: '4' }, { mode: '1' },
  { sigma: '-1' },
  { rc: 20 }, { rc: 60 },
  { kappaW: 0.2 },
  { zfrac: 0.95 },
];

function parseStats(buf) {
  const dv = new DataView(buf.buffer ? buf.buffer : buf, buf.byteOffset || 0, buf.byteLength);
  const jlen = dv.getUint32(12, true);
  const json = JSON.parse(new TextDecoder().decode(new Uint8Array(dv.buffer, dv.byteOffset + 20, jlen)));
  const parts = (json.nodes || []).filter((n) => n.mesh != null).map((n) => {
    const s = (n.extras && n.extras.sculta) || {};
    return { name: n.name, tris: s.tris || 0, wt: !!s.watertight, nm: s.non_manifold_edges || 0 };
  });
  return parts;
}

let bad = 0, totalBuilds = 0, totalTris = 0;
const t0 = performance.now();
for (const id of Solids.ids) {
  const seen = new Set();
  let builds = 0, maxMs = 0, maxTris = 0, parts = [], fail = 0;
  for (const v of VARIANTS) {
    const prm = Object.assign({}, BASE, v);
    const script = Solids.script(id, prm);
    if (seen.has(script)) continue;
    seen.add(script);
    builds++; totalBuilds++;
    const t = performance.now();
    try {
      const glb = await exportMesh(script, 'glb', { strict: true, scene: true });
      const ms = Math.round(performance.now() - t);
      const st = parseStats(glb);
      const tris = st.reduce((a, s) => a + s.tris, 0);
      const broken = st.filter((s) => !s.wt || s.nm);
      if (broken.length) { fail++; bad++; console.log(`  FAIL ${id}: не замкнуто: ${broken.map((s) => s.name).join(', ')}`); }
      if (!st.length) { fail++; bad++; console.log(`  FAIL ${id}: нет тел`); }
      maxMs = Math.max(maxMs, ms); maxTris = Math.max(maxTris, tris); totalTris += tris;
      parts = st.map((s) => s.name);
    } catch (err) {
      fail++; bad++;
      console.log(`  FAIL ${id}: ${String(err.message || err).split('\n')[0].slice(0, 200)}`);
    }
  }
  console.log(`${fail ? 'FAIL' : 'ok  '} ${id.padEnd(10)} сборок ${String(builds).padStart(2)} · тел ${parts.length} · до ${String(maxTris).padStart(5)} тр · до ${String(maxMs).padStart(3)} мс · [${parts.join(', ')}]`);
}
console.log(`\nитого: ${Solids.ids.length} модулей, ${totalBuilds} сборок, ${Math.round(performance.now() - t0)} мс, ошибок: ${bad}`);
process.exit(bad ? 1 : 0);
