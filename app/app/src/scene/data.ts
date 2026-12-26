/** Playback of solver output (see scripts/export.py). */
type Frame = { rc: number[]; v: number[]; dp: number[]; rows: string[]; s: number[] };
type SkyFrame = { t: number; g: number[] };
export type Run = "network" | "natural";
export const runs: Partial<Record<Run, { z: number[]; step: number; f: Frame[] }>> = {};
export let sky: { z: number[]; b: SkyFrame[]; base: SkyFrame[] } | null = null;
const load = (n: string) => fetch(`./${n}.json`).then((r) => r.json());
for (const n of ["network", "natural"] as const) load(n).then((j) => (runs[n] = j)).catch(console.error);
load("sky").then((j) => (sky = j)).catch(console.error);
export const DURATION = 48;
export const clock = { t: 0, playing: true };
export function sample(time: number, run: Run = "network") {
  const d = runs[run];
  if (!d) return null;
  const t = Math.min(Math.max(time, 0), (d.f.length - 1) * d.step);
  const i = Math.max(0, Math.min(Math.floor(t / d.step), d.f.length - 2)), k = t / d.step - i;
  const a = d.f[i], b = d.f[i + 1];
  const mix = (key: "rc" | "v" | "dp") => a[key].map((x, j) => x + (b[key][j] - x) * k);
  return { t, z: d.z, rc: mix("rc"), v: mix("v"), dp: mix("dp"), rows: a.rows, s: a.s };
}
export const ui = { view: 0, rate: 1, z: 76, wall: true, flow: true, rain: true, snap: false, eng: false, color: "v" as "v" | "dp", cut: 0.3, range: [0, 0], art: true, gltf: false };
export function at(zs: number[], q: number[], z: number) {
  const i = zs.findIndex((v) => v > z);
  if (i <= 0) return q[i < 0 ? q.length - 1 : 0];
  return q[i - 1] + ((q[i] - q[i - 1]) * (z - zs[i - 1])) / (zs[i] - zs[i - 1]);
}
