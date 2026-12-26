/** Visual-only steering and scale shared by console, arrows and scene. */
export const MULT = { size: 1, width: 1, height: 1, spin: 1, speed: 1, dust: 1 };
export type Mult = keyof typeof MULT;
export const LIMITS: Record<Mult, [number, number]> = { size: [0.2, 8], width: [0.3, 5], height: [0.3, 4], spin: [0, 6], speed: [0.1, 10], dust: [0, 3] };
export const drive = { m: { ...MULT }, x: 0, z: 0, vx: 0, vz: 0, goal: null as { x: number; z: number } | null, keys: new Set<string>() };
export function setMult(k: Mult, v: number) { return (drive.m[k] = Math.min(LIMITS[k][1], Math.max(LIMITS[k][0], v))); }
export function stop() { drive.goal = null; drive.vx = drive.vz = 0; drive.keys.clear(); }
export function home() { stop(); drive.x = drive.z = 0; drive.m = { ...MULT }; }
