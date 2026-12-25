/**
 * Visual mapping used by the three.js scene.
 *
 * Horizontal scale: the certified overlay scale — R_VIS world units per
 * coreRadiusM() metres (certifiedOverlay.ts / needles.ts) — so exact fields
 * (r_c(z), dust ring, needle tracks) keep their relative sizes.
 * Vertical scale: the 1200 m trunk is compressed to VISUAL_HEIGHT_WORLD so the
 * storm fits the camera; this compression is a display choice, not physics.
 */
import { R_VIS } from "./certifiedOverlay";
import { coreRadiusM } from "../physics/needles";

export const VISUAL_METERS_TO_WORLD = R_VIS / coreRadiusM();
export const VISUAL_HEIGHT_WORLD = 8.64;

export function heightWorldPerMeter(zTopM: number): number {
  return VISUAL_HEIGHT_WORLD / Math.max(zTopM, 1);
}
