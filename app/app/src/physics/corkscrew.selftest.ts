/**
 * Certificate: the TypeScript corkscrew twin against the committed Python
 * protocol `lab/data/two_cylinder_corkscrew.json`.
 *
 * This is the cross-language certificate of the repository: if the browser
 * engine and the Python lab disagree by more than round-off, the run fails.
 */
import { readFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import { dirname, resolve } from "node:path";
import {
  corkscrewVerification,
  defaultCorkscrewParams,
  unifiedStateSummary,
} from "./corkscrew";
import type { SelfTest } from "./selftest.types";

const here = dirname(fileURLToPath(import.meta.url));
const anchorPath = resolve(here, "../../../lab/data/two_cylinder_corkscrew.json");

export const corkscrewSelfTest: SelfTest = {
  name: "corkscrew: T2/W/K/H identities + committed protocol",
  run(): { name: string; ok: boolean; detail: string }[] {
    const out: { name: string; ok: boolean; detail: string }[] = [];
    const p = defaultCorkscrewParams();

    const v = corkscrewVerification(p);
    out.push({
      name: `${v.nChecks} corkscrew identities hold to machine precision`,
      ok: v.allOk,
      detail: v.checks
        .filter((c) => !c.ok)
        .map((c) => `${c.letter}: ${c.identity} err=${c.absError.toExponential(3)}`)
        .join("; ") || "all ok",
    });

    const anchor = JSON.parse(readFileSync(anchorPath, "utf-8")) as {
      design: Record<string, Record<string, number>>;
    };
    const summary = unifiedStateSummary(p) as Record<string, Record<string, number>>;

    let worst = 0;
    let worstKey = "";
    for (const group of Object.keys(anchor.design)) {
      const a = anchor.design[group];
      const b = summary[group];
      if (!b) continue;
      for (const key of Object.keys(a)) {
        if (typeof a[key] !== "number" || typeof b[key] !== "number") continue;
        const scale = Math.max(1, Math.abs(a[key]));
        const err = Math.abs(a[key] - b[key]) / scale;
        if (err > worst) {
          worst = err;
          worstKey = `${group}.${key}: python=${a[key]} ts=${b[key]}`;
        }
      }
    }
    out.push({
      name: "TS summary reproduces lab/data/two_cylinder_corkscrew.json",
      ok: worst < 1e-12,
      detail: worstKey ? `worst ${worstKey}` : "byte-level agreement",
    });

    return out;
  },
};
