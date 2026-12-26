/**
 * Certificate runner: the browser engine against the committed Python records.
 *
 *   npm run selftest
 *
 * Every check is a machine-precision identity or an agreement with a protocol
 * committed under `lab/data/`. The runner is intentionally dependency-free
 * (no test framework) so it runs identically under Node and in CI.
 */
import { corkscrewSelfTest } from "./corkscrew.selftest";
import { fftSelfTest } from "./fft.selftest";
import { fieldSelfTest } from "./field2d.selftest";
import { chaseSelfTest } from "../game/rules.selftest";
import { nsSelfTest } from "./ns3d.selftest";
import type { SelfTest } from "./selftest.types";

const TESTS: SelfTest[] = [fftSelfTest, corkscrewSelfTest, nsSelfTest, fieldSelfTest, chaseSelfTest];

const GREEN = "\u001b[32m";
const RED = "\u001b[31m";
const DIM = "\u001b[2m";
const OFF = "\u001b[0m";

let failed = 0;
let total = 0;
const started = Date.now();

console.log("\n  Tornado Lab -- engine certificate");
console.log(`  ${DIM}cross-language twin of the Python lab (lab/master_equation.py, tasks/solver/solver.py)${OFF}\n`);

for (const test of TESTS) {
  console.log(`  ${test.name}`);
  for (const check of test.run()) {
    total++;
    if (!check.ok) failed++;
    const mark = check.ok ? `${GREEN}ok  ${OFF}` : `${RED}FAIL${OFF}`;
    console.log(`    [${mark}] ${check.name}`);
    if (!check.ok) console.log(`           ${RED}${check.detail}${OFF}`);
    else if (check.detail) console.log(`           ${DIM}${check.detail}${OFF}`);
  }
  console.log("");
}

const ms = Date.now() - started;
if (failed === 0) {
  console.log(`  ${GREEN}all ${total} checks passed${OFF} in ${ms} ms\n`);
  process.exit(0);
} else {
  console.log(`  ${RED}${failed} of ${total} checks failed${OFF} in ${ms} ms\n`);
  process.exit(1);
}
