/**
 * Node selftest: the committed 2.10 protocol must be internally consistent
 * (m-table entries trace back to the eigenvalue list; the confrontation
 * covers the 2.8 families; the refinement carries its own spectrum).
 * Run from app/: npm run selftest
 */
import { readFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import { dirname, join } from "node:path";
import assert from "node:assert/strict";
import { eigen, mTableConsistent, maxResidual, declaredFamilies } from "./lattice_eigen.ts";

const here = dirname(fileURLToPath(import.meta.url));
// the protocol file must be exactly the committed one
const protocolPath = join(here, "..", "..", "..", "..", "tasks", "lab_stages", "data", "lattice_eigen.json");
const committed = JSON.parse(readFileSync(protocolPath, "utf8"));

assert.equal(eigen.block, "lattice_eigen");
assert.equal(eigen.status, "computed");
assert.deepEqual(eigen.grid, committed.grid);

// 1. spectra are self-consistent
for (const part of [eigen.tornado_spectrum, eigen.control_resting]) {
  assert.ok(mTableConsistent(part), "m-table entries must trace to eigenvalues");
  assert.ok(part.eigenvalues.length >= 4, "leading eigenpairs present");
}
assert.ok(maxResidual(eigen.tornado_spectrum) < 1e-7, "ARPACK residuals are machine-level");

// 2. the abscissa matches the committed 2.6a protocol at the same design
const tornadoState = JSON.parse(
  readFileSync(join(here, "..", "..", "..", "..", "lab", "data", "tornado_state.json"), "utf8"));
assert.ok(
  Math.abs(eigen.tornado_spectrum.growth_rate_max_s1
    - tornadoState.linear_spectrum.growth_rate_max_s1) < 1e-6,
  "2.10 abscissa must reproduce the 2.6a spectral abscissa",
);

// 3. the confrontation covers the declared 2.8 families and the verdicts are
//    consistent with the numbers
const fams = declaredFamilies();
assert.equal(fams.length, 3);
const control = JSON.parse(
  readFileSync(join(here, "..", "..", "..", "..", "lab", "data", "vortex_core.json"), "utf8"));
for (const f of fams) {
  assert.equal(f.closure, control.scenarios.control.growth_rates[String(f.m)]);
  if (f.lattice !== null && f.closure !== null) {
    const expect = f.lattice > 0 && f.closure > 0 ? "both-growing"
      : f.lattice < 0 && f.closure < 0 ? "both-decaying" : "mismatch";
    assert.equal(f.verdict, expect, `family m=${f.m} verdict`);
  } else {
    assert.equal(f.verdict, "undecided");
  }
}

// 4. the refinement carries its own spectrum and control
assert.ok(eigen.refinement, "grid-12 refinement present");
assert.notEqual(eigen.refinement!.tornado_spectrum.growth_rate_max_s1, 0);
assert.ok(mTableConsistent(eigen.refinement!.tornado_spectrum));

// 5. scope and limitations travel with the protocol
assert.ok(eigen.limitations.length >= 4);
assert.ok(eigen.scope.includes("linearized-Euler"));

console.log("lattice_eigen.selftest: OK —", {
  grid: eigen.grid,
  abscissa: eigen.tornado_spectrum.growth_rate_max_s1,
  control: eigen.control_resting.growth_rate_max_s1,
  agreements: eigen.closure_confrontation.sign_agreements,
  decided: eigen.closure_confrontation.decided,
});
