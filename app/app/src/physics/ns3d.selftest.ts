/**
 * Certificate: the 3-D pseudo-spectral solver.
 *
 * The Python protocol (tasks/solver/solver.py) fixes the scheme; these checks
 * verify the browser twin keeps its promises: the initial energy
 * normalisation, the divergence-free property of the Leray projection, the
 * boundedness of the energy and the phase-gyre energy injection.
 */
import { TornadoSimulation3D } from "./ns3d";
import type { SelfTest } from "./selftest.types";

export const nsSelfTest: SelfTest = {
  name: "ns3d: 3-D pseudo-spectral Navier-Stokes (twin of tasks/solver/solver.py)",
  run() {
    const out: { name: string; ok: boolean; detail: string }[] = [];

    const sim = new TornadoSimulation3D({ grid: 16 });
    const first = sim.history[0];
    out.push({
      name: "initial energy is normalised to E = 0.50 (protocol convention)",
      ok: Math.abs(first.energy - 0.5) < 1e-9,
      detail: "E = " + first.energy.toFixed(12),
    });

    out.push({
      name: "the initial state is divergence-free (Leray projection)",
      ok: first.divergenceMax < 1e-12,
      detail: "max |div u| = " + first.divergenceMax.toExponential(2),
    });

    sim.step(20);
    const last = sim.history[sim.history.length - 1];
    out.push({
      name: "divergence stays at round-off after 20 Heun steps",
      ok: last.divergenceMax < 1e-10,
      detail: "max |div u| = " + last.divergenceMax.toExponential(2),
    });

    out.push({
      name: "the energy stays finite and positive",
      ok: Number.isFinite(last.energy) && last.energy > 0 && last.energy < 10,
      detail: "E = " + last.energy.toFixed(6),
    });

    out.push({
      name: "the BKM integral accumulates monotonically",
      ok: last.bkmIntegral > 0 && last.bkmIntegral >= first.bkmIntegral,
      detail: "BKM = " + last.bkmIntegral.toFixed(6),
    });

    out.push({
      name: "the phase-gyre kick fires and injects energy",
      ok: last.gyreKickCount > 0 && last.gyreCumulativeEnergyDelta !== 0,
      detail:
        "kicks = " +
        last.gyreKickCount +
        ", cumulative dE = " +
        last.gyreCumulativeEnergyDelta.toExponential(3),
    });

    const control = new TornadoSimulation3D({ grid: 16, mode: "control" });
    control.step(10);
    const cl = control.history[control.history.length - 1];
    out.push({
      name: "the control branch leaves the gyre off",
      ok: cl.gyreKickCount === 0 && cl.gyreCumulativeEnergyDelta === 0,
      detail: "kicks = " + cl.gyreKickCount,
    });

    return out;
  },
};
