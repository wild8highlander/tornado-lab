/**
 * Headless engine -- the same code the browser runs, without a browser.
 *
 *   npm run engine -- --mode field --steps 200 --grid 128 --out field.json
 *   npm run engine -- --mode ns     --steps 400 --grid 16  --out ns.json
 *   npm run engine -- --mode sweep  --sweep theta        --out sweep.csv
 *
 * This is the "other modes" of the engine: batch runs, parameter sweeps and
 * protocol exports that feed the same JSON/CSV contracts as the Python lab.
 */
import { writeFileSync } from "node:fs";
import { FieldSimulation, type FieldConfig } from "./field2d";
import { TornadoSimulation3D, type SolverConfig } from "./ns3d";
import { corkscrewVerification, defaultCorkscrewParams, unifiedStateSummary } from "./corkscrew";

interface Args {
  mode: string;
  steps: number;
  grid: number;
  out: string | null;
  sweep: string | null;
  seed: number;
}

function parseArgs(argv: string[]): Args {
  const args: Args = {
    mode: "field",
    steps: 120,
    grid: 128,
    out: null,
    sweep: null,
    seed: 424242,
  };
  for (let i = 0; i < argv.length; i++) {
    const a = argv[i];
    const next = () => argv[++i] ?? "";
    if (a === "--mode") args.mode = next();
    else if (a === "--steps") args.steps = Number(next());
    else if (a === "--grid") args.grid = Number(next());
    else if (a === "--out") args.out = next();
    else if (a === "--sweep") args.sweep = next();
    else if (a === "--seed") args.seed = Number(next());
  }
  return args;
}

function runField(args: Args): void {
  const cfg: Partial<FieldConfig> = { n: args.grid, seed: args.seed };
  const sim = new FieldSimulation(cfg);
  const t0 = Date.now();
  const rows: string[] = ["t_s,energy,vorticity_max,speed_max,bkm,deficit_pa,rmw_m,div_max"];
  let last = sim.metrics();
  for (let i = 0; i < args.steps; i++) {
    last = sim.step(1);
    rows.push(
      [
        last.time.toFixed(4),
        last.energy.toFixed(6),
        last.vorticityMax.toFixed(6),
        last.speedMax.toFixed(4),
        last.bkmIntegral.toFixed(6),
        last.deficitPeak.toFixed(2),
        last.rmw.toFixed(2),
        last.divergenceMax.toExponential(4),
      ].join(","),
    );
  }
  const ms = Date.now() - t0;
  const snapshot = sim.snapshot();
  const protocol = {
    title: "Tornado Lab -- browser engine protocol (field branch)",
    notice: "Research prototype; not a validated real-tornado forecast.",
    scheme: {
      name: "pseudo-spectral incompressible Navier-Stokes (2-D horizontal reduction)",
      grid: args.grid + "x" + args.grid,
      time_integrator: "Heun RK2",
      dealiasing: "2/3",
      projection: "Leray",
      closure: "two-cylinder corkscrew (T2/W/K/H)",
      viscosity: "effective turbulent closure nu = U L / Re + Smagorinsky",
    },
    config: sim.config,
    metrics: last,
    radial: {
      r_m: Array.from(snapshot.radial.r),
      u_theta_ms: Array.from(snapshot.radial.uTheta),
      deficit_pa: Array.from(snapshot.radial.deficit),
    },
    corkscrew: snapshot.corkscrew,
    wall_clock_ms: ms,
    ms_per_step: ms / Math.max(args.steps, 1),
  };
  const text = JSON.stringify(protocol, null, 1);
  if (args.out) {
    writeFileSync(args.out, text);
    writeFileSync(args.out.replace(/\.json$/, "") + ".csv", rows.join("\n") + "\n");
    console.log("wrote " + args.out + " and the CSV twin");
  } else {
    console.log(text);
  }
  console.log(
    "field: " +
      args.steps +
      " steps in " +
      ms +
      " ms (" +
      (ms / Math.max(args.steps, 1)).toFixed(1) +
      " ms/step), E = " +
      last.energy.toFixed(4) +
      ", |div u| = " +
      last.divergenceMax.toExponential(2),
  );
}

function runNs(args: Args): void {
  const cfg: Partial<SolverConfig> = { grid: args.grid, seed: args.seed };
  const sim = new TornadoSimulation3D(cfg);
  const t0 = Date.now();
  for (let i = 0; i < args.steps; i++) sim.step(1);
  const ms = Date.now() - t0;
  const last = sim.history[sim.history.length - 1];
  const protocol = {
    title: "Tornado Lab -- browser engine protocol (3-D NS branch)",
    notice: "Research prototype; not a validated real-tornado forecast.",
    scheme: {
      name: "pseudo-spectral incompressible Navier-Stokes",
      grid: args.grid + "^3",
      time_integrator: "Heun RK2",
      dealiasing: "2/3",
      projection: "Leray",
      gyre: "Rodrigues B_theta + Leray projection",
    },
    config: sim.config,
    metrics: last,
    history: sim.history,
    wall_clock_ms: ms,
  };
  const text = JSON.stringify(protocol, null, 1);
  if (args.out) {
    writeFileSync(args.out, text);
    console.log("wrote " + args.out);
  } else {
    console.log(text);
  }
  console.log(
    "ns: " +
      args.steps +
      " steps in " +
      ms +
      " ms, E = " +
      last.energy.toFixed(6) +
      ", |div u| = " +
      last.divergenceMax.toExponential(2),
  );
}

function runSweep(args: Args): void {
  const rows = ["theta_deg,energy,enstrophy,vorticity_max,bkm,div_max"];
  const values = [0, 1, 2, 4, 6, 8, 10, 12];
  for (const theta of values) {
    const sim = new FieldSimulation({ n: args.grid, thetaDeg: theta, seed: args.seed });
    const steps = Math.max(1, Math.round(args.steps / 4));
    for (let i = 0; i < steps; i++) sim.step(1);
    const m = sim.metrics();
    rows.push(
      [
        theta,
        m.energy.toFixed(6),
        m.enstrophy.toFixed(6),
        m.vorticityMax.toFixed(6),
        m.bkmIntegral.toFixed(6),
        m.divergenceMax.toExponential(4),
      ].join(","),
    );
  }
  const text = rows.join("\n") + "\n";
  if (args.out) {
    writeFileSync(args.out, text);
    console.log("wrote " + args.out);
  } else {
    console.log(text);
  }
}

function runCertificate(): void {
  const v = corkscrewVerification(defaultCorkscrewParams());
  console.log("corkscrew identities: " + (v.allOk ? "all ok" : "FAILURES") + " (" + v.nChecks + ")");
  for (const c of v.checks) {
    console.log(
      "  [" + (c.ok ? "OK" : "FAIL") + "] " + c.letter.padEnd(4) + " " + c.identity + " err=" + c.absError.toExponential(3),
    );
  }
  const summary = unifiedStateSummary(defaultCorkscrewParams());
  console.log(JSON.stringify(summary.field, null, 1));
  if (!v.allOk) process.exit(1);
}

function main(): void {
  const args = parseArgs(process.argv.slice(2));
  switch (args.mode) {
    case "field":
      runField(args);
      break;
    case "ns":
      runNs(args);
      break;
    case "sweep":
      runSweep(args);
      break;
    case "certificate":
      runCertificate();
      break;
    default:
      console.error("unknown mode: " + args.mode + " (field | ns | sweep | certificate)");
      process.exit(2);
  }
}

main();
