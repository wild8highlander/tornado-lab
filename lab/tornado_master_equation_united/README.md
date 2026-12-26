# Tornado Master Equation Lab, v3

One code, one task, one menu. This folder is the complete single-file system
built around the tornado master equation (`master_equation.py`): the analytic
master operator, the **precise numerical solvers** re-embedded from the
research package, the **3D laboratory** driven by the embedded Sculta engine,
the **unlimited scaling console**, and the **empirical benchmark** against the
committed observed anchors. Everything is composed into **one unified physics
task** -- not separate demos.

```
python3 master_equation.py          # opens the interactive menu (TTY)
python3 master_equation.py --help   # CLI flags for automation
```

## What is new in v3

| Feature | What it does |
|---|---|
| Interactive startup menu | Running the file opens a menu (English + Russian hints): unified verification, 3D laboratory, scaling console, empirical benchmark, info screens, legacy anchor run. |
| Precise solver layer | The dimensional SI (r, z) conical solver (`evaluate_si_conical_master`) with the condensation funnel R_funnel(z), cyclostrophic residual and divergence diagnostics, plus high-precision verifiers: Gauss-Kronrod quadrature, DOP853 ODE, brentq + Newton root polishing and a modal eigensolver. |
| Unified task (one run) | `1` in the menu / `--verify-all`: the whole master equation verified in a single coupled run -- 17 corkscrew identities + 12 letter checks + 10 precise-solver checks + 11 empirical benchmark rows = **50 checks**, plus a JSON report. |
| 3D laboratory (Sculta) | The vendored Sculta engine (pure-Rust headless CAD, `vendor/`) turns the solved physics into watertight solids: full scene, corkscrew cutaway, Kelvin bending wave, pi-antenna tiers, SI condensation funnel. Exports `.glb/.stl/.obj + .png + .svg` and always writes the `.sculta` script. |
| Scaling console | Any knob up to infinity: SI grid nodes, corkscrew z-resolution, helix quadrature points, scene segments, tube samples, debris rings, render size, Reynolds number. No caps -- only cost estimates and hardware warnings (`3` in the menu / `--scale name=value`). |
| Empirical benchmark | Model vs observed anchors (Newcastle-Moore 2013-05-20 couplet, OUN 72357 sounding, radar radial fit, vortex-core rates): 11 rows, all closed against the committed protocols. |

## File tree

```
master_equation.py        the single-file system (~2600 lines):
                          sections 0-13  master equation, letters T2/W/K/H,
                                         corkscrew closure, protocols (v2, unchanged
                                         and byte-identical)
                          sections 14-15 precise solvers: SI (r,z) branch, quad /
                                         DOP853 / brentq / Newton / eigensolver
                          sections 16-17 scaling registry, ScalingProfile
                          sections 18-19 Sculta engine driver + scene generators,
                                         empirical benchmark
                          sections 20-22 unified task, interactive menu, CLI
data/                     committed anchor protocols (immutable experimental records;
                          the CLI rewrites them byte-identically)
docs/master_equation.md   methodology of the master equation (v2 document)
tests/                    33 original tests + 31 v3 tests = 64, all passing
vendor/                   embedded 3D engine: sculta.py wrapper, prebuilt static
                          kits (linux x86_64 sandbox, windows x86_64), GPL-3.0 license
examples/                 rendered sample scenes produced by the 3D laboratory
run.sh / run.bat          double-click launchers (open the menu)
requirements.txt          numpy, scipy (scipy only for the precise verifiers)
```

## The unified task (menu item 1 / `--verify-all`)

One coupled run composes five branches of the same physics:

1. **Corkscrew identities** (letters T2, W, K, H) -- closed forms: chi(z) =
   2Hz/(4z^2+H^2), <chi> = ln(5)/4, cot(beta) = 2z/H, Frenet-Serret curvature /
   torsion, helix length, Burgers-Rott peak, core diffusion, precession,
   phi-ladder invariants, Kelvin LIA spectrum, pi-antenna certificate.
2. **Master-operator letters vs committed anchors** -- every algebraic formula
   of the operator checked against `data/*.json`.
3. **Precise solvers** -- the same identities re-derived by independent
   numerical methods (quad, DOP853, brentq/Newton, eigvalsh) and the SI (r, z)
   field solver with a 2nd-order grid-convergence study (residual must drop
   ~4x when the grid is refined -- this is where the scaling console pays off
   on strong hardware).
4. **SI field diagnostics** -- condensation funnel R_funnel(z), cyclostrophic
   residual, divergence RMS, peak winds.
5. **Empirical benchmark** -- model vs observed anchors, 11 rows.

Result: `UNIFIED TASK RESULT: ALL OK (17 + 12 + 10 + 11 checks)` and a JSON
report in `out/unified_task_report.json`.

## The 3D laboratory (menu item 2 / `--lab3d`)

Every scene is generated **from the solver output**, so the 3D lab is a view of
the unified task:

| Scene | Physics it renders |
|---|---|
| `full` | ground, cloud base, T2 envelope funnel `R_env(z)`, SI condensation funnel `R_funnel(z)`, corkscrew helix axis `A2(z,t)`, debris rings on the envelope |
| `corkscrew` | cutaway (quarter-wedge cut) of the envelope revealing the helical lateral axis and the trunk |
| `kelvin` | bending Kelvin wave `eta(z,t) = A_s d0(z) sin(k_s z - omega_w t)` versus the straight axis |
| `needles` | 30 antenna tiers as rings plus the four helical needle windings (certified gamma) |
| `si_field` | SI solver view: core cylinder `r_c(z)` and the visible condensation funnel |

The engine is located automatically:

1. `SCULTA_BIN` environment variable;
2. `vendor/bin/sculta` (or `sculta.exe`);
3. binaries extracted on demand from the vendored kits in `vendor/`
   (`sculta-sandbox-linux-x86_64.zip`, `sculta-windows-x86_64.zip`);
4. `sculta` on `PATH` (e.g. installed via `npx -y sculta-3d`).

If no binary is found the lab falls back to **scripts-only mode**: the same
`.sculta` scripts are written, ready for any Sculta runner. macOS users can
drop `sculta-macos-*.zip` from the Sculta releases into `vendor/`.

```bash
python3 master_equation.py --lab3d full --scene-time 12.0 --formats glb,png,svg
python3 master_equation.py --engine-status
```

The vendored Sculta engine is GPL-3.0 (see `vendor/LICENSE.sculta-GPL3`);
calling it as a separate program from this file keeps the lab's own usage
unchanged.

## Scaling console (menu item 3 / `--scale`)

Ten knobs, no upper bounds -- raise anything to whatever the hardware
tolerates; the cost model only prints estimates and warnings:

```
si_grid_nr / si_grid_nz   SI solver grid nodes (cost ~ nr*nz fields)
si_radius_m               SI domain radius
z_stations                corkscrew z-resolution (default 100001 points)
helix_quad_n              helix quadrature points (default 2,000,001)
scene_segs                3D scene angular segments (Sculta segs)
tube_points               3D helix tube samples
debris_rings              3D debris ring count
render_size               3D render size (px)
reynolds                  Reynolds number Re (nu = 1/Re)
```

```bash
python3 master_equation.py --scale si_grid_nr=640 --scale si_grid_nz=512 --verify-all
python3 master_equation.py --scale scene_segs=512 --scale tube_points=4000 --lab3d full
```

The SI convergence checks in the unified task are grid-aware: on a refined
grid the residuals shrink at 2nd order, so strong hardware buys measurable
precision, not just longer runs.

## Tests

```bash
python3 -m pip install -r requirements.txt pytest
PYTHONPATH=. python3 -m pytest tests -q      # 64 passed
```

The 33 original v2 tests pass unchanged (the analytic API is intact); the 31
new v3 tests cover the precise solvers, the SI solver convergence, the scaling
profile, the scene generators and the engine locator (with and without the
binary present).

## Legacy CLI (unchanged contract)

```bash
python3 master_equation.py --no-menu            # build + verify + write anchors
python3 master_equation.py --no-write           # verify and print only
python3 master_equation.py --benchmark          # empirical benchmark only
```

Running without a TTY (CI, pipes) reproduces the v2 behaviour exactly, and the
committed protocols in `data/` are rewritten byte-identically.
