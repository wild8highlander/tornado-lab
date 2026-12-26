# Tornado Master Equation Lab

One code, one task, one menu. This folder is the complete single-file system
built around the tornado master equation (`master_equation.py`): the analytic
master operator, the **precise numerical solvers** re-embedded from the
research package, the **3D laboratory** driven by the embedded Sculta engine,
the **unlimited scaling console**, and the **empirical benchmark** against the
committed observed anchors. Everything is composed into **one unified physics
task** -- not separate demos. On top of the core lives the interactive shell
**Tor - 🧪 LAB 🧫** (`tor_lab/` + `tor_lab_cli.py`) with the decorated console
experience and the self-contained HTML report.

```
python3 master_equation.py          # opens the interactive menu (TTY)
python3 master_equation.py --help   # CLI flags for automation
python3 tor_lab_cli.py              # the Tor LAB shell menu (Storm theme)
python3 tor_lab_cli.py --run-all    # ONE command -> full results folder
```

## Overview

| Part | What it does |
|---|---|
| Interactive startup menu | Running the file opens a menu (Russian + English): unified verification, 3D laboratory, scaling console, empirical benchmark, info screens, legacy anchor run. The Tor LAB shell adds sub-menus, a language page (RU / EN / both) and themes. |
| Bilingual documentation | Every docstring of the shell carries the English text and its Russian mirror (the `~RU~` marker); a runtime switcher (`--lang ru|en|both`, the menu Language page, `TOR_LANG`) rewrites `help()` and the UI in place. |
| Precise solver layer | The dimensional SI (r, z) conical solver (`evaluate_si_conical_master`) with the condensation funnel R_funnel(z), cyclostrophic residual and divergence diagnostics, plus high-precision verifiers: Gauss-Kronrod quadrature, DOP853 ODE, brentq + Newton root polishing and a modal eigensolver. |
| Unified task (one run) | `1` in the menu / `--verify-all`: the whole master equation verified in a single coupled run -- 17 corkscrew identities + 12 letter checks + 10 precise-solver checks + 11 empirical benchmark rows = **50 checks**, plus a JSON report. |
| 3D laboratory (Sculta) | The vendored Sculta engine (pure-Rust headless CAD, `vendor/`) turns the solved physics into watertight solids: full scene, corkscrew cutaway, Kelvin bending wave, pi-antenna tiers, SI condensation funnel, Storm Cinematic. Exports `.glb/.stl/.obj + .png + .svg` and always writes the `.sculta` script. |
| Scaling console | Any knob up to infinity: SI grid nodes, corkscrew z-resolution, helix quadrature points, scene segments, tube samples, debris rings, render size, Reynolds number. No caps -- only cost estimates and hardware warnings (`3` in the menu / `--scale name=value`). |
| Empirical benchmark | Model vs observed anchors (Newcastle-Moore 2013-05-20 couplet, OUN 72357 sounding, radar radial fit, vortex-core rates): 11 rows, all closed against the committed protocols. |

## File tree

```
master_equation.py        the single-file system (~2600 lines):
                          sections 0-13  master equation, letters T2/W/K/H,
                                         corkscrew closure, protocols (unchanged
                                         and byte-identical)
                          sections 14-15 precise solvers: SI (r,z) branch, quad /
                                         DOP853 / brentq / Newton / eigensolver
                          sections 16-17 scaling registry, ScalingProfile
                          sections 18-19 Sculta engine driver + scene generators,
                                         empirical benchmark
                          sections 20-22 unified task, interactive menu, CLI
tor_lab/                  the Tor LAB shell: theme, i18n engine, menu, runner,
                          telemetry, configs, scenes, engines_ext (4 standalone
                          physics engines), report builder
tor_lab_cli.py            the shell CLI (--run-all, --sweep, --engines, --docs, --lang, ...)
julia_torlab/             the full Julia clone of the lab (zero external deps):
                          physics core port, 1 Hz timeline, 4 engines with an own
                          radix-2 FFT, configs, verification, bilingual report,
                          CLI; see julia_torlab/README.md
data/                     committed anchor protocols (immutable experimental records;
                          the CLI rewrites them byte-identically)
docs/master_equation.md   methodology of the master equation
tests/                    158 tests (core + shell + engines + regressions),
                          all passing; 3 documented xfail markers pin the
                          frozen-core physics fixes awaiting approval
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
| `storm_cinematic` | the storm decoration layer: lightning, wall cloud, rain curtain, dust vortices |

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
helix_quad_n              helix quadrature points (default 2,000,000)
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
PYTHONPATH=. python3 -m pytest tests -q      # 155 passed + 3 xfail (frozen core)
```

The analytic API is intact, so the core tests pass unchanged; the shell tests
cover the theme, the i18n engine, the telemetry, the configs, the scenes, the
report and the full-run pipeline.

---

## Tor - 🧪 LAB 🧫 -- the interactive shell, full runs and the HTML report

The physics core `master_equation.py` is untouched and keeps every legacy
contract (byte-identical anchors, original menu, original CLI). The shell
`tor_lab/` + `tor_lab_cli.py` wraps it into a decorated console experience:

```
python3 tor_lab_cli.py                 # interactive menu (Storm theme, sub-menus)
python3 tor_lab_cli.py --run-all       # ONE command -> full results folder
python3 tor_lab_cli.py --run-all --config cinematic
python3 tor_lab_cli.py --run-all --seed 42 --sweep reynolds=700,1000,1400
python3 tor_lab_cli.py --timeline      # per-second physics table
python3 tor_lab_cli.py --engine-status # Sculta engine status
python3 tor_lab_cli.py --docs          # bilingual docs: module index
python3 tor_lab_cli.py --docs tor_lab.theme.print_banner
python3 tor_lab_cli.py --lang en       # ru | en | both
```

`run.sh` / `run.bat` open the interactive menu (double-click works).

### What the interactive menu gives you

* precise block-letter banner **TOR LAB** with the Storm gradient, a gradient
  rule and a language-aware tagline (animated reveal on TTY, plain art
  without colors);
* framed main page with **interactive buttons**: arrow keys move, Enter
  opens, number keys jump, Esc goes back (works on Windows via msvcrt,
  POSIX via termios; plain line input as fallback);
* **sub-menus**: unified task (full run / verification only / config picker /
  latest summary), 3D lab (engine status / one scene / all scenes / evolution
  time t), configs, scaling console (reset / edit / warnings), reports (full
  run / open folder / summary / run browser), theme (Storm / Midnight /
  Paper / Mono), **language (RU / EN / both)**, physics info (equations,
  20-letter operator table, control vector k, anchors), legacy run
  (including the core lab menu), sensitivity sweep;
* the theme AND the language choice persist in `.tor_lab_settings.json`.

### Bilingual code and the language switcher

Every docstring of `tor_lab/` is written in one string in two languages:
English first, then a line with the `~RU~` marker, then the Russian mirror.
The switcher rewrites `__doc__` attributes at runtime, so `help()`, the
`--docs` viewer and every console line honor one language:

* `python tor_lab_cli.py --lang ru` (or `en`, or `both`) -- for one session;
* `TOR_LANG=ru|en|both` environment variable -- the default for every start;
* the menu page **Язык / Language** -- persists in `.tor_lab_settings.json`;
* `import tor_lab; tor_lab.set_language("en")` -- programmatically;
* `python tor_lab_cli.py --docs tor_lab.theme` -- the docs viewer for a
  module or any dotted object path (empty target shows the module index).

### Standard configs (configs/)

| config | что делает |
|---|---|
| `fast_preview` | минимальные сетки и рендер 640px -- полный конвейер за секунды |
| `default` | значения мастер-уравнения: сетка SI 80x64, шкала 120 с, рендер 1024px |
| `precise` | SI 160x128 и 200001 z-станций -- глубже сходимость 2-го порядка |
| `cinematic` | 160 сегментов сцены, 720 точек спирали, рендер 1600px, шкала 180 с |
| `extreme` | SI 320x256, 500001 z-станций, 256 сегментов, рендер 2048px (модель стоимости только предупреждает -- потолков нет) |

Any config can be overridden: `--scale name=value` (repeatable), or edited in
the menu (scaling console). Unknown knobs/scenes/formats fail fast with a
clear message.

### The one-command full run (`--run-all` / menu item 1)

Produces one folder `results/run_<stamp>/`:

```
index.html                      полный интерактивный HTML-отчёт (всё внутри)
config_used.json                конфигурация прогона
data/unified_task_report.json   все 50 проверок с деталями
data/physics_timeline.csv       сырая физика: строка в секунду (1 Гц)
data/physics_timeline.json      та же шкала в JSON
data/telemetry.json             телеметрия выполнения: сэмпл 1 Гц + события
data/scene_meta.json            метаданные сцен Sculta
data/summary.json               краткая сводка
data/data_dictionary.csv        словарь колонок шкалы
manifest.json + SHA256SUMS.txt  провенанс прогона: seed, версии, SHA-256
scenes/scene_*.{glb,png,svg,sculta}   шесть сцен, включая storm_cinematic
logs/run.log                    полный лог с метками времени [секунды]
```

The per-second timeline records the solved state every simulated second
t = 0..T: envelope radii at 5 heights, SI condensation funnel, exact NS core
diffusion `R_c^2 = R_c0^2 + 4 nu t`, precession phase, helix phase, Kelvin
bending wave, axial pumping, peak wind and axis vorticity -- plus the derived
diagnostics (circulation, swirl ratio, enstrophy, KE proxy, pressure deficit,
EF class). The wall-clock telemetry samples every real second: active stage,
RSS memory, CPU share, progress counters.

### The HTML report (`index.html`)

Self-contained single file -- works offline from a double click:

* three.js r128 + GLTFLoader + OrbitControls + pako are embedded verbatim
  (no CDN); the JSON payload is zlib-compressed and base64-packed;
* every `.glb` scene is embedded as base64 -- **interactive 3D viewer** with
  orbit/zoom/pan, auto-rotate, wireframe, grid, reset, fullscreen, four camera
  presets, HQ toggle, FPS counter and per scene metadata;
* cinematic playback: the master clock (play/pause, scrub, speed, space and
  arrows) drives the charts cursor, the helix axis, the funnel deformation,
  debris/dust particles and the lightning schedule;
* interactive canvas charts of the per-second timeline (hover tooltips,
  legend toggles, zoom, PNG export);
* all 50 checks with filter (all/OK/FAIL) and full-text search;
* the empirical benchmark table (11 observed anchors);
* the telemetry stage Gantt + 1 Hz RSS/CPU chart;
* the full run log with live search;
* the output file manifest with SHA-256 and relative download links;
* the data dictionary and the sensitivity sweep tab;
* the **Engines tab**: the cross-check of the four standalone physics
  engines (u_max(t) and r_core(t) per engine, the core law vs the spectral
  engine, the bilingual consensus table with methods);
* the **physics texts switch**: every physics text of the report -- the
  eight timeline chart titles/subtitles, the series labels, the stat cards,
  the units (с/м/м/с/Па) and the "Master-operator letters" panel (T2, W, H,
  K, q*, S, EF explanations) -- follows the same RU/EN button as the
  interface labels and persists in the browser;
* Storm-themed decoration: gradient sky, glass panels, subtle lightning
  flashes; keyboard 1-9 switches sections; RU/EN labels switch inside the
  page; deep links `#timeline`, `#scenes`, ...; print styles and
  accessibility (aria/focus/reduced-motion).

### Four standalone physics engines (no borrowings)

`tor_lab/engines_ext.py` adds four fully independent engines -- none of
them imports `master_equation`; each carries its own formulation, numerics
and textbook basis. They exist to cross-examine the balanced solutions of
the master equation:

| engine | numerics | what it independently confirms |
|---|---|---|
| `spectral` | pseudo-spectral NS vortex: exact spectral diffusion `exp(-nu k^2 dt)` + FFT Poisson solve | the viscous core law `R_c^2 = R_c0^2 + 4 nu t` (~2% over 60 s) |
| `lagrangian` | polar particle swarm, SPH-style poly-6 kernel, angular-momentum coupling | the tangential target profile (peak at r = r_c) |
| `filaments` | ring stack, exact on-axis Biot-Savart coupling + `dR/dt = 2 nu/R`, RK4 | circulation conservation along the trunk |
| `buoyancy` | two-cell moist parcel: Brunt-Vaisala + latent heat + swirl spin-up, RK4 | moisture-limited bounded spin-up |

Run them from the menu (item **E**, attachable to the next report) or from
the CLI:

```bash
python tor_lab_cli.py --engines --engine-seconds 120
```

Every full run embeds the comparison into `data/engines_report.json` and
the new **Engines** report tab. Determinism: seeded `numpy.random.Generator`;
`tests/test_engines_ext.py` pins the schema, determinism, physical sanity
(monotone enstrophy decay, core-law agreement) and JSON round-trips.

### The Julia clone (`julia_torlab/`)

A full Julia port of the lab with **zero external dependencies** (stdlib
only): the mirrored physics core (letters W/K/H/T2 + SI q*), the same 1 Hz
timeline with derived diagnostics, the same five configs with strict
validation, the same four engines re-implemented with an **own radix-2
Cooley-Tukey FFT**, a compact 14-check unified verification, a bilingual
summary report (SVG charts + RU/EN switch) and a CLI:

```bash
cd julia_torlab
julia --project=. run.jl --run-all --config fast_preview
julia --project=. run.jl --engines --engine-seconds 120
julia --project=. run.jl --verify          # 14 identities, ALL OK
julia --project=. run.jl --lang ru|en|both
julia --project=. test/runtests.jl         # 64 tests
```

Every docstring/comment of the clone follows the same bilingual EN/~RU~
convention, and `TOR_LANG`/`--lang` switches the console language.
Results land in `julia_torlab/results/run_<stamp>/` with a SHA-256
manifest (stdlib SHA). See `julia_torlab/README.md`.

### The Storm Cinematic scene (physics decoration)

`storm_cinematic` extends the full scene with physics-decorated elements --
all colors come from the Storm theme and every element is annotated in the
scene metadata and shown in the report:

| element | physics it decorates |
|---|---|
| lightning bolts | детерминированные облако-земные разряды у воронки |
| wall cloud | стенообразное основание мезоциклона: радиус 1.9 R_env(H) по букве T2 |
| rain curtain | полупрозрачная завеса осадков на краю стенового облака |
| dust vortices | приземные вихри: диаметр масштабирован r_c(0) SI-солвера |
| emissive helix | ось A2(z,t) винтового замыкания с подсветкой |

### Tests

```
PYTHONPATH=. python3 -m pytest tests -q      # 155 passed + 3 xfail (158 total)
julia --project=. test/runtests.jl           # 50 tests of the Julia clone (was 48)
```

## Legacy CLI (unchanged contract)

```bash
python3 master_equation.py --no-menu            # build + verify + write anchors
python3 master_equation.py --no-write           # verify and print only
python3 master_equation.py --benchmark          # empirical benchmark only
```

Running without a TTY (CI, pipes) reproduces the legacy behaviour exactly, and
the committed protocols in `data/` are rewritten byte-identically.
