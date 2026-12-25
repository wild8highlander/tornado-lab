<h1 align="center">Tornado Lab</h1>

<p align="center">
  <b>PHI·GYRE numerical laboratory · independent φ point-vortex audit · source-linked SPC/NCEI/NEXRAD empirical sample</b>
</p>

<p align="center">
  One structure · one continuous flow of physics · one version
</p>

![Tornado Lab hero](docs/baku-hero.png)

---

## What this repository is

Tornado Lab is a single research repository for tornado physics. One versioned
codebase carries a continuous flow from a verified numerical core to a cinematic
visual console:

1. a pseudo-spectral incompressible Navier–Stokes core with the φ-seed and the
   Phase-Gyre control;
2. three atmospheric branches (Boussinesq + LES, conservative compressible,
   SI finite-volume);
3. coupling with observations (observed soundings, moisture, storm-relative
   frame, radar forward operator, radial fit);
4. a measured extension layer (sections 2.1–2.11) of operators, lattice
   matrices, needle models, a tornado constructor and stability laboratories;
5. a browser console that recomputes the certified formulas;
6. an independent φ point-vortex audit, four autonomous research packages and a
   source-linked empirical corpus.

Committed numerical protocols under `lab/data/` and the research packages are
**immutable experimental records**: their file names and JSON values do not
change between runs. All folder READMEs are written in English. Some long-form
research reports (`docs/`, `lab/docs/`, package `REPORT*.md` files) are kept in
Russian as archival records of the original research; the folder READMEs
summarize them in English and mark their language.

## Repository map

```text
tornado-lab/
├── README.md                     this file
├── LICENSE                       research license (EN/RU)
├── SHA256SUMS.txt                seal over the master-equation artifacts and unified results
├── .github/                      CI workflow, issue and pull-request templates
├── docs/                         cross-cutting reports: roadmap, verification, model scope, ML guide
├── lab/                          the numerical laboratory (one package, one pipeline)
│   ├── pipeline.py               the single ensemble task: every block in one run
│   ├── app.py                    HTTP API + zero-dependency browser console
│   ├── solver.py, boussinesq.py, compressible.py, atmospheric_fv.py
│   ├── operators.py, full_functions.py, lattice.py, lattice_eigen.py
│   ├── needle_model.py, needles.py, needle_derivation.py, needle_coupling.py, pi_needles.py
│   ├── vortex_grid_lab.py, tornado_state.py, vortex_core_stability.py
│   ├── sounding.py, moisture.py, moving_frame.py, radar_reference.py, forward_operator.py
│   ├── radial_fit.py, master_equation.py
│   ├── docs/                     methodology of each block (2.1–2.11 and the core)
│   ├── data/                     committed protocols and reference fields
│   ├── static/                   index.html, styles.css, app.js (no CDN)
│   └── tests/                    the lab test suite (215 tests)
├── app/                          cinematic console: Vite + React + three.js, RU/EN
└── research/                     autonomous research packages
    ├── phi_point_vortex/         independent φ point-vortex audit (8 tests)
    ├── analytical_study/         analytical addendum 2.11 (exact consequences of 2.7/2.8)
    ├── tornado_assembly/         tornado assembly: φ-funnel, needles, b-correction, screws, rivets (12 tests)
    ├── tornado_master_equation_lab/  conical master-formula laboratory, v1–v7 (31 tests)
    └── two_cylinder_tornado/     two-cylinder conical tornado animation and metrics
└── empirical/                    Moore 2013 sample + SPC 1950–2025 catalog + bounded NCEI cross-check
```

## What runs what

| Entry point | Command | What it does |
|---|---|---|
| **Numerical laboratory** | `python -m lab.pipeline` (from the repository root) | Runs the single `ensemble` task: every block and formula in one process in physics order, and writes the committed protocols to `lab/data/` plus `lab/data/unified_results.json`. |
| **Subset / smoke run** | `python -m lab.pipeline --list`, `--only block1,block2`, `--fast`, `--set block.key=value` | Selects blocks inside the same task, or writes a small smoke profile to `lab/data/_fast/`. |
| **Interactive lab console** | `cd lab && python app.py --host 0.0.0.0 --port 8000` | Serves the zero-dependency UI in `lab/static/` and the HTTP API over four physics branches. |
| **Cinematic console** | `cd app && npm ci && npm run dev` | Vite + React + three.js scene with certified browser twins and the SI conical master-equation port; `npm run build` for production. |
| **Lab tests** | `cd lab && PYTHONPATH=. python -m pytest tests -q` | 215 tests: solvers, validation, coupling, extensions, master equation. |
| **Research packages** | see each package README | Independent audits with their own scripts, committed results and tests. |
| **Empirical pipeline** | `cd empirical && python scripts/acquire_sources.py` … | Rebuilds the curated observational corpus from public sources. |

There are **no separate `run_*.py` driver scripts** in `lab/`. The former stage
drivers were removed; every numerical block is a named block of the single
`ensemble` task in `lab/pipeline.py`. `--only` runs a subset, `--fast` runs a
smoke profile, and missing inputs are taken from the committed protocols.

## Quick start

Requirements: Python **3.10+**; Node **18+** for the visual console.

**Interactive laboratory (HTTP API + browser UI):**

```bash
cd lab
python -m pip install -r requirements.txt
python app.py --host 0.0.0.0 --port 8000     # open http://localhost:8000
```

**Headless ensemble and all protocols:**

```bash
# from the repository root
python -m lab.pipeline                        # every block, one process
python -m lab.pipeline --only gyre_experiment # one block: spectral core vs control
python -m lab.pipeline --only radial_fit      # Doppler profile fit + Δp + EF catalog
python -m lab.pipeline --fast                 # smoke profile into lab/data/_fast/
```

**Cinematic console:**

```bash
cd app
npm ci
npm run selftest     # browser twins against the committed Python protocols
npm run dev          # http://localhost:5173
npm run build        # production build into app/dist
```

**Research packages** (each has its own README):

```bash
# φ point-vortex audit
cd research/phi_point_vortex
python -m unittest discover -s tests -v
python run_audit.py --output results_repro

# analytical addendum 2.11
cd research/analytical_study
python3 scripts/full_analysis.py
python3 scripts/generate_plots.py
python3 scripts/deep_analysis.py
python3 scripts/screw_thread_analysis.py
python3 scripts/b_correction_analysis.py

# tornado assembly (order matters)
cd research/tornado_assembly
for s in phi_funnel needle_bends b_water screws_debris rivets_heating assemble_compare scale_tornado make_plots; do
  python3 scripts/$s.py || break
done
python3 -m pytest tests -q && sha256sum -c SHA256SUMS.txt

# conical master-formula laboratory
cd research/tornado_master_equation_lab
python3 scripts/run_research.py
python3 scripts/run_3d_lab.py

# two-cylinder tornado
cd research/two_cylinder_tornado
python3 two_cylinder_tornado.py --quick    # smoke run
python3 two_cylinder_tornado.py            # full run: frames + GIF/MP4 + metrics
```

**Empirical pipeline:**

```bash
cd empirical
python -m pip install -r requirements.txt
python scripts/acquire_sources.py            # downloads public sources
python scripts/prepare_moore_sample.py       # curates event, soundings, radar
python -m unittest discover -s tests -v      # regression checks (13 tests)
```

## Tests and checks

| Suite | Command | Count |
|---|---|---:|
| Lab | `cd lab && PYTHONPATH=. python -m pytest tests -q` | 215 |
| φ point-vortex | `cd research/phi_point_vortex && python -m unittest discover -s tests -v` | 8 |
| Tornado assembly | `cd research/tornado_assembly && python -m pytest tests -q` | 12 |
| Master-equation lab | `cd research/tornado_master_equation_lab && PYTHONPATH=. python -m pytest tests -q` | 27 |
| Empirical | `cd empirical && python -m unittest discover -s tests -v` | 13 |
| App selftests | `cd app && npm run selftest` | 7 self-tests |
| App build | `cd app && npm run build` | TypeScript + Vite build |

All suites pass on Python 3.12 and Node 24. CI runs them on Python 3.10 and 3.12.

## The flow of physics

| Section | Where | What it computes |
|---|---|---|
| **1. Spectral core** | `lab/solver.py` | Pseudo-spectral incompressible Navier–Stokes, φ-seed (quadruplet **13, 13, 21, 21**, R₁/R₂ = φ), Phase-Gyre/Bθ control operator; Taylor–Green / ABC / Lamb–Oseen verification. |
| **2. Atmospheric branches** | `lab/boussinesq.py`, `lab/compressible.py`, `lab/atmospheric_fv.py` | Boussinesq + Smagorinsky LES, conservative compressible ideal gas, SI finite-volume branch with well-balanced hydrostatics. |
| **3. Validation** | blocks `validation1`, `validation2`, `dynamics_studies` | Controlled checks: acoustic boundaries, moving-lid Couette, radial controls. |
| **4. Observation coupling** | `lab/sounding.py`, `lab/moisture.py`, `lab/moving_frame.py`, `lab/radar_reference.py`, `lab/forward_operator.py` | OUN 72357 soundings, moist branch, storm-relative frame, radar forward operator with earned `comparable=true` flips. |
| **5. Matrix operators** | `lab/operators.py`, `lab/full_functions.py` (2.1) | Sparse gradient/divergence/Laplacian on the repository grid, direct Poisson solve, full derived-function suite (ωz budget, SRH, indices). |
| **6. Lattice matrix** | `lab/lattice.py` (2.2) | Semi-discrete Jacobian `A(q)` of the repository scheme: 3072×3072, directional check **5.7e-8**. |
| **7. Needle models** | `lab/needle_model.py`, `lab/needles.py`, `lab/needle_derivation.py` (2.3) | Aperture weight matrix, trunk reconstruction, 24→48→96 ladder, analytic derivation (exactly two design degrees of freedom). |
| **8. Needle–atmosphere coupling** | `lab/needle_coupling.py` (2.4) | Divergence-free, grid-filtered three-class needle perturbation in the SI branch. |
| **9. Discretization lab** | `lab/vortex_grid_lab.py` (2.5) | FD2/FD4/Fourier, MAC projection (divergence 6.17 → 1.2e-15), manufactured stretch identity. |
| **10. Tornado constructor** | `lab/tornado_state.py` (2.6) | Balanced tornado states on the lattice: cyclostrophic identity `dp/dr = ρu_θ²/r`, exact `C = −rhs(q)` hold, linear spectrum, surface heat flux. |
| **11. Π-needle stabilizer** | `lab/pi_needles.py` (2.7) | Neutral Goldstone-mode stabilizer; certificate γ = **1.3728838912813e-3 s⁻¹**, trunk spectrum −γ ± iβμₖ. |
| **12. Core stability** | `lab/vortex_core_stability.py` (2.8) | Rankine/Lamb–Oseen profiles, Rayleigh discriminant Φ = 2Ωζ, reduced modal closure σ_m = g₀ − ν(k²+m²) − d_m + cross_m. |
| **13. Visual console** | `app/` (2.9) | Cinematic three.js scene (funnel shaped by r_c(z), wall cloud, dust ring from C_dust(r,z), rain, lightning, chase camera) + verified browser twins of 2.7/2.8/2.10/2.11 and the SI conical master-equation port; RU/EN UI. |
| **14. Lattice spectrum** | `lab/lattice_eigen.py` (2.10) | Eigenproblem of the linearized Euler equations on the verified lattice. |
| **15. Analytical addendum** | `research/analytical_study/` (2.11) | Exact consequences of 2.7+2.8: scale invariance of γ, Kelvin band Q₁ ≈ 936.9, golden step, screw trace, rivet/flare thresholds, Burgers–Rott, non-normal transient. |
| **16. Radial fit** | `lab/radial_fit.py` (block `radial_fit`) | Generalized profile Φ(x; α, β) fitted to a Doppler snapshot, cyclostrophic Δp, condensation closure for R_funnel, SPC EF-catalog comparison. |
| **17. Tornado assembly** | `research/tornado_assembly/` | Autonomous package: φ-funnel, needle bends, b-correction and water, screws/debris, rivets, rating scaling — build and honest empirical comparison (13/13 invariants, 7 plots, 12 tests). |
| **φ point-vortex audit** | `research/phi_point_vortex/` | Independent reproducible point-vortex computations with committed results. |
| **Master-equation laboratory** | `research/tornado_master_equation_lab/` | Independent conical master-formula development, v1–v7, with committed protocols and figures. |
| **Two-cylinder tornado** | `research/two_cylinder_tornado/` | Independent two-cylinder Lamb–Oseen tornado animation, wobble/jitter metrics, φ scaling ladder. |
| **Empirical corpus** | `empirical/` | Newcastle–Moore tornado of 20 May 2013 (SPC/NCEI, two Norman soundings, KTLX NEXRAD Level II volume) + SPC 1950–2025 catalog (73,458 tracks) with bounded NCEI cross-check. |

## Key numerical results

All values are committed and reproduced by the listed commands. They certify
numerical schemes **analytically**; physical validation against the curated
observations is the goal of the coupling program (`docs/ROADMAP.md`).

**Spectral core — analytical validation** (`docs/VERIFICATION.md`, chapter 1;
grid 16³, Re = 20, dt = 0.02, 25 steps):

| Benchmark | Velocity L2 error (rel.) | Energy error (rel.) | max divergence |
|---|---:|---:|---:|
| 3D Taylor–Green | 3.34e-8 | 6.68e-8 | 1.15e-32 |
| 3D ABC / Beltrami | 4.17e-9 | 8.34e-9 | 2.01e-32 |
| Radial Lamb–Oseen benchmark | 7.95e-5 (ω L2) | — | — |

**Validation II — moving-lid Couette against the unsteady Stokes solution**
(`docs/VERIFICATION.md`, chapter 5; t = 0.1 s):

| Nz | Profile L2 error | Bottom-wall shift error | Top-wall shift error |
|---:|---:|---:|---:|
| 16 | 1.93e-3 | 2.16e-3 | 6.70e-4 |
| 32 | 5.20e-4 | 5.71e-4 | 1.66e-4 |

Radial-flow controls separate the roles of the initial conditions: vortex only
gives a weak **outward** response (+0.0024 m/s), pressure deficit only moves
**inward** (−0.057 m/s), both together move inward (−0.054 m/s).

**Unified Moore case** (`docs/VERIFICATION.md`, chapter 6; protocols in
`lab/data/`): the observed OUN 72357 sounding initializes the SI solver as an
exact discrete equilibrium (rest RHS norm 1.6e-20); planetary Coriolis
f = 8.4302e-5 s⁻¹ at the SPC track latitude; the observed KTLX volume gives a
track-bound velocity couplet of 0.4331 s⁻¹ at 107.4 m (−21.5/+25.0 m/s),
1.7 km from the SPC track line. Model–observation pairs carry explicit
`comparable=false` flags until forward operators act.

**Coupled R2–R3 case** (`lab/data/stage6_r2_seed.json`,
`empirical/data/curated/stage6_r3_comparison.json`): the storm-relative frame
moves with the SPC translation speed (9.525 m/s, azimuth 72.974°, 1243 s offset
to the KTLX volume); the φ-seed is bounded by the radar folded peak and rotated
to the track frame. The observed moist line preserves the resting sounding as
an exact discrete equilibrium (RHS < 1e-12). The forward operator flips
P1/P2/P5 to `comparable=true`: couplet shift 0.4754 vs observed 0.4331 s⁻¹,
peak folded gate speed 26.091 vs 26.0 m/s, anchor drift 355 m within the
1000 m tolerance; P3/P4 stay `comparable=false` with written rationale.

**Radial fit** (`lab/data/stage12_radial_fit.json`): Φ(x; α, β) on the
storm-centred radial envelope of the observed V_r field gives α ≈ 2.0 (upper
bound), β ≈ 0.317, V_m ≈ 19.15 m/s, R_m ≈ 100 m (lower bound); cyclostrophic
Δp(centre) ≈ 1208 Pa, Δp(R_m) ≈ 832 Pa; the condensation closure degenerates
at surface values (r_funnel = 0, explicit caveats); SPC EF-catalog comparison:
Spearman ρ ≈ 0.494 (n = 71,352), with the stated caveat that F/EF ratings are
damage ratings, not direct wind measurements.

**Extension layer** (`lab/docs/overview.md`):

- **2.1 numerics** (`lab/data/stage7_full_functions.*`): matrix operator layer
  plus full derived functions — p′ min −4856 Pa, column water 21.60 kg/m²,
  SRH 288.8 / 123.5 m² s⁻² (12/18 UTC), reported MUCAPE 4434.8 / 3316.2 J/kg,
  MUCIN −42.0 / 0.0 J/kg; ωz-budget residual RMS 2.0e-20 s⁻².
- **2.2 lattice matrix** (`lab/data/stage8_lattice.json`): 8³ grid, 3072×3072,
  directional check **5.7e-8**.
- **2.3 needle models** (`stage9_needles.*`, `stage9_needle_derivation.*`,
  `stage8_needle_ensemble.json`): aperture weight matrix (exact tent
  integrals), trunk reconstruction to 60 needles (tilt 0.970°, wander max
  405.6 m), 24→48→96 ladder, analytic derivation: exactly two design degrees
  of freedom (N = 60, radius/length = 1/20).
- **2.4 needle coupling** (`stage9_preflight.json`): divergence-free needle
  perturbation in the SI branch; honest sub-grid boundary (needle diameter
  ≈ 0.02 cells at the committed 48³ spacing).
- **2.5 grid lab** (`stage10_benchmark.json`, N = 16–128): FD2/FD4/Fourier,
  MAC flux projection (RMS divergence 6.17 → 1.2e-15 at N = 16),
  manufactured stretch identity.
- **2.6 tornado constructor** (`stage11_tornado_state.json`): balanced states,
  exact hold, linear spectrum through the 2.2 matrix (+2.0e-3 1/s at 8³),
  surface heat-flux control; documented numerical viscosity floor
  `ν ≈ 0.5 a dx`.
- **2.7 Π-needles** (`stage9_pi_antenna.json`): stabilizer certificate
  γ = 1.3728838912813e-3 s⁻¹ (verified to 2e-16),
  β = (R_cV_max/2)·ln(1/Π_a); trunk spectrum exactly −γ ± iβμₖ; network-force
  theorem: for n_θ ≥ 4 the quadratic aliasing vanishes (~1e-8); live/ghost
  probes 3.0/g·(1−e^{−gT}) against 3.0·T.
- **2.8 core stability** (`stage11_vortex_core{,_sweep}.json`): Rankine and
  Lamb–Oseen profiles keep Φ = 2Ωζ ≥ 0 over the tested radius; the modal
  closure σ_m = g₀ − ν(k²+m²) − d_m + cross_m over five scenarios lowers the
  maximum growth from +0.148 to +0.070; damping sweep d ∈ [0, 0.25].
- **2.10 lattice spectrum** (`stage2_lattice_eigen.json`): the abscissa about
  the balanced state reproduces the 2.6a value; leading modes are labelled by
  m = 0/1/2 families (+3 on the 12 grid).
- **2.11 analytical addendum** (`research/analytical_study/`): γ/S_θ invariant
  to R_c and reproduces the certificate with 0.000e+00 difference; Kelvin band
  Q₁ ≈ 936.9; m = 1/m = 2 moments vanish identically; golden collar step
  458/1200 suppresses the m = 4 harmonic 50.9× (to 0.0197); screw trace
  η_lat + η_heave = 2 exact; steel length identity
  L_screw = L_needles = π·n_θ·R_c to 1.7e-16; rivet threshold d₂ ≥ 0.130;
  static flare threshold κ_crit ≈ 1.792; Burgers–Rott vs Lamb–Oseen peak at
  1.1209·R₀, V_peak = 1.0096·V₀; non-normal transient a₂^max ≈ 0.326 at
  t ≈ 30.5 s even in a fully stable pair. All four JSON protocols reproduce
  with 0 differences at 1e-12.

**Tornado assembly** (`research/tornado_assembly/REPORT.md`): R_funnel = φ·R_core
exactly; 13/13 assembly invariants pass; 16 model–empirical pairs carry explicit
`comparable=false` flags in `data/comparison.csv`; rating scaling λ_r rises from
EF0 0.12 to EF5 2.81 (Spearman 0.49) over the SPC catalog.

**φ point-vortex audit** (`research/phi_point_vortex/results/headline.json`):

| Quantity | Value |
|---|---:|
| Golden ratio φ | 1.618033988749895 |
| Reference singular values, cubic vs direct (max rel. deviation) | 1.90e-13 |
| τ_φ (model time) | 365.792 |
| τ_φ (turnovers) | 152.416 |
| Trajectory frequency, R₂ vs ρ | 4.958333 = 119/24 (both) |
| Zero-drift identity, max rel. residual | 1.73e-16 |
| dt convergence (max \|ΔR₁\|, \|ΔR₂\|) | 1.54e-3 / 1.28e-3 |

**Empirical corpus** (`empirical/README.md`):

| Item | Size |
|---|---:|
| SPC track catalog, 1950–2025 | 73,458 rows (+ 74,956-row raw segment dump) |
| NCEI cross-check years (1999, 2005–08, 2011, 2013, 2016, 2020) | 12,783 tornado segments |
| Selected case overviews | 50 |
| Moore 2013 event | 1 SPC whole track + 2 NCEI segments |
| Observed soundings (OUN 72357, 12 and 18 UTC) | 228 profile rows |
| KTLX NEXRAD Level II volume 20130520_201643 | sweeps 0–1 curated, gate sample + NPZ |

## Documentation map

| Document | Contents |
|---|---|
| [`docs/README.md`](docs/README.md) | Index of cross-cutting reports and their languages |
| [`docs/ROADMAP.md`](docs/ROADMAP.md) | Roadmap: tornado track T1–T5, milestones R5–R6, principles |
| [`docs/VERIFICATION.md`](docs/VERIFICATION.md) | Verification report: core, validation campaigns, coupling (7 chapters) |
| [`docs/MODEL_SCOPE.md`](docs/MODEL_SCOPE.md) | Status and boundaries of the physical model |
| [`docs/MACHINE_LEARNING.md`](docs/MACHINE_LEARNING.md) | Curated datasets mapped to ML feature/target tasks |
| [`lab/README.md`](lab/README.md) | Laboratory: equations, Phase-Gyre, HTTP API, CLI, protocols, module map |
| [`lab/docs/README.md`](lab/docs/README.md) | Index of per-block methodology documents (2.1–2.11) |
| [`app/README.md`](app/README.md) | Visual console: browser physics twins, scene, honesty notes |
| [`research/README.md`](research/README.md) | Research packages: purpose, entry points, outputs, tests |
| [`research/phi_point_vortex/README.md`](research/phi_point_vortex/README.md) | Independent φ point-vortex audit |
| [`research/analytical_study/README.md`](research/analytical_study/README.md) | Analytical addendum 2.11 and its four reports |
| [`research/tornado_assembly/README.md`](research/tornado_assembly/README.md) | Tornado assembly package |
| [`research/tornado_master_equation_lab/README.md`](research/tornado_master_equation_lab/README.md) | Conical master-formula laboratory v1–v7 |
| [`research/two_cylinder_tornado/README.md`](research/two_cylinder_tornado/README.md) | Two-cylinder conical tornado package |
| [`empirical/README.md`](empirical/README.md) | Empirical coverage, reproducible pipeline, measurement boundaries |
| [`empirical/REPORT.md`](empirical/REPORT.md) | Event, soundings, radar, QC and model boundaries |
| [`empirical/CATALOG_REPORT.md`](empirical/CATALOG_REPORT.md), [`empirical/NCEI_RECONCILIATION.md`](empirical/NCEI_RECONCILIATION.md), [`empirical/INDICATORS.md`](empirical/INDICATORS.md) | Wide catalog, NCEI cross-check, indicator tables |

## Data provenance

All empirical inputs are **public** U.S. sources downloaded by the committed
scripts, with per-file SHA-256 manifests:

- **SPC** (Storm Prediction Center) tornado database, 1950–2025;
- **NCEI** (NOAA Storm Events database) details/fatalities/locations;
- **NEXRAD Level II** KTLX volume (NCEI/Unidata archive);
- **University of Wyoming** observed Norman soundings (OUN 72357);
- NWS publications (service assessment, storm data) for the Moore event.

U.S. government data are in the public domain; residual terms of the original
sources apply. See `empirical/data/source_manifest.json` and
`empirical/data/raw_file_manifest.csv` for the complete URL-and-hash chain.

## Using the data for machine learning

The curated tables are ML-ready (normalized columns, explicit missing markers,
QC flags, stable schemas). [`docs/MACHINE_LEARNING.md`](docs/MACHINE_LEARNING.md)
maps every dataset — catalog, segments, indicators, radar slices, soundings,
model diagnostics — to typical feature/target formulations and includes loading
snippets. In the coupling program these models double as fast surrogates and
priors for the physics solver (`docs/ROADMAP.md`, milestone R5).

## Integrity

- `SHA256SUMS.txt` (repository root) seals the master-equation artifacts and
  the unified results file. Verify with `sha256sum -c SHA256SUMS.txt`.
- `research/tornado_assembly/SHA256SUMS.txt` covers the whole assembly package.
- `lab/data/` protocols are immutable experimental records; the `--fast` smoke
  profile writes to the ignored `lab/data/_fast/` directory and never replaces
  committed protocols.

## License

Copyright © 2026 **Isaev Iskhak Khamzatovich** (ORCID
[0009-0003-7299-0701](https://orcid.org/0009-0003-7299-0701)). All rights
reserved. Released under a research license — see [`LICENSE`](LICENSE).
Viewing, reading, cloning for personal non-commercial academic study, local
runs for reproducibility checks and citation with attribution are permitted;
redistribution of substantial parts, commercial use and misattribution are not.
Third-party public data keep the terms of their original sources.

## Contact

Isaev Iskhak Khamzatovich · [aslan08_05@mail.ru](mailto:aslan08_05@mail.ru) ·
[ORCID 0009-0003-7299-0701](https://orcid.org/0009-0003-7299-0701)
