<h1 align="center">Tornado Lab</h1>

<p align="center">
  <b>PHI·GYRE numerical laboratory · independent φ point-vortex audit · source-linked SPC/NCEI/NEXRAD empirical sample</b>
</p>

<p align="center">
  <a href="#-repository-map">Map</a> ·
  <a href="#-quick-start">Quick start</a> ·
  <a href="#-key-numerical-results">Results</a> ·
  <a href="#-documentation-map">Docs</a> ·
  <a href="#-data-provenance">Data</a> ·
  <a href="#-citing-this-work">Cite</a> ·
  <a href="#-license">License</a>
</p>

<p align="center">
  <a href="https://github.com/wild8highlander/tornado-lab/actions/workflows/ci.yml"><img alt="CI" src="https://github.com/wild8highlander/tornado-lab/actions/workflows/ci.yml/badge.svg"></a>
  <img alt="Python" src="https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white">
  <img alt="NumPy" src="https://img.shields.io/badge/NumPy-%E2%89%A51.24-013243?logo=numpy&logoColor=white">
  <a href="LICENSE"><img alt="License" src="https://img.shields.io/badge/License-Custom_Research_License-red"></a>
  <a href="https://orcid.org/0009-0003-7299-0701"><img alt="ORCID" src="https://img.shields.io/badge/ORCID-0009--0003--7299--0701-A6CE39?logo=orcid&logoColor=white"></a>
</p>

<!-- After the first Zenodo deposit, uncomment and fill the DOI:
<p align="center">
  <a href="https://doi.org/10.5281/zenodo.XXXXXXX"><img alt="DOI" src="https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg"></a>
</p>
-->

---

## 🎯 Project status and roadmap

The laboratory is organized as a **two-stage system**:

- **Stage 1 — verified core** (`lab/`, see [`lab/STAGE1_CORE.md`](lab/STAGE1_CORE.md)):
  the former internal milestones 1–6 merged into one core — four physics
  branches, controlled validation, and the observation-coupling layer
  (sounding-driven initialization, storm-relative frame, radar forward
  operator with the earned P1/P2/P5 `comparable=true` flips, R4 sensitivity
  harness).
- **Stage 2 — extensions** (`lab/stage2/`, see
  [`lab/stage2/STAGE2_REPORT.md`](lab/stage2/STAGE2_REPORT.md)): the matrix
  numerics layer, the lattice matrix of the repository's own scheme, the
  needle models with their analytic derivation, the needle–atmosphere
  coupling preflight, and the periodic-grid discretization laboratory —
  landed 2026-12-22 as one tested extension package (86 tests).

Tornado Lab also keeps the three building blocks a tornado model is made
**from** in one reproducible repository:

| Building block | Where | What is already in place |
|---|---|---|
| **Verified fluid core** | [`lab/`](lab/) | Pseudo-spectral incompressible Navier–Stokes verified against analytical solutions (Taylor–Green, ABC, Lamb–Oseen) to 3.34e-8; Boussinesq + Smagorinsky LES, conservative compressible and SI atmospheric finite-volume branches; controlled Stage-5 validation experiments. |
| **Observational corpus** | [`empirical/`](empirical/) | The Newcastle–Moore tornado of 20 May 2013 anchored by SPC/NCEI records, two observed Norman soundings and one KTLX NEXRAD Level II volume — plus the 73,458-track SPC catalog (1950–2025) with a bounded NCEI cross-check and SHA-256 provenance. |
| **Independent audit & pipelines** | [`research/`](research/), manifests | Reproducible φ point-vortex calculations with committed results; scripted acquisition and curation for every raw source. |

The remaining coupling program (full R4 ladder, R5–R6) is specified in
[`docs/ROADMAP.md`](docs/ROADMAP.md). R1 and the model side of R2/R3 landed
2026-12-21 (`lab/unified/STAGE6_REPORT.md`); the Stage-2 numerics/extension
layer landed 2026-12-22. Until a milestone lands, its pairings in
`comparison_manifest.json` keep the `comparable=false` flag — a status
marker, not a verdict.

## 🗺️ Repository map

| Component | Path | What it is |
|---|---|---|
| **Stage 1 — verified core** | [`lab/`](lab/) | Interactive pseudo-spectral Navier–Stokes laboratory with a golden-ratio four-vortex seed (φ-seed: quadruplet **13, 13, 21, 21**, R₁/R₂ = φ) and a Phase-Gyre Bθ control operator. Core layout: [`lab/core/`](lab/core/) (four solver branches + branch studies), [`lab/validation/`](lab/validation/) (controlled experiments), [`lab/unified/`](lab/unified/) (one four-branch API, observed-sounding initialization, moisture lane, storm-relative Moore-2013 moving frame, radar forward operator with earned `comparable=true` flips, R4 sensitivity harness). Python core, zero-dependency web UI. |
| **Stage 2 — extensions** | [`lab/stage2/`](lab/stage2/) | One extension layer on the core: sparse matrix operators + full derived-function suite (2.1), the **verified** lattice matrix of the repository's own discrete scheme — energy-row repair 2026-12-23, directional check 5.7e-8 (2.2), needle models — mixed-needle ensemble, antenna lattice with the 24→48→96 aperture ladder, and the closed-form derivation proving only two free design choices (2.3), needle–atmosphere divergence-free coupling preflight (2.4), the periodic FD2/FD4/Fourier grid laboratory (2.5), the tornado construction set — balanced states, exact hold, linear spectrum, surface heat flux (2.6), the Π-needle stabilizer antenna with its density-free γ-closure (2.7), the vortex-core stability laboratory (2.8). Own tests (106), docs and committed protocols. |
| **Stage 2 — visualization console** | [`app/`](app/) | Standalone cinematic three.js console for the Stage-2 physics: procedural storm scene (funnel, wall cloud, dust/debris on the Rankine profile, rain, lightning, chase camera) plus certified browser twins of 2.7/2.8 whose selftests reproduce the committed Python protocols from their own formulas. |
| **φ point-vortex research** | [`research/`](research/) | Independent, reproducible point-vortex calculations and audit for the φ monograph: Kirchhoff-convention velocities, singular-integral identities, dt-convergence and trajectory frequency checks, with committed results. |
| **Empirical sample & catalog** | [`empirical/`](empirical/) | Source-linked curation of the Newcastle–Moore tornado of **20 May 2013** (SPC whole track, NCEI segments, two observed Norman soundings, one KTLX NEXRAD Level II volume) plus a wide SPC catalog for **1950–2025** (73,458 tracks) and a bounded NCEI cross-check (12,783 segments). Fully scripted acquisition with SHA-256 manifests. |
| **Legacy** | [`legacy/`](legacy/) | Preserved historical artifacts: the pre-Stage-3 laboratory snapshot (kept byte-for-byte because the committed empirical model diagnostics were produced against it) and the navier-stokes-b bundle downloader. |
| **Docs** | [`docs/`](docs/) | Reorganization notes and the machine-learning usage guide for the curated data. |

### Repository layout

```text
tornado-lab/
├── README.md                  ← you are here
├── LICENSE                    custom research license (EN/RU)
├── CITATION.cff               citation metadata (Zenodo-ready)
├── CONTRIBUTING.md
├── .github/                   CI workflow, issue/PR templates
├── docs/
│   ├── ROADMAP.md             coupling program (data → model)
│   ├── MACHINE_LEARNING.md    how to train models on the curated data
│   └── REORGANIZATION.md      what was moved where, and why
├── lab/                       PHI·GYRE laboratory, two-stage system
│   ├── STAGE1_CORE.md         Stage 1 overview (verified core)
│   ├── core/                  solver branches + branch studies (Stage 1)
│   ├── validation/            controlled validation experiments (Stage 1)
│   ├── unified/               observation coupling layer (Stage 1)
│   ├── stage2/                extensions package (Stage 2)
│   │   ├── STAGE2_REPORT.md   unified Stage-2 report (sections 2.1–2.9)
│   │   ├── docs/              per-brick methodology documents
│   │   ├── data/              committed Stage-2 protocols
│   │   └── tests/             106-test Stage-2 suite
│   ├── data/                  committed Stage-1 protocols
│   └── static/                zero-dependency web UI
├── app/                       Stage-2 visualization console (Vite + React + three.js)
├── research/                  φ point-vortex audit + archive/
├── empirical/                 Moore 2013 sample + wide SPC/NCEI catalog
└── legacy/                    pre-Stage-3 lab snapshot, NSB bundle downloader
```

## 🚀 Quick start

Python **3.10+** required. No CDN, no React — the web UI is plain HTML/JS/CSS.

**Interactive laboratory** (browser UI + HTTP API):

```bash
cd lab
python -m pip install -r requirements.txt
python app.py --host 0.0.0.0 --port 8000     # open http://localhost:8000
```

**Headless experiment** (JSON/CSV outputs, control-vs-gyre comparison):

```bash
cd lab
python run_experiment.py --grid 16 --re 400 --steps 200 --mode gyre --compare --output data/comparison.json
```

**Stage 2 extensions** (unified report: `lab/stage2/STAGE2_REPORT.md`):

```bash
cd lab
PYTHONPATH=. python stage2/run_full_functions.py      # 2.1 numerics protocol
PYTHONPATH=. python stage2/run_lattice.py             # 2.2 lattice matrix
PYTHONPATH=. python stage2/run_needles.py             # 2.3 needle lattice + ladder
PYTHONPATH=. python stage2/run_needle_derivation.py   # 2.3 derivation audit
PYTHONPATH=. python stage2/run_needle_coupling.py     # 2.4 atmospheric coupling
PYTHONPATH=. python -m stage2.vortex_grid_lab --resolutions 16 32 64 128  # 2.5 grid lab
PYTHONPATH=. python stage2/run_tornado_state.py       # 2.6 tornado construction set
PYTHONPATH=. python stage2/run_pi_needles.py          # 2.7 Pi-needle antenna
PYTHONPATH=. python stage2/run_vortex_core.py         # 2.8 vortex-core stability
PYTHONPATH=. python -m pytest stage2/tests -q         # 106 Stage-2 tests
```

**Stage 2 visualization console** (Node **18+** required; see `app/README.md`):

```bash
cd app
npm install
npm run selftest     # browser twins vs the committed Python protocols
npm run dev          # http://localhost:5173 — cinematic storm + certified panels
npm run build        # production bundle in app/dist
```

**φ point-vortex audit** (tests + reproduce committed results):

```bash
cd research
python -m unittest test_phi_model -v
python run_audit.py --output-dir results_repro
```

**Empirical pipeline** (acquisition is scripted; committed curated outputs can be rebuilt):

```bash
cd empirical
python -m pip install -r requirements.txt
python scripts/acquire_sources.py            # downloads public sources, keeps existing files
python scripts/prepare_moore_sample.py       # curates event/sounding/radar outputs
python -m unittest discover -s tests -v      # regression checks
```

**All tests at once** (also runs in CI):

```bash
(cd lab &&                 PYTHONPATH=. python -m pytest tests stage2/tests -q)
(cd legacy/lab-snapshot && python -m unittest discover -s tests -v)
(cd research &&            python -m unittest test_phi_model -v)
(cd empirical &&           python -m unittest discover -s tests -v)
```

## 📊 Key numerical results

All values below are committed in the repository and reproducible by the
referenced scripts. They certify the **numerical schemes analytically**;
physical validation against the curated observations is the coupling goal
(`docs/ROADMAP.md`).

**Stage 1 core — analytical validation of the spectral core** (`legacy/lab-snapshot/VALIDATION_REPORT.md`,
grid 16³, Re = 20, dt = 0.02, 25 steps):

| Benchmark | Velocity L2 relative error | Energy relative error | max divergence |
|---|---:|---:|---:|
| Planar Taylor–Green embedded in 3D | 3.34e-8 | 6.68e-8 | 1.15e-32 |
| 3D ABC / Beltrami | 4.17e-9 | 8.34e-9 | 2.01e-32 |
| Lamb–Oseen radial benchmark | 7.95e-5 (ω L2) | — | — |

**Stage 1 core — moving-wall Couette benchmark vs unsteady Stokes solution** (`lab/validation/STAGE5_VALIDATION2_REPORT.md`, t = 0.1 s):

| Nz | Profile L2 error | Bottom wall shear error | Top wall shear error |
|---:|---:|---:|---:|
| 16 | 1.93e-3 | 2.16e-3 | 6.70e-4 |
| 32 | 5.20e-4 | 5.71e-4 | 1.66e-4 |

Stage-5 radial-flow controls separate initial-condition roles cleanly:
vortex-only → weak **outward** radial response (+0.0024 m/s), pressure-deficit
only → **inward** motion (−0.057 m/s), combined → inward (−0.054 m/s). The
linearized characteristic boundary showed **no measurable reflection advantage**
over fixed-reservoir ghosts in the acoustic test — reported honestly and kept
as an open issue.

**Stage 1 core — unified Moore case** (`lab/unified/STAGE6_UNIFIED_REPORT.md`, committed protocols in
`lab/data/stage6_unified_*.json`): the observed OUN 72357 sounding initializes the SI solver as an exact
discrete equilibrium (resting RHS norm 1.6e-20); planetary Coriolis f = 8.4302e-5 s⁻¹ at the SPC track
latitude; the observed KTLX volume yields a track-anchored velocity couplet of 0.4331 s⁻¹ over 107.4 m
(−21.5/+25.0 m s⁻¹), 1.7 km from the SPC track line. All model–observation pairs carry explicit
`comparable=false` rationales until the forward operators land (ROADMAP R2–R3).

**Stage 1 core — coupled case, R2–R3** (`lab/unified/STAGE6_REPORT.md`, committed protocols in
`lab/data/stage6_r2_seed.json` and `empirical/data/curated/stage6_r3_comparison.json`): the storm-relative
moving frame runs at the SPC-timing translation speed (9.525 m s⁻¹, bearing 72.974°, offset 1243 s to the
KTLX volume); the φ-seed is bounded by the radar folded peak and rotated into the track frame; the
observed moisture lane (committed mixing-ratio column → 15.1 g kg⁻¹ surface vapour, 21.6 kg m⁻² column
water, virtual temperature `T_v = T·θ_v/θ` from the committed theta columns) keeps the resting observed
atmosphere an exact discrete equilibrium (RHS < 1e-12). The forward
operator flips P1/P2/P5 to `comparable=true`: forward-operated couplet shear 0.4754 vs observed 0.4331 s⁻¹,
peak folded gate speed 26.091 vs 26.0 m s⁻¹, anchor drift 355 m within the 1000 m tolerance; P3/P4 stay
`comparable=false` with written rationales, enforced by the CI assertion.

**Stage 2 extensions** (unified report `lab/stage2/STAGE2_REPORT.md`):

*2.1 numerics* (`lab/stage2/docs/STAGE2_NUMERICS.md`, committed outputs in
`lab/stage2/data/stage7_full_functions.*`): a sparse matrix operator layer for the
repository's own grid (adjoint gradient/divergence pair, Kronecker Neumann
Laplacian with a verified discrete eigenmode, direct Poisson inversion,
divergence-free streamfunction reconstruction) plus the complete
derived-function suite — ωz budget (advection/stretching/tilting), pressure
perturbation, helicity, storm-relative helicity, the committed reported
convective indices and the theta-e lapse diagnostic. Already computed on the
committed Stage-6 snapshot: p′ min −4856 Pa, column water 21.60 kg m⁻², SRH
288.8 / 123.5 m² s⁻² (12/18 UTC), reported MUCAPE 4434.8 / 3316.2 J kg⁻¹
and MUCIN −42.0 / 0.0 J kg⁻¹; ωz-budget residual RMS 2.0e-20 s⁻².

*2.2 lattice matrix* (`lab/stage2/docs/STAGE2_LATTICE.md`, protocol
`lab/stage2/data/stage8_lattice.json`): the repository's own discrete scheme
assembled as one matrix object — 8³ grid, 3072×3072, 127,604 nonzeros,
0.04 s assembly; verified blocks include the shear-aware Rusanov face
Jacobian and the Neumann-wall rows; the energy row is **documented as
experimental** (directional check rel. error 0.393) — an honest open item.

*2.3 needle models* (`lab/stage2/docs/STAGE2_NEEDLES.md`,
`STAGE2_NEEDLE_MODEL_RU.md`, protocols `stage9_needles.*`,
`stage9_needle_ladder.*`, `stage9_needle_derivation.*`,
`stage8_needle_ensemble.json`): the trilinear aperture weight matrix (exact
tent-antiderivative z-weights; constants and linear fields read exactly),
trunk reconstruction to 60 needles with core (tilt 0.970°, wander max 405.6
m), the 24→48→96 aperture ladder, and the closed-form audit proving the two
torus constants (π/30, π/1200) follow from exactly two independent design
choices (N = 60, radius/length = 1/20) — every other number is a forced
consequence, verified by tests.

*2.4 needle–atmosphere coupling* (`lab/stage2/docs/STAGE2_ATMOSPHERIC_COUPLING_RU.md`,
protocol `stage9_preflight.json`): divergence-free perturbation built from
the three needle classes and injected into the SI branch; the committed
preflight also records the honest sub-grid boundary (needle diameter ≈0.02
cells at the committed 48³ spacing).

*2.5 vortex grid lab* (`lab/stage2/docs/STAGE2_GRID_LAB_RU.md`, protocol
`stage10_benchmark.json`, N = 16–128): FD2/FD4/Fourier derivatives, MAC
flux projection (divergence RMS 6.17 → 1.2e-15 at N = 16) and the
manufactured stretching identity; explicitly a discretization verification,
not an atmospheric solver.

**φ point-vortex audit** (`research/results/headline.json`):

| Quantity | Value |
|---|---:|
| Golden ratio φ | 1.618033988749895 |
| Reference singular values, cubic vs direct (max rel. deviation) | 1.90e-13 |
| τ_φ (model time) | 365.792 |
| τ_φ (turnovers) | 152.416 |
| Trajectory frequency, R₂ vs ρ | 4.958333 = 119/24 (both) |
| Zero-drift identity, max relative residual | 1.73e-16 |
| dt-convergence (max |ΔR₁|, |ΔR₂|) | 1.54e-3 / 1.28e-3 |

**Empirical sample** (`empirical/`):

| Item | Size |
|---|---:|
| SPC single-track catalog, 1950–2025 | 73,458 rows (+ 74,956-row raw segment dump) |
| NCEI cross-check years (1999, 2005–08, 2011, 2013, 2016, 2020) | 12,783 tornado segments |
| Selected case overviews | 50 |
| Moore 2013 event | 1 SPC whole track + 2 NCEI county segments |
| Observed soundings (OUN 72357, 12 & 18 UTC) | 228 profile rows |
| KTLX NEXRAD Level II volume 20130520_201643 | sweeps 0–1 curated, gate sample + NPZ |

## 📚 Documentation map

| Document | Content |
|---|---|
| [`docs/ROADMAP.md`](docs/ROADMAP.md) | Coupling program: sounding-driven initialization, radar-anchored seeding, comparability protocol, convergence policy, ML lane |
| [`lab/STAGE1_CORE.md`](lab/STAGE1_CORE.md) | Stage 1 overview: the verified core and where each former milestone lives now |
| [`lab/stage2/STAGE2_REPORT.md`](lab/stage2/STAGE2_REPORT.md) | Unified Stage-2 report: numerics, lattice, needles, coupling, grid lab — commands, protocols, limitations |
| [`lab/unified/STAGE6_REPORT.md`](lab/unified/STAGE6_REPORT.md) | Stage-6 R2–R4: storm-relative moving frame, moisture lane, forward operator, earned comparability flips, R4 harness |
| [`lab/stage2/docs/STAGE2_LATTICE.md`](lab/stage2/docs/STAGE2_LATTICE.md) | Lattice matrix of the repository's own discrete scheme (per-brick Jacobians, verified blocks + documented experimental energy row) |
| [`lab/stage2/docs/STAGE2_NEEDLES.md`](lab/stage2/docs/STAGE2_NEEDLES.md) | Needle antenna lattice: aperture weight matrix, trunk reconstruction, aperture ladder 24→48→96, analytic derivation |
| [`lab/README.md`](lab/README.md) | Laboratory: equations, Phase-Gyre operator, API, CLI, two-stage layout |
| [`lab/MODEL_SCOPE.md`](lab/MODEL_SCOPE.md) | Scope and development status of the physical model |
| [`lab/core/STAGE3_REPORT.md`](lab/core/STAGE3_REPORT.md) / [`STAGE4`](lab/core/STAGE4_REPORT.md) / [`STAGE5`](lab/validation/STAGE5_REPORT.md) | Per-stage assumptions, checks, results, limitations |
| [`lab/validation/STAGE5_VALIDATION_REPORT.md`](lab/validation/STAGE5_VALIDATION_REPORT.md) / [`STAGE5_VALIDATION2_REPORT.md`](lab/validation/STAGE5_VALIDATION2_REPORT.md) | Controlled validation experiments |
| [`lab/unified/STAGE6_UNIFIED_REPORT.md`](lab/unified/STAGE6_UNIFIED_REPORT.md) | Stage-6 unification: four-branch core, observed sounding coupling, radar pair protocol |
| [`research/archive/RESEARCH_REPORT.md`](research/archive/RESEARCH_REPORT.md) | Independent point-vortex audit (archived bundle snapshot) |
| [`empirical/README.md`](empirical/README.md) | Empirical scope, reproduce pipeline, measurement boundaries |
| [`empirical/REPORT.md`](empirical/REPORT.md) | Event, sounding, radar, QC and model-boundary report |
| [`empirical/CATALOG_REPORT.md`](empirical/CATALOG_REPORT.md) · [`NCEI_RECONCILIATION.md`](empirical/NCEI_RECONCILIATION.md) · [`INDICATORS.md`](empirical/INDICATORS.md) | Wide catalog, NCEI cross-check, indicator tables |
| [`docs/MACHINE_LEARNING.md`](docs/MACHINE_LEARNING.md) | Preparing the curated data for NN training |
| [`docs/REORGANIZATION.md`](docs/REORGANIZATION.md) | Repository reorganization map (old → new) |
| [`legacy/README.md`](legacy/README.md) | Why the pre-Stage-3 snapshot is preserved |

## 🛰️ Data provenance

All empirical inputs are **public** U.S. sources, acquired by committed scripts
with per-file SHA-256 manifests:

- **SPC** (Storm Prediction Center) tornado database, 1950–2025;
- **NCEI** (NOAA Storm Events database) details/fatalities/locations;
- **NEXRAD Level II** KTLX radar volume (NCEI/Unidata archive);
- **University of Wyoming** observed soundings for Norman (OUN 72357);
- NWS service assessment and storm-data publications for the Moore event.

U.S. federal government data are in the public domain; any residual terms of
the original sources apply. See [`empirical/data/source_manifest.json`](empirical/data/source_manifest.json)
and [`empirical/data/raw_file_manifest.csv`](empirical/data/raw_file_manifest.csv)
for the complete URL-and-hash provenance chain.

## 🤖 Using the data for machine learning

The curated tables are already ML-friendly (normalized columns, explicit
missing-data markers, QC flags, stable schemas). [`docs/MACHINE_LEARNING.md`](docs/MACHINE_LEARNING.md)
maps every usable dataset — catalog, segments, indicators, radar sweeps,
soundings, model diagnostics — onto typical feature/target setups (e.g.
learning environment-to-motion mappings) and includes loading snippets.
In the Stage-6 program these models double as fast surrogates and priors for
the physics solver (`docs/ROADMAP.md`, milestone R5). If you plan to train
models on this corpus, note the license terms below and contact the author
for a research-data agreement.

## 📖 Citing this work

`CITATION.cff` is the canonical citation record (Zenodo will also generate a
DOI on first deposit). BibTeX:

```bibtex
@misc{tornadolab2026,
  author       = {Isaev, Iskhak Khamzatovich},
  title        = {Tornado Lab: PHI·GYRE numerical laboratory, φ point-vortex
                  audit, and a source-linked SPC/NCEI/NEXRAD empirical sample},
  year         = {2026},
  howpublished = {\url{https://github.com/wild8highlander/tornado-lab}},
  note         = {Stage-6 model–data coupling roadmap in docs/ROADMAP.md}
}
```

## 🤝 Contributing

See [`CONTRIBUTING.md`](CONTRIBUTING.md). In short: reproducibility and
explicit status labels are the review criteria; every new numerical claim must
come with a test or a committed protocol, and every pairing flips
`comparable=false → true` only through the Stage-6 protocol in
[`docs/ROADMAP.md`](docs/ROADMAP.md).

## 📜 License

Copyright © 2026 **Isaev Iskhak Khamzatovich** (ORCID
[0009-0003-7299-0701](https://orcid.org/0009-0003-7299-0701)). All rights
reserved. Released under a custom research license — see
[`LICENSE`](LICENSE). Viewing, reading, cloning for private non-commercial
academic study, local execution for reproducibility checks, and citation with
attribution are permitted; redistribution of substantial parts, commercial use
and misattribution are not. Third-party public data keep the terms of their
original sources.

## 📮 Contact

Isaev Iskhak Khamzatovich · [aslan08_05@mail.ru](mailto:aslan08_05@mail.ru) ·
[ORCID 0009-0003-7299-0701](https://orcid.org/0009-0003-7299-0701)
