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

Tornado Lab keeps the three building blocks a tornado model is made **from**
in one reproducible repository:

| Building block | Where | What is already in place |
|---|---|---|
| **Verified fluid core** | [`lab/`](lab/) | Pseudo-spectral incompressible Navier–Stokes verified against analytical solutions (Taylor–Green, ABC, Lamb–Oseen) to 3.34e-8; Boussinesq + Smagorinsky LES, conservative compressible and SI atmospheric finite-volume branches; controlled Stage-5 validation experiments. |
| **Observational corpus** | [`empirical/`](empirical/) | The Newcastle–Moore tornado of 20 May 2013 anchored by SPC/NCEI records, two observed Norman soundings and one KTLX NEXRAD Level II volume — plus the 73,458-track SPC catalog (1950–2025) with a bounded NCEI cross-check and SHA-256 provenance. |
| **Independent audit & pipelines** | [`research/`](research/), manifests | Reproducible φ point-vortex calculations with committed results; scripted acquisition and curation for every raw source. |

The remaining work is their **coupling**: sounding-driven initialization of
the atmospheric solver, radar-anchored vortex seeding, and a per-pair
model–observation comparability protocol. That program is specified as
**Stage 6** in [`docs/ROADMAP.md`](docs/ROADMAP.md) — milestones R1–R6 with
concrete inputs, work items and acceptance criteria. **R1 and the model side
of R2/R3 landed 2026-12-21** (`lab/STAGE6_REPORT.md`): storm-relative moving
frame, radar-anchored moist seed, the forward operator with the earned
P1/P2/P5 flips, and the R4 convergence harness; R5–R6 and the full R4 ladder
remain open. Until a milestone lands, its pairings in
`comparison_manifest.json` keep the `comparable=false` flag — a status
marker, not a verdict.

## 🗺️ Repository map

| Component | Path | What it is |
|---|---|---|
| **PHI·GYRE laboratory** | [`lab/`](lab/) | Interactive pseudo-spectral Navier–Stokes laboratory with a golden-ratio four-vortex seed (φ-seed: quadruplet **13, 13, 21, 21**, R₁/R₂ = φ) and a Phase-Gyre Bθ control operator. Extensions: Boussinesq buoyancy + Smagorinsky LES, conservative compressible ideal-gas branch (Stage 3), SI atmospheric finite-volume prototype (Stage 4), controlled validation experiments (Stage 5), the Stage-6 unification (one four-branch API, observed-sounding initialization, planetary Coriolis), and the Stage-6 max-physics lane — warm-cloud moisture from the observed dewpoint with latent heating, the storm-relative Moore-2013 moving frame, the radar forward operator with earned `comparable=true` flips (P1/P2/P5), and the R4 convergence harness. Python core, zero-dependency web UI. |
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
│   ├── ROADMAP.md             Stage-6 coupling program (data → model)
│   ├── MACHINE_LEARNING.md    how to train models on the curated data
│   └── REORGANIZATION.md      what was moved where, and why
├── lab/                       PHI·GYRE laboratory (stages 1–5)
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
(cd lab &&                 PYTHONPATH=. python -m pytest tests -q)
(cd legacy/lab-snapshot && python -m unittest discover -s tests -v)
(cd research &&            python -m unittest test_phi_model -v)
(cd empirical &&           python -m unittest discover -s tests -v)
```

## 📊 Key numerical results

All values below are committed in the repository and reproducible by the
referenced scripts. They certify the **numerical schemes analytically**;
physical validation against the curated observations is the Stage-6 goal
(`docs/ROADMAP.md`).

**Analytical validation of the spectral core** (`legacy/lab-snapshot/VALIDATION_REPORT.md`,
grid 16³, Re = 20, dt = 0.02, 25 steps):

| Benchmark | Velocity L2 relative error | Energy relative error | max divergence |
|---|---:|---:|---:|
| Planar Taylor–Green embedded in 3D | 3.34e-8 | 6.68e-8 | 1.15e-32 |
| 3D ABC / Beltrami | 4.17e-9 | 8.34e-9 | 2.01e-32 |
| Lamb–Oseen radial benchmark | 7.95e-5 (ω L2) | — | — |

**Stage 5 moving-wall Couette benchmark vs unsteady Stokes solution** (`lab/STAGE5_VALIDATION2_REPORT.md`, t = 0.1 s):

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

**Stage 6 unified Moore case** (`lab/unified/STAGE6_UNIFIED_REPORT.md`, committed protocols in
`lab/data/stage6_unified_*.json`): the observed OUN 72357 sounding initializes the SI solver as an exact
discrete equilibrium (resting RHS norm 1.6e-20); planetary Coriolis f = 8.4302e-5 s⁻¹ at the SPC track
latitude; the observed KTLX volume yields a track-anchored velocity couplet of 0.4331 s⁻¹ over 107.4 m
(−21.5/+25.0 m s⁻¹), 1.7 km from the SPC track line. All model–observation pairs carry explicit
`comparable=false` rationales until the forward operators land (ROADMAP R2–R3).

**Stage 6 coupled case, R2–R3** (`lab/STAGE6_REPORT.md`, committed protocols in
`lab/data/stage6_r2_seed.json` and `empirical/data/curated/stage6_r3_comparison.json`): the storm-relative
moving frame runs at the SPC-timing translation speed (9.525 m s⁻¹, bearing 72.974°, offset 1243 s to the
KTLX volume); the φ-seed is bounded by the radar folded peak and rotated into the track frame; the
warm-cloud moisture lane (dewpoint → 15.1 g kg⁻¹ surface vapour, 21.8 mm column water, latent heating
`L_v(T)`) keeps the resting observed atmosphere an exact discrete equilibrium (RHS 2.3e-20). The forward
operator flips P1/P2/P5 to `comparable=true`: forward-operated couplet shear 0.4752 vs observed 0.4331 s⁻¹,
peak folded gate speed 26.089 vs 26.0 m s⁻¹, anchor drift 355 m within the 1000 m tolerance; P3/P4 stay
`comparable=false` with written rationales, enforced by the CI assertion.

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
| [`docs/ROADMAP.md`](docs/ROADMAP.md) | Stage 6: sounding-driven initialization, radar-anchored seeding, comparability protocol, convergence policy, ML lane |
| [`lab/STAGE6_REPORT.md`](lab/STAGE6_REPORT.md) | Stage-6 R2–R4: storm-relative moving frame, moisture lane, forward operator, earned comparability flips, R4 harness |
| [`lab/README.md`](lab/README.md) | Laboratory: equations, Phase-Gyre operator, API, CLI, stages 3–5 |
| [`lab/MODEL_SCOPE.md`](lab/MODEL_SCOPE.md) | Scope and development status of the physical model |
| [`lab/STAGE3_REPORT.md`](lab/STAGE3_REPORT.md) / [`STAGE4`](lab/STAGE4_REPORT.md) / [`STAGE5`](lab/STAGE5_REPORT.md) | Per-stage assumptions, checks, results, limitations |
| [`lab/STAGE5_VALIDATION_REPORT.md`](lab/STAGE5_VALIDATION_REPORT.md) / [`STAGE5_VALIDATION2_REPORT.md`](lab/STAGE5_VALIDATION2_REPORT.md) | Controlled validation experiments |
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
